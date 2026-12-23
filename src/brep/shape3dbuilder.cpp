// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/shape3dbuilder.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/boolean/arrangement.hpp"
#include "planex/boolean/snap.hpp"
#include "planex/brep/curve3d.hpp"
#include "planex/brep/face3d.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/seamintheway.hpp"
#include "planex/core/config.hpp"
#include "planex/core/disjointsets.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/timer.hpp"
#include "planex/shape/face.hpp"
#include "planex/shape/identification.hpp"
#include "planex/shape/measure.hpp"
#include "planex/shape/split.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        Edge WithLink(Edge e, uint32_t link) {
            SetProps(e, ChangedProperties(PropsOf(e), [&](ShapeProperties &q) { q.edge3d = link; }));
            return e;
        }

        double TolAt(const Vertex &uv) { return Tol(Norm(uv)); }

        Edge WithEnds(Edge e, const Vertex &a, const Vertex &b) {
            std::visit([&](auto &x) {
                using T = std::decay_t<decltype(x)>;
                if constexpr (std::is_same_v<T, Line>)
                    x = Line(a, b);
                else if constexpr (std::is_same_v<T, Arc>)
                    x = Arc(a, b, x.Center(), x.CCW());
                else if constexpr (std::is_same_v<T, Circle>)
                    x = Circle(x.Center(), a, x.CCW());
                else
                    // an end may move by the picture's fit, off its arc: the arc is centered anew
                    x.template Trim<true>(a, b);
            }, e);
            return e;
        }

        // where a picture cut at a vertex ends, uv the vertex's image: there for a fitted one, else its foot on the curve
        Vertex EndOn(const Edge &e, const Vertex &uv) { return std::holds_alternative<Spline>(e) ? uv : ExactNearestOn(e, uv); }

    }

    // a picture added to a face meets the face's pictures at its two vertices where they are: each end is moved onto the
    // point another picture of the face has at that vertex (the copy nearest the end, on a face with seams). A split edge's
    // picture ends on its own exact curve, off the vertex's image by the picture's fit, so the two are joined by the vertex
    // they share, not by nearness. An end ten times as far off as the fit and an approximation's tolerance leave it lies on another copy of the vertex, across a
    // seam: refused, the picture would jump there
    void Shape3dBuilder::AddPicture(uint32_t face, Picture p) {
        // a seam's second picture is another copy of the first: not joined to it where no other picture of the face ends at the vertex yet
        const double tolerance = 10.0 * (ssi::fitTolerance + config::state->spline_tol * Norm(BoxOf(p.edge).Size()));
        const bool isSecond = std::ranges::any_of(faces[face], [&](const Picture &q) { return p.link && q.link == p.link; });
        const auto endAt = [&](uint32_t vertex, const Vertex &own) {
            std::optional<Vertex> best;
            for (const Picture &q : faces[face])
                for (const auto &[v, at] : {std::pair{q.from, StartOf(q.edge)}, std::pair{q.to, EndOf(q.edge)}})
                    if (v == vertex && !(isSecond && q.link == p.link) && (!best || Norm(at - own) < Norm(*best - own)))
                        best = at;
            return best ? *best : own;
        };
        const Vertex start = endAt(p.from, StartOf(p.edge)), end = endAt(p.to, EndOf(p.edge));
        const double moved = std::max(Norm(start - StartOf(p.edge)), Norm(end - EndOf(p.edge)));
        if (moved > tolerance)
            throw std::invalid_argument(call + ": an edge drawn on a face ends " + NumberText(moved, 2) + " beside its vertex near " + PointText(points[start == StartOf(p.edge) ? p.to : p.from]));
        if (moved > 0.0) {
            p.edge = WithEnds(p.edge, start, end);
            p.box.reset();
        }
        faces[face].push_back(std::move(p));
    }

    // a closed edge's start stays a cut. A spline by the parameters of its exact curve nearest to the points: its
    // lines and arcs lie up to its approximation's tolerance from a point of the curve, so a point is not looked for
    // on them
    std::vector<Edge> Pieces(const Edge &e, const std::vector<Vertex> &at) {
        return std::visit([&](const auto &c) {
            using E = std::decay_t<decltype(c)>;
            std::vector<Edge> out;
            const double tol = Tol(LengthScaleOf(e));
            if constexpr (IsCircle<E>) {
                std::vector<Vertex> cuts = at;
                cuts.push_back(c.Start());
                std::vector<Arc> arcs = c.Arcs(cuts, tol);
                // Arcs begins at the least parameter; the start's may round to just below a full turn
                std::rotate(arcs.begin(), std::min_element(arcs.begin(), arcs.end(), [&](const Arc &a, const Arc &b) {
                    return Norm(a.Start() - c.Start()) < Norm(b.Start() - c.Start());
                }), arcs.end());
                for (Arc &a : arcs)
                    out.emplace_back(std::move(a));
            } else if constexpr (std::is_same_v<E, Spline>) {
                std::vector<double> params;
                for (const Vertex &p : at)
                    params.push_back(c.ExactNearest(p).first);
                for (Spline &p : c.ExactSplit(params))
                    out.emplace_back(std::move(p));
            } else {
                SplitPoints pts;
                for (const Vertex &p : at)
                    pts.Add(c.Param(p), p);
                for (E &p : Split(c, pts, tol))
                    out.emplace_back(std::move(p));
            }
            return out;
        }, e);
    }

    Curve3d StretchOf(const Curve3d &c, double from, double to, const std::string &call) {
        if (from <= 0.0 && to >= 1.0)
            return c;
        return std::visit([&](const auto &x) -> Curve3d {
            if constexpr (std::is_same_v<std::decay_t<decltype(x)>, FreeSpline3d>)
                throw std::invalid_argument(call + ": a free spline edge that lies on a face for a part of its length is not built yet");
            else {
                std::vector<Vertex> ends;
                for (const double t : {from, to})
                    if (t > 0.0 && t < 1.0)
                        ends.push_back(ExactPointAtFraction(Edge(x.curve), t));
                return std::visit([&](const auto &e) -> Curve3d { return Mapped<std::decay_t<decltype(e)>>{x.map, e}; }, Pieces(x.curve, ends).at(from > 0.0 ? 1 : 0));
            }
        }, c);
    }

    std::vector<const SurfaceMap *> Shape3dBuilder::MapsOf(const std::vector<uint32_t> &links) const {
        std::vector<const SurfaceMap *> out;
        for (size_t g = 0; g < faces.size(); ++g)
            if (std::any_of(faces[g].begin(), faces[g].end(),
                            [&](const Picture &p) { return p.link && std::count(links.begin(), links.end(), *p.link) > 0; }))
                out.push_back(&maps[g]);
        return out;
    }

    void Shape3dBuilder::CleanFace(size_t f, std::vector<bool> &pending) {
        const std::string name = call + ": face " + std::to_string(f);
        Wire w;
        for (const Picture &p : faces[f])
            w.Add(p.link ? WithLink(p.edge, *p.link) : p.edge);
        const Wire cleaned = InitialClean(w);
        std::map<uint32_t, size_t> before, after;
        std::map<uint32_t, std::vector<Vertex>> ends;
        for (const Picture &p : faces[f])
            if (p.link)
                ++before[*p.link];
        for (const Edge &e : cleaned.Edges())
            if (const Properties &q = PropsOf(e); q && q->edge3d) {
                ++after[*q->edge3d];
                ends[*q->edge3d].insert(ends[*q->edge3d].end(), {StartOf(e), EndOf(e)});
            }
        std::vector<std::pair<Vertex, std::vector<uint32_t>>> cutAt;
        std::vector<uint32_t> removed;
        for (const auto &[link, n] : before) {
            const size_t m = after.count(link) ? after.at(link) : 0;
            if (m == n)
                continue;
            std::vector<Vertex> own;
            for (const Picture &p : faces[f])
                if (p.link == link)
                    own.insert(own.end(), {StartOf(p.edge), EndOf(p.edge)});
            if (m == 0) {
                if (Norm(own[1] - own[0]) > TolAt(own[0]))
                    throw std::invalid_argument(name + ": its cleanup dropped edge " + std::to_string(link) + ", which bounds nothing");
                removed.push_back(link);
                continue;
            }
            if (m < n)
                throw std::invalid_argument(name + ": its cleanup removed part of edge " + std::to_string(link));
            for (const Vertex &uv : ends[link]) {
                if (std::any_of(own.begin(), own.end(), [&](const Vertex &o) { return o.IsClose(uv, TolAt(uv)); }))
                    continue;
                auto it = std::find_if(cutAt.begin(), cutAt.end(), [&](const auto &c) { return c.first.IsClose(uv, TolAt(uv)); });
                if (it == cutAt.end())
                    cutAt.push_back({uv, {link}});
                else if (std::count(it->second.begin(), it->second.end(), link) == 0)
                    it->second.push_back(link);
            }
        }
        std::map<uint32_t, std::vector<std::pair<Vertex, uint32_t>>> cuts;
        for (const auto &[uv, links] : cutAt) {
            std::optional<uint32_t> v;
            for (const Picture &p : faces[f])
                if (StartOf(p.edge).IsClose(uv, TolAt(uv)))
                    v = p.from;
                else if (EndOf(p.edge).IsClose(uv, TolAt(uv)))
                    v = p.to;
            if (!v)
                v = AddVertex(Snapped(MapsOf(links), ToXYZ(maps[f], uv)));
            for (uint32_t link : links)
                cuts[link].emplace_back(uv, *v);
        }
        for (const auto &[link, at] : cuts)
            Split(link, at, f, pending);
        for (uint32_t link : removed)
            Merge(link, pending);
    }

    // each piece made once, by the first picture that meets it, its creator's first where it can: a face may run the edge
    // the other way, around a closed edge from elsewhere, or hold it twice across a seam, so a piece is found again by its
    // ends, each once in a picture, and where pieces share both (a closed edge cut once) by the nearer middle
    void Shape3dBuilder::Split(uint32_t link, const std::vector<std::pair<Vertex, uint32_t>> &cuts, size_t f, std::vector<bool> &pending) {
        const Course original = *edges[link];
        struct Made {
            uint32_t from, to, id;
            Vector3 middle;
        };
        std::vector<Made> made;
        std::vector<size_t> order{original.creator};
        for (size_t g = 0; g < faces.size(); ++g)
            if (g != original.creator)
                order.push_back(g);
        for (const size_t g : order) {
            std::vector<Picture> kept;
            for (const Picture &p : faces[g]) {
                if (p.link != link) {
                    kept.push_back(p);
                    continue;
                }
                const Vertex middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, p.edge);
                std::vector<std::pair<Vertex, uint32_t>> here;
                std::vector<Vertex> at;
                for (const auto &[uv, v] : cuts) {
                    if (std::any_of(here.begin(), here.end(), [&](const auto &h) { return h.second == v; }))
                        continue;
                    Vertex own = NearestCopy(maps[g], points[v], middle);
                    // where the cleanup found the cut, its own point: that face's next cleanup finds the pieces meeting
                    // there. Else the vertex's image through the map, which lies off a fitted picture by its fit: that picture's end
                    // moves to it (the lines and arcs that meet it there stay exact), any other's it is put on
                    const auto found = std::find_if(cuts.begin(), cuts.end(), [&](const auto &c) {
                        return g == f && c.second == v && own.IsClose(c.first, TolAt(c.first));
                    });
                    own = found != cuts.end() ? found->first : EndOn(p.edge, own);
                    here.emplace_back(own, v);
                    at.push_back(own);
                }
                const auto vertexAt = [&](const Vertex &uv) {
                    return std::min_element(here.begin(), here.end(), [&](const auto &a, const auto &b) {
                        return Norm(a.first - uv) < Norm(b.first - uv);
                    })->second;
                };
                const std::vector<Edge> pieces = Pieces(p.edge, at);
                std::vector<uint32_t> used;
                const auto uvOf = [&](uint32_t v) {
                    return std::find_if(here.begin(), here.end(), [&](const auto &h) { return h.second == v; })->first;
                };
                for (size_t k = 0; k < pieces.size(); ++k) {
                    const bool isFirst = k == 0, isLast = k + 1 == pieces.size();
                    const uint32_t from = isFirst ? p.from : vertexAt(StartOf(pieces[k]));
                    const uint32_t to = isLast ? p.to : vertexAt(EndOf(pieces[k]));
                    const Edge piece = WithEnds(pieces[k], isFirst ? StartOf(p.edge) : uvOf(from), isLast ? EndOf(p.edge) : uvOf(to));
                    const Vector3 half = ToXYZ(maps[g], std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, piece));
                    const Made *same = nullptr;
                    for (const Made &m : made)
                        if (std::minmax(m.from, m.to) == std::minmax(from, to) && std::count(used.begin(), used.end(), m.id) == 0 &&
                            (!same || Norm(m.middle - half) < Norm(same->middle - half)))
                            same = &m;
                    uint32_t id = link;
                    if (same)
                        id = same->id;
                    else {
                        if (made.empty())
                            *edges[link] = Course{from, to, (uint32_t)g, original.isCut, original.isLying, original.props, original.isContact, original.tolerance};
                        else {
                            id = AddEdge(from, to, (uint32_t)g, original.props, original.tolerance);
                            edges[id]->isCut = original.isCut;
                            edges[id]->isLying = original.isLying;
                            edges[id]->isContact = original.isContact;
                        }
                        made.push_back({from, to, id, half});
                    }
                    used.push_back(id);
                    kept.push_back(Picture{piece, id, from, to});
                }
                pending[g] = true;
            }
            faces[g] = std::move(kept);
        }
    }

    // the edge's two vertices one, with their properties merged
    void Shape3dBuilder::Merge(uint32_t link, std::vector<bool> &pending) {
        const Course c = *edges[link];
        edges[link].reset();
        const auto isAt = [&](uint32_t v) { return v == c.start || v == c.end; };
        std::vector<const SurfaceMap *> at;
        for (size_t g = 0; g < faces.size(); ++g)
            if (std::any_of(faces[g].begin(), faces[g].end(), [&](const Picture &p) { return isAt(p.from) || isAt(p.to); }))
                at.push_back(&maps[g]);
        if (c.start != c.end) {
            points[c.start] = Snapped(at, (points[c.start] + points[c.end]) * 0.5);
            pointProps[c.start] = MergedProperties(pointProps[c.start], pointProps[c.end]);
            pointTolerance[c.start] = std::max(pointTolerance[c.start], pointTolerance[c.end]);
            isMerged[c.end] = true;
            for (std::optional<Course> &e : edges)
                if (e) {
                    e->start = isAt(e->start) ? c.start : e->start;
                    e->end = isAt(e->end) ? c.start : e->end;
                }
            for (Edge3d &e : freeEdges) {
                e.start = isAt(e.start) ? c.start : e.start;
                e.end = isAt(e.end) ? c.start : e.end;
            }
        }
        for (size_t g = 0; g < faces.size(); ++g) {
            std::vector<Picture> kept;
            bool isChanged = false;
            for (Picture p : faces[g]) {
                isChanged = isChanged || p.link == link || isAt(p.from) || isAt(p.to);
                if (p.link == link)
                    continue;
                const Vertex a = StartOf(p.edge), b = EndOf(p.edge);
                if (isAt(p.from) || isAt(p.to)) {
                    p.edge = WithEnds(p.edge, isAt(p.from) ? NearestCopy(maps[g], points[c.start], a) : a,
                                      isAt(p.to) ? NearestCopy(maps[g], points[c.start], b) : b);
                    p.box.reset();
                }
                p.from = isAt(p.from) ? c.start : p.from;
                p.to = isAt(p.to) ? c.start : p.to;
                kept.push_back(std::move(p));
            }
            if (isChanged) {
                faces[g] = std::move(kept);
                pending[g] = true;
            }
        }
    }

    // each edge made by the first of its kept faces by CreatorRank, as the import makes them; a free edge, or one only
    // dropped faces used, keeps an empty course so that the links stay the shape's edge indices; an unlinked picture's
    // ends take the vertices nearest them. The shells and solids keep their indices
    Shape3dBuilder::Shape3dBuilder(const Shape3d &s, std::string call, const std::vector<bool> &isDropped, const FaceSources &sources) : call(std::move(call)) {
        static Timer timing("planex brep builder take");
        Region timed(timing);
        const auto isKept = [&](uint32_t f) { return isDropped.empty() || !isDropped[f]; };
        std::vector<uint32_t> faceId(s.Faces().size());
        for (uint32_t f = 0, n = 0; f < (uint32_t)s.Faces().size(); ++f)
            faceId[f] = isKept(f) ? n++ : 0;
        for (const Vertex3d &v : s.Vertices())
            AddVertex(v.point, v.props, v.tolerance);
        for (const Edge3d &e : s.Edges()) {
            std::optional<uint32_t> creator;
            for (uint32_t f : e.faces)
                if (isKept(f) && (!creator || std::pair{CreatorRank(s.Faces()[f].Map()), f} < std::pair{CreatorRank(s.Faces()[*creator].Map()), *creator}))
                    creator = f;
            if (e.faces.empty())
                freeEdges.push_back(e);
            const bool isTouched = !std::all_of(e.faces.begin(), e.faces.end(), isKept);
            edges.push_back(creator ? std::optional(Course{e.start, e.end, faceId[*creator], false, false, e.props, false, e.tolerance, isTouched}) : std::nullopt);
        }
        const auto nearest = [&](const Vector3 &p) {
            uint32_t best = 0;
            for (uint32_t v = 1; v < (uint32_t)points.size(); ++v)
                if (Norm(points[v] - p) < Norm(points[best] - p))
                    best = v;
            return best;
        };
        std::vector<bool> isUsed(points.size(), false);
        for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
            if (!isKept(f))
                continue;
            const Face3d &face = s.Faces()[f];
            std::vector<Picture> pictures;
            for (const Edge &e : face.Domain().Edges().Edges()) {
                if (const Properties &p = PropsOf(e); p && p->edge3d) {
                    const Edge3d &edge = s.Edges()[*p->edge3d];
                    pictures.push_back({s.RunsAlong(f, e) ? e : ReversedOf(e), *p->edge3d, edge.start, edge.end});
                } else
                    pictures.push_back({e, std::nullopt, nearest(face.PointAt(StartOf(e))), nearest(face.PointAt(EndOf(e)))});
                isUsed[pictures.back().from] = isUsed[pictures.back().to] = true;
            }
            AddFace(face.Map(), std::move(pictures), face.Domain().Props(), sources.empty() ? std::vector<FaceSource>{} : sources[f], face.Tolerance());
            for (const Edge &e : face.Inner()) {
                const uint32_t link = *PropsOf(e)->edge3d;
                inner.back().push_back({e, link, s.Edges()[link].start, s.Edges()[link].end});
                isUsed[s.Edges()[link].start] = isUsed[s.Edges()[link].end] = true;
            }
            for (const uint32_t v : face.InnerVertices()) {
                innerVertices.back().emplace_back(v, face.UVOf(points[v]));
                isUsed[v] = true;
            }
        }
        for (const Edge3d &e : freeEdges)
            isUsed[e.start] = isUsed[e.end] = true;
        for (size_t v = 0; v < points.size(); ++v)
            isMerged[v] = !isUsed[v];
        for (const Shell3d &shell : s.Shells()) {
            Shell3d kept;
            for (const OrientedFace &o : shell.faces)
                if (isKept(o.face))
                    kept.faces.push_back({faceId[o.face], o.isReversed});
            const bool isLost = kept.faces.size() != shell.faces.size();
            isOpened[AddShell(std::move(kept))] = isLost;
        }
        solids = s.Solids();
    }

    void Shape3dBuilder::Replace(const Shape3d &s, uint32_t dropped, uint32_t face, bool isReversed) {
        const bool isTurned = isReversed != s.IsTurned(dropped);
        for (uint32_t h = 0; h < (uint32_t)s.Shells().size(); ++h)
            for (const OrientedFace &o : s.Shells()[h].faces)
                if (o.face == dropped)
                    shells[h].faces.push_back({face, o.isReversed != isTurned});
    }

    // the other shape's kept faces added. Its vertices at this one's points (within the band, as the cut takes its points:
    // each shape made them from the cut's exact points through its own map, rounding differently) are those. Each of its
    // edges is this one's edge of the same cut (the cut index both shapes' pictures carry), else the one with the same ends
    // whose course its middle lies on (an outline a face on one surface imprinted, against the other's own edge), its
    // pictures turned to run along that course; its other edges new courses made by their first kept face by CreatorRank.
    // The solids go and the shells only hold the faces' flags: the caller assembles them
    // isInsideOut: the other's faces join facing the other way (a subtraction's tool). A vertex or an edge of both takes
    // the two's properties merged, this one's first
    void Shape3dBuilder::Join(const Shape3d &other, const std::vector<bool> &isDropped, bool isInsideOut, const FaceSources &sources) {
        static Timer timing("planex brep join");
        Region timed(timing);
        solids.clear();
        std::vector<uint32_t> vertexOf;
        for (const Vertex3d &v : other.Vertices()) {
            uint32_t same = (uint32_t)points.size();
            for (uint32_t w = 0; w < (uint32_t)points.size() && same == points.size(); ++w)
                if (!isMerged[w] && Norm(points[w] - v.point) <= ssi::fitTolerance)
                    same = w;
            if (same < points.size()) {
                pointProps[same] = MergedProperties(pointProps[same], v.props);
                pointTolerance[same] = std::max(pointTolerance[same], v.tolerance);
            }
            vertexOf.push_back(same < points.size() ? same : AddVertex(v.point, v.props, v.tolerance));
        }
        std::map<std::pair<uint32_t, uint32_t>, std::vector<uint32_t>> byEnds;
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (edges[e])
                byEnds[std::minmax(edges[e]->start, edges[e]->end)].push_back(e);
        const auto offCourse = [&](uint32_t e, const Vector3 &p) { return OffCourse(maps[edges[e]->creator], PictureOf(e).edge, p); };
        std::map<uint32_t, uint32_t> courseOfCut;
        for (const auto *of : {&faces, &inner})
            for (const std::vector<Picture> &face : *of)
                for (const Picture &p : face)
                    if (const Properties &q = PropsOf(p.edge); p.link && q && q->cut)
                        courseOfCut[*q->cut] = *p.link;
        std::vector<std::optional<uint32_t>> cutOf(other.Edges().size());
        for (uint32_t f = 0; f < (uint32_t)other.Faces().size(); ++f) {
            for (const Edge &e : other.Faces()[f].Domain().Edges().Edges())
                if (const Properties &q = PropsOf(e); q && q->edge3d && q->cut)
                    cutOf[*q->edge3d] = *q->cut;
            for (const Edge &e : other.Faces()[f].Inner())
                if (const Properties &q = PropsOf(e); q->cut)
                    cutOf[*q->edge3d] = *q->cut;
        }
        std::vector<std::optional<uint32_t>> edgeOf(other.Edges().size());
        std::vector<bool> isTaken(edges.size(), false);
        for (uint32_t e = 0; e < (uint32_t)other.Edges().size(); ++e) {
            const Edge3d &edge = other.Edges()[e];
            if (std::all_of(edge.faces.begin(), edge.faces.end(), [&](uint32_t f) { return isDropped[f]; }))
                continue;
            const std::pair<uint32_t, uint32_t> ends = std::minmax(vertexOf[edge.start], vertexOf[edge.end]);
            if (const auto c = cutOf[e] ? courseOfCut.find(*cutOf[e]) : courseOfCut.end();
                c != courseOfCut.end() && !isTaken[c->second] && std::minmax(edges[c->second]->start, edges[c->second]->end) == ends) {
                edgeOf[e] = c->second;
                isTaken[c->second] = true;
                continue;
            }
            const auto it = byEnds.find(ends);
            if (it == byEnds.end())
                continue;
            const Vector3 middle = std::visit([](const auto &x) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(x)>, Spline3d>)
                    return ToXYZ(x.map, x.curve.ExactPointAtFraction(0.5));
                else
                    return x.PointAtFraction(0.5);
            }, edge.curve);
            std::optional<uint32_t> same;
            // both courses within the fit tolerance (the band) of one exact curve: within twice it of each other
            double best = 2.0 * ssi::fitTolerance;
            for (uint32_t c : it->second)
                if (!isTaken[c])
                    if (const double d = offCourse(c, middle); d <= best) {
                        best = d;
                        same = c;
                    }
            if (same) {
                edgeOf[e] = *same;
                isTaken[*same] = true;
            }
        }
        const uint32_t first = (uint32_t)faces.size();
        std::vector<uint32_t> faceId(other.Faces().size());
        for (uint32_t f = 0, n = first; f < (uint32_t)other.Faces().size(); ++f)
            faceId[f] = isDropped[f] ? 0 : n++;
        for (uint32_t e = 0; e < (uint32_t)other.Edges().size(); ++e) {
            const Edge3d &edge = other.Edges()[e];
            std::optional<uint32_t> creator;
            for (uint32_t f : edge.faces)
                if (!isDropped[f] && (!creator || std::pair{CreatorRank(other.Faces()[f].Map()), f} < std::pair{CreatorRank(other.Faces()[*creator].Map()), *creator}))
                    creator = f;
            if (!edgeOf[e] && creator) {
                edgeOf[e] = AddEdge(vertexOf[edge.start], vertexOf[edge.end], faceId[*creator], edge.props, edge.tolerance);
                edges[*edgeOf[e]]->isTouched = std::any_of(edge.faces.begin(), edge.faces.end(), [&](uint32_t f) { return isDropped[f]; });
            } else if (edgeOf[e]) {
                edges[*edgeOf[e]]->props = MergedProperties(edges[*edgeOf[e]]->props, edge.props);
                edges[*edgeOf[e]]->isTouched = true;
            }
        }
        const auto nearest = [&](const Vector3 &p) {
            uint32_t best = 0;
            for (uint32_t v = 1; v < (uint32_t)points.size(); ++v)
                if (Norm(points[v] - p) < Norm(points[best] - p))
                    best = v;
            return best;
        };
        for (uint32_t f = 0; f < (uint32_t)other.Faces().size(); ++f) {
            if (isDropped[f])
                continue;
            const Face3d &face = other.Faces()[f];
            std::vector<Picture> pictures;
            for (const Edge &e : face.Domain().Edges().Edges())
                if (const Properties &p = PropsOf(e); p && p->edge3d) {
                    const Edge3d &edge = other.Edges()[*p->edge3d];
                    const Course &c = *edges[*edgeOf[*p->edge3d]];
                    const bool isTurned = c.start != c.end && vertexOf[edge.start] == c.end;
                    const Edge along = other.RunsAlong(f, e) != isTurned ? e : ReversedOf(e);
                    pictures.push_back({along, *edgeOf[*p->edge3d], c.start, c.end});
                } else
                    pictures.push_back({e, std::nullopt, nearest(face.PointAt(StartOf(e))), nearest(face.PointAt(EndOf(e)))});
            AddFace(face.Map(), std::move(pictures), face.Domain().Props(), sources.empty() ? std::vector<FaceSource>{} : sources[f], face.Tolerance());
            for (const Edge &e : face.Inner()) {
                const uint32_t link = *edgeOf[*PropsOf(e)->edge3d];
                const Course &c = *edges[link];
                const bool isTurned = c.start != c.end && vertexOf[other.Edges()[*PropsOf(e)->edge3d].start] == c.end;
                inner.back().push_back({isTurned ? ReversedOf(e) : e, link, c.start, c.end});
            }
            for (const uint32_t v : face.InnerVertices())
                innerVertices.back().emplace_back(vertexOf[v], face.UVOf(other.Vertices()[v].point));
        }
        for (const Shell3d &shell : other.Shells()) {
            Shell3d kept;
            for (const OrientedFace &o : shell.faces)
                if (!isDropped[o.face])
                    kept.faces.push_back({faceId[o.face], o.isReversed != isInsideOut});
            if (!kept.faces.empty())
                AddShell(std::move(kept));
        }
    }

    // copies: the same course (within the band, as `Join`'s) between ends at the same points
    void Shape3dBuilder::JoinCopies() {
        static Timer timing("planex brep join copies");
        Region timed(timing);
        std::vector<uint32_t> order;
        for (uint32_t v = 0; v < (uint32_t)points.size(); ++v)
            if (!isMerged[v])
                order.push_back(v);
        std::sort(order.begin(), order.end(), [&](uint32_t v, uint32_t w) { return points[v].x < points[w].x; });
        DisjointSets at(points.size());
        for (size_t i = 0; i < order.size(); ++i)
            for (size_t k = i + 1; k < order.size() && points[order[k]].x - points[order[i]].x <= ssi::fitTolerance; ++k)
                if (Norm(points[order[k]] - points[order[i]]) <= ssi::fitTolerance)
                    at.Join(order[i], order[k]);
        std::map<std::pair<size_t, size_t>, std::vector<uint32_t>> byEnds;
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (edges[e])
                byEnds[std::minmax({at.Find(edges[e]->start), at.Find(edges[e]->end)})].push_back(e);
        const auto offCourse = [&](uint32_t e, const Vector3 &p) { return OffCourse(maps[edges[e]->creator], PictureOf(e).edge, p); };
        // per edge the copy it becomes, and whether that runs the other way
        std::vector<std::pair<uint32_t, bool>> edgeOf;
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            edgeOf.push_back({e, false});
        DisjointSets joined(points.size());
        for (const auto &[ends, all] : byEnds)
            for (size_t i = 0; i < all.size(); ++i) {
                if (edgeOf[all[i]].first != all[i])
                    continue;
                std::vector<uint32_t> copies{all[i]};
                for (size_t k = i + 1; k < all.size(); ++k) {
                    const Picture &p = PictureOf(all[k]);
                    const Vector3 middle = ToXYZ(maps[edges[all[k]]->creator], ExactPointAtFraction(p.edge, 0.5));
                    if (edgeOf[all[k]].first == all[k] && offCourse(all[i], middle) <= 2.0 * ssi::fitTolerance)
                        copies.push_back(all[k]);
                }
                if (copies.size() == 1 || std::none_of(copies.begin(), copies.end(), [&](uint32_t e) { return edges[e]->isTouched; }))
                    continue;
                Course &first = *edges[copies[0]];
                for (size_t k = 1; k < copies.size(); ++k) {
                    const Course &c = *edges[copies[k]];
                    const bool isTurned = first.start != first.end && at.Find(c.start) != at.Find(first.start);
                    edgeOf[copies[k]] = {copies[0], isTurned};
                    joined.Join(isTurned ? c.end : c.start, first.start);
                    joined.Join(isTurned ? c.start : c.end, first.end);
                    first.props = MergedProperties(first.props, c.props);
                    first.tolerance = std::max(first.tolerance, c.tolerance);
                    first.isCut = first.isCut || c.isCut;
                    first.isLying = first.isLying || c.isLying;
                }
            }
        const auto vertexOf = [&](uint32_t v) { return (uint32_t)joined.Find(v); };
        for (uint32_t v = 0; v < (uint32_t)points.size(); ++v)
            if (const uint32_t w = vertexOf(v); w != v) {
                pointProps[w] = MergedProperties(pointProps[w], pointProps[v]);
                pointTolerance[w] = std::max(pointTolerance[w], pointTolerance[v]);
                isMerged[v] = true;
            }
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (edgeOf[e].first != e)
                edges[e] = std::nullopt;
            else if (edges[e]) {
                edges[e]->start = vertexOf(edges[e]->start);
                edges[e]->end = vertexOf(edges[e]->end);
            }
        for (Edge3d &e : freeEdges) {
            e.start = vertexOf(e.start);
            e.end = vertexOf(e.end);
        }
        for (auto *of : {&faces, &inner})
            for (std::vector<Picture> &pictures : *of)
                for (Picture &p : pictures) {
                    p.from = vertexOf(p.from);
                    p.to = vertexOf(p.to);
                    if (!p.link || edgeOf[*p.link].first == *p.link)
                        continue;
                    const auto [link, isTurned] = edgeOf[*p.link];
                    p.link = link;
                    if (isTurned) {
                        p.edge = ReversedOf(p.edge);
                        std::swap(p.from, p.to);
                    }
                }
        for (std::vector<std::pair<uint32_t, Vertex>> &vs : innerVertices)
            for (auto &[v, uv] : vs)
                v = vertexOf(v);
    }

    void Shape3dBuilder::JoinShells() {
        DisjointSets sets(shells.size());
        std::vector<std::optional<size_t>> shellOf(edges.size());
        for (size_t k = 0; k < shells.size(); ++k)
            for (const OrientedFace &o : shells[k].faces)
                for (const Picture &p : faces[o.face])
                    if (p.link) {
                        std::optional<size_t> &first = shellOf[*p.link];
                        if (first)
                            sets.Join(k, *first);
                        else
                            first = k;
                    }
        std::vector<Shell3d> joined(shells.size());
        for (size_t k = 0; k < shells.size(); ++k)
            joined[sets.Find(k)].faces.insert(joined[sets.Find(k)].faces.end(), shells[k].faces.begin(), shells[k].faces.end());
        std::erase_if(joined, [](const Shell3d &s) { return s.faces.empty(); });
        shells = std::move(joined);
        isOpened.assign(shells.size(), false);
    }

    // a picture's end of the face, else a vertex at the point in 3D (a cut another face's cut ends at), else a new one
    uint32_t Shape3dBuilder::VertexAt(uint32_t face, const Vertex &uv) {
        for (const Picture &p : faces[face]) {
            if (StartOf(p.edge).IsClose(uv, TolAt(uv)))
                return p.from;
            if (EndOf(p.edge).IsClose(uv, TolAt(uv)))
                return p.to;
        }
        const Vector3 q = ToXYZ(maps[face], uv);
        for (uint32_t v = 0; v < (uint32_t)points.size(); ++v)
            if (!isMerged[v] && Norm(points[v] - q) <= Tol(Norm(q)))
                return v;
        return AddVertex(q);
    }

    // x on the edge's course
    uint32_t Shape3dBuilder::SplitEdge(uint32_t edge, const Vector3 &x) {
        if (!edges[edge])
            throw std::invalid_argument(call + ": an edge is met twice near " + PointText(x) + ": not built yet");
        const uint32_t face = edges[edge]->creator;
        const Picture &p = *std::find_if(faces[face].begin(), faces[face].end(), [&](const Picture &q) { return q.link == edge; });
        const Vertex middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, p.edge);
        const uint32_t v = AddVertex(x);
        std::vector<bool> pending(faces.size(), false);
        Split(edge, {{ExactNearestOn(p.edge, NearestCopy(maps[face], x, middle)), v}}, face, pending);
        return v;
    }

    std::optional<uint32_t> Shape3dBuilder::EdgeBetween(uint32_t a, uint32_t b) const {
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (edges[e] && ((edges[e]->start == a && edges[e]->end == b) || (edges[e]->start == b && edges[e]->end == a)))
                return e;
        return std::nullopt;
    }

    void Shape3dBuilder::SplitEdges(const std::vector<std::pair<uint32_t, Vector3>> &through) {
        static Timer timing("planex brep imprint split edges");
        Region timed(timing);
        std::map<uint32_t, std::vector<std::pair<Vertex, uint32_t>>> cuts;
        for (const auto &[e, x] : through) {
            const uint32_t face = edges[e]->creator;
            const Picture &p = *std::find_if(faces[face].begin(), faces[face].end(), [&](const Picture &q) { return q.link == e; });
            const Vertex middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, p.edge);
            const Vertex uv = ExactNearestOn(p.edge, NearestCopy(maps[face], x, middle));
            cuts[e].emplace_back(uv, VertexAt(face, uv));
        }
        std::vector<bool> pending(faces.size(), false);
        for (const auto &[e, at] : cuts)
            Split(e, at, edges[e]->creator, pending);
    }

    // a point two shapes share, given in 3D by their cut (an edge of one through a face or an edge of the other): an edge
    // whose course it lies on gets a vertex there in every face, before any face is split. No cut need end at it: where
    // a solid stands on another the cuts run along the faces' borders and are left out, and the two outlines on the one
    // surface cross at these points. On: within twice the band, as a cutter's end; an edge whose course's box, grown by
    // the picture's fit and twice the band, misses the point is not asked (a split piece lies in its whole's box)
    bool Shape3dBuilder::SplitAt(const std::vector<Vector3> &shared) {
        static Timer timing("planex brep imprint split at points");
        Region timed(timing);
        std::vector<bool> pending(faces.size(), false);
        std::vector<std::optional<BBox3>> boxes;
        bool isSplit = false;
        for (const Vector3 &x : shared)
            for (uint32_t e = 0, n = (uint32_t)edges.size(); e < n; ++e) {
                if (!edges[e] || Norm(points[edges[e]->start] - x) <= 2.0 * ssi::fitTolerance || Norm(points[edges[e]->end] - x) <= 2.0 * ssi::fitTolerance)
                    continue;
                const uint32_t face = edges[e]->creator;
                const Picture &p = *std::find_if(faces[face].begin(), faces[face].end(), [&](const Picture &q) { return q.link == e; });
                boxes.resize(edges.size());
                if (!boxes[e])
                    boxes[e] = CourseBox(maps[face], p.edge);
                if (!boxes[e]->Overlaps(BBox3{x, x}, ssi::fitTolerance + 2.0 * ssi::fitTolerance) || OffCourse(maps[face], p.edge, x) > 2.0 * ssi::fitTolerance)
                    continue;
                const Vertex middle = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, p.edge);
                // the vertex the shared point itself, the same for both shapes
                const auto vertexAt = [&] {
                    for (uint32_t v = 0; v < (uint32_t)points.size(); ++v)
                        if (!isMerged[v] && Norm(points[v] - x) <= Tol(Norm(x)))
                            return v;
                    return AddVertex(x);
                };
                Split(e, {{EndOn(p.edge, NearestCopy(maps[face], x, middle)), vertexAt()}}, face, pending);
                isSplit = true;
            }
        return isSplit;
    }

    // the first stage of a face's cut. A cutter that runs along one of the face's edges is that edge and goes (decision
    // 0566): two fits of one curve cross each other at stray points. Along: 17 points of it within twice the band of the
    // edge's course (each within the band of the one exact curve, as Join pairs two shapes' edges) where one of the two is
    // a fitted picture; two in closed form are one within rounding only: a gap above it is real, the strip between them
    // not built yet.
    // A cutter's end on the outline becomes a vertex of the outline: the end is the cut point's
    // image through the map, which lies off the edge's picture by the picture's fit, so it is not looked for on the
    // picture's lines and arcs. Within twice the band of a vertex it is that vertex; within twice the band of an edge's
    // course the edge gets a vertex there in every face, on each picture's exact curve. An end on an unlinked picture (a
    // pole line, one point in 3D) stays as it is. A picture whose course's box, grown by the picture's fit and twice the
    // band, misses the point is not asked. Returns the cutters left
    Wire Shape3dBuilder::SplitOutline(uint32_t face, const Wire &cutter) {
        static Timer timing("planex brep imprint split outline");
        Region timed(timing);
        constexpr int samples = 16;
        std::vector<Edge> crossing, along;
        std::map<uint32_t, std::vector<std::pair<Vertex, uint32_t>>> inside;
        const auto isNear = [&](const Vertex &uv, uint32_t v) { return Norm(ToXYZ(maps[face], uv) - points[v]) <= 2.0 * ssi::fitTolerance; };
        const auto vertexOn = [&](const Picture &p, const Vertex &uv) {
            std::vector<std::pair<Vertex, uint32_t>> &ends = inside[*p.link];
            if (!isNear(uv, p.from) && !isNear(uv, p.to) && std::none_of(ends.begin(), ends.end(), [&](const auto &e) { return isNear(uv, e.second); }))
                ends.emplace_back(ExactNearestOn(p.edge, uv), VertexAt(face, uv));
        };
        const auto isClear = [&](const Picture &p, const Vector3 &x) {
            std::optional<BBox3> &box = faces[face][(size_t)(&p - faces[face].data())].box;
            if (!box)
                box = CourseBox(maps[face], p.edge);
            return !box->Overlaps(BBox3{x, x}, ssi::fitTolerance + 2.0 * ssi::fitTolerance);
        };
        // how far two courses of one curve may lie apart: in closed form each is known to the rounding of its (u, v) (`ClosedForm`)
        const auto apart = [&](const Picture &p, const Edge &c, const Vector3 &x) {
            const auto sizeOf = [](const Edge &e) {
                const BBox box = BoxOf(e);
                return std::max(NormInf(Vertex{box.x0, box.y0}), NormInf(Vertex{box.x1, box.y1}));
            };
            const bool isFitted = std::holds_alternative<Spline>(p.edge) || std::holds_alternative<Spline>(c);
            return isFitted ? 2.0 * ssi::fitTolerance
                            : 2.0 * ssi::PointRounding(std::max(Norm(x), std::max(sizeOf(p.edge), sizeOf(c)))) + edges[*p.link]->tolerance + faceTolerance[face];
        };
        for (const Edge &c : cutter.Edges()) {
            std::array<Vector3, samples + 1> points;
            for (int k = 0; k <= samples; ++k)
                points[(size_t)k] = ToXYZ(maps[face], ExactPointAtFraction(c, (double)k / samples));
            const auto at = [&](int k) { return points[(size_t)k]; };
            double beside = 0.0;
            bool isBesideSeam = false;
            static const Timer ruling("planex brep imprint along rule");
            std::optional<Region> alongTimed(std::in_place, ruling);
            const auto same = std::find_if(faces[face].begin(), faces[face].end(), [&](const Picture &p) {
                if (!p.link || isClear(p, at(samples / 2)) || OffCourse(maps[face], p.edge, at(samples / 2)) > 2.0 * ssi::fitTolerance)
                    return false;
                double off = 0.0;
                for (int k = 0; k <= samples; ++k) {
                    off = std::max(off, OffCourse(maps[face], p.edge, at(k)));
                    if (off > 2.0 * ssi::fitTolerance)
                        return false;
                }
                if (off <= apart(p, c, at(samples / 2)))
                    return true;
                beside = off;
                isBesideSeam = std::ranges::count_if(faces[face], [&](const Picture &q) { return q.link == p.link; }) == 2;
                return false;
            });
            alongTimed.reset();
            if (same == faces[face].end() && beside > 0.0) {
                const std::string why = call + ": a cut runs " + NumberText(beside, 2) + " beside an edge of its face, at " + PointText(at(samples / 2)) + ": the strip between them is not built yet";
                if (isBesideSeam)
                    throw ssi::SeamInTheWay(why, true, face, at(samples / 2));
                throw std::invalid_argument(why);
            }
            if (same == faces[face].end()) {
                crossing.push_back(c);
                continue;
            }
            for (const Vertex &uv : {StartOf(c), EndOf(c)})
                vertexOn(*same, uv);
            along.push_back(c);
        }
        const auto isOnPole = [&](const Vertex &uv) {
            return std::any_of(faces[face].begin(), faces[face].end(), [&](const Picture &p) { return !p.link && (isNear(uv, p.from) || isNear(uv, p.to)); });
        };
        for (const Edge &c : crossing)
            if (!IsClosedEdge(c))
                for (const Vertex &uv : {StartOf(c), EndOf(c)}) {
                    if (isOnPole(uv) || std::any_of(faces[face].begin(), faces[face].end(), [&](const Picture &p) { return isNear(uv, p.from) || isNear(uv, p.to); }))
                        continue;
                    const Vector3 x = ToXYZ(maps[face], uv);
                    const auto on = std::find_if(faces[face].begin(), faces[face].end(), [&](const Picture &p) {
                        return p.link && !isClear(p, x) && OffCourse(maps[face], p.edge, x) <= 2.0 * ssi::fitTolerance;
                    });
                    if (on != faces[face].end())
                        vertexOn(*on, uv);
                }
        std::vector<bool> pending(faces.size(), false);
        for (const auto &[link, ends] : inside)
            if (!ends.empty()) {
                Split(link, ends, face, pending);
            }
        // the outline's pieces a cut runs along are the cut there, asked only of those whose middle lies at the cut's box
        for (const Edge &c : along) {
            const BBox box = BoxOf(c);
            const double beside = 0.01 * Norm(box.Size()) + 2.0 * ssi::fitTolerance;
            for (const Picture &p : faces[face]) {
                if (!p.link)
                    continue;
                const Vertex middle = NearestCopy(maps[face], ExactPointAtFraction(p.edge, 0.5), box.Center());
                const Vector3 x = ToXYZ(maps[face], middle);
                if (box.Overlaps(BBox::Of(middle, middle), beside) && OffCourse(maps[face], c, x) <= apart(p, c, x))
                    MarkLying(*p.link);
            }
        }
        Wire left;
        for (const Edge &c : crossing)
            left.Add(c);
        return left;
    }

    // the cutters of a face that gets the outline of another shape's face on its surface. A cut of two surfaces that runs
    // along that outline is the outline's edge (the cut with the edge's other face: two fits of one curve), and so is an
    // outline edge that arrives again (two faces of the other shape share it);
    // along: 17 points within twice the band of the edges' courses. An outline edge meets this face's outline at vertices
    // (SplitAt made one at each point the shapes share), so the edge is split at the face's vertices on it. A piece
    // along one of the face's edges is that edge, a piece outside the face goes. A piece partly inside: the two outlines
    // cross where no edge of one shape passes through a face of the other (both neighbours tangent); refused
    Wire Shape3dBuilder::WithOutline(uint32_t face, const Wire &cuts, const Wire &outlines) const {
        static Timer timing("planex brep imprint with outline");
        Region timed(timing);
        constexpr int samples = 16;
        if (outlines.Size() == 0)
            return cuts;
        // an edge with its box in space, wider by the band and a hundredth of itself: a point outside lies on it nowhere
        struct Course {
            const Edge *edge = nullptr;
            BBox3 box;
        };
        const auto courseOf = [&](const Edge &e) {
            Course out{&e, CourseBox(maps[face], e)};
            const double wider = 2.0 * ssi::fitTolerance + 0.01 * Norm(out.box.hi - out.box.lo);
            out.box.lo = out.box.lo - Vector3{wider, wider, wider};
            out.box.hi = out.box.hi + Vector3{wider, wider, wider};
            return out;
        };
        const auto isAlong = [&](const Edge &c, const std::vector<Course> &courses) {
            const auto isOn = [&](int k) {
                const Vector3 x = ToXYZ(maps[face], ExactPointAtFraction(c, (double)k / samples));
                return std::any_of(courses.begin(), courses.end(), [&](const Course &e) { return e.box.Holds(x) && OffCourse(maps[face], *e.edge, x) <= 2.0 * ssi::fitTolerance; });
            };
            if (!isOn(samples / 2))
                return false;
            for (int k = 0; k <= samples; ++k)
                if (!isOn(k))
                    return false;
            return true;
        };
        std::vector<Course> own, accepted;
        Wire border;
        for (const Picture &p : faces[face]) {
            border.Add(p.edge);
            if (p.link)
                own.push_back(courseOf(p.edge));
        }
        const Face domain(border);
        const Vertex centre = border.Box().Center();
        // the vertex's copy at the edge: on a closed surface the edge's picture may lie a seam's motion from the face's own
        const auto splitAt = [&](const Course &course, const Vector3 &p, std::vector<Vertex> &at) {
            if (!course.box.Holds(p))
                return;
            const Edge &e = *course.edge;
            const auto isAt = [&](const Vertex &uv) { return Norm(ToXYZ(maps[face], uv) - p) <= 2.0 * ssi::fitTolerance; };
            const Vertex q = ExactNearestOn(e, NearestCopy(maps[face], p, ExactPointAtFraction(e, 0.5)));
            if (isAt(q) && !isAt(StartOf(e)) && !isAt(EndOf(e)) && std::none_of(at.begin(), at.end(), isAt))
                at.push_back(q);
        };
        std::vector<Edge> pieces;
        for (const Edge &e : outlines.Edges()) {
            std::vector<Vertex> at;
            const Course course = courseOf(e);
            for (const Picture &p : faces[face])
                if (p.link)
                    for (const uint32_t v : {p.from, p.to})
                        splitAt(course, points[v], at);
            for (const Edge &other : outlines.Edges())
                if (&other != &e)
                    for (const Vertex &uv : {StartOf(other), EndOf(other)})
                        splitAt(course, ToXYZ(maps[face], uv), at);
            for (Edge &piece : at.empty() ? std::vector<Edge>{e} : Pieces(e, at)) {
                SetProps(piece, PropsOf(e));
                pieces.push_back(std::move(piece));
            }
        }
        for (const Edge &e : pieces)
            if (!isAlong(e, accepted))
                accepted.push_back(courseOf(e));
        Wire out;
        for (const Edge &c : cuts.Edges())
            if (!isAlong(c, accepted))
                out.Add(c);
        for (const Course &e : accepted) {
            Edge piece = *e.edge;
            if (isAlong(piece, own))
                continue;
            // the piece's copy at the face: between two vertices it crosses no seam. Not on a cone
            //: its turns lie over each other in the plane, where the nearer copy is not
            // the face's, and its pieces arrive placed through the two maps
            if (!std::holds_alternative<ConeMap>(maps[face]))
                for (const Affine2 &seam : Seams(maps[face]))
                    for (const Affine2 &g : {seam, seam.Inverse()}) {
                        const Vertex middle = ExactPointAtFraction(piece, 0.5);
                        if (Norm(g(middle) - centre) < Norm(middle - centre))
                            std::visit([&](auto &x) {
                                x.Rotate(Vertex{0.0, 0.0}, g.m[0], g.m[2]);
                                x.Translate(g.t);
                            }, piece);
                    }
            int inside = 0;
            for (int k = 1; k < samples; ++k)
                inside += domain.Edges().Contains(ExactPointAtFraction(piece, (double)k / samples));
            if (inside != 0 && inside != samples - 1)
                throw std::invalid_argument(call + ": two faces on one surface whose outlines cross near " +
                                            PointText(ToXYZ(maps[face], ExactPointAtFraction(piece, 0.5))) + " where no edge passes through a face");
            if (inside == 0)
                continue;
            out.Add(std::move(piece));
        }
        return out;
    }

    // the face split by the cutters SplitOutline left: each end takes the (u, v) of the vertex it lies on, ends at one
    // point inside the face one (u, v); the kept cuts become the face's edges and its regions its pieces.
    // isSearched (curves drawn on the face): planex2d's split in the face's (u, v) looks for the crossings and keeps the
    // cuts that separate something; where one ends inside a picture, that edge is split there in every face.
    // Not isSearched: every point of the cutters is given from 3D, so they meet the
    // outline and each other at their ends only, and the regions are built from the edges as they are. The split's
    // search for crossings works on the splines' lines and arcs, which cross where the curves do not. A cut that then
    // bounds no piece ends at a point the two shapes share and one of them missed; refused
    std::vector<uint32_t> Shape3dBuilder::Cut(uint32_t face, const Wire &cutter, bool isSearched) {
        static Timer timing("planex brep imprint cut face");
        Region timed(timing);
        const auto isNear = [&](const Vertex &uv, uint32_t v) { return Norm(ToXYZ(maps[face], uv) - points[v]) <= 2.0 * ssi::fitTolerance; };
        const auto isOnPole = [&](const Vertex &uv) {
            return std::any_of(faces[face].begin(), faces[face].end(), [&](const Picture &p) { return !p.link && (isNear(uv, p.from) || isNear(uv, p.to)); });
        };
        std::vector<bool> pending(faces.size(), false);
        Wire fresh;
        // the vertices made inside the face, each with its (u, v) where this cut made it on a B-spline face (known by
        // construction: no foot searched for it), else none (a vertex found in 3D, another face's; an analytic face's,
        // whose foot is closed form and whose copies need not be translations: a cone's turns)
        std::vector<std::pair<uint32_t, std::optional<Vertex>>> inner;
        for (const Edge &c : cutter.Edges()) {
            const auto onVertex = [&](const Vertex &uv) {
                if (isOnPole(uv))
                    return uv;
                std::optional<Vertex> best;
                double nearest = std::numeric_limits<double>::infinity();
                for (const Picture &p : faces[face])
                    for (const auto &[end, v] : {std::pair{StartOf(p.edge), p.from}, std::pair{EndOf(p.edge), p.to}})
                        if (p.link && isNear(uv, v) && Norm(end - uv) < nearest) {
                            nearest = Norm(end - uv);
                            best = end;
                        }
                if (best)
                    return *best;
                // the vertex's own copy next to the end: a curve once around the surface ends at one point in 3D, a turn
                // apart in (u, v)
                for (const auto &[v, at] : inner)
                    if (isNear(uv, v))
                        return at ? NearestCopy(maps[face], *at, uv) : NearestCopy(maps[face], points[v], uv);
                const size_t before = points.size();
                const uint32_t made = VertexAt(face, uv);
                inner.emplace_back(made, points.size() > before && std::holds_alternative<BSplineMap>(maps[face]) ? std::optional(uv) : std::nullopt);
                return inner.back().second ? uv : NearestCopy(maps[face], points[made], uv);
            };
            Edge moved = IsClosedEdge(c) ? c : WithEnds(c, onVertex(StartOf(c)), onVertex(EndOf(c)));
            SetProps(moved, PropsOf(c));
            fresh.Add(moved);
        }
        if (fresh.Size() == 0)
            return {face};
        Wire border;
        for (const Picture &p : faces[face])
            border.Add(p.link ? WithLink(p.edge, *p.link) : p.edge);
        const Face domain(border);
        if (!isSearched) {
            SplitPoleLines(face, fresh);
            std::vector<uint32_t> made;
            for (const Edge &c : fresh.Edges()) {
                const uint32_t from = VertexAt(face, StartOf(c)), to = IsClosedEdge(c) ? from : VertexAt(face, EndOf(c));
                made.push_back(AddEdge(from, to, face));
                edges[made.back()]->isCut = true;
                if (const Properties &q = PropsOf(c); q && q->cut)
                    edges[made.back()]->isContact = contactCuts.contains(*q->cut);
                faces[face].push_back({c, made.back(), from, to});
            }
            std::vector<Vector3> starts;
            for (const uint32_t link : made)
                starts.push_back(points[edges[link]->start]);
            const std::vector<uint32_t> pieces = Separate(face, domain);
            for (size_t k = 0; k < made.size(); ++k)
                if (!edges[made[k]])
                    throw std::invalid_argument(call + ": a cut from " + PointText(starts[k]) + " bounds no piece of its face (a point the two shapes share was not found)");
            return pieces;
        }
        const FaceSplit s = SplitFace(domain, fresh);
        if (s.pieces.empty())
            return {face};
        const auto isEnd = [&](const Vertex &uv) {
            return std::any_of(faces[face].begin(), faces[face].end(), [&](const Picture &p) {
                return StartOf(p.edge).IsClose(uv, TolAt(uv)) || EndOf(p.edge).IsClose(uv, TolAt(uv));
            });
        };
        std::map<uint32_t, std::vector<std::pair<Vertex, uint32_t>>> at;
        for (size_t i = 0; i < s.edges.Size(); ++i)
            if (const Properties &q = PropsOf(s.edges[i]); s.edges.Owner(i) == 0 && q && q->edge3d)
                for (const Vertex &uv : {StartOf(s.edges[i]), EndOf(s.edges[i])}) {
                    std::vector<std::pair<Vertex, uint32_t>> &cuts = at[*q->edge3d];
                    if (!isEnd(uv) && std::none_of(cuts.begin(), cuts.end(), [&](const auto &c) { return c.first.IsClose(uv, TolAt(uv)); }))
                        cuts.emplace_back(uv, VertexAt(face, uv));
                }
        for (const auto &[link, cuts] : at)
            if (!cuts.empty())
                Split(link, cuts, face, pending);
        // an unlinked picture (a sphere's pole line, no 3D edge) taken as the split left it: whole, a cut ending inside it
        // would bound no region
        std::vector<Picture> &own = faces[face];
        own.erase(std::remove_if(own.begin(), own.end(), [](const Picture &p) { return !p.link; }), own.end());
        for (size_t i = 0; i < s.edges.Size(); ++i)
            if (const Properties &q = PropsOf(s.edges[i]); s.edges.Owner(i) == 0 && !(q && q->edge3d))
                own.push_back({s.edges[i], std::nullopt, VertexAt(face, StartOf(s.edges[i])), VertexAt(face, EndOf(s.edges[i]))});
        // a closed cutter runs from a vertex of the shape it comes from to that vertex (another solid's outline on this
        // surface): the piece its start lies inside ends there too, as that shape's own pieces of the edge do
        const auto startInside = [&](const Edge &e) -> std::optional<Vertex> {
            const Properties &q = PropsOf(e);
            for (const Edge &c : fresh.Edges()) {
                const Properties &r = PropsOf(c);
                const Vertex uv = StartOf(c);
                if (IsClosedEdge(c) && q && r && q->cut && q->cut == r->cut && !StartOf(e).IsClose(uv, TolAt(uv)) && !EndOf(e).IsClose(uv, TolAt(uv)) &&
                    std::visit([&](const auto &x) { return x.Distance(uv); }, e) <= TolAt(uv))
                    return uv;
            }
            return std::nullopt;
        };
        for (size_t i = 0; i < s.edges.Size(); ++i)
            if (s.edges.Owner(i) == 1) {
                const std::optional<Vertex> start = IsClosedEdge(s.edges[i]) ? std::nullopt : startInside(s.edges[i]);
                for (const Edge &e : start ? Pieces(s.edges[i], {*start}) : std::vector<Edge>{s.edges[i]}) {
                    const uint32_t from = VertexAt(face, StartOf(e)), to = IsClosedEdge(e) ? from : VertexAt(face, EndOf(e));
                    const uint32_t link = AddEdge(from, to, face);
                    edges[link]->isCut = true;
                    faces[face].push_back({e, link, from, to});
                }
            }
        return Separate(face, domain);
    }

    // a pole line (an unlinked picture) is one point in 3D: a cutter ends anywhere along it, and the line gets an end at
    // that (u, v). It lies off the line by the map's rounding at the pole (an arcsine near 1: ~1e-8 for 1e-16 in 3D)
    void Shape3dBuilder::SplitPoleLines(uint32_t face, const Wire &cutters) {
        const auto isNear = [&](const Vertex &uv, uint32_t v) { return Norm(ToXYZ(maps[face], uv) - points[v]) <= 2.0 * ssi::fitTolerance; };
        std::map<size_t, std::vector<Vertex>> ends;
        for (const Edge &c : cutters.Edges())
            for (const Vertex &uv : {StartOf(c), EndOf(c)}) {
                std::optional<size_t> line;
                double nearest = std::numeric_limits<double>::infinity();
                for (size_t k = 0; k < faces[face].size(); ++k) {
                    const Picture &p = faces[face][k];
                    if (p.link || !(isNear(uv, p.from) || isNear(uv, p.to)))
                        continue;
                    const double d = std::visit([&](const auto &x) { return x.Distance(uv); }, p.edge);
                    if (d < nearest) {
                        nearest = d;
                        line = k;
                    }
                }
                if (!line)
                    continue;
                const Edge &e = faces[face][*line].edge;
                std::vector<Vertex> &at = ends[*line];
                if (!StartOf(e).IsClose(uv, TolAt(uv)) && !EndOf(e).IsClose(uv, TolAt(uv)) &&
                    std::none_of(at.begin(), at.end(), [&](const Vertex &q) { return q.IsClose(uv, TolAt(uv)); }))
                    at.push_back(uv);
            }
        std::vector<Picture> split;
        for (size_t k = 0; k < faces[face].size(); ++k) {
            const Picture &p = faces[face][k];
            if (const auto at = ends.find(k); at != ends.end() && !at->second.empty())
                for (const Edge &e : Pieces(p.edge, at->second))
                    split.push_back({e, std::nullopt, p.from, p.to});
            else
                split.push_back(p);
        }
        faces[face] = std::move(split);
    }

    // the regions inside the face's domain before its cuts, each with the face's properties; a cut with a loose end
    // separates nothing and goes, and so does a vertex only it used. A circle another picture meets at its vertex (a face
    // pinched there) is traced as its halves, as the 2D core cuts a met circle into arcs: an arc's end carries the
    // curvature that orders it against an edge leaving along it
    std::vector<uint32_t> Shape3dBuilder::Separate(uint32_t face, const Face &domain) {
        static Timer timing("planex brep imprint separate");
        Region timed(timing);
        std::vector<Picture> &pictures = faces[face];
        const auto drop = [&](const Picture &p) {
            edges[*p.link].reset();
            for (const uint32_t v : {p.from, p.to})
                isMerged[v] = isMerged[v] || std::none_of(edges.begin(), edges.end(), [&](const std::optional<Course> &c) { return c && (c->start == v || c->end == v); });
        };
        // a contact that separates nothing goes inside the face: its pieces' faces get it where its middle lies
        std::vector<Picture> &within = inner[face];
        std::map<uint32_t, int> degree;
        for (bool isLoose = true; isLoose;) {
            degree.clear();
            for (const Picture &p : pictures) {
                ++degree[p.from];
                ++degree[p.to];
            }
            isLoose = false;
            std::vector<Picture> kept;
            for (const Picture &p : pictures)
                if (p.link && edges[*p.link]->isCut && (degree[p.from] < 2 || degree[p.to] < 2)) {
                    isLoose = true;
                    if (edges[*p.link]->isContact)
                        within.push_back(p);
                    else
                        drop(p);
                } else
                    kept.push_back(p);
            pictures = std::move(kept);
        }
        Wire w;
        std::vector<size_t> pictureOf;
        std::vector<bool> isHalved(pictures.size(), false);
        for (size_t i = 0; i < pictures.size(); ++i) {
            const Edge e = pictures[i].link ? WithLink(pictures[i].edge, *pictures[i].link) : pictures[i].edge;
            if (const Circle *c = std::get_if<Circle>(&e); c && degree[pictures[i].from] > 2) {
                isHalved[i] = true;
                for (const Arc &half : c->Halves()) {
                    w.Add(half);
                    pictureOf.push_back(i);
                }
            } else {
                w.Add(e);
                pictureOf.push_back(i);
            }
        }
        std::vector<std::vector<Picture>> regions;
        for (const HalfEdges &piece : ArrangementFaces(w, w.ExactFaceCycles(ssi::fitTolerance))) {
            const std::optional<Vertex> q = EdgesOf(w, piece).InteriorPoint();
            if (!q || !domain.Edges().Contains(*q))
                continue;
            std::vector<size_t> used;
            for (auto [i, forward] : piece)
                if (!isHalved[pictureOf[i]] || std::find(used.begin(), used.end(), pictureOf[i]) == used.end())
                    used.push_back(pictureOf[i]);
            std::vector<Picture> region;
            for (const size_t i : used)
                region.push_back(pictures[i]);
            regions.push_back(std::move(region));
        }
        if (regions.size() < 2) {
            std::vector<Picture> kept;
            for (const Picture &p : pictures)
                if (p.link && edges[*p.link]->isContact) {
                    if (std::none_of(within.begin(), within.end(), [&](const Picture &q) { return q.link == p.link; }))
                        within.push_back(p);
                } else if (p.link && edges[*p.link]->isCut)
                    drop(p);
                else
                    kept.push_back(p);
            pictures = std::move(kept);
            return {face};
        }
        // a cut in none of the pieces bounds nothing and goes like a loose one; an edge of the outline is in one
        std::vector<bool> isKept(edges.size(), false);
        for (const std::vector<Picture> &region : regions)
            for (const Picture &p : region)
                if (p.link)
                    isKept[*p.link] = true;
        for (const Picture &p : pictures)
            if (p.link && !isKept[*p.link] && edges[*p.link]) {
                if (!edges[*p.link]->isCut)
                    throw std::invalid_argument(call + ": the edge at " + PointText(points[p.from]) + " lies in no piece of its face after the face's cut");
                if (edges[*p.link]->isContact)
                    within.push_back(p);
                else
                    drop(p);
            }
        const auto regionOf = [&](const Vertex &uv) {
            for (size_t k = 0; k < regions.size(); ++k) {
                Wire w;
                for (const Picture &p : regions[k])
                    w.Add(p.edge);
                if (w.Contains(uv))
                    return k;
            }
            throw std::invalid_argument(call + ": a contact inside a face lies in none of its pieces, at " + PointText(ToXYZ(maps[face], uv)));
        };
        std::vector<std::vector<Picture>> innerOf(regions.size());
        std::vector<std::vector<std::pair<uint32_t, Vertex>>> verticesOf(regions.size());
        for (const Picture &p : within)
            innerOf[regionOf(std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, p.edge))].push_back(p);
        for (const auto &[v, uv] : innerVertices[face])
            verticesOf[regionOf(uv)].emplace_back(v, uv);
        faces[face] = std::move(regions[0]);
        inner[face] = std::move(innerOf[0]);
        innerVertices[face] = std::move(verticesOf[0]);
        std::vector<uint32_t> out{face};
        for (size_t k = 1; k < regions.size(); ++k) {
            out.push_back((uint32_t)faces.size());
            AddFace(maps[face], std::move(regions[k]), faceProps[face], faceSources[face], faceTolerance[face]);
            inner.back() = std::move(innerOf[k]);
            innerVertices.back() = std::move(verticesOf[k]);
        }
        for (Shell3d &shell : shells) {
            std::vector<OrientedFace> added;
            for (const OrientedFace &o : shell.faces)
                if (o.face == face)
                    for (size_t k = 1; k < out.size(); ++k)
                        added.push_back({out[k], o.isReversed});
            shell.faces.insert(shell.faces.end(), added.begin(), added.end());
        }
        // Build takes an edge's curve from its creator's picture: one the face made may now lie in another piece
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (edges[e] && edges[e]->creator == face)
                for (uint32_t g : out)
                    if (std::any_of(faces[g].begin(), faces[g].end(), [&](const Picture &p) { return p.link == e; }) ||
                        std::any_of(inner[g].begin(), inner[g].end(), [&](const Picture &p) { return p.link == e; })) {
                        edges[e]->creator = g;
                        break;
                    }
        return out;
    }

    const Shape3dBuilder::Picture &Shape3dBuilder::PictureOf(uint32_t edge) const {
        const uint32_t f = edges[edge]->creator;
        const auto it = std::find_if(faces[f].begin(), faces[f].end(), [&](const Picture &q) { return q.link == edge; });
        return it != faces[f].end() ? *it : *std::find_if(inner[f].begin(), inner[f].end(), [&](const Picture &q) { return q.link == edge; });
    }

    void Shape3dBuilder::Clean() {
        static Timer timing("planex brep clean");
        Region timed(timing);
        std::vector<bool> pending(faces.size(), true);
        // a cut or a merge only adds vertices on edges or removes edges: this many rounds means faces undo each other
        for (int round = 0; round < 64; ++round) {
            bool isAny = false;
            for (size_t f = 0; f < faces.size(); ++f)
                if (pending[f]) {
                    pending[f] = false;
                    isAny = true;
                    CleanFace(f, pending);
                }
            if (!isAny)
                return;
        }
        throw std::invalid_argument(call + ": the faces' cleanups keep changing each other");
    }

    Shape3d Shape3dBuilder::Build(std::vector<uint32_t> *cuts, FaceSources *sources) const {
        static Timer timing("planex brep build");
        Region timed(timing);
        Shape3d out;
        std::vector<uint32_t> vertexId(points.size()), edgeId(edges.size());
        std::vector<bool> isUsed(points.size(), false);
        for (const std::optional<Course> &c : edges)
            if (c)
                isUsed[c->start] = isUsed[c->end] = true;
        for (const Edge3d &e : freeEdges)
            isUsed[e.start] = isUsed[e.end] = true;
        for (const std::vector<std::pair<uint32_t, Vertex>> &vs : innerVertices)
            for (const auto &[v, uv] : vs)
                isUsed[v] = true;
        for (size_t v = 0; v < points.size(); ++v)
            if (!isMerged[v] && isUsed[v]) {
                vertexId[v] = out.AddVertex(points[v]);
                out.SetVertexProps(vertexId[v], pointProps[v]);
                out.SetVertexTolerance(vertexId[v], pointTolerance[v]);
            }
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (const std::optional<Course> &c = edges[e]) {
                const Picture &p = PictureOf(e);
                const Curve3d curve = std::visit([&](const auto &x) -> Curve3d { return Mapped<std::decay_t<decltype(x)>>{maps[c->creator], x}; }, p.edge);
                edgeId[e] = out.Add(Edge3d{curve, vertexId[c->start], vertexId[c->end], {}, c->props, c->tolerance});
                if (cuts && (c->isCut || c->isLying))
                    cuts->push_back(edgeId[e]);
            }
        for (const Edge3d &e : freeEdges)
            out.Add(Edge3d{e.curve, vertexId[e.start], vertexId[e.end], {}, e.props, e.tolerance});
        for (size_t f = 0; f < faces.size(); ++f) {
            Wire w;
            for (const Picture &p : faces[f])
                w.Add(p.link ? WithLink(p.edge, edgeId[*p.link]) : p.edge);
            Face3d made(maps[f], Face(std::move(w)));
            std::vector<Edge> within;
            for (const Picture &p : inner[f])
                within.push_back(WithLink(p.edge, edgeId[*p.link]));
            std::vector<uint32_t> at;
            for (const auto &[v, uv] : innerVertices[f])
                at.push_back(vertexId[v]);
            made.SetInner(std::move(within), std::move(at));
            made.SetTolerance(faceTolerance[f]);
            out.SetFaceProps(out.AddFace(std::move(made)), faceProps[f]);
        }
        if (sources)
            *sources = faceSources;
        // a shell left empty goes; a solid stays where each of its shells that lost a face is closed again
        std::vector<std::optional<uint32_t>> shellId;
        for (const Shell3d &s : shells)
            shellId.push_back(s.faces.empty() ? std::nullopt : std::optional(out.AddShell(s)));
        for (const Solid3d &s : solids) {
            Solid3d kept{{}, s.props};
            for (const OrientedShell &l : s.shells)
                if (shellId[l.shell] && (!isOpened[l.shell] || shells[l.shell].IsClosed(out)))
                    kept.shells.push_back({*shellId[l.shell], l.isReversed});
            if (kept.shells.size() == s.shells.size())
                out.AddSolid(std::move(kept));
        }
        return out;
    }

    // px3.Faces on the own kernel: the faces with their edges and vertices, one shell per group joined through edges, no solid
    Shape3d ShellsOf(const Shape3d &s, const std::vector<uint32_t> &faces) {
        std::vector<bool> isDropped(s.Faces().size(), true);
        for (uint32_t f : faces)
            isDropped[f] = false;
        Shape3d open = s;
        open.Disassemble();
        Shape3d out = Shape3dBuilder(open, "Faces", isDropped).Build();
        out.Assemble();
        out.Disassemble();
        return out;
    }

    // the solids with their faces, edges and vertices
    Shape3d SolidsOf(const Shape3d &s, const std::vector<uint32_t> &solids, const std::string &call) {
        std::vector<bool> isDropped(s.Faces().size(), true);
        for (uint32_t k : solids)
            for (const OrientedShell &l : s.Solids()[k].shells)
                for (const OrientedFace &o : s.Shells()[l.shell].faces)
                    isDropped[o.face] = false;
        return Shape3dBuilder(s, call, isDropped).Build();
    }

    // px3.Wires on the own kernel: the edges with their vertices, two edges joined where they share one
    Shape3d CurvesOf(const Shape3d &s, const std::vector<uint32_t> &edges) {
        Shape3d out;
        std::vector<std::optional<uint32_t>> vertexOf(s.Vertices().size());
        const auto vertex = [&](uint32_t v) {
            if (!vertexOf[v]) {
                vertexOf[v] = out.AddVertex(s.Vertices()[v].point);
                out.SetVertexProps(*vertexOf[v], s.Vertices()[v].props);
                out.SetVertexTolerance(*vertexOf[v], s.Vertices()[v].tolerance);
            }
            return *vertexOf[v];
        };
        for (uint32_t e : edges) {
            const Edge3d &edge = s.Edges()[e];
            out.Add(Edge3d{edge.curve, vertex(edge.start), vertex(edge.end), {}, edge.props, edge.tolerance});
        }
        return out;
    }

    // px3.Join of curves on the own kernel: the edges of a shape of curves, ends at the same point one vertex (the first's
    // properties)
    Shape3d EndsJoined(const Shape3d &curves) {
        Shape3d out;
        std::vector<uint32_t> vertexOf(curves.Vertices().size());
        for (uint32_t v = 0; v < (uint32_t)curves.Vertices().size(); ++v) {
            const Vector3 &p = curves.Vertices()[v].point;
            const auto same = std::find_if(out.Vertices().begin(), out.Vertices().end(), [&](const Vertex3d &q) { return q.point == p; });
            if (same != out.Vertices().end()) {
                vertexOf[v] = (uint32_t)(same - out.Vertices().begin());
                continue;
            }
            vertexOf[v] = out.AddVertex(p);
            out.SetVertexProps(vertexOf[v], curves.Vertices()[v].props);
            out.SetVertexTolerance(vertexOf[v], curves.Vertices()[v].tolerance);
        }
        for (const Edge3d &e : curves.Edges())
            out.Add(Edge3d{e.curve, vertexOf[e.start], vertexOf[e.end], {}, e.props, e.tolerance});
        return out;
    }

    // the smallest distance between two vertices that lie apart within tol; none where no two do
    std::optional<double> GapWithin(const Shape3d &s, double tol) {
        std::optional<double> out;
        const std::vector<Vertex3d> &vs = s.Vertices();
        for (size_t i = 0; i < vs.size(); ++i)
            for (size_t j = i + 1; j < vs.size(); ++j)
                if (const double d = Norm(vs[i].point - vs[j].point); d <= tol && (!out || d < *out))
                    out = d;
        return out;
    }

}
