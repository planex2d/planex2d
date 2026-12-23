// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/shape3d.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/brep/part3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/ssi/flatcut.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/config.hpp"
#include "planex/core/disjointsets.hpp"
#include "planex/core/timer.hpp"
#include "planex/shape/hull.hpp"

namespace planex2d {

    namespace {

        // in the face's (u, v), each point of a chain next to the one before; a contact point alone
        std::vector<std::vector<Vertex>> ContactsOn(const Face3d &face, const Shape3d &other) {
            const bool isCone = std::holds_alternative<ConeMap>(face.Map());
            std::vector<std::vector<Vertex>> out;
            for (const Face3d &g : other.Faces()) {
                if (!face.Box().Overlaps(g.Box(), ssi::fitTolerance))
                    continue;
                const std::optional<ssi::FlatCut> cut = ssi::FlatCut::Of(face, g, 256);
                if (!cut)
                    continue;
                // a touch of a B-spline (or fillet) face is not traced (left uncut, told): no contact to keep off
                try {
                    for (const ssi::ContactCurve &c : cut->Contacts()) {
                        std::vector<Vertex> &line = out.emplace_back();
                        for (const Vector3 &p : c.points)
                            line.push_back(line.empty() || isCone ? face.UVOf(p) : NearestCopy(face.Map(), p, line.back()));
                    }
                    if (const std::optional<ssi::SpecialPoints> special = cut->SpecialPointsOf())
                        for (const Vector3 &p : cut->ContactPointsOf(*special))
                            out.push_back({face.UVOf(p)});
                } catch (const ssi::Touching &) {
                }
            }
            return out;
        }

    }

    // picture: linked, of the face
    bool Shape3d::RunsAlong(uint32_t face, const Edge &picture) const {
        const SurfaceMap &map = faces[face].Map();
        const Edge3d &edge = edges[*PropsOf(picture)->edge3d];
        if (edge.start != edge.end) {
            const Vector3 p = ToXYZ(map, std::visit([](const auto &c) { return c.Start(); }, picture));
            return Norm(p - vertices[edge.start].point) <= Norm(p - vertices[edge.end].point);
        }
        const Vector3 p = ToXYZ(map, std::visit([](const auto &c) { return c.PointAtFraction(0.25); }, picture));
        const auto at = [&](double t) { return std::visit([&](const auto &c) { return c.PointAtFraction(t); }, edge.curve); };
        const double along = Norm(p - at(0.25)), against = Norm(p - at(0.75));
        // a tie: the curve stays at its vertex and has no direction to read
        if (along == against)
            throw std::invalid_argument("a closed edge's curve does not leave its vertex, at " + PointText(vertices[edge.start].point));
        return along < against;
    }

    // an inner edge used by its face on both sides, once each way
    std::map<uint32_t, std::vector<std::pair<uint32_t, bool>>> Shape3d::EdgeUses(const Shell3d &shell) const {
        std::map<uint32_t, std::vector<std::pair<uint32_t, bool>>> uses;
        for (const OrientedFace &o : shell.faces) {
            for (const Wire &loop : faces[o.face].Domain().Loops())
                for (const Edge &e : loop.Edges())
                    if (const Properties &p = PropsOf(e); p && p->edge3d)
                        uses[*p->edge3d].emplace_back(o.face, RunsAlong(o.face, e) != o.isReversed);
            for (const uint32_t e : faces[o.face].InnerEdges3d()) {
                uses[e].emplace_back(o.face, true);
                uses[e].emplace_back(o.face, false);
            }
        }
        return uses;
    }

    // the way a face takes is its first neighbour's turned against it: G = not (w_f xor w_g xor F) for the ways w the faces
    // run their shared edge in now and F, G whether each is turned
    void Shape3d::OrientSheets() {
        std::vector<bool> isInSolid(shells.size(), false);
        for (const Solid3d &solid : solids)
            for (const OrientedShell &l : solid.shells)
                isInSolid[l.shell] = true;
        for (size_t h = 0; h < shells.size(); ++h) {
            if (isInSolid[h])
                continue;
            Shell3d &shell = shells[h];
            std::map<uint32_t, size_t> at;
            for (size_t k = 0; k < shell.faces.size(); ++k)
                at[shell.faces[k].face] = k;
            std::vector<std::vector<std::pair<size_t, bool>>> next(shell.faces.size());
            for (const auto &[edge, uses] : EdgeUses(shell))
                if (uses.size() == 2 && uses[0].first != uses[1].first) {
                    const bool isSame = uses[0].second == uses[1].second;
                    next[at[uses[0].first]].emplace_back(at[uses[1].first], isSame);
                    next[at[uses[1].first]].emplace_back(at[uses[0].first], isSame);
                }
            std::vector<std::optional<bool>> turn(shell.faces.size());
            bool isOrientable = true;
            for (size_t start = 0; start < turn.size(); ++start) {
                if (turn[start])
                    continue;
                turn[start] = false;
                std::vector<size_t> open{start};
                while (!open.empty()) {
                    const size_t f = open.back();
                    open.pop_back();
                    for (const auto &[g, isSame] : next[f]) {
                        const bool wanted = *turn[f] != isSame;
                        if (!turn[g]) {
                            turn[g] = wanted;
                            open.push_back(g);
                        } else if (*turn[g] != wanted)
                            isOrientable = false;
                    }
                }
            }
            if (isOrientable)
                for (size_t k = 0; k < shell.faces.size(); ++k)
                    if (*turn[k])
                        shell.faces[k].isReversed = !shell.faces[k].isReversed;
        }
    }

    bool Shape3d::AreJoined(uint32_t f, uint32_t g) const {
        return std::ranges::any_of(edges, [&](const Edge3d &e) { return std::ranges::count(e.faces, f) > 0 && std::ranges::count(e.faces, g) > 0; });
    }

    bool Shape3d::FacesCross(uint32_t f, uint32_t g) const {
        std::vector<bool> isDropped(faces.size(), true);
        isDropped[f] = false;
        const Shape3d one = Shape3dBuilder(*this, "Unify", isDropped).Build();
        isDropped[f] = true;
        isDropped[g] = false;
        const Shape3d other = Shape3dBuilder(*this, "Unify", isDropped).Build();
        const ssi::CutEdges cuts = ssi::Intersection(one, other);
        if (cuts.refused)
            throw std::invalid_argument("Unify: " + *cuts.refused);
        return !cuts.edges.empty();
    }

    FaceSources Shape3d::Sources(uint32_t operand) const {
        FaceSources out(faces.size());
        for (uint32_t k = 0; k < (uint32_t)solids.size(); ++k)
            for (const OrientedShell &l : solids[k].shells)
                for (const OrientedFace &o : shells[l.shell].faces)
                    out[o.face].push_back({operand, k, solids[k].props});
        return out;
    }

    void Shape3d::TakeSolidProps(const FaceSources &sources, const std::vector<uint32_t> &only) {
        for (uint32_t k = 0; k < (uint32_t)solids.size(); ++k) {
            std::map<std::pair<uint32_t, uint32_t>, Properties> from;
            for (const OrientedShell &l : solids[k].shells)
                for (const OrientedFace &o : shells[l.shell].faces)
                    for (const FaceSource &x : sources[o.face])
                        if (only.empty() || only[k] == x.operand)
                            from.emplace(std::pair{x.operand, x.solid}, x.props);
            for (const auto &[at, props] : from)
                solids[k].props = MergedProperties(solids[k].props, props);
        }
    }

    // its pictures' links and its indices moved past this shape's
    void Shape3d::Add(const Shape3d &other) {
        const uint32_t v0 = (uint32_t)vertices.size(), e0 = (uint32_t)edges.size(), f0 = (uint32_t)faces.size(), s0 = (uint32_t)shells.size();
        const auto moved = [e0](Edge e) {
            if (const Properties p = PropsOf(e); p && p->edge3d)
                planex2d::SetProps(e, ChangedProperties(p, [&](ShapeProperties &q) { q.edge3d = *q.edge3d + e0; }));
            return e;
        };
        vertices.insert(vertices.end(), other.vertices.begin(), other.vertices.end());
        for (Edge3d e : other.edges) {
            e.start += v0;
            e.end += v0;
            for (uint32_t &f : e.faces)
                f += f0;
            edges.push_back(std::move(e));
        }
        for (const Face3d &f : other.faces) {
            Wire w;
            for (const Wire &loop : f.Domain().Loops())
                for (const Edge &e : loop.Edges())
                    w.Add(moved(e));
            Face3d g(f.Map(), Face(std::move(w), f.Domain().Props()));
            std::vector<Edge> inner;
            for (const Edge &e : f.Inner())
                inner.push_back(moved(e));
            std::vector<uint32_t> innerVertices = f.InnerVertices();
            for (uint32_t &v : innerVertices)
                v += v0;
            if (f.HasInner())
                g.SetInner(std::move(inner), std::move(innerVertices));
            faces.push_back(std::move(g));
        }
        for (Shell3d s : other.shells) {
            for (OrientedFace &o : s.faces)
                o.face += f0;
            shells.push_back(std::move(s));
        }
        for (Solid3d s : other.solids) {
            for (OrientedShell &o : s.shells)
                o.shell += s0;
            solids.push_back(std::move(s));
        }
    }

    Shape3d &Shape3d::Translate(const Vector3 &v) {
        for (Vertex3d &p : vertices)
            p.point = p.point + v;
        for (Edge3d &e : edges)
            e.Translate(v);
        for (Face3d &f : faces)
            f.Translate(v);
        return *this;
    }

    Shape3d &Shape3d::Move(const RigidMotion &g) {
        for (Vertex3d &p : vertices)
            p.point = g.Point(p.point);
        for (Edge3d &e : edges)
            e.Move(g);
        for (Face3d &f : faces)
            f.Move(g);
        return *this;
    }

    // a contact is a cut that may stay inside its face; a touch an inner vertex of its face: either builds the shape anew
    std::vector<uint32_t> Shape3d::Cut(const std::vector<FaceCurve> &cuts, const std::vector<Vector3> &shared, const std::vector<uint32_t> &lying,
                                       const std::vector<std::pair<uint32_t, Vector3>> &through, const std::vector<std::pair<uint32_t, Vector3>> &touches,
                                       const std::string &call, FaceSources *sources) {
        static Timer timing("planex brep imprint");
        Region timed(timing);
        struct Cutters {
            Wire drawn, cuts, outlines;
        };
        std::map<uint32_t, Cutters> cutters;
        Shape3dBuilder builder(*this, call, {}, sources ? *sources : FaceSources{});
        bool isContact = !touches.empty();
        for (const FaceCurve &c : cuts) {
            Cutters &of = cutters[c.face];
            (c.kind == FaceCurve::Kind::Drawn ? of.drawn : c.kind == FaceCurve::Kind::Outline ? of.outlines : of.cuts).Add(c.curve);
            if (c.kind == FaceCurve::Kind::Contact) {
                builder.MarkContact(*PropsOf(c.curve)->cut);
                isContact = true;
            }
        }
        for (const auto &[f, p] : touches)
            builder.AddInnerVertex(f, p, faces[f].UVOf(p));
        for (const uint32_t e : lying)
            builder.MarkLying(e);
        builder.SplitEdges(through);
        // a vertex a shared point puts on an edge stays where curves of the other shape lie on this one (they end there);
        // a point contact alone leaves the shape as it is
        bool isCut = builder.SplitAt(shared) && !cutters.empty();
        for (const auto &[f, c] : cutters) {
            if (c.drawn.Size()) {
                isCut = builder.Cut(f, builder.SplitOutline(f, c.drawn), true).size() > 1 || isCut;
                continue;
            }
            const Wire cut = builder.SplitOutline(f, c.cuts), outline = builder.SplitOutline(f, c.outlines);
            isCut = builder.Cut(f, builder.WithOutline(f, cut, outline), false).size() > 1 || isCut;
        }
        if (!isCut && lying.empty() && !isContact)
            return {};
        std::vector<uint32_t> made;
        *this = builder.Build(&made, sources);
        return made;
    }

    // on a face the solids hold where it lies within tolerance of one (a point on a surface lies on it only up to
    // rounding: a ray from it would count it either side), else by the parity of a ray's crossings with those faces; a ray
    // that meets a face's border or grazes a surface is cast again in another direction; none where every direction
    // does, or where no solid holds a face
    std::optional<Where> Shape3d::Locate(const Vector3 &p) const {
        std::vector<bool> isHeld(faces.size(), false);
        for (const Solid3d &s : solids)
            for (const OrientedShell &l : s.shells)
                for (const OrientedFace &o : shells[l.shell].faces)
                    isHeld[o.face] = true;
        std::vector<uint32_t> held;
        for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
            if (isHeld[f])
                held.push_back(f);
        return LocateAmong(p, held);
    }

    std::optional<Where> Shape3d::LocateAmong(const Vector3 &p, const std::vector<uint32_t> &held) const {
        static Timer timing("planex brep locate");
        Region timed(timing);
        // along no axis and in no simple ratio: a part built on axes rarely puts an edge or a ruling on one of them
        static constexpr std::array<std::array<double, 3>, 6> directions{
            {{0.5257, 0.6189, 0.5837}, {-0.6823, 0.2716, 0.6787}, {0.3011, -0.8462, 0.4396}, {-0.4471, -0.3359, -0.8290}, {0.8813, 0.1279, -0.4549}, {-0.1723, 0.9142, -0.3669}}};
        if (held.empty())
            return std::nullopt;
        static Timer boxing("planex brep locate boxes"), touching("planex brep locate on a face"), casting("planex brep locate rays");
        std::vector<BBox3> boxes;
        BBox3 box;
        {
            Region boxed(boxing);
            for (const uint32_t f : held) {
                boxes.push_back(faces[f].Box());
                box.Grow(boxes.back());
            }
        }
        const double tol = Tol(Norm(p));
        BBox3 at;
        at.Grow(p);
        if (!box.Overlaps(at, tol))
            return Where::Outside;
        {
            Region touched(touching);
            for (size_t k = 0; k < held.size(); ++k)
                if (boxes[k].Overlaps(at, tol) && faces[held[k]].Distance(p) <= tol)
                    return Where::Boundary;
        }
        Region cast(casting);
        const double far = Norm(box.hi - box.lo) + Norm(p - box.lo) + 1.0;
        for (const std::array<double, 3> &d : directions) {
            const Vector3 direction = Normalized(Vector3{d[0], d[1], d[2]});
            BBox3 ray;
            ray.Grow(p);
            ray.Grow(p + direction * far);
            int crossings = 0;
            bool isClean = true;
            for (size_t k = 0; k < held.size() && isClean; ++k)
                if (boxes[k].Overlaps(ray, tol))
                    for (const RayHit &hit : faces[held[k]].Hits(p, direction, far)) {
                        if (hit.isGrazing || (hit.where == Where::Boundary && hit.t > tol)) {
                            isClean = false;
                            break;
                        }
                        if (hit.t <= tol)
                            return Where::Boundary;
                        ++crossings;
                    }
            if (isClean)
                return crossings % 2 == 1 ? Where::Inside : Where::Outside;
        }
        return std::nullopt;
    }

    // each piece's side of the other shape, from one point inside one of its faces: after the imprint no face crosses
    // the other shape, and faces joined through edges that are not cuts lie on one side. A point on the other's boundary
    // lies on a contact of the face with it: taken again off the face's traced contacts, by construction
    std::vector<std::optional<Where>> Shape3d::Sides(const std::vector<Shell3d> &pieces, const Shape3d &other) const {
        static Timer timing("planex brep sides");
        Region timed(timing);
        std::vector<std::optional<Where>> out;
        for (const Shell3d &piece : pieces) {
            std::optional<Where> side;
            for (const OrientedFace &o : piece.faces) {
                const Face3d &face = faces[o.face];
                if (const std::optional<Vertex> uv = face.Domain().Edges().InteriorPoint()) {
                    side = other.Locate(face.PointAt(*uv));
                    if (side == Where::Boundary) {
                        std::vector<std::vector<Vertex>> avoided = ContactsOn(face, other);
                        std::optional<Vertex> off = face.Domain().Edges().InteriorPoint(avoided);
                        if (off)
                            side = other.Locate(face.PointAt(*off));
                        // still on the other shape where a touch is not traced (a B-spline face's, left uncut): the point
                        // kept off itself and off the line across the face through it, so off a line through it either way
                        if (off && side == Where::Boundary) {
                            const BBox box = face.Domain().Box();
                            avoided.push_back({*off});
                            avoided.push_back({Vertex{off->x, box.y0}, Vertex{off->x, box.y1}});
                            if (const std::optional<Vertex> again = face.Domain().Edges().InteriorPoint(avoided))
                                side = other.Locate(face.PointAt(*again));
                        }
                    }
                    break;
                }
            }
            out.push_back(side);
        }
        return out;
    }

    bool Shape3d::IsTurned(uint32_t face) const {
        for (uint32_t h = 0; h < (uint32_t)shells.size(); ++h)
            for (const OrientedFace &o : shells[h].faces)
                if (o.face == face) {
                    for (const Solid3d &s : solids)
                        for (const OrientedShell &l : s.shells)
                            if (l.shell == h)
                                return o.isReversed != l.isReversed;
                    return o.isReversed;
                }
        return false;
    }

    void Shape3d::Disassemble() {
        for (const Solid3d &solid : solids)
            for (const OrientedShell &l : solid.shells)
                if (l.isReversed)
                    for (OrientedFace &o : shells[l.shell].faces)
                        o.isReversed = !o.isReversed;
        solids.clear();
    }

    void Shape3d::Assemble() {
        std::vector<OrientedFace> all;
        for (const Shell3d &shell : shells)
            all.insert(all.end(), shell.faces.begin(), shell.faces.end());
        Assemble({all});
    }

    // each group's faces joined through their edges into shells, a closed one facing out of what it encloses; within a
    // group each closed shell's innermost holder (a point inside one of its faces inside it): an even number of holders
    // around it makes a solid, the closed shells it holds directly its voids. Groups apart: a face may be in two (a glue)
    void Shape3d::Assemble(const std::vector<std::vector<OrientedFace>> &groups, std::vector<uint32_t> *groupOf,
                           const std::vector<std::map<uint32_t, std::vector<std::pair<uint32_t, uint32_t>>>> *joined) {
        static Timer timing("planex brep assemble");
        Region timed(timing);
        shells.clear();
        solids.clear();
        if (groupOf)
            groupOf->clear();
        for (const std::vector<OrientedFace> &group : groups) {
            std::map<uint32_t, size_t> at;
            for (size_t k = 0; k < group.size(); ++k)
                at[group[k].face] = k;
            DisjointSets part(group.size());
            const size_t g = (size_t)(&group - groups.data());
            for (uint32_t k = 0; k < (uint32_t)edges.size(); ++k) {
                const Edge3d &e = edges[k];
                if (joined && (*joined)[g].contains(k)) {
                    for (const auto &[f, h] : (*joined)[g].at(k))
                        part.Join(at.at(f), at.at(h));
                    continue;
                }
                std::optional<size_t> first;
                for (uint32_t f : e.faces)
                    if (const auto it = at.find(f); it != at.end()) {
                        if (first)
                            part.Join(*first, it->second);
                        else
                            first = it->second;
                    }
            }
            std::map<size_t, uint32_t> shellOf;
            std::vector<uint32_t> made;
            for (size_t k = 0; k < group.size(); ++k) {
                const auto [it, isNew] = shellOf.try_emplace(part.Find(k), (uint32_t)shells.size());
                if (isNew) {
                    shells.emplace_back();
                    made.push_back(it->second);
                }
                shells[it->second].faces.push_back(group[k]);
            }
            std::vector<uint32_t> closed;
            std::vector<BBox3> boxes;
            for (const uint32_t h : made) {
                if (shells[h].IsClosed(*this)) {
                    closed.push_back(h);
                    BBox3 &box = boxes.emplace_back();
                    for (const OrientedFace &o : shells[h].faces)
                        box.Grow(faces[o.face].Box());
                }
            }
            // a point inside a shell lies in every box that contains the shell; one box inside another only with the least boxes
            // a point of shell i that lies on shell j (they touch there) tells nothing: the next one, off it and off the lines through it
            std::vector<std::vector<size_t>> holders(closed.size());
            for (size_t i = 0; closed.size() > 1 && i < closed.size(); ++i) {
                std::vector<Vector3> points;
                for (const OrientedFace &o : shells[closed[i]].faces) {
                    const Wire &domain = faces[o.face].Domain().Edges();
                    const BBox box = domain.Box();
                    std::vector<std::vector<Vertex>> avoided;
                    for (std::optional<Vertex> uv = domain.InteriorPoint(); uv && points.size() < 4; uv = domain.InteriorPoint(avoided)) {
                        points.push_back(faces[o.face].PointAt(*uv));
                        avoided.push_back({*uv});
                        avoided.push_back({Vertex{uv->x, box.y0}, Vertex{uv->x, box.y1}});
                        avoided.push_back({Vertex{box.x0, uv->y}, Vertex{box.x1, uv->y}});
                    }
                    if (!points.empty())
                        break;
                }
                for (size_t j = 0; j < closed.size(); ++j) {
                    if (j == i)
                        continue;
                    std::vector<uint32_t> held;
                    for (const OrientedFace &o : shells[closed[j]].faces)
                        held.push_back(o.face);
                    for (const Vector3 &p : points) {
                        const std::optional<Where> where = boxes[j].Overlaps(BBox3{p, p}, ssi::fitTolerance) ? LocateAmong(p, held) : Where::Outside;
                        if (where == Where::Boundary)
                            continue;
                        if (where == Where::Inside)
                            holders[i].push_back(j);
                        break;
                    }
                }
            }
            // a shell's holders lie one in the next: the innermost is held by all the others
            std::vector<std::optional<size_t>> holder(closed.size());
            for (size_t i = 0; i < closed.size(); ++i)
                for (const size_t j : holders[i])
                    if (!holder[i] || holders[j].size() > holders[*holder[i]].size())
                        holder[i] = j;
            const auto depth = [&](size_t i) {
                size_t d = 0;
                for (std::optional<size_t> h = holder[i]; h; h = holder[*h])
                    ++d;
                return d;
            };
            // the faces come facing out of the material: a void's into its cavity
            for (size_t i = 0; i < closed.size(); ++i)
                if (depth(i) % 2 == 1)
                    for (OrientedFace &o : shells[closed[i]].faces)
                        o.isReversed = !o.isReversed;
            for (size_t i = 0; i < closed.size(); ++i)
                if (depth(i) % 2 == 0) {
                    Solid3d solid{{{closed[i], false}}};
                    for (size_t j = 0; j < closed.size(); ++j)
                        if (holder[j] == i)
                            solid.shells.push_back({closed[j], true});
                    solids.push_back(std::move(solid));
                    if (groupOf)
                        groupOf->push_back((uint32_t)(&group - groups.data()));
                }
        }
    }

    // the shell's faces joined through the edges that are not cuts
    std::vector<Shell3d> Shape3d::Pieces(const Shell3d &shell, const std::vector<uint32_t> &cuts) const {
        static Timer timing("planex brep pieces");
        Region timed(timing);
        std::map<uint32_t, size_t> at;
        for (size_t k = 0; k < shell.faces.size(); ++k)
            at[shell.faces[k].face] = k;
        DisjointSets part(shell.faces.size());
        for (const auto &[e, u] : EdgeUses(shell))
            if (std::find(cuts.begin(), cuts.end(), e) == cuts.end())
                for (size_t k = 1; k < u.size(); ++k)
                    part.Join(at[u[0].first], at[u[k].first]);
        std::map<size_t, size_t> pieceOf;
        std::vector<Shell3d> out;
        for (size_t k = 0; k < shell.faces.size(); ++k) {
            const auto [it, isNew] = pieceOf.try_emplace(part.Find(k), out.size());
            if (isNew)
                out.emplace_back();
            out[it->second].faces.push_back(shell.faces[k]);
        }
        return out;
    }

    std::vector<size_t> Dropped(const std::vector<TrimPiece> &pieces, const TrimRule3d &rule) {
        std::vector<size_t> out;
        if (rule.kind == TrimRule::KeepLeft || rule.kind == TrimRule::KeepRight) {
            const int side = rule.kind == TrimRule::KeepLeft ? 1 : -1;
            for (size_t k = 0; k < pieces.size(); ++k)
                if (pieces[k].side != side)
                    out.push_back(k);
            if (out.size() == pieces.size())
                throw std::invalid_argument(std::string("Trim: no piece lies on the ") + (side == 1 ? "left" : "right") +
                                            " of the cutter (left is the side its normal points to)");
            return out;
        }
        const auto key = [&](const TrimPiece &p) {
            return rule.kind == TrimRule::KeepLargest ? -p.size : rule.kind == TrimRule::KeepSmallest ? p.size : Dot(p.center - rule.point, p.center - rule.point);
        };
        size_t best = 0;
        for (size_t k = 1; k < pieces.size(); ++k)
            if (key(pieces[k]) < key(pieces[best]))
                best = k;
        for (size_t k = 0; k < pieces.size(); ++k)
            if ((k == best) == (rule.kind == TrimRule::RemoveClosest))
                out.push_back(k);
        return out;
    }

    // a closed shell stays one: its faces split
    void Shape3d::Split(const std::vector<FaceCurve> &cuts) {
        const std::vector<uint32_t> made = Cut(cuts, {}, {}, {}, {}, "Split");
        if (made.empty()) {
            Warning() << "Split: the cuts separate no face; the shape stays as it is";
            return;
        }
        for (size_t h = 0, n = shells.size(); h < n; ++h)
            if (!shells[h].IsClosed(*this)) {
                std::vector<Shell3d> pieces = Pieces(shells[h], made);
                shells[h] = std::move(pieces[0]);
                for (size_t k = 1; k < pieces.size(); ++k)
                    shells.push_back(std::move(pieces[k]));
            }
    }

    // the pieces of each shell the cuts separate, chosen per shell; a piece's side: left where it runs along each cut edge
    // it has, with its outward normal up (its flag turns the map's)
    void Shape3d::Trim(const std::vector<FaceCurve> &cuts, const TrimRule3d &rule) {
        const std::vector<uint32_t> made = Cut(cuts, {}, {}, {}, {}, "Trim");
        if (made.empty()) {
            Warning() << "Trim: the cuts separate no face; the shape stays as it is";
            return;
        }
        std::vector<bool> isDropped(faces.size(), false);
        for (const Shell3d &shell : shells) {
            const std::vector<Shell3d> pieces = Pieces(shell, made);
            if (pieces.size() < 2)
                continue;
            std::vector<TrimPiece> measured;
            for (const Shell3d &piece : pieces) {
                std::vector<bool> isOff(faces.size(), true);
                int side = 0;
                for (const OrientedFace &o : piece.faces) {
                    isOff[o.face] = false;
                    for (const Wire &loop : faces[o.face].Domain().Loops())
                        for (const Edge &e : loop.Edges())
                            if (const Properties &p = PropsOf(e); p && p->edge3d && std::count(made.begin(), made.end(), *p->edge3d))
                                side |= RunsAlong(o.face, e) != o.isReversed ? 1 : 2;
                }
                measured.push_back(Part3d(Shape3dBuilder(*this, "Trim", isOff).Build(), "").TrimPieceOf(rule, side == 1 ? 1 : side == 2 ? -1 : 0));
            }
            for (size_t k : Dropped(measured, rule))
                for (const OrientedFace &o : pieces[k].faces)
                    isDropped[o.face] = true;
        }
        *this = Shape3dBuilder(*this, "Trim", isDropped).Build();
    }

    // the faces of the pieces of each shell that the edges `made` separate, all but the piece nearest the point (the one it
    // lies on where it lies on a face)
    std::vector<bool> Shape3d::DroppedBeside(const std::vector<uint32_t> &made, const Vector3 &point) const {
        std::vector<bool> isDropped(faces.size(), false);
        for (const Shell3d &shell : shells) {
            const std::vector<Shell3d> pieces = Pieces(shell, made);
            std::vector<double> distances;
            for (const Shell3d &piece : pieces) {
                double nearest = std::numeric_limits<double>::infinity();
                for (const OrientedFace &o : piece.faces)
                    nearest = std::min(nearest, faces[o.face].Distance(point));
                distances.push_back(nearest);
            }
            const size_t best = (size_t)(std::min_element(distances.begin(), distances.end()) - distances.begin());
            for (size_t k = 0; pieces.size() > 1 && k < pieces.size(); ++k)
                for (const OrientedFace &o : pieces[k].faces)
                    isDropped[o.face] = k != best;
        }
        return isDropped;
    }

    // a pole line or a cone's tip is an unlinked picture: no 3D edge to compare with
    void Shape3d::CheckPictures(std::vector<std::string> &problems) const {
        static Timer timing("planex brep check pictures");
        Region timed(timing);
        // the tube: OCC's and a file's stored data lies within it, the own fits inside it
        static constexpr double tube = 1e-7;
        // a wrong picture takes the wrong path (another copy across a seam, across the wrong part of the surface) and leaves the curve over most of its
        // length: its ends and seven points between find it. A spline can be wrong on some of its spans only: the middle of each as well, by the
        // length of the chords before it. The curve is asked against the picture the same way: it is another face's picture, and may be the wrong one
        static constexpr int samples = 8;
        struct Point {
            double fraction = 0.0;
            Vertex uv;
        };
        const auto pointsOf = [](const Edge &e, bool isEven) {
            std::vector<Point> out;
            for (int k = 0; isEven && k <= samples; ++k)
                out.push_back({(double)k / samples, ExactPointAtFraction(e, (double)k / samples)});
            if (const Spline *spline = std::get_if<Spline>(&e)) {
                const Curve<double, Vertex> &c = spline->Segment();
                const size_t from = out.size();
                Vertex last = c.At(c.First());
                double u = c.First(), length = 0.0;
                for (const double knot : c.knots) {
                    if (knot <= u || knot > c.Last())
                        continue;
                    const Vertex middle = c.At(0.5 * (u + knot)), next = c.At(knot);
                    length += Norm(middle - last);
                    out.push_back({length, middle});
                    length += Norm(next - middle);
                    last = next;
                    u = knot;
                }
                for (size_t k = from; k < out.size() && length > 0.0; ++k)
                    out[k].fraction /= length;
            }
            return out;
        };
        for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f) {
            std::vector<Edge> pictures = faces[f].Domain().Edges().Edges();
            pictures.insert(pictures.end(), faces[f].Inner().begin(), faces[f].Inner().end());
            for (const Edge &picture : pictures) {
                const Properties &props = PropsOf(picture);
                if (!props || !props->edge3d)
                    continue;
                static const Timer one("planex brep check picture");
                Region timedOne(one);
                // a fitted picture's ends are moved onto its neighbours' by less than the fit and its approximation's tolerance; one moved ten times as far ends on
                // another copy of its vertex
                if (const Spline *s = std::get_if<Spline>(&picture)) {
                    const auto [first, last] = s->ExactEnds();
                    if (const double moved = std::max(Norm(StartOf(picture) - first), Norm(EndOf(picture) - last)); moved > 10.0 * (tube + config::state->spline_tol * Norm(BoxOf(picture).Size()))) {
                        std::ostringstream o;
                        o << "edge " << *props->edge3d << ", face " << f << ": its picture's end lies " << std::setprecision(3) << moved << " off its curve's";
                        problems.push_back(o.str());
                    }
                }
                const auto at = [&](int k) { return ToXYZ(faces[f].Map(), ExactPointAtFraction(picture, (double)k / samples)); };
                const double off = std::visit([&](const auto &c) {
                    double worst = 0.0;
                    // a free curve is no face's picture: no creator to compare with
                    if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>) {
                        std::vector<Vector3> points;
                        for (int k = 0; k <= samples; ++k)
                            points.push_back(at(k));
                        const bool isAlong = Norm(points.front() - c.Start()) <= Norm(points.back() - c.Start());
                        for (int k = 0; k <= samples; ++k) {
                            const double g = isAlong ? (double)k / samples : 1.0 - (double)k / samples;
                            const double near = c.Distance(points[k], std::max(g - 0.5 / samples, 0.0), std::min(g + 0.5 / samples, 1.0));
                            worst = std::max(worst, near <= tube ? near : c.Distance(points[k]));
                        }
                    } else {
                        const Edge course = c.curve;
                        const Vertex a = ExactPointAtFraction(picture, 0.0), m = ExactPointAtFraction(picture, 0.5), b = ExactPointAtFraction(picture, 1.0);
                        const Vertex ca = ExactPointAtFraction(course, 0.0), cb = ExactPointAtFraction(course, 1.0);
                        // the creator's picture is the curve itself
                        if (a == ca && b == cb && m == ExactPointAtFraction(course, 0.5) && ToXYZ(faces[f].Map(), m) == ToXYZ(c.map, m))
                            return 0.0;
                        // near the course's same fraction first (run the way the ends say): a distance found there bounds the
                        // nearest's from above, so one within the tube settles the point; else the whole course is searched
                        const Vector3 first = ToXYZ(c.map, ca);
                        const bool isAlong = Norm(ToXYZ(faces[f].Map(), a) - first) <= Norm(ToXYZ(faces[f].Map(), b) - first);
                        const auto ask = [&](const SurfaceMap &map, const Edge &e, bool isEven, const SurfaceMap &onto, const Edge &other) {
                            for (const Point &x : pointsOf(e, isEven)) {
                                const Vector3 p = ToXYZ(map, x.uv);
                                const double g = isAlong ? x.fraction : 1.0 - x.fraction;
                                const auto from = [&](double t) { return ToXYZ(onto, ExactPointAtFraction(other, t)) - p; };
                                const double lo = std::max(g - 0.5 / samples, 0.0), hi = std::min(g + 0.5 / samples, 1.0);
                                const double t = LeastByParabolas(lo, hi, [&](double x) { const Vector3 d = from(x); return Dot(d, d); });
                                // to sqrt(eps) of the edge, more than the tube on a long one: one step along the chord to a neighbour onto the foot
                                const double step = t + 1e-5 <= hi ? 1e-5 : -1e-5;
                                const Vector3 d = from(t), chord = from(t + step) - d;
                                const double foot = std::clamp(t - step * Dot(d, chord) / std::max(Dot(chord, chord), std::numeric_limits<double>::min()), lo, hi);
                                const double near = std::min(Norm(d), Norm(from(foot)));
                                worst = std::max(worst, near <= tube ? near : OffCourse(onto, other, p));
                            }
                        };
                        ask(faces[f].Map(), picture, true, c.map, course);
                        ask(c.map, course, !std::holds_alternative<Spline>(course), faces[f].Map(), picture);
                    }
                    return worst;
                }, edges[*props->edge3d].curve);
                if (off > tube) {
                    std::ostringstream o;
                    o << "edge " << *props->edge3d << ", face " << f << ": its picture lies " << std::setprecision(3) << off << " off the edge's curve";
                    problems.push_back(o.str());
                }
            }
        }
    }

    // an edge's uses counted per shell: two in each, one face on both sides of an inner edge or two faces; an edge a Glue
    // shares between two solids so used four times
    std::vector<std::string> Shape3d::Check() const {
        static Timer timing("planex brep check");
        Region timed(timing);
        std::vector<std::string> problems;
        const auto names = [](const std::vector<std::pair<uint32_t, bool>> &u) {
            std::string out;
            for (const auto &[f, along] : u)
                out += (out.empty() ? "" : ", ") + std::to_string(f);
            return out;
        };
        for (uint32_t h = 0; h < (uint32_t)shells.size(); ++h) {
            const std::string shell = "shell " + std::to_string(h);
            for (const auto &[e, u] : EdgeUses(shells[h])) {
                const std::string where = shell + ", edge " + std::to_string(e);
                if (u.size() > 2)
                    problems.push_back(where + ": used " + std::to_string(u.size()) + " times, by faces " + names(u));
                else if (u.size() == 2 && u[0].second == u[1].second)
                    problems.push_back(where + ": runs the same way in faces " + names(u));
            }
        }
        for (uint32_t s = 0; s < (uint32_t)solids.size(); ++s) {
            const std::string solid = "solid " + std::to_string(s);
            for (const OrientedShell &l : solids[s].shells)
                for (const auto &[e, u] : EdgeUses(shells[l.shell]))
                    if (u.size() == 1)
                        problems.push_back(solid + ", shell " + std::to_string(l.shell) + ", edge " + std::to_string(e) + ": used 1 time, by face " + names(u));
            // one shell alone is asked for its sign only
            std::vector<double> volumes;
            for (const OrientedShell &l : solids[s].shells) {
                if (solids[s].shells.size() > 1)
                    volumes.push_back(shells[l.shell].SignedVolume(*this));
                if (problems.empty() && !(volumes.empty() ? shells[l.shell].IsFacingOut(*this) : volumes.back() > 0.0))
                    problems.push_back(solid + ", shell " + std::to_string(l.shell) + ": faces into what it encloses");
            }
            const std::optional<uint32_t> outer = solids[s].Outer(*this, volumes);
            if (!outer)
                problems.push_back(solid + ": no shell holds the others");
            else
                for (const OrientedShell &l : solids[s].shells)
                    if (l.isReversed == (l.shell == *outer))
                        problems.push_back(solid + ", shell " + std::to_string(l.shell) + ": linked the wrong way round");
        }
        std::vector<bool> isOnEdge(vertices.size(), false);
        for (const Edge3d &e : edges)
            isOnEdge[e.start] = isOnEdge[e.end] = true;
        for (const Face3d &f : faces)
            for (const uint32_t v : f.InnerVertices())
                isOnEdge[v] = true;
        for (uint32_t v = 0; v < (uint32_t)vertices.size(); ++v)
            if (!isOnEdge[v])
                problems.push_back("vertex " + std::to_string(v) + ": on no edge");
        CheckPictures(problems);
        return problems;
    }

    void Shape3d::RefuseInner(const std::string &call) const {
        for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f)
            if (faces[f].HasInner())
                throw std::invalid_argument(call + ": face " + std::to_string(f) + " holds " + std::to_string(faces[f].Inner().size()) + " edges and " +
                                            std::to_string(faces[f].InnerVertices().size()) + " vertices inside it (a Glue's contacts), which " + call +
                                            " does not take yet");
    }

}
