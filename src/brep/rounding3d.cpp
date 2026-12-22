// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/rounding3d.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <variant>

#include "planex/brep/facecurvature.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/sharpened.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/config.hpp"
#include "planex/wire/chain.hpp"

namespace planex2d {

    namespace {

        std::optional<double> BallRadius(const SurfaceMap &map) {
            if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
                return m->radius;
            if (const TorusMap *m = std::get_if<TorusMap>(&map))
                return m->minorRadius;
            if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map))
                return std::abs(m->surface->Ball().Radius());
            return std::nullopt;
        }

        std::vector<uint32_t> EdgesOf(const Shape3d &s, uint32_t face) {
            std::vector<uint32_t> out;
            for (uint32_t e : s.Faces()[face].Edges3d())
                if (std::find(out.begin(), out.end(), e) == out.end())
                    out.push_back(e);
            return out;
        }

        uint32_t OtherFace(const Edge3d &e, uint32_t face) { return e.faces[0] == face ? e.faces[1] : e.faces[0]; }

        // the edge runs along the ball's way, not across it
        bool RunsWithBall(const Shape3d &s, uint32_t face, const Edge3d &e) {
            const SurfaceMap &map = s.Faces()[face].Map();
            const Vector3 p = e.PointAtFraction(0.5);
            const FaceCurvature k = FaceCurvature::At(map, p, Normal(map, ToUV(map, p)));
            return std::abs(Dot(Normalized(e.TangentAtFraction(0.5)), std::abs(k.k1) > std::abs(k.k2) ? k.d1 : k.d2)) < std::sqrt(0.5);
        }

        class WithoutRoundings {
            private:
                const Shape3d &s;
                const std::vector<Rounding3d> &roundings;
                std::string call;
                std::vector<bool> isGoneFace, isGoneEdge, isTurned;
                std::vector<uint32_t> weldedVertex, weldedEdge;

                std::string TextOf(const Rounding3d &r) const { return s.FaceText(r.face); }
                bool HasMoreEdges(uint32_t v, const Rounding3d &r) const;
                void Weld(const Rounding3d &r);
                MovedFaces FacesAsTheyAre() const;

            public:
                WithoutRoundings(const Shape3d &s, const std::vector<Rounding3d> &roundings, const std::string &call);
                Unrounded3d Made() const;
        };

        WithoutRoundings::WithoutRoundings(const Shape3d &s, const std::vector<Rounding3d> &roundings, const std::string &call)
            : s(s), roundings(roundings), call(call), isGoneFace(s.Faces().size(), false), isGoneEdge(s.Edges().size(), false), isTurned(s.Edges().size(), false),
              weldedVertex(s.Vertices().size()), weldedEdge(s.Edges().size()) {
            s.RefuseInner(call);
            std::iota(weldedVertex.begin(), weldedVertex.end(), 0u);
            std::iota(weldedEdge.begin(), weldedEdge.end(), 0u);
            for (const Rounding3d &r : roundings)
                isGoneFace[r.face] = true;
            for (const Rounding3d &r : roundings) {
                if (isGoneFace[r.sides[0]] || isGoneFace[r.sides[1]])
                    throw std::invalid_argument(call + ": " + TextOf(r) + " rounds an edge of another rounding: not built yet");
                Weld(r);
            }
            for (uint32_t v = 0; v < (uint32_t)weldedVertex.size(); ++v)
                while (weldedVertex[v] != weldedVertex[weldedVertex[v]])
                    weldedVertex[v] = weldedVertex[weldedVertex[v]];
        }

        // an edge at v beside the rounding's own
        bool WithoutRoundings::HasMoreEdges(uint32_t v, const Rounding3d &r) const {
            for (const Edge3d &e : s.Edges())
                if ((e.start == v || e.end == v) && std::find(e.faces.begin(), e.faces.end(), r.face) == e.faces.end())
                    return true;
            return false;
        }

        // the two contacts become the first, their ends one vertex each
        void WithoutRoundings::Weld(const Rounding3d &r) {
            const Edge3d &a = s.Edges()[r.contacts[0]], &b = s.Edges()[r.contacts[1]];
            const auto weld = [&](uint32_t v, uint32_t w) {
                while (weldedVertex[v] != v)
                    v = weldedVertex[v];
                while (weldedVertex[w] != w)
                    w = weldedVertex[w];
                weldedVertex[std::max(v, w)] = std::min(v, w);
            };
            for (uint32_t e : EdgesOf(s, r.face))
                isGoneEdge[e] = e != r.contacts[0];
            weldedEdge[r.contacts[1]] = r.contacts[0];
            if (r.ends.empty()) {
                if (HasMoreEdges(a.start, r) && HasMoreEdges(b.start, r))
                    throw std::invalid_argument(call + ": the two faces beside " + TextOf(r) + " both have an edge ending at it: not built yet");
                isTurned[r.contacts[1]] = Dot(a.TangentAtFraction(0.25), b.TangentAtFraction(b.NearestFraction(a.PointAtFraction(0.25)))) < 0.0;
                weld(a.start, b.start);
                return;
            }
            const auto across = [&](uint32_t v) {
                for (uint32_t k : r.ends) {
                    const Edge3d &e = s.Edges()[k];
                    if (e.start == v || e.end == v)
                        return e.start == v ? e.end : e.start;
                }
                throw std::logic_error(call + ": the contact line of " + TextOf(r) + " ends at none of its end edges");
            };
            isTurned[r.contacts[1]] = across(a.start) == b.end;
            weld(a.start, across(a.start));
            weld(a.end, across(a.end));
        }

        MovedFaces WithoutRoundings::FacesAsTheyAre() const {
            MovedFaces m;
            for (const Vertex3d &v : s.Vertices())
                m.points.push_back(v.point);
            m.owners.assign(s.Vertices().size(), (uint32_t)s.Faces().size());
            const auto nearest = [&](const Vector3 &p) {
                return weldedVertex[std::min_element(s.Vertices().begin(), s.Vertices().end(), [&](const Vertex3d &v, const Vertex3d &w) { return Norm(v.point - p) < Norm(w.point - p); }) -
                                    s.Vertices().begin()];
            };
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                const Face3d &face = s.Faces()[f];
                m.maps.push_back(face.Map());
                m.pictures.emplace_back();
                if (isGoneFace[f])
                    continue;
                for (const Edge &e : face.Domain().Edges().Edges()) {
                    const Properties &p = PropsOf(e);
                    if (!p || !p->edge3d) {
                        m.pictures.back().push_back({e, std::nullopt, nearest(face.PointAt(StartOf(e))), nearest(face.PointAt(EndOf(e))), {}});
                        continue;
                    }
                    const uint32_t k = *p->edge3d;
                    if (isGoneEdge[k] && weldedEdge[k] == k)
                        continue;
                    const bool isAlong = s.RunsAlong(f, e) != isTurned[k];
                    const std::array<uint32_t, 2> ends{weldedVertex[s.Edges()[k].start], weldedVertex[s.Edges()[k].end]};
                    m.pictures.back().push_back({isAlong ? e : ReversedOf(e), weldedEdge[k], ends[isTurned[k] ? 1 : 0], ends[isTurned[k] ? 0 : 1], {}});
                    for (const uint32_t v : {s.Edges()[k].start, s.Edges()[k].end})
                        if (weldedVertex[v] == v)
                            m.owners[v] = std::min(m.owners[v], f);
                }
            }
            return m;
        }

        Unrounded3d WithoutRoundings::Made() const {
            Topology t = TopologyOf(s);
            std::vector<bool> isSharp(s.Edges().size(), false);
            for (std::array<uint32_t, 2> &e : t.ends)
                e = {weldedVertex[e[0]], weldedVertex[e[1]]};
            MovedFaces m = FacesAsTheyAre();
            uint32_t gone = 0;
            while (gone + 1 < (uint32_t)weldedVertex.size() && weldedVertex[gone] == gone)
                ++gone;
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k)
                if (isGoneEdge[k]) {
                    t.faces[k] = {};
                    t.ends[k] = {gone, gone};
                }
            for (const Rounding3d &r : roundings) {
                for (uint32_t f : r.sides)
                    if (ssi::IsParametric(m.maps[f]))
                        throw std::invalid_argument(call + ": " + s.FaceText(f) + " beside " + TextOf(r) + " is a free-form face, which is not run on yet");
                t.faces[r.contacts[0]] = {r.sides[0], r.sides[1]};
                isSharp[r.contacts[0]] = true;
            }
            // a curve that cannot simply end elsewhere is cut anew
            for (const std::vector<Shape3dBuilder::Picture> &pictures : m.pictures)
                for (const Shape3dBuilder::Picture &p : pictures)
                    if (p.link && !std::holds_alternative<Line>(p.edge) && !std::holds_alternative<Arc>(p.edge) && !std::holds_alternative<Circle>(p.edge) &&
                        std::any_of(roundings.begin(), roundings.end(), [&](const Rounding3d &r) {
                            const std::array<uint32_t, 2> &ends = t.ends[r.contacts[0]];
                            return p.from == ends[0] || p.from == ends[1] || p.to == ends[0] || p.to == ends[1];
                        }))
                        isSharp[*p.link] = true;
            Sharpened(t, isSharp, m, CornerEnds{}, call);

            Unrounded3d out;
            out.faces.resize(s.Faces().size());
            for (uint32_t f = 0, n = 0; f < (uint32_t)s.Faces().size(); ++f)
                if (!isGoneFace[f])
                    out.faces[f] = n++;
            std::vector<Vector3> middles;
            for (const Rounding3d &r : roundings)
                for (const Shape3dBuilder::Picture &p : m.pictures[r.sides[0]])
                    if (p.link == r.contacts[0])
                        middles.push_back(ToXYZ(m.maps[r.sides[0]], std::visit([](const auto &e) { return e.PointAtFraction(0.5); }, p.edge)));
            Shape3dBuilder builder(call);
            for (uint32_t v = 0; v < (uint32_t)m.points.size(); ++v)
                builder.AddVertex(m.points[v], s.Vertices()[v].props, s.Vertices()[v].tolerance);
            for (uint32_t k = 0; k < (uint32_t)t.ends.size(); ++k) {
                const std::vector<uint32_t> &on = t.faces[k];
                const auto creator = std::min_element(on.begin(), on.end(), [&](uint32_t f, uint32_t g) { return std::pair{CreatorRank(m.maps[f]), f} < std::pair{CreatorRank(m.maps[g]), g}; });
                builder.AddEdge(t.ends[k][0], t.ends[k][1], on.empty() ? 0 : *out.faces[*creator], isSharp[k] ? nullptr : s.Edges()[k].props, isSharp[k] ? 0.0 : s.Edges()[k].tolerance);
            }
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                if (out.faces[f])
                    builder.AddFace(m.maps[f], std::move(m.pictures[f]), s.Faces()[f].Domain().Props(), {}, s.Faces()[f].Tolerance());
            for (const Shell3d &shell : s.Shells()) {
                Shell3d kept;
                for (const OrientedFace &o : shell.faces)
                    if (out.faces[o.face])
                        kept.faces.push_back({*out.faces[o.face], o.isReversed});
                builder.AddShell(std::move(kept));
            }
            for (const Solid3d &solid : s.Solids())
                builder.AddSolid(solid);
            for (uint32_t k = 0; k < (uint32_t)isGoneEdge.size(); ++k)
                if (isGoneEdge[k])
                    builder.TakeOut(k);
            out.shape = builder.Build();
            if (const std::vector<std::string> problems = out.shape.Check(); !problems.empty())
                throw std::invalid_argument(call + ": the part without its roundings is not whole: " + problems.front());
            for (size_t n = 0; n < roundings.size(); ++n) {
                const uint32_t a = *out.faces[roundings[n].sides[0]], b = *out.faces[roundings[n].sides[1]];
                std::optional<uint32_t> best;
                const auto off = [&](uint32_t k) { return Norm(out.shape.Edges()[k].PointAtFraction(0.5) - middles[n]); };
                for (uint32_t k = 0; k < (uint32_t)out.shape.Edges().size(); ++k) {
                    const std::vector<uint32_t> &on = out.shape.Edges()[k].faces;
                    if (on.size() == 2 && ((on[0] == a && on[1] == b) || (on[0] == b && on[1] == a)) && (!best || off(k) < off(*best)))
                        best = k;
                }
                if (!best)
                    throw std::invalid_argument(call + ": the faces beside " + TextOf(roundings[n]) + " meet in no edge");
                out.edges.push_back(*best);
            }
            return out;
        }

    }

    std::optional<Rounding3d> RoundingOf(const Part3d &part, uint32_t face, std::string &why) {
        const Shape3d &s = part.Shape();
        const auto none = [&](std::string text) {
            why = std::move(text);
            return std::nullopt;
        };
        const std::optional<double> radius = BallRadius(s.Faces()[face].Map());
        if (!radius)
            return none("its surface is no ball's way: a cylinder, a torus or a rolling ball's");
        Rounding3d r{face, {}, {}, {}, *radius};
        std::vector<uint32_t> smooth;
        for (uint32_t k : EdgesOf(s, face)) {
            const Edge3d &e = s.Edges()[k];
            if (e.faces.size() == 1)
                continue;
            if (e.faces.size() != 2)
                return none("more than two faces meet in its edge " + s.EdgeText(k));
            if (part.Continues(Kind3d::Face, k, face, OtherFace(e, face), Continuity::Tangent))
                smooth.push_back(k);
            else
                r.ends.push_back(k);
        }
        std::vector<uint32_t> beside;
        for (uint32_t k : smooth)
            if (const uint32_t f = OtherFace(s.Edges()[k], face); std::find(beside.begin(), beside.end(), f) == beside.end())
                beside.push_back(f);
        if (beside.size() != 2)
            return none("it runs on smoothly into " + std::to_string(beside.size()) + " faces, a rounding of one edge into 2");
        if (smooth.size() != 2)
            return none("its lines of contact are more than one edge each: not built yet");
        r.contacts = {smooth[0], smooth[1]};
        r.sides = {OtherFace(s.Edges()[smooth[0]], face), OtherFace(s.Edges()[smooth[1]], face)};
        const Edge3d &a = s.Edges()[smooth[0]], &b = s.Edges()[smooth[1]];
        if (!RunsWithBall(s, face, a) || !RunsWithBall(s, face, b))
            return none("it runs on into its neighbours along the ball's way, not across it");
        for (size_t k = 0; k < 2; ++k)
            if (const std::optional<double> beside = BallRadius(s.Faces()[r.sides[k]].Map()); beside && *beside <= *radius && RunsWithBall(s, r.sides[k], s.Edges()[r.contacts[k]]))
                return none("it runs on into another round face beside it, as two halves of a full round do");
        if ((a.start == a.end) != (b.start == b.end) || r.ends.size() != (a.start == a.end ? 0u : 2u))
            return none("its ends are more than one edge each");
        const Vector3 p = a.PointAtFraction(0.5), q = b.PointAtFraction(0.5);
        const SurfaceMap &onA = s.Faces()[r.sides[0]].Map(), &onB = s.Faces()[r.sides[1]].Map();
        if (Norm(Cross(Normal(onA, ToUV(onA, p)), Normal(onB, ToUV(onB, q)))) <= curveAngular)
            return none("its two neighbours are parallel there and never meet");
        return r;
    }

    Vector3 BallCentreNear(const SurfaceMap &map, const Vector3 &p) {
        if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
            return m->frame.Origin() + m->frame.Normal() * m->frame.Height(p);
        if (const TorusMap *m = std::get_if<TorusMap>(&map)) {
            const Vector3 out = p - m->frame.Origin() - m->frame.Normal() * m->frame.Height(p);
            return m->frame.Origin() + Normalized(out) * m->majorRadius;
        }
        if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map))
            return m->surface->CentreAt(m->surface->UVOf(p).x);
        throw std::invalid_argument("the ball's centre: the surface is no ball's way");
    }

    Unrounded3d Unrounded(const Shape3d &s, const std::vector<Rounding3d> &roundings, const std::string &call) { return WithoutRoundings(s, roundings, call).Made(); }

}
