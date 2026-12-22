// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/joined3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/freecurves.hpp"
#include "planex/brep/freespline3d.hpp"
#include "planex/brep/sharpened.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/config.hpp"
#include "planex/wire/chain.hpp"

namespace planex2d {

    namespace {

        // a free border of a sheet: an edge of one face, its curve in space
        struct Border {
            uint32_t edge, face;
            FreeSpline3d curve;
        };

        // two borders within tol of each other: isBack: the second runs the other way, gap the largest distance found
        struct Seam {
            size_t a, b;
            bool isBack;
            double gap;
        };

        class AcrossGaps {
            private:
                Shape3d s;
                double tol;
                std::string call;
                std::vector<Border> borders;
                std::vector<Seam> seams;
                std::vector<uint32_t> weldedVertex, weldedEdge;

                std::string TextOf(const Border &b) const { return s.FaceText(b.face); }
                const Vector3 &PointOf(uint32_t v) const { return s.Vertices()[v].point; }
                std::vector<Border> BordersOf(const Shape3d &x) const;
                Shape3d SplitWhereOthersEnd(const Shape3d &x) const;
                void FindSeams();
                void Weld();
                void CheckNear(const MovedFaces &m, const std::vector<bool> &isSharp) const;
                void RefuseParallel(const Seam &seam) const;
                MovedFaces FacesAsTheyAre() const;
                BSplineMap RunOn(const BSplineMap &map, const Edge &picture) const;

            public:
                AcrossGaps(const Shape3d &sheets, double tol, const std::string &call) : tol(tol), call(call) {
                    s = SplitWhereOthersEnd(sheets);
                    borders = BordersOf(s);
                    FindSeams();
                    Weld();
                }
                Shape3d Joined() const;
        };

        std::vector<Border> AcrossGaps::BordersOf(const Shape3d &x) const {
            std::vector<Border> out;
            for (uint32_t k = 0; k < (uint32_t)x.Edges().size(); ++k) {
                const Edge3d &e = x.Edges()[k];
                if (e.faces.size() != 1)
                    continue;
                const std::optional<Curve<double, Vector3>> c = SpaceCurve(e, {x.Vertices()[e.start].point, x.Vertices()[e.end].point});
                if (!c)
                    throw std::invalid_argument(call + "(tol=): " + x.EdgeText(k) + " borders a fillet's surface, which is not run on yet; join it without tol=");
                out.push_back({k, e.faces[0], FreeSpline3d{*c}});
            }
            return out;
        }

        // a border another sheet's corner lies beside gets a vertex there: a wall along two floor pieces
        Shape3d AcrossGaps::SplitWhereOthersEnd(const Shape3d &x) const {
            const std::vector<Border> all = BordersOf(x);
            std::vector<Vector3> at;
            for (const Border &b : all) {
                const Edge3d &e = x.Edges()[b.edge];
                for (const Border &o : all) {
                    if (o.face == b.face)
                        continue;
                    for (const uint32_t v : {x.Edges()[o.edge].start, x.Edges()[o.edge].end}) {
                        const Vector3 &p = x.Vertices()[v].point;
                        if (Norm(p - x.Vertices()[e.start].point) <= tol || Norm(p - x.Vertices()[e.end].point) <= tol)
                            continue;
                        const Vector3 foot = b.curve.curve.At(b.curve.NearestParameter(p));
                        if (Norm(foot - p) <= tol && std::none_of(at.begin(), at.end(), [&](const Vector3 &q) { return Norm(q - foot) <= tol; }))
                            at.push_back(foot);
                    }
                }
            }
            if (at.empty())
                return x;
            Shape3dBuilder builder(x, call);
            builder.SplitAt(at);
            return builder.Build();
        }

        void AcrossGaps::FindSeams() {
            std::vector<bool> isTaken(borders.size(), false);
            for (size_t i = 0; i < borders.size(); ++i)
                for (size_t j = i + 1; j < borders.size(); ++j) {
                    if (borders[i].face == borders[j].face)
                        continue;
                    const Edge3d &e = s.Edges()[borders[i].edge], &g = s.Edges()[borders[j].edge];
                    const Vector3 &e0 = PointOf(e.start), &e1 = PointOf(e.end), &g0 = PointOf(g.start), &g1 = PointOf(g.end);
                    const double along = std::max(Norm(e0 - g0), Norm(e1 - g1)), back = std::max(Norm(e0 - g1), Norm(e1 - g0));
                    double gap = std::min(along, back);
                    for (int k = 1; k <= 5 && gap <= tol; ++k) {
                        gap = std::max(gap, borders[j].curve.Distance(borders[i].curve.PointAtFraction(k / 6.0)));
                        gap = std::max(gap, borders[i].curve.Distance(borders[j].curve.PointAtFraction(k / 6.0)));
                    }
                    if (!(gap <= tol))
                        continue;
                    if (isTaken[i] || isTaken[j])
                        throw std::invalid_argument(call + "(tol=): three borders meet within tol= at " + PointText(borders[i].curve.PointAtFraction(0.5)) +
                                                    "; join two of them first, or give a smaller tol=");
                    isTaken[i] = isTaken[j] = true;
                    // a closed border runs the way its quarter point's neighbour does
                    bool isBack = back < along;
                    if (e.start == e.end || g.start == g.end) {
                        const FreeSpline3d &c = borders[j].curve;
                        const Vector3 q = borders[i].curve.PointAtFraction(0.25);
                        isBack = Norm(c.PointAtFraction(0.75) - q) < Norm(c.PointAtFraction(0.25) - q);
                    }
                    seams.push_back({i, j, isBack, gap});
                }
        }

        void AcrossGaps::Weld() {
            weldedVertex.resize(s.Vertices().size());
            weldedEdge.resize(s.Edges().size());
            std::iota(weldedVertex.begin(), weldedVertex.end(), 0u);
            std::iota(weldedEdge.begin(), weldedEdge.end(), 0u);
            const auto rootOf = [&](uint32_t v) {
                while (weldedVertex[v] != v)
                    v = weldedVertex[v];
                return v;
            };
            const auto weld = [&](uint32_t a, uint32_t b) {
                a = rootOf(a);
                b = rootOf(b);
                weldedVertex[std::max(a, b)] = std::min(a, b);
            };
            for (const Seam &x : seams) {
                const Edge3d &e = s.Edges()[borders[x.a].edge], &g = s.Edges()[borders[x.b].edge];
                weld(e.start, x.isBack ? g.end : g.start);
                weld(e.end, x.isBack ? g.start : g.end);
                weldedEdge[borders[x.b].edge] = borders[x.a].edge;
            }
            for (uint32_t v = 0; v < (uint32_t)weldedVertex.size(); ++v)
                weldedVertex[v] = rootOf(v);
        }

        // the faces' surfaces and pictures, linked to the welded edges and vertices
        MovedFaces AcrossGaps::FacesAsTheyAre() const {
            MovedFaces m;
            for (const Vertex3d &v : s.Vertices())
                m.points.push_back(v.point);
            m.owners.assign(s.Vertices().size(), (uint32_t)s.Faces().size());
            std::vector<bool> isTurned(s.Edges().size(), false);
            for (const Seam &x : seams)
                isTurned[borders[x.b].edge] = x.isBack;
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                const Face3d &face = s.Faces()[f];
                m.maps.push_back(face.Map());
                std::vector<Shape3dBuilder::Picture> pictures;
                for (const Edge &e : face.Domain().Edges().Edges()) {
                    const Properties &p = PropsOf(e);
                    if (!p || !p->edge3d)
                        throw std::invalid_argument(call + "(tol=): " + s.FaceText(f) + " has a point its surface closes in (a pole), which is not joined across a gap yet");
                    const uint32_t k = *p->edge3d;
                    const bool isAlong = s.RunsAlong(f, e) != isTurned[k];
                    const std::array<uint32_t, 2> ends{weldedVertex[s.Edges()[k].start], weldedVertex[s.Edges()[k].end]};
                    pictures.push_back({isAlong ? e : ReversedOf(e), weldedEdge[k], ends[isTurned[k] ? 1 : 0], ends[isTurned[k] ? 0 : 1], {}});
                    for (const uint32_t v : {s.Edges()[k].start, s.Edges()[k].end})
                        if (weldedVertex[v] == v)
                            m.owners[v] = std::min(m.owners[v], f);
                }
                m.pictures.push_back(std::move(pictures));
            }
            return m;
        }

        // the surface run on past the border the picture lies along, by four times tol: a crossing more than tol away is refused, the
        // rest is room for the search; as it is where the picture lies inside
        BSplineMap AcrossGaps::RunOn(const BSplineMap &map, const Edge &picture) const {
            const Vertex from = StartOf(picture), to = EndOf(picture);
            const std::array<double, 4> range{map.vScale * map.vKnots[map.vDegree], map.vScale * map.vKnots[map.VCount()], map.uScale * map.uKnots[map.uDegree],
                                              map.uScale * map.uKnots[map.UCount()]};
            const SurfacePartials p = map.Partials((from + to) * 0.5);
            for (size_t side = 0; side < 4; ++side) {
                const bool isAlongU = side < 2;
                const double rounding = ssi::PointRounding(std::abs(range[side]));
                if (!(isAlongU ? map.isVClosed : map.isUClosed) && std::abs((isAlongU ? from.y : from.x) - range[side]) <= rounding &&
                    std::abs((isAlongU ? to.y : to.x) - range[side]) <= rounding)
                    return map.Extended(side, 4.0 * tol / Norm(isAlongU ? p.v : p.u));
            }
            return map;
        }

        void AcrossGaps::RefuseParallel(const Seam &x) const {
            const Vector3 p = borders[x.a].curve.PointAtFraction(0.5), q = borders[x.b].curve.PointAtFraction(0.5);
            const SurfaceMap &a = s.Faces()[borders[x.a].face].Map(), &b = s.Faces()[borders[x.b].face].Map();
            if (Norm(Cross(Normal(a, ToUV(a, p)), Normal(b, ToUV(b, q)))) <= curveAngular)
                throw std::invalid_argument(call + "(tol=): " + TextOf(borders[x.a]) + " and " + TextOf(borders[x.b]) + " run on side by side " + LengthText(x.gap) +
                                            " apart, so their surfaces never cross; px3.Blend closes such a gap");
        }

        // surfaces at a small angle cross far from the gap
        void AcrossGaps::CheckNear(const MovedFaces &m, const std::vector<bool> &isSharp) const {
            for (const Seam &x : seams) {
                const Border &a = borders[x.a], &b = borders[x.b];
                if (!isSharp[a.edge])
                    continue;
                const Shape3dBuilder::Picture &p = *std::find_if(m.pictures[a.face].begin(), m.pictures[a.face].end(), [&](const auto &q) { return q.link == a.edge; });
                double off = 0.0;
                for (int k = 0; k <= 6; ++k) {
                    const Vector3 at = ToXYZ(m.maps[a.face], std::visit([&](const auto &c) { return k == 0 ? c.Start() : k == 6 ? c.End() : c.PointAtFraction(k / 6.0); }, p.edge));
                    // past a border's end the distance to its end counts
                    off = std::max({off, a.curve.Distance(at), b.curve.Distance(at)});
                }
                if (off > tol + ssi::PointRounding(Norm(a.curve.Start()) + Norm(a.curve.End())))
                    throw std::invalid_argument(call + "(tol=): the surfaces of " + TextOf(a) + " and " + TextOf(b) + " cross " + LengthText(off) + " from their borders, farther than tol= = " +
                                                LengthText(tol));
            }
        }

        Shape3d AcrossGaps::Joined() const {
            Topology t = TopologyOf(s);
            std::vector<bool> isSharp(s.Edges().size(), false);
            for (std::array<uint32_t, 2> &e : t.ends)
                e = {weldedVertex[e[0]], weldedVertex[e[1]]};
            MovedFaces m = FacesAsTheyAre();
            // a vertex welded away, where the edges welded away go
            uint32_t gone = 0;
            while (gone + 1 < (uint32_t)weldedVertex.size() && weldedVertex[gone] == gone)
                ++gone;
            for (const Seam &x : seams) {
                const Border &a = borders[x.a], &b = borders[x.b];
                t.faces[a.edge] = {a.face, b.face};
                t.faces[b.edge] = {};
                t.ends[b.edge] = {gone, gone};
                if (x.gap <= ssi::PointRounding(Norm(a.curve.Start()) + Norm(a.curve.End())))
                    continue;
                RefuseParallel(x);
                isSharp[a.edge] = true;
                for (const Border &x : {a, b})
                    if (const BSplineMap *map = std::get_if<BSplineMap>(&m.maps[x.face]))
                        m.maps[x.face] = RunOn(*map, std::find_if(m.pictures[x.face].begin(), m.pictures[x.face].end(), [&](const auto &q) { return q.link == a.edge; })->edge);
                    else if (ssi::IsParametric(m.maps[x.face]))
                        throw std::invalid_argument(call + "(tol=): " + TextOf(x) + " is an offset or a thickened sheet's side, which is not run on across a gap yet; build it up to the "
                                                    "other face");
            }
            Sharpened(t, isSharp, m, CornerEnds{}, call + "(tol=)");
            CheckNear(m, isSharp);
            Shape3dBuilder builder(call);
            for (uint32_t v = 0; v < (uint32_t)m.points.size(); ++v)
                builder.AddVertex(m.points[v], s.Vertices()[v].props);
            for (uint32_t k = 0; k < (uint32_t)t.ends.size(); ++k) {
                const std::vector<uint32_t> &on = t.faces[k];
                const auto flat = std::find_if(on.begin(), on.end(), [&](uint32_t f) { return std::holds_alternative<PlaneMap>(m.maps[f]); });
                builder.AddEdge(t.ends[k][0], t.ends[k][1], on.empty() ? 0 : flat != on.end() ? *flat : on.front(), s.Edges()[k].props);
            }
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                builder.AddFace(m.maps[f], std::move(m.pictures[f]), s.Faces()[f].Domain().Props());
            for (const Shell3d &shell : s.Shells())
                builder.AddShell(shell);
            for (const Seam &x : seams)
                builder.TakeOut(borders[x.b].edge);
            builder.JoinShells();
            Shape3d out = builder.Build();
            out.OrientSheets();
            return out;
        }

    }

    Shape3d JoinedAcross(const Shape3d &sheets, double tol, const std::string &call) { return AcrossGaps(sheets, tol, call).Joined(); }

}
