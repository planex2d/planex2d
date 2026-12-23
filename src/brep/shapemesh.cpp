// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/shapemesh.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <optional>
#include <queue>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/brep/edge3d.hpp"
#include "planex/brep/facechart.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/surfacebends.hpp"
#include "planex/core/config.hpp"
#include "planex/core/grid.hpp"
#include "planex/core/parallel.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/triangulation.hpp"

namespace planex2d {

    namespace {

        double Extent(const BBox3 &b) { return std::max({b.hi.x - b.lo.x, b.hi.y - b.lo.y, b.hi.z - b.lo.z}); }

        using EdgeRun = ShapeMesh::EdgeRun;

        // a 3D edge divided until each segment is within the tolerance and the angle
        class EdgeDivision {
            private:
                const Edge3d &edge;
                double tolerance, angle;
                std::optional<SurfaceBends> bends;
                std::vector<double> at{0.0};

                // a spline's piece lies in the hull of its poles
                template <class P>
                static double PolesOff(const Curve<double, P> &c, double from, double to) {
                    const double span = c.Last() - c.First();
                    const Curve<double, P> piece = c.Segment(c.First() + from * span, c.First() + to * span);
                    const P a = piece.poles.front(), chord = piece.poles.back() - a;
                    const double length = Dot(chord, chord);
                    double off = 0.0;
                    for (const P &p : piece.poles)
                        off = std::max(off, Norm(p - a - chord * (length > 0.0 ? std::clamp(Dot(p - a, chord) / length, 0.0, 1.0) : 0.0)));
                    return off;
                }
                // the curve's piece from its chord in its own (u, v), its height there
                static double PictureOff(const Edge &e, double from, double to) {
                    if (const Spline *s = std::get_if<Spline>(&e))
                        return PolesOff(s->Segment(), from, to);
                    const auto height = [&](double radius, double sweep) { return 2.0 * radius * std::pow(std::sin(0.25 * std::min(sweep * (to - from), 2.0 * std::numbers::pi)), 2); };
                    if (const Arc *a = std::get_if<Arc>(&e))
                        return height(a->Radius(), a->Sweep());
                    if (const Circle *c = std::get_if<Circle>(&e))
                        return height(c->Radius(), 2.0 * std::numbers::pi);
                    return 0.0;
                }
                // on a surface: the chord in (u, v) bends with the surface by (|S_uu| du^2 + 2 |S_uv| du dv + |S_vv| dv^2) / 8, and the curve
                // lies off that chord by its height there times |S_u| + |S_v|
                double Off(double from, double to) const {
                    return std::visit([&](const auto &c) {
                        if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                            return PolesOff(c.curve, from, to);
                        else {
                            const Edge e = c.curve;
                            const double height = PictureOff(e, from, to);
                            if (std::holds_alternative<PlaneMap>(c.map))
                                return height;
                            const Vertex a = ExactPointAtFraction(e, from), b = ExactPointAtFraction(e, to);
                            if (bends->IsProven()) {
                                BBox box;
                                for (const double side : {-1.0, 1.0})
                                    for (const Vertex &p : {a, b})
                                        box.Grow(p + Vertex{height, height} * side);
                                const SurfaceBends::Bend bend = bends->Over(box);
                                if (const double off = bend.Of(std::abs(b.x - a.x), std::abs(b.y - a.y)) / 8.0 + height * (bend.u + bend.v); std::isfinite(off))
                                    return off;
                            }
                            return Measured(from, to);
                        }
                    }, edge.curve);
                }
                double Measured(double from, double to) const {
                    const Vector3 a = edge.PointAtFraction(from), chord = edge.PointAtFraction(to) - a;
                    const double length = Dot(chord, chord);
                    double off = 0.0;
                    for (const double t : {0.25, 0.5, 0.75}) {
                        const Vector3 p = edge.PointAtFraction(from + (to - from) * t) - a;
                        off = std::max(off, Norm(p - chord * (length > 0.0 ? std::clamp(Dot(p, chord) / length, 0.0, 1.0) : 0.0)));
                    }
                    return off;
                }
                bool IsFine(double from, double to) const {
                    const Vector3 a = Normalized(edge.TangentAtFraction(from)), m = Normalized(edge.TangentAtFraction(0.5 * (from + to))), b = Normalized(edge.TangentAtFraction(to));
                    const double least = std::cos(0.5 * angle);
                    return !(Dot(a, m) < least || Dot(m, b) < least) && Off(from, to) <= tolerance;
                }
                void Halve(double from, double to, int depth) {
                    // 2^20 segments: far below any view's tolerance
                    if (depth < 20 && !IsFine(from, to)) {
                        Halve(from, 0.5 * (from + to), depth + 1);
                        Halve(0.5 * (from + to), to, depth + 1);
                    } else
                        at.push_back(to);
                }

            public:
                EdgeDivision(const Edge3d &e, const MeshFineness &fineness)
                    : edge(e), tolerance(fineness.tolerance * (fineness.isRelative ? Extent(e.TightBox()) : 1.0)), angle(Radians(fineness.angle)) {
                    // a closed edge encloses something with three segments or more
                    const size_t least = e.start == e.end ? 3 : 1;
                    if (e.IsLine())
                        at.push_back(1.0);
                    else if (const std::optional<Round3d> r = e.Round()) {
                        const double turn = FaceChart::TurnOf(r->radius, tolerance, angle);
                        // the full steps' rounding is no reason for one more
                        const size_t n = std::max(least, (size_t)std::ceil(r->sweep / turn * (1.0 - 1e-12)));
                        for (size_t k = 1; k <= n; ++k)
                            at.push_back((double)k / (double)n);
                    } else {
                        std::visit([&](const auto &c) {
                            if constexpr (!std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                                bends.emplace(c.map, c.curve.Box());
                        }, e.curve);
                        for (size_t k = 0; k < least; ++k)
                            Halve((double)k / (double)least, (double)(k + 1) / (double)least, 0);
                    }
                }
                const std::vector<double> &At() const { return at; }
        };

        // the fraction along the picture whose point lies nearest p, by Newton from t; where that does not come to a point on the edge, by search
        double FootNear(const SurfaceMap &map, const Edge &picture, double t, const Vector3 &p) {
            const auto at = [&](double x) { return ToXYZ(map, ExactPointAtFraction(picture, x)); };
            for (int k = 0; k < 8; ++k) {
                const double lo = std::max(t - 1e-5, 0.0), hi = std::min(t + 1e-5, 1.0);
                const Vector3 d = (at(hi) - at(lo)) * (1.0 / (hi - lo)), off = p - at(t);
                const double step = Dot(off, d) / Dot(d, d);
                if (std::abs(step) <= 1e-12 && Norm(off) <= 2.0 * ssi::fitTolerance)
                    return t;
                if (!std::isfinite(step))
                    break;
                t = std::clamp(t + step, 0.0, 1.0);
            }
            return CourseFoot(map, picture, p);
        }

        // a piece of a face's outline or an edge inside it as points: the mesh's, in the face's (u, v) and in its chart; edge: none along a pole
        struct OutlineRun {
            std::vector<uint32_t> points;
            std::vector<Vertex> uv, chart;
            std::optional<uint32_t> edge;
            bool isAlong = true, isOutline = true;
        };

        // a segment of a 3D edge to divide into parts; edge none: along a pole
        struct Coarse {
            std::optional<uint32_t> edge;
            uint32_t place = 0, parts = 2;
        };

        // a triangle's corner: below the mesh's points one of them, from there on the face's own inner points
        struct FaceTriangles {
            std::vector<Vector3> inner;
            std::vector<ShapeMesh::Triangle> triangles;
            bool isLeftOut = false;
            // the largest excess of a triangle that could not be split further, 1 where none is over its bound
            double worst = 1.0;
        };

        class FaceMesh {
            private:
                const Shape3d &shape;
                const uint32_t f;
                const Face3d &face;
                const std::vector<EdgeRun> &edges;
                const std::vector<Vector3> &points;
                FaceChart chart;
                std::vector<OutlineRun> runs;

                static double ToleranceOf(const Face3d &face, const MeshFineness &m) { return m.tolerance * (m.isRelative ? Extent(face.TightBox()) : 1.0); }
                using Ends = std::array<Vertex, 2>;
                std::vector<Ends> LoopEnds() const;
                OutlineRun RunOf(const Edge &picture, const Ends &ends, uint32_t edge, bool isOutline) const;
                void AddPoleLines(std::vector<Ends> open);
                void AddTip();

            public:
                FaceMesh(const Shape3d &shape, uint32_t f, const std::vector<EdgeRun> &edges, const std::vector<Vector3> &points, const MeshFineness &fineness)
                    : shape(shape), f(f), face(shape.Faces()[f]), edges(edges), points(points), chart(face, ToleranceOf(face, fineness), Radians(fineness.angle)) {}
                // from the edges' points as they are now
                void TakeOutline();

                // per crossing of two segments the longer one
                std::vector<Coarse> Crossings() const;
                // the segments no triangle on which can be within the face's tolerance
                std::vector<Coarse> TooLong() const;
                FaceTriangles Triangles(bool isReversed) const;
        };

        void FaceMesh::TakeOutline() {
            runs.clear();
            const std::vector<Edge> &pictures = face.Domain().Edges().Edges();
            const std::vector<Ends> ends = LoopEnds();
            std::vector<Ends> unlinked;
            for (size_t k = 0; k < pictures.size(); ++k)
                if (const Properties &q = PropsOf(pictures[k]); q && q->edge3d)
                    runs.push_back(RunOf(pictures[k], ends[k], *q->edge3d, true));
                else
                    unlinked.push_back(ends[k]);
            for (const Edge &e : face.Inner())
                runs.push_back(RunOf(e, {StartOf(e), EndOf(e)}, *PropsOf(e)->edge3d, false));
            if (chart.IsPolar())
                AddTip();
            else
                AddPoleLines(unlinked);
        }

        // per picture its start and end: two that follow each other in a loop meet in one corner, whose (u, v) each may hold with its own rounding
        std::vector<FaceMesh::Ends> FaceMesh::LoopEnds() const {
            const Wire &outline = face.Domain().Edges();
            std::vector<Ends> out;
            for (const Edge &e : outline.Edges())
                out.push_back({StartOf(e), EndOf(e)});
            for (const Loop &loop : outline.Loops())
                for (size_t k = 0; k < loop.edges.size(); ++k) {
                    const auto [i, isForward] = loop.edges[k];
                    const auto [j, isNextForward] = loop.edges[(k + 1) % loop.edges.size()];
                    if (loop.closed || k + 1 < loop.edges.size())
                        out[j][isNextForward ? 0 : 1] = out[i][isForward ? 1 : 0];
                }
            return out;
        }

        // the points of the 3D edge in the face's (u, v): on the face that drew the curve the picture's own, on another plane, cylinder, cone,
        // sphere or torus in closed form, else the picture's nearest. The ends are the loop's corners
        OutlineRun FaceMesh::RunOf(const Edge &picture, const Ends &ends, uint32_t edge, bool isOutline) const {
            const Edge3d &e = shape.Edges()[edge];
            const EdgeRun &run = edges[edge];
            OutlineRun out;
            out.edge = edge;
            out.isOutline = isOutline;
            out.isAlong = shape.RunsAlong(f, picture);
            const SurfaceMap &map = face.Map();
            static constexpr std::array<double, 4> places{0.0, 0.25, 0.5, 1.0};
            const bool isOwn = std::visit([&](const auto &c) {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                    return false;
                else
                    return std::ranges::all_of(places, [&](double t) {
                        const Vertex q = ExactPointAtFraction(picture, t);
                        return q == ExactPointAtFraction(Edge(c.curve), t) && ToXYZ(map, q) == ToXYZ(c.map, q);
                    });
            }, e.curve);
            const bool isPlain = CreatorRank(map) <= 4;
            const size_t n = run.at.size();
            for (size_t k = 0; k < n; ++k) {
                const size_t i = out.isAlong ? k : n - 1 - k;
                const double t = out.isAlong ? run.at[i] : 1.0 - run.at[i];
                out.points.push_back(run.points[i]);
                Vertex uv = k == 0 ? ends[0] : k + 1 == n ? ends[1] : ExactPointAtFraction(picture, t);
                if (k > 0 && k + 1 < n && !isOwn)
                    uv = isPlain ? NearestCopy(map, points[run.points[i]], uv) : ExactPointAtFraction(picture, FootNear(map, picture, t, points[run.points[i]]));
                out.uv.push_back(uv);
                out.chart.push_back(chart.ToChart(uv));
            }
            return out;
        }

        // a line of the outline that is one point in space (a sphere's pole): its points are all that vertex, divided as the chart's step asks
        void FaceMesh::AddPoleLines(std::vector<Ends> open) {
            const auto vertexAt = [&](const Vertex &uv) -> std::optional<uint32_t> {
                for (const OutlineRun &r : runs)
                    if (r.uv.front() == uv || r.uv.back() == uv)
                        return r.uv.front() == uv ? r.points.front() : r.points.back();
                return std::nullopt;
            };
            for (size_t left = open.size() + 1; !open.empty() && open.size() < left;) {
                left = open.size();
                std::erase_if(open, [&](const Ends &e) {
                    const Vertex a = e[0], b = e[1], d = chart.ToChart(b) - chart.ToChart(a);
                    std::optional<uint32_t> p = vertexAt(a);
                    if (!p)
                        p = vertexAt(b);
                    if (!p)
                        return false;
                    OutlineRun line;
                    const size_t n = std::max<size_t>(1, (size_t)std::ceil(Norm(d)));
                    for (size_t j = 0; j <= n; ++j) {
                        line.points.push_back(*p);
                        line.uv.push_back(j == 0 ? a : j == n ? b : a + (b - a) * ((double)j / (double)n));
                        line.chart.push_back(chart.ToChart(line.uv.back()));
                    }
                    runs.push_back(std::move(line));
                    return true;
                });
            }
        }

        // a cone's tip is one point of its (u, v) and a side of the chart: each ruling that ends there keeps its own angle, and the side is
        // closed between two rulings in turn
        void FaceMesh::AddTip() {
            const BBox box = face.Domain().Box();
            const double tol = Tol(std::max({std::abs(box.x0), std::abs(box.x1), std::abs(box.y0), std::abs(box.y1)}));
            std::vector<std::pair<Vertex, uint32_t>> ends;
            for (OutlineRun &r : runs)
                for (const bool isStart : {true, false})
                    if (Norm(isStart ? r.uv.front() : r.uv.back()) <= tol) {
                        (isStart ? r.uv.front() : r.uv.back()) = Vertex{};
                        Vertex &tip = isStart ? r.chart.front() : r.chart.back();
                        tip = {0.0, (isStart ? r.chart[1] : r.chart[r.chart.size() - 2]).y};
                        ends.emplace_back(tip, isStart ? r.points.front() : r.points.back());
                    }
            std::sort(ends.begin(), ends.end(), [](const auto &a, const auto &b) { return a.first.y < b.first.y; });
            for (size_t k = 0; k + 1 < ends.size(); k += 2) {
                OutlineRun side;
                const double from = ends[k].first.y, to = ends[k + 1].first.y;
                const size_t n = std::max<size_t>(1, (size_t)std::ceil(to - from));
                for (size_t j = 0; j <= n; ++j) {
                    side.points.push_back(ends[k].second);
                    side.uv.push_back(Vertex{});
                    side.chart.push_back(j == 0 ? ends[k].first : j == n ? ends[k + 1].first : Vertex{0.0, from + (to - from) * (double)j / (double)n});
                }
                runs.push_back(std::move(side));
            }
        }

        std::vector<Coarse> FaceMesh::TooLong() const {
            std::vector<Coarse> out;
            for (const OutlineRun &r : runs)
                for (size_t k = 0; r.edge && k + 1 < r.uv.size(); ++k)
                    // the bound falls with the segment's square; a step taken at the bound is over it by its rounding only
                    if (const double excess = chart.SegmentExcess(r.uv[k], r.uv[k + 1], points[r.points[k]], points[r.points[k + 1]]); excess > 1.0 + 1e-9)
                        out.push_back({r.edge, (uint32_t)(r.isAlong ? k : r.uv.size() - 2 - k), (uint32_t)std::ceil(std::min(std::sqrt(excess), 64.0))});
            return out;
        }

        std::vector<Coarse> FaceMesh::Crossings() const {
            struct Segment {
                Vertex a, b;
                std::optional<uint32_t> edge;
                uint32_t place = 0;
            };
            std::vector<Segment> segments;
            std::vector<BBox> boxes;
            for (const OutlineRun &r : runs)
                for (size_t k = 0; k + 1 < r.chart.size(); ++k) {
                    segments.push_back({r.chart[k], r.chart[k + 1], r.edge, (uint32_t)(r.isAlong ? k : r.chart.size() - 2 - k)});
                    BBox &box = boxes.emplace_back();
                    box.Grow(r.chart[k]);
                    box.Grow(r.chart[k + 1]);
                }
            std::vector<Coarse> out;
            if (segments.size() < 4)
                return out;
            Grid grid = Grid::OfBoxes(boxes);
            for (size_t k = 0; k < boxes.size(); ++k)
                grid.Insert(k, boxes[k]);
            const auto isBetween = [](const Segment &s, const Vertex &p) { return Dot(p - s.a, s.b - s.a) > 0.0 && Dot(p - s.b, s.a - s.b) > 0.0; };
            std::vector<uint32_t> near;
            for (size_t i = 0; i < segments.size(); ++i) {
                near.clear();
                grid.InBox(boxes[i], near);
                for (const uint32_t j : near) {
                    const Segment &s = segments[i], &t = segments[j];
                    if (j <= i || !boxes[i].Overlaps(boxes[j], 0.0))
                        continue;
                    const int ta = SideOfLine(s.a, s.b, t.a), tb = SideOfLine(s.a, s.b, t.b), sa = SideOfLine(t.a, t.b, s.a), sb = SideOfLine(t.a, t.b, s.b);
                    const bool isMet = (ta * tb < 0 && sa * sb < 0) || (ta == 0 && isBetween(s, t.a)) || (tb == 0 && isBetween(s, t.b)) || (sa == 0 && isBetween(t, s.a)) ||
                                       (sb == 0 && isBetween(t, s.b));
                    if (!isMet)
                        continue;
                    const bool isFirst = t.edge ? s.edge && Norm(s.b - s.a) >= Norm(t.b - t.a) : true;
                    const Segment &longer = isFirst ? s : t;
                    out.push_back({longer.edge, longer.place});
                }
            }
            return out;
        }

        // the outline's points and the edges inside joined and forced, the outside away, then the triangle farthest over its bound halved at
        // its longest side that is no outline, until none is over
        FaceTriangles FaceMesh::Triangles(bool isReversed) const {
            constexpr size_t most = 1000000;
            struct Corner {
                Vertex uv;
                uint32_t point;
                Vector3 normal;
            };
            FaceTriangles out;
            BBox box;
            for (const OutlineRun &r : runs)
                for (const Vertex &q : r.chart)
                    box.Grow(q);
            Triangulation t(box);
            std::vector<Corner> corners(Triangulation::first, Corner{{}, Triangulation::none, {}});
            const auto insert = [&](const Vertex &q, const Vertex &uv, uint32_t point) {
                const uint32_t k = t.Insert(q);
                if (k == corners.size())
                    corners.push_back({uv, point, chart.NormalAt(uv)});
                return k;
            };
            std::vector<std::vector<uint32_t>> at;
            for (const OutlineRun &r : runs) {
                std::vector<uint32_t> &run = at.emplace_back();
                for (size_t k = 0; k < r.points.size(); ++k)
                    run.push_back(insert(r.chart[k], r.uv[k], r.points[k]));
            }
            for (const uint32_t v : face.InnerVertices()) {
                const Vertex uv = face.UVOf(shape.Vertices()[v].point);
                insert(chart.ToChart(uv), uv, v);
            }
            for (size_t r = 0; r < runs.size(); ++r)
                for (size_t k = 0; k + 1 < at[r].size(); ++k)
                    if (at[r][k] != at[r][k + 1] && !t.Force(at[r][k], at[r][k + 1], runs[r].isOutline)) {
                        out.isLeftOut = true;
                        return out;
                    }
            t.KeepInside();
            const uint32_t known = (uint32_t)points.size();
            const auto pointOf = [&](uint32_t p) { return p < known ? points[p] : out.inner[p - known]; };
            const auto isFlat = [&](const std::array<uint32_t, 3> &c) {
                const uint32_t p = corners[c[0]].point, q = corners[c[1]].point, r = corners[c[2]].point;
                return p == q || q == r || r == p;
            };
            struct Over {
                double excess;
                uint32_t triangle;
                std::array<uint32_t, 3> corners;
                bool operator<(const Over &o) const { return excess < o.excess || (excess == o.excess && triangle < o.triangle); }
            };
            std::priority_queue<Over> over;
            const auto measure = [&](uint32_t k) {
                const std::array<uint32_t, 3> &c = t.Triangles()[k].corners;
                if (!t.IsInside(k) || isFlat(c))
                    return;
                const double excess = chart.Excess({corners[c[0]].uv, corners[c[1]].uv, corners[c[2]].uv},
                                                   {pointOf(corners[c[0]].point), pointOf(corners[c[1]].point), pointOf(corners[c[2]].point)},
                                                   {corners[c[0]].normal, corners[c[1]].normal, corners[c[2]].normal});
                // a step taken at the bound is over it by its rounding only
                if (excess > 1.0 + 1e-9)
                    over.push({excess, k, c});
            };
            if (!chart.IsFlat())
                for (uint32_t k = 0; k < (uint32_t)t.Triangles().size(); ++k)
                    measure(k);
            while (!over.empty() && t.Triangles().size() < most) {
                const Over o = over.top();
                over.pop();
                const Triangulation::Triangle &x = t.Triangles()[o.triangle];
                if (x.corners != o.corners)
                    continue;
                int side = 3;
                double longest = 0.0;
                for (int k = 0; k < 3; ++k)
                    if (const Vertex d = t.Points()[x.corners[(k + 1) % 3]] - t.Points()[x.corners[(k + 2) % 3]]; !x.isForced[k] && Dot(d, d) > longest) {
                        longest = Dot(d, d);
                        side = k;
                    }
                const std::vector<uint32_t> changed = side == 3 ? std::vector<uint32_t>{} : t.SplitMiddle(o.triangle, side);
                if (changed.empty()) {
                    out.worst = std::max(out.worst, o.excess);
                    continue;
                }
                const Vertex uv = chart.ToUV(t.Points().back());
                const auto [p, normal, area] = PointNormalArea(face.Map(), uv);
                corners.push_back({uv, known + (uint32_t)out.inner.size(), normal});
                out.inner.push_back(p);
                for (const uint32_t k : changed)
                    measure(k);
            }
            if (!over.empty())
                out.worst = std::max(out.worst, over.top().excess);
            for (uint32_t k = 0; k < (uint32_t)t.Triangles().size(); ++k) {
                std::array<uint32_t, 3> c = t.Triangles()[k].corners;
                if (!t.IsInside(k) || isFlat(c))
                    continue;
                if (isReversed)
                    std::swap(c[1], c[2]);
                ShapeMesh::Triangle x{{}, f, {}, {}};
                for (size_t j = 0; j < 3; ++j) {
                    x.points[j] = corners[c[j]].point;
                    x.uv[j] = corners[c[j]].uv;
                }
                const Vector3 a = pointOf(x.points[0]), own = Normalized(Cross(pointOf(x.points[1]) - a, pointOf(x.points[2]) - a));
                for (size_t j = 0; j < 3; ++j) {
                    const Vector3 &n = corners[c[j]].normal;
                    x.normals[j] = Dot(n, n) > 0.0 ? n * (isReversed ? -1.0 : 1.0) : own;
                }
                out.triangles.push_back(x);
            }
            return out;
        }

        // each a sheet in its own plane; a loop's edges meet in one vertex
        Shape3d SheetsOf(const std::vector<Face> &faces) {
            Shape3d out;
            for (const Face &f : faces) {
                const SurfaceMap map = PlaneMap{f.Axes()};
                const Wire &outline = f.Edges();
                std::vector<std::array<uint32_t, 2>> ends(outline.Size());
                for (const Loop &loop : outline.Loops())
                    for (size_t k = 0; k < loop.edges.size(); ++k) {
                        const auto [i, isForward] = loop.edges[k];
                        const auto [j, isNextForward] = loop.edges[(k + 1) % loop.edges.size()];
                        const uint32_t corner = out.AddVertex(ToXYZ(map, isForward ? EndOf(outline[i]) : StartOf(outline[i])));
                        ends[i][isForward ? 1 : 0] = corner;
                        ends[j][isNextForward ? 0 : 1] = corner;
                    }
                Wire linked;
                for (size_t k = 0; k < outline.Size(); ++k) {
                    const uint32_t e = out.Add(Edge3d{std::visit([&](const auto &c) -> Curve3d { return Mapped<std::decay_t<decltype(c)>>{map, c}; }, outline[k]), ends[k][0], ends[k][1], {}, PropsOf(outline[k])});
                    Edge picture = outline[k];
                    SetProps(picture, ChangedProperties(nullptr, [&](ShapeProperties &q) { q.edge3d = e; }));
                    linked.Add(std::move(picture));
                }
                out.AddShell(Shell3d{{{out.AddFace(Face3d(map, Face(std::move(linked), f.Props()))), false}}});
            }
            return out;
        }

    }

    ShapeMesh::ShapeMesh(const std::vector<Face> &faces, const MeshFineness &fineness) : ShapeMesh(SheetsOf(faces), fineness) {}

    EdgeRun ShapeMesh::Divided(const EdgeRun &run, const std::map<uint32_t, uint32_t> &places, const Edge3d &edge) {
        EdgeRun out;
        for (size_t k = 0; k < run.at.size(); ++k) {
            out.at.push_back(run.at[k]);
            out.points.push_back(run.points[k]);
            const auto it = places.find((uint32_t)k);
            for (uint32_t j = 1; it != places.end() && j < it->second; ++j) {
                out.at.push_back(run.at[k] + (run.at[k + 1] - run.at[k]) * (double)j / (double)it->second);
                out.points.push_back((uint32_t)points.size());
                points.push_back(edge.PointAtFraction(out.at.back()));
            }
        }
        return out;
    }

    ShapeMesh::ShapeMesh(const Shape3d &shape, const MeshFineness &fineness) {
        static const Timer timing("planex mesh"), dividing("planex mesh edges"), clearing("planex mesh crossings"), filling("planex mesh faces");
        Region timed(timing);
        std::vector<EdgeRun> edges(shape.Edges().size());
        points = shape.VertexPoints();
        {
            Region timed(dividing);
            ForEachOnThreads(edges.size(), [&](size_t k) { edges[k].at = EdgeDivision(shape.Edges()[k], fineness).At(); });
            for (size_t k = 0; k < edges.size(); ++k) {
                edges[k].points.push_back(shape.Edges()[k].start);
                for (size_t i = 1; i + 1 < edges[k].at.size(); ++i) {
                    edges[k].points.push_back((uint32_t)points.size());
                    points.push_back(shape.Edges()[k].PointAtFraction(edges[k].at[i]));
                }
                edges[k].points.push_back(shape.Edges()[k].end);
            }
        }
        const size_t n = shape.Faces().size();
        std::vector<bool> isReversed(n, false);
        std::vector<bool> isVoid(shape.Shells().size(), false);
        for (const Solid3d &solid : shape.Solids())
            for (const OrientedShell &l : solid.shells)
                isVoid[l.shell] = l.isReversed;
        for (size_t h = 0; h < shape.Shells().size(); ++h)
            for (const OrientedFace &o : shape.Shells()[h].faces)
                isReversed[o.face] = o.isReversed != isVoid[h];
        std::vector<std::optional<FaceMesh>> faces(n);
        std::vector<char> isStuck(n, false);
        {
            Region timed(clearing);
            // a segment too long for a face it bounds is divided for both; then each halving of the longer of two crossing segments takes both
            // nearer their curves, which do not cross
            constexpr int rounds = 40;
            std::vector<uint32_t> open(n);
            for (size_t k = 0; k < n; ++k)
                open[k] = (uint32_t)k;
            for (int round = 0; !open.empty(); ++round) {
                std::vector<std::vector<Coarse>> coarse(open.size());
                ForEachOnThreads(open.size(), [&](size_t k) {
                    if (!faces[open[k]])
                        faces[open[k]].emplace(shape, open[k], edges, points, fineness);
                    faces[open[k]]->TakeOutline();
                    coarse[k] = faces[open[k]]->TooLong();
                    if (coarse[k].empty())
                        coarse[k] = faces[open[k]]->Crossings();
                });
                std::map<uint32_t, std::map<uint32_t, uint32_t>> divided;
                for (size_t k = 0; k < open.size(); ++k) {
                    isStuck[open[k]] = !coarse[k].empty() && (round == rounds || std::any_of(coarse[k].begin(), coarse[k].end(), [](const Coarse &c) { return !c.edge; }));
                    if (isStuck[open[k]])
                        continue;
                    for (const Coarse &c : coarse[k]) {
                        uint32_t &parts = divided[*c.edge][c.place];
                        parts = std::max(parts, c.parts);
                    }
                }
                std::vector<bool> isOpen(n, false);
                for (const auto &[e, places] : divided) {
                    edges[e] = Divided(edges[e], places, shape.Edges()[e]);
                    for (const uint32_t f : shape.Edges()[e].faces)
                        isOpen[f] = true;
                }
                open.clear();
                for (size_t k = 0; k < n; ++k)
                    if (isOpen[k])
                        open.push_back((uint32_t)k);
            }
        }
        std::vector<FaceTriangles> made(n);
        {
            Region timed(filling);
            ForEachOnThreads(n, [&](size_t k) {
                if (isStuck[k])
                    made[k].isLeftOut = true;
                else
                    made[k] = faces[k]->Triangles(isReversed[k]);
            });
        }
        const uint32_t known = (uint32_t)points.size();
        for (size_t k = 0; k < n; ++k) {
            if (made[k].isLeftOut) {
                leftOut.push_back((uint32_t)k);
                Warning() << "mesh: face " << shape.FaceText((uint32_t)k) << " is left out: two of its edges cross in its own (u, v)";
                continue;
            }
            worst = std::max(worst, made[k].worst);
            const uint32_t moved = (uint32_t)points.size() - known;
            points.insert(points.end(), made[k].inner.begin(), made[k].inner.end());
            for (Triangle &t : made[k].triangles) {
                for (uint32_t &p : t.points)
                    p += p < known ? 0 : moved;
                triangles.push_back(t);
            }
        }
        for (EdgeRun &e : edges)
            edgePoints.push_back(std::move(e.points));
    }

    // the divergence theorem about the first point
    double ShapeMesh::Volume() const {
        double v = 0.0;
        for (const Triangle &t : triangles)
            v += Dot(points[t.points[0]] - points.front(), Cross(points[t.points[1]] - points.front(), points[t.points[2]] - points.front()));
        return v / 6.0;
    }

}
