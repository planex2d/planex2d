// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/cutcurves3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>
#include <variant>

#include "planex/brep/face3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/skin.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/core/config.hpp"
#include "planex/curves/spline.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        // the vertices' largest coordinate: the size Tol is taken of
        double SizeOf(const Shape3d &curve) {
            double s = 0.0;
            for (const Vertex3d &v : curve.Vertices())
                s = std::max({s, std::abs(v.point.x), std::abs(v.point.y), std::abs(v.point.z)});
            return s;
        }

        // the cuts in order along the curve, those at an edge's end vertices and the repeats of one point dropped
        std::vector<CurveCut> Interior(const Shape3d &curve, std::vector<CurveCut> cuts) {
            const double tol = Tol(SizeOf(curve));
            const auto isAtEnd = [&](const CurveCut &c) {
                const Edge3d &e = curve.Edges()[c.edge];
                return Norm(curve.Vertices()[e.start].point - c.point) <= tol || Norm(curve.Vertices()[e.end].point - c.point) <= tol;
            };
            std::erase_if(cuts, isAtEnd);
            std::sort(cuts.begin(), cuts.end(), [](const CurveCut &a, const CurveCut &b) { return a.edge != b.edge ? a.edge < b.edge : a.at < b.at; });
            cuts.erase(std::unique(cuts.begin(), cuts.end(), [&](const CurveCut &a, const CurveCut &b) { return a.edge == b.edge && Norm(a.point - b.point) <= tol; }),
                       cuts.end());
            return cuts;
        }

        std::vector<double> LineCrossings(const Edge3d &e, const AxisSystem &plane) {
            const double a = plane.Height(e.PointAtFraction(0.0)), b = plane.Height(e.PointAtFraction(1.0));
            if (a == b || (a > 0.0) == (b > 0.0))
                return {};
            return {a / (a - b)};
        }

        // normal . (c + r (u cos t + w sin t) - origin) = K + A cos t + B sin t, t the sweep's fraction times the sweep
        std::vector<double> RoundCrossings(const Round3d &r, const AxisSystem &plane) {
            const double turn = 2.0 * std::numbers::pi, k = plane.Height(r.center), a = r.radius * Dot(plane.Normal(), r.u),
                         b = r.radius * Dot(plane.Normal(), Cross(r.axis, r.u)), reach = std::hypot(a, b);
            if (!(std::abs(k) < reach))
                return {};
            const double phi = std::atan2(b, a), d = std::acos(-k / reach);
            std::vector<double> out;
            for (const double t : {phi - d, phi + d})
                if (const double at = std::fmod(t + turn, turn); at <= r.sweep)
                    out.push_back(at / r.sweep);
            return out;
        }

        std::vector<double> SplineCrossings(const FreeSpline3d &s, const AxisSystem &plane) {
            std::vector<double> out;
            for (const double t : Skin::PlaneCrossings(s.curve, plane.Origin(), plane.Normal()))
                out.push_back((t - s.curve.First()) / (s.curve.Last() - s.curve.First()));
            return out;
        }

        // a curve on a curved face against the plane as a face about the curve's box
        std::vector<double> OnFaceCrossings(const Edge3d &e, const AxisSystem &plane) {
            const BBox3 box = e.TightBox();
            const Vector3 middle = (box.lo + box.hi) * 0.5, origin = middle - plane.Normal() * plane.Height(middle);
            const double half = Norm(box.hi - box.lo);
            Wire border;
            border.Add(Line({-half, -half}, {half, -half}));
            border.Add(Line({half, -half}, {half, half}));
            border.Add(Line({half, half}, {-half, half}));
            border.Add(Line({-half, half}, {-half, -half}));
            return ssi::FaceCrossings(e, Face3d(PlaneMap{AxisSystem(origin, plane.Normal(), plane.XDirection())}, Face(std::move(border))));
        }

        std::vector<double> PlaneFractions(const Edge3d &e, const AxisSystem &plane) {
            if (e.IsLine())
                return LineCrossings(e, plane);
            if (const std::optional<Round3d> r = e.Round())
                return RoundCrossings(*r, plane);
            if (const FreeSpline3d *s = std::get_if<FreeSpline3d>(&e.curve))
                return SplineCrossings(*s, plane);
            return OnFaceCrossings(e, plane);
        }

        constexpr size_t samples = 32;

        std::array<double, 2> StepOf(const Edge3d &a, const Edge3d &b, double s, double t) {
            const Vector3 f = a.PointAtFraction(s) - b.PointAtFraction(t), da = a.TangentAtFraction(s), db = b.TangentAtFraction(t);
            const double g00 = Dot(da, da), g01 = -Dot(da, db), g11 = Dot(db, db), r0 = -Dot(da, f), r1 = Dot(db, f), det = g00 * g11 - g01 * g01;
            return {(g11 * r0 - g01 * r1) / det, (g00 * r1 - g01 * r0) / det};
        }

        // Gauss-Newton on |a(s) - b(t)| from (s, t); none where it leaves the edges or does not settle
        std::optional<std::array<double, 2>> Meeting(const Edge3d &a, const Edge3d &b, double s, double t) {
            for (int step = 0; step < 50; ++step) {
                const std::array<double, 2> d = StepOf(a, b, s, t);
                if (!(std::abs(d[0]) < 1.0 && std::abs(d[1]) < 1.0))
                    return std::nullopt;
                s += d[0];
                t += d[1];
                if (std::abs(d[0]) <= 1e-15 && std::abs(d[1]) <= 1e-15)
                    break;
            }
            if (s < 0.0 || s > 1.0 || t < 0.0 || t > 1.0)
                return std::nullopt;
            return std::array<double, 2>{s, t};
        }

        // per sample of a its nearest sample of b, and per sample of b its nearest of a
        std::vector<std::array<double, 2>> Seeds(const Edge3d &a, const Edge3d &b) {
            std::vector<Vector3> pa, pb;
            for (size_t i = 0; i <= samples; ++i) {
                pa.push_back(a.PointAtFraction((double)i / (double)samples));
                pb.push_back(b.PointAtFraction((double)i / (double)samples));
            }
            const auto nearest = [](const Vector3 &p, const std::vector<Vector3> &among) {
                size_t best = 0;
                for (size_t j = 1; j < among.size(); ++j)
                    if (Norm(among[j] - p) < Norm(among[best] - p))
                        best = j;
                return (double)best / (double)samples;
            };
            std::vector<std::array<double, 2>> out;
            for (size_t i = 0; i <= samples; ++i) {
                out.push_back({(double)i / (double)samples, nearest(pa[i], pb)});
                out.push_back({nearest(pb[i], pa), (double)i / (double)samples});
            }
            return out;
        }

        // the vertex of a piece's end: an original vertex k (k >= 0) or the cut -1 - k
        struct CurvePiece {
            uint32_t origin;
            Curve3d curve;
            std::array<int64_t, 2> vertex;
        };

        Vertex EndAt(const auto &c, double f) { return f == 0.0 ? c.Start() : f == 1.0 ? c.End() : c.PointAtFraction(f); }

        template <class C>
        C Trimmed(const C &c, double a, double b) {
            C piece = c;
            if constexpr (std::is_same_v<C, Arc3d>)
                piece.curve.template Trim<false>(EndAt(c.curve, a), EndAt(c.curve, b));
            else
                piece.curve.Trim(EndAt(c.curve, a), EndAt(c.curve, b));
            return piece;
        }

        // the stretch of the edge's own curve between the fractions a and b, exactly by knot insertion for a spline, its parameter
        // from 0 as every free curve's
        Curve3d SubCurve(const Edge3d &e, double a, double b) {
            if (a == 0.0 && b == 1.0)
                return e.curve;
            if (const FreeSpline3d *s = std::get_if<FreeSpline3d>(&e.curve)) {
                const double first = s->curve.First(), span = s->curve.Last() - first;
                const Curve<double, Vector3> piece = s->curve.Segment(first + span * a, first + span * b);
                return FreeSpline3d{piece.Shifted(-piece.First())};
            }
            if (const Line3d *l = std::get_if<Line3d>(&e.curve))
                return Trimmed(*l, a, b);
            if (const Spline3d *s = std::get_if<Spline3d>(&e.curve)) {
                const Curve<double, Vertex> &whole = s->curve.Segment();
                const double first = whole.First(), span = whole.Last() - first;
                const std::vector<Spline> piece = Spline::FromCurve(whole.Segment(first + span * a, first + span * b));
                if (piece.size() != 1)
                    throw std::invalid_argument("the piece of a curve on a face fell into " + std::to_string(piece.size()) + " pieces");
                return Spline3d{s->map, piece.front()};
            }
            return Trimmed(std::get<Arc3d>(e.curve), a, b);
        }

        std::vector<CurvePiece> PiecesOf(const Shape3d &curve, const std::vector<CurveCut> &cuts) {
            std::vector<CurvePiece> out;
            size_t next = 0;
            for (uint32_t k = 0; k < (uint32_t)curve.Edges().size(); ++k) {
                const Edge3d &e = curve.Edges()[k];
                int64_t from = e.start;
                double at = 0.0;
                const Vector3 *start = nullptr;
                for (; next < cuts.size() && cuts[next].edge == k; ++next) {
                    out.push_back({k, PieceOf(e, at, cuts[next].at, start, &cuts[next].point), {from, -1 - (int64_t)next}});
                    from = -1 - (int64_t)next;
                    at = cuts[next].at;
                    start = &cuts[next].point;
                }
                out.push_back({k, PieceOf(e, at, 1.0, start, nullptr), {from, e.end}});
            }
            return out;
        }

        // a cut at a point the curve is known to run through is that point
        std::vector<CurveCut> Snapped(const Shape3d &curve, std::vector<CurveCut> cuts, const std::vector<Vector3> &through, const char *call) {
            if (cuts.empty())
                throw std::invalid_argument(std::string(call) + ": the cutter does not meet the curve");
            const double tol = Tol(SizeOf(curve));
            for (CurveCut &c : cuts)
                for (const Vector3 &q : through)
                    if (Norm(q - c.point) <= tol)
                        c.point = q;
            return cuts;
        }

        // the pieces as edges of a shape: an edge left in one piece with its own properties, in several named along it
        Shape3d ShapeOf(const Shape3d &curve, const std::vector<CurveCut> &cuts, const std::vector<CurvePiece> &pieces, const std::string &curveId) {
            std::map<uint32_t, size_t> left;
            for (const CurvePiece &p : pieces)
                ++left[p.origin];
            std::map<uint32_t, size_t> numbered;
            std::map<int64_t, uint32_t> made;
            Shape3d out;
            const auto vertexOf = [&](int64_t v) {
                const auto [at, isNew] = made.emplace(v, (uint32_t)made.size());
                if (isNew && v >= 0) {
                    out.AddVertex(curve.Vertices()[(size_t)v].point);
                    out.SetVertexProps(at->second, curve.Vertices()[(size_t)v].props);
                } else if (isNew)
                    out.AddVertex(cuts[(size_t)(-1 - v)].point);
                return at->second;
            };
            for (const CurvePiece &p : pieces) {
                Edge3d e = curve.Edges()[p.origin];
                e.curve = p.curve;
                e.faces.clear();
                if (left[p.origin] > 1) {
                    const std::string base = e.props && e.props->id ? *e.props->id : curveId + ".Edge." + std::to_string(p.origin + 1);
                    e.props = ChangedProperties(e.props, [&](ShapeProperties &q) { q.id = base + "." + std::to_string(++numbered[p.origin]); });
                }
                e.start = vertexOf(p.vertex[0]);
                e.end = vertexOf(p.vertex[1]);
                out.Add(std::move(e));
            }
            return out;
        }

        double DistanceTo(const Curve3d &piece, const Vector3 &p) {
            const Edge3d probe{piece, 0, 1};
            return Norm(probe.PointAtFraction(probe.NearestFraction(p)) - p);
        }

    }

    Edge3d Reversed(Edge3d e) {
        std::visit([](auto &c) { c.curve = c.curve.Reversed(); }, e.curve);
        std::swap(e.start, e.end);
        return e;
    }

    std::vector<std::vector<Edge3d>> ConnectedRuns(const Shape3d &curves) {
        std::vector<Edge3d> left = curves.Edges();
        std::vector<std::vector<Edge3d>> out;
        while (!left.empty()) {
            std::vector<Edge3d> run{left.front()};
            left.erase(left.begin());
            for (bool isGrown = true; isGrown;) {
                isGrown = false;
                for (size_t k = 0; k < left.size() && !isGrown; ++k) {
                    const uint32_t from = run.front().start, to = run.back().end;
                    const Edge3d &e = left[k];
                    if (e.start == to || e.end == to)
                        run.push_back(e.start == to ? e : Reversed(e));
                    else if (e.end == from || e.start == from)
                        run.insert(run.begin(), e.end == from ? e : Reversed(e));
                    else
                        continue;
                    left.erase(left.begin() + (std::ptrdiff_t)k);
                    isGrown = true;
                }
            }
            out.push_back(std::move(run));
        }
        return out;
    }

    Shape3d ChainInOrder(const Shape3d &curves, const std::string &call) {
        const Shape3d joined = EndsJoined(curves);
        std::vector<size_t> ends(joined.Vertices().size(), 0);
        for (const Edge3d &e : joined.Edges()) {
            ++ends[e.start];
            ++ends[e.end];
        }
        for (size_t v = 0; v < ends.size(); ++v)
            if (ends[v] > 2)
                throw std::invalid_argument(call + ": " + std::to_string(ends[v]) + " curves meet at " + PointText(joined.Vertices()[v].point) + "; a chain does not branch");
        const std::vector<std::vector<Edge3d>> runs = ConnectedRuns(joined);
        if (runs.size() > 1) {
            double gap = INFINITY;
            Vector3 at;
            for (const uint32_t a : {runs[0].front().start, runs[0].back().end})
                for (size_t r = 1; r < runs.size(); ++r)
                    for (const uint32_t b : {runs[r].front().start, runs[r].back().end})
                        if (const double d = Norm(joined.Vertices()[a].point - joined.Vertices()[b].point); d < gap) {
                            gap = d;
                            at = joined.Vertices()[a].point;
                        }
            throw std::invalid_argument(call + ": a gap of " + NumberText(gap, 3) + " at " + PointText(at) + "; the curves must meet end to end, join them first with "
                                               "px3.Join(..., tol=)");
        }
        Shape3d out;
        for (const Vertex3d &v : joined.Vertices())
            out.SetVertexProps(out.AddVertex(v.point), v.props);
        for (const Edge3d &e : runs.front())
            out.Add(Edge3d{e.curve, e.start, e.end, {}, e.props, e.tolerance});
        return out;
    }

    // a spline's end pole is its end point: a piece ends at its cut's vertex exactly
    Curve3d PieceOf(const Edge3d &e, double a, double b, const Vector3 *first, const Vector3 *last) {
        Curve3d c = SubCurve(e, a, b);
        if (FreeSpline3d *s = std::get_if<FreeSpline3d>(&c)) {
            if (first)
                s->curve.poles.front() = *first;
            if (last)
                s->curve.poles.back() = *last;
        }
        return c;
    }

    std::vector<CurveCut> CutsAtPoint(const Shape3d &curve, const Vector3 &p) {
        std::vector<CurveCut> cuts;
        for (uint32_t k = 0; k < (uint32_t)curve.Edges().size(); ++k) {
            const Edge3d &e = curve.Edges()[k];
            if (!e.IsLine() && !e.Round() && !std::holds_alternative<FreeSpline3d>(e.curve))
                throw std::invalid_argument("a point on a curve that lies on a curved face is not searched yet; give a plane, a face or a curve through it");
            const double at = e.NearestFraction(p);
            if (Norm(e.PointAtFraction(at) - p) <= Tol(SizeOf(curve)))
                cuts.push_back({k, at, p});
        }
        return Interior(curve, cuts);
    }

    // the point on the plane by knowing: the curve's point moved along the normal by its height
    std::vector<CurveCut> CutsAtPlane(const Shape3d &curve, const AxisSystem &plane) {
        std::vector<CurveCut> cuts;
        for (uint32_t k = 0; k < (uint32_t)curve.Edges().size(); ++k)
            for (const double at : PlaneFractions(curve.Edges()[k], plane)) {
                const Vector3 p = curve.Edges()[k].PointAtFraction(at);
                cuts.push_back({k, at, p - plane.Normal() * plane.Height(p)});
            }
        return Interior(curve, cuts);
    }

    std::vector<CurveCut> CutsAtEdges(const Shape3d &curve, const std::vector<const Edge3d *> &others) {
        std::vector<CurveCut> cuts;
        const double tol = Tol(SizeOf(curve));
        for (uint32_t k = 0; k < (uint32_t)curve.Edges().size(); ++k)
            for (const Edge3d *other : others) {
                std::vector<double> found;
                for (const std::array<double, 2> &seed : Seeds(curve.Edges()[k], *other))
                    if (const std::optional<std::array<double, 2>> m = Meeting(curve.Edges()[k], *other, seed[0], seed[1]);
                        m && Norm(curve.Edges()[k].PointAtFraction((*m)[0]) - other->PointAtFraction((*m)[1])) <= tol &&
                        std::none_of(found.begin(), found.end(), [&](double s) { return std::abs(s - (*m)[0]) <= 1e-9; })) {
                        found.push_back((*m)[0]);
                        cuts.push_back({k, (*m)[0], curve.Edges()[k].PointAtFraction((*m)[0])});
                    }
            }
        return Interior(curve, cuts);
    }

    std::vector<CurveCut> CutsAtFaces(const Shape3d &curve, const std::vector<const Face3d *> &faces) {
        std::vector<CurveCut> cuts;
        for (uint32_t k = 0; k < (uint32_t)curve.Edges().size(); ++k)
            for (const Face3d *face : faces)
                for (const double at : ssi::FaceCrossings(curve.Edges()[k], *face))
                    cuts.push_back({k, at, curve.Edges()[k].PointAtFraction(at)});
        return Interior(curve, cuts);
    }

    Shape3d SplitCurve(const Shape3d &curve, const std::vector<CurveCut> &given, const std::vector<Vector3> &through, const std::string &curveId) {
        const std::vector<CurveCut> cuts = Snapped(curve, given, through, "Split");
        return ShapeOf(curve, cuts, PiecesOf(curve, cuts), curveId);
    }

    // a new run starts where two pieces of one edge meet: a cut between them; a closed curve's first and last runs are one
    Shape3d TrimCurve(const Shape3d &curve, const std::vector<CurveCut> &given, const std::vector<Vector3> &through, const Vector3 &near, bool reverse,
                      const std::string &curveId) {
        const std::vector<CurveCut> cuts = Snapped(curve, given, through, "Trim");
        const std::vector<CurvePiece> pieces = PiecesOf(curve, cuts);
        std::vector<std::vector<size_t>> runs(1);
        for (size_t k = 0; k < pieces.size(); ++k) {
            if (k > 0 && pieces[k].origin == pieces[k - 1].origin)
                runs.emplace_back();
            runs.back().push_back(k);
        }
        if (curve.Edges().front().start == curve.Edges().back().end && runs.size() > 1) {
            runs.back().insert(runs.back().end(), runs.front().begin(), runs.front().end());
            runs.erase(runs.begin());
        }
        if (runs.size() < 2)
            throw std::invalid_argument("Trim: the cutter meets the curve once round, which leaves nothing to take away");
        std::vector<std::pair<double, size_t>> nearest;
        for (size_t r = 0; r < runs.size(); ++r) {
            double d = INFINITY;
            for (const size_t k : runs[r])
                d = std::min(d, DistanceTo(pieces[k].curve, near));
            nearest.emplace_back(d, r);
        }
        std::sort(nearest.begin(), nearest.end());
        const size_t gone = nearest[reverse ? 1 : 0].second;
        std::vector<CurvePiece> kept;
        for (size_t r = 0; r < runs.size(); ++r)
            if (r != gone)
                for (const size_t k : runs[r])
                    kept.push_back(pieces[k]);
        return ShapeOf(curve, cuts, kept, curveId);
    }

    // px3.Part.Intersection on the own kernel: of two shapes with faces the curves where they cut (the shearing's cut
    // edges); of curves and a shape the points where the curves cross its faces, or its edges where it has no face
    Shape3d SectionOf(const Shape3d &a, const Shape3d &b, const std::string &call) {
        Shape3d out;
        if (!a.Faces().empty() && !b.Faces().empty()) {
            const ssi::CutEdges cuts = ssi::Intersection(a, b);
            if (cuts.refused)
                throw std::invalid_argument(call + ": " + *cuts.refused);
            std::vector<Vector3> made;
            const auto vertex = [&](const Vector3 &p) {
                const auto same = std::find(made.begin(), made.end(), p);
                if (same != made.end())
                    return (uint32_t)(same - made.begin());
                made.push_back(p);
                return out.AddVertex(p);
            };
            for (const ssi::CutEdge &x : cuts.edges)
                out.Add(Edge3d{x.curve, vertex(cuts.points[x.start]), vertex(cuts.points[x.end])});
            for (const ssi::LyingEdge &l : cuts.lying) {
                const Shape3d &of = l.isOfA ? a : b;
                const Edge3d &e = of.Edges()[l.edge];
                const Vector3 start = l.from > 0.0 ? e.PointAtFraction(l.from) : of.Vertices()[e.start].point, end = l.to < 1.0 ? e.PointAtFraction(l.to) : of.Vertices()[e.end].point;
                const Edge3d copy{StretchOf(e.curve, l.from, l.to, call), vertex(start), vertex(end)};
                const Vector3 middle = copy.PointAtFraction(0.5);
                const auto isSame = [&](const Edge3d &f) {
                    return std::minmax(f.start, f.end) == std::minmax(copy.start, copy.end) && f.PointAtFraction(0.5) == middle;
                };
                if (std::none_of(out.Edges().begin(), out.Edges().end(), isSame))
                    out.Add(copy);
            }
        } else {
            const Shape3d &curves = a.Faces().empty() ? a : b, &other = a.Faces().empty() ? b : a;
            std::vector<CurveCut> cuts;
            if (other.Faces().empty()) {
                std::vector<const Edge3d *> edges;
                for (const Edge3d &e : other.Edges())
                    edges.push_back(&e);
                cuts = CutsAtEdges(curves, edges);
            } else {
                std::vector<const Face3d *> faces;
                for (const Face3d &f : other.Faces())
                    faces.push_back(&f);
                cuts = CutsAtFaces(curves, faces);
            }
            std::vector<Vector3> made;
            for (const CurveCut &c : cuts)
                if (std::find(made.begin(), made.end(), c.point) == made.end()) {
                    made.push_back(c.point);
                    out.AddVertex(c.point);
                }
        }
        if (out.Vertices().empty())
            throw std::invalid_argument(call + ": they do not meet");
        return out;
    }

}
