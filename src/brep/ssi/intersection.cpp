// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/freecurves.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/bezier.hpp"
#include "planex/brep/facecurvature.hpp"
#include "planex/brep/freespline3d.hpp"
#include "planex/brep/ssi/ballcrossings.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/seamintheway.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/parallel.hpp"
#include "planex/core/timer.hpp"
#include "planex/curves/interpolate.hpp"
#include "planex/curves/spline.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d::ssi {

    namespace {

        // a quadric's about the origin, or a torus's
        struct Equation {
            std::optional<Quadric> quadric;
            Vector3 centre, axis;
            double major = 0.0, minor = 0.0;

            double At(const Vector3 &p) const {
                if (quadric)
                    return quadric->Value(p);
                const Vector3 q = p - centre;
                const double qq = Dot(q, q), h = Dot(q, axis), s = qq + major * major - minor * minor;
                return s * s - 4.0 * major * major * (qq - h * h);
            }
            // of its terms' sizes, a torus's of the point's own coordinates through its slope as well (the flat cut's bounds)
            double Rounding(const Vector3 &p) const {
                const double eps = std::numeric_limits<double>::epsilon();
                if (quadric) {
                    const double r = Norm(p - quadric->c);
                    return 8.0 * eps * (quadric->qSize * r * r + 2.0 * quadric->bSize * r + quadric->kSize) +
                           2.0 * eps * (Norm(p) + Norm(quadric->c)) * Norm(quadric->Gradient(p));
                }
                const Vector3 q = p - centre;
                const double qq = Dot(q, q), big = qq + major * major + minor * minor, s = qq + major * major - minor * minor;
                const Vector3 slope = q * (4.0 * s) - (q - axis * Dot(q, axis)) * (8.0 * major * major);
                return 16.0 * eps * (big * big + (Norm(p) + Norm(centre)) * Norm(slope));
            }
            Vector3 Gradient(const Vector3 &p) const {
                if (quadric)
                    return quadric->Gradient(p);
                const Vector3 q = p - centre;
                const double s = Dot(q, q) + major * major - minor * minor;
                return q * (4.0 * s) - (q - axis * Dot(q, axis)) * (8.0 * major * major);
            }
            // d's second derivative of the equation at p
            double Bend(const Vector3 &p, const Vector3 &d) const {
                if (quadric)
                    return 2.0 * Dot(d, quadric->q.Times(d));
                const Vector3 q = p - centre;
                const double s = Dot(q, q) + major * major - minor * minor, dd = Dot(d, d), qd = Dot(q, d), ad = Dot(axis, d);
                return 4.0 * s * dd + 8.0 * qd * qd - 8.0 * major * major * (dd - ad * ad);
            }
        };

        // a surface with a polynomial equation: not a B-spline, offset or side face, nor a fillet face (its own search)
        bool HasEquation(const SurfaceMap &map) { return !IsParametric(map) && !std::holds_alternative<RollingBallMap>(map); }

        Equation EquationOf(const SurfaceMap &map, const Vector3 &near) {
            const Vector3 origin = std::holds_alternative<CylinderMap>(map) ? near : std::visit([](const auto &m) {
                if constexpr (requires { m.frame.Origin(); })
                    return m.frame.Origin();
                else
                    return Vector3{};
            }, map);
            Equation e{QuadricOf(map, origin)};
            if (e.quadric)
                e.quadric->c = e.quadric->c + origin;
            if (const TorusMap *t = std::get_if<TorusMap>(&map)) {
                e.centre = t->frame.Origin();
                e.axis = t->frame.Normal();
                e.major = t->majorRadius;
                e.minor = t->minorRadius;
            }
            return e;
        }

        // a spline picture on its exact curve
        Vector3 PointOn(const Curve3d &curve, double t) {
            return std::visit([&](const auto &c) -> Vector3 {
                using C = std::decay_t<decltype(c)>;
                if constexpr (std::is_same_v<C, FreeSpline3d>)
                    return c.PointAtFraction(t);
                else if constexpr (std::is_same_v<C, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, curve);
        }

        Vector3 PointOn(const Edge3d &e, double t) { return PointOn(e.curve, t); }

        // a mapped curve's (u, v) at t on the face that made it, PointOn's point there; none for a free curve
        std::optional<Vertex> MappedUVAt(const Curve3d &curve, double t) {
            return std::visit([&](const auto &c) -> std::optional<Vertex> {
                using C = std::decay_t<decltype(c)>;
                if constexpr (std::is_same_v<C, FreeSpline3d>)
                    return std::nullopt;
                else if constexpr (std::is_same_v<C, Spline3d>)
                    return c.curve.ExactPointAtFraction(t);
                else
                    return c.curve.PointAtFraction(t);
            }, curve);
        }

        // the cut edge a picture is fitted from: its curve on the face of a (isOfA) or of b that traced it
        struct Traced {
            const Curve3d *curve = nullptr;
            bool isOfA = true;
        };

        double DistanceToSurface(const SurfaceMap &map, const Vector3 &p) { return Norm(p - ToXYZ(map, ToUV(map, p))); }

        bool IsWithin(const SurfaceMap &map, const Vector3 &p, double reach) {
            const BSplineMap *s = std::get_if<BSplineMap>(&map);
            return s ? s->FootWithin(p, reach).has_value() : DistanceToSurface(map, p) <= reach;
        }

        // an edge's point, first and second derivative along its fraction s
        std::array<Vector3, 3> EdgeDerivatives(const Edge3d &e, double s) {
            return std::visit([&](const auto &c) -> std::array<Vector3, 3> {
                using C = std::decay_t<decltype(c)>;
                if constexpr (std::is_same_v<C, FreeSpline3d>) {
                    const double span = c.curve.Last() - c.curve.First(), u = c.curve.First() + s * span;
                    return {c.curve.At(u), c.curve.At(u, 1) * span, c.curve.At(u, 2) * (span * span)};
                } else {
                    Vertex uv, d1, d2;
                    if constexpr (std::is_same_v<C, Spline3d>) {
                        const Curve<double, Vertex> &k = c.curve.Segment();
                        const double span = k.Last() - k.First(), u = k.First() + s * span;
                        uv = k.At(u);
                        d1 = k.At(u, 1) * span;
                        d2 = k.At(u, 2) * (span * span);
                    } else
                        uv = c.curve.PointAtFraction(s);
                    if constexpr (std::is_same_v<C, Line3d>)
                        d1 = c.curve.End() - c.curve.Start();
                    else if constexpr (!std::is_same_v<C, Spline3d>) {
                        double w = 2.0 * std::numbers::pi;
                        if constexpr (std::is_same_v<C, Arc3d>)
                            w = c.curve.Sweep();
                        const Vertex r = uv - c.curve.Center();
                        d1 = (c.curve.CCW() ? Vertex{-r.y, r.x} : Vertex{r.y, -r.x}) * w;
                        d2 = r * (-w * w);
                    }
                    const SurfacePartials p = Partials(c.map, uv);
                    return {ToXYZ(c.map, uv), p.u * d1.x + p.v * d1.y,
                            p.uu * (d1.x * d1.x) + p.uv * (2.0 * d1.x * d1.y) + p.vv * (d1.y * d1.y) + p.u * d2.x + p.v * d2.y};
                }
            }, e.curve);
        }

        bool IsSplineEdge(const Edge3d &e) { return std::holds_alternative<Spline3d>(e.curve) || std::holds_alternative<FreeSpline3d>(e.curve); }

        // Newton stops where a step no longer lowers the slope: its last bits
        std::optional<Vector3> TouchPolished(const Edge3d &e, const Equation &f, double t) {
            const auto along = [&](double s) { return EdgeDerivatives(e, s); };
            const auto slope = [&](const std::array<Vector3, 3> &x) { return Dot(f.Gradient(x[0]), x[1]); };
            std::array<Vector3, 3> x = along(t);
            for (int k = 0; k < 64; ++k) {
                const double g = slope(x), dg = f.Bend(x[0], x[1]) + Dot(f.Gradient(x[0]), x[2]);
                if (g == 0.0)
                    return x[0];
                if (dg == 0.0 || !std::isfinite(dg))
                    return std::nullopt;
                const double next = t - g / dg;
                if (next == t)
                    return x[0];
                const std::array<Vector3, 3> y = along(next);
                if (std::abs(slope(y)) >= std::abs(g))
                    return x[0];
                t = next;
                x = y;
            }
            return std::nullopt;
        }

        // the edge's point of touch with a surface, near its parameter t: polished on the surface's equation; on a B-spline
        // face the point of `TouchesAlong`'s proven root, as found
        // none on a spline edge (its grazes are left out, told) but where asked for
        std::optional<Vector3> TouchPoint(const Edge3d &e, const SurfaceMap &onto, double t, bool isAsked = false) {
            return !HasEquation(onto) ? std::optional<Vector3>(PointOn(e, t)) : IsSplineEdge(e) && !isAsked ? std::nullopt : TouchPolished(e, EquationOf(onto, PointOn(e, t)), t);
        }

        // the surface's equation along the edge in Chebyshev form on each of 16 stretches (degree 16), each root bisected on the
        // exact equation where it changes sign about it; a stretch running on the surface (within the band all along: a
        // cylinder's seam in a box's face) pierces nothing there, its rounding read as roots
        // isLying: every stretch runs on the surface; doubled: where the edge is tangent to the surface
        // uv: per root in at the face's (u, v) where the search gave it (a B-spline face's), else empty
        // isRunning: a B-spline face's search met a stretch where the edge runs in the face or touches it where no touch
        // was found
        struct Pierces {
            std::vector<double> at, doubled;
            bool isLying = true;
            bool isRunning = false;
            std::vector<Vertex> uv;
        };

        // x: in its stretch's own [-1, 1]; a joint of two stretches is the end of one and the start of the next
        struct EdgeBreak {
            double t = 0.0, y = 0.0, rounding = 0.0;
            size_t stretch = 0;
            double x = 0.0;
        };

        // the equation 0 within its rounding on a run of breaks, between neighbours beyond theirs and of one sign: a double
        // root. Its place the zero of the slope, known to rounding (where the value is 0 is known to its square root
        // only): no root is read on the run. Nor on a run at an end of the row: the edge's own end on the surface, its
        // vertex asked directly, or the border of a stretch running on it
        void SnapDoubleRoots(std::vector<EdgeBreak> &row, std::vector<double> &doubled) {
            const auto isNearZero = [&](size_t i) { return std::abs(row[i].y) <= row[i].rounding; };
            size_t i = 0;
            while (i < row.size() && isNearZero(i))
                ++i;
            if (i == row.size())
                return;
            for (size_t j = 0; j < i; ++j)
                row[j].y = row[i].y;
            for (++i; i < row.size(); ++i) {
                if (!isNearZero(i))
                    continue;
                size_t end = i;
                while (end < row.size() && isNearZero(end))
                    ++end;
                if (end < row.size() && (row[i - 1].y > 0.0) != (row[end].y > 0.0)) {
                    i = end;
                    continue;
                }
                if (end < row.size()) {
                    size_t at = i;
                    while (at < end && std::abs(row[at].x) == 1.0)
                        ++at;
                    doubled.push_back(row[at < end ? at : i].t);
                }
                for (size_t j = i; j < end; ++j)
                    row[j].y = row[i - 1].y;
                i = end;
            }
        }

        // a fitted curve's points are known to its fit, any other curve's to rounding
        double PrecisionOf(const Edge3d &e, const Vector3 &at) {
            return std::holds_alternative<Spline3d>(e.curve) || std::holds_alternative<FreeSpline3d>(e.curve) ? fitTolerance : PointRounding(Norm(at));
        }

        constexpr size_t pierceStretches = 16, pierceDegree = 16;

        struct PiercePiece {
            double t0 = 0.0, t1 = 1.0;
            size_t degree = pierceDegree;
            BBox3 reach;
        };

        // the pieces a B-spline face's search takes, each of its degree in t: a line one of degree 1; a free B-spline, or a
        // picture on a plane (its segment's poles mapped by the plane, which is affine), without weights (or all equal; its
        // fraction affine in its parameter) one per knot span of its degree; a round stretches of at most 45 degrees of
        // degree 16 (its interpolant off cos and sin by at most (pi/4)^17 / 17! = 4.7e-17 of the radius, below its
        // rounding); any other course 16 stretches of degree 16. The reaches: a line's its ends, a round's its arc
        // (`ArcInSpace`), a free B-spline's the box of its pieces' Bezier poles (breaks at its knots and the stretches' ends)
        // grown by their rounding as `BSplineMap::Spans`' hulls (at most p insertions per inner break), a picture's as well
        // and by the mapping's rounding (origin + X u + Y v with unit X, Y: 2 eps (|origin| + |u| + |v|) per pole), any
        // other course the whole edge's box
        std::vector<PiercePiece> PiercePieces(const Edge3d &e) {
            const double eps = std::numeric_limits<double>::epsilon();
            if (e.IsLine()) {
                PiercePiece line{0.0, 1.0, 1};
                line.reach.Grow(PointOn(e, 0.0));
                line.reach.Grow(PointOn(e, 1.0));
                return {line};
            }
            std::vector<PiercePiece> pieces;
            if (const std::optional<Round3d> round = e.Round()) {
                const size_t n = (size_t)std::ceil(round->sweep / (0.25 * std::numbers::pi));
                for (size_t k = 0; k < n; ++k) {
                    const double a = (double)k / (double)n, b = (double)(k + 1) / (double)n;
                    pieces.push_back({a, b, pierceDegree,
                                      ArcInSpace{round->center, round->u * round->radius, Cross(round->axis, round->u) * round->radius, a * round->sweep, (b - a) * round->sweep}.Box()});
                }
                return pieces;
            }
            const auto isEven = [](const std::vector<double> &w) { return std::all_of(w.begin(), w.end(), [&](double x) { return x == w.front(); }); };
            const FreeSpline3d *free = std::get_if<FreeSpline3d>(&e.curve);
            const Spline3d *picture = std::get_if<Spline3d>(&e.curve);
            const PlaneMap *plane = picture ? std::get_if<PlaneMap>(&picture->map) : nullptr;
            std::optional<Curve<double, Vector3>> mapped;
            double mapping = 0.0;
            if (plane && isEven(picture->curve.Segment().weights)) {
                const Curve<double, Vertex> &segment = picture->curve.Segment();
                const Vector3 &o = plane->frame.Origin();
                const double far = std::max({std::abs(o.x), std::abs(o.y), std::abs(o.z)});
                mapped.emplace();
                mapped->degree = segment.degree;
                mapped->knots = segment.knots;
                mapped->weights = segment.weights;
                for (const Vertex &q : segment.poles) {
                    mapped->poles.push_back(plane->ToXYZ(q));
                    mapping = std::max(mapping, 2.0 * eps * (far + std::abs(q.x) + std::abs(q.y)));
                }
            }
            const Curve<double, Vector3> *course = free ? &free->curve : mapped ? &*mapped : nullptr;
            const bool isPolynomial = course && isEven(course->weights);
            std::vector<bool> isKnown;
            if (course) {
                const Curve<double, Vector3> &c = *course;
                const size_t stretches = isPolynomial ? 1 : pierceStretches;
                const double first = c.First(), span = c.Last() - c.First();
                std::vector<double> breaks;
                for (size_t k = 0; k <= stretches; ++k)
                    breaks.push_back(first + span * ((double)k / (double)stretches));
                for (const double t : c.knots)
                    if (first < t && t < c.Last())
                        breaks.push_back(t);
                std::sort(breaks.begin(), breaks.end());
                breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());
                if (isPolynomial)
                    for (size_t i = 0; i + 1 < breaks.size(); ++i)
                        pieces.push_back({i == 0 ? 0.0 : (breaks[i] - first) / span, i + 2 == breaks.size() ? 1.0 : (breaks[i + 1] - first) / span, c.degree});
                else
                    for (size_t k = 0; k < stretches; ++k)
                        pieces.push_back({(double)k / (double)stretches, (double)(k + 1) / (double)stretches});
                isKnown.assign(pieces.size(), true);
                double size = 0.0, heaviest = 1.0;
                for (size_t i = 0; i < c.poles.size(); ++i) {
                    const double w = c.weights.empty() ? 1.0 : c.weights[i];
                    size = std::max({size, std::abs(c.poles[i].x * w), std::abs(c.poles[i].y * w), std::abs(c.poles[i].z * w)});
                    heaviest = std::max(heaviest, std::abs(w));
                }
                const double grown = (double)((breaks.size() - 2) * c.degree + 1) * 10.0 * eps, ep = grown * size, ew = grown * heaviest;
                const std::vector<Bezier<Homogeneous>> beziers = BezierPieces(c, breaks);
                for (size_t i = 0; i < beziers.size(); ++i) {
                    const size_t k = isPolynomial ? i : std::min(stretches - 1, (size_t)((0.5 * (breaks[i] + breaks[i + 1]) - first) / span * (double)stretches));
                    double lightest = std::numeric_limits<double>::infinity(), largest = 0.0;
                    BBox3 box;
                    for (const Homogeneous &q : beziers[i].poles) {
                        lightest = std::min(lightest, q.w);
                        const Vector3 x = q.p / q.w;
                        largest = std::max({largest, std::abs(x.x), std::abs(x.y), std::abs(x.z)});
                        box.Grow(x);
                    }
                    if (lightest - ew <= 0.0) {
                        isKnown[k] = false;
                        continue;
                    }
                    const double g = (ep + largest * ew) / (lightest - ew) + eps * largest + mapping;
                    box.lo = box.lo - Vector3{g, g, g};
                    box.hi = box.hi + Vector3{g, g, g};
                    pieces[k].reach.Grow(box);
                }
            } else {
                for (size_t k = 0; k < pierceStretches; ++k)
                    pieces.push_back({(double)k / (double)pierceStretches, (double)(k + 1) / (double)pierceStretches});
                isKnown.assign(pieces.size(), false);
            }
            std::optional<BBox3> whole;
            for (size_t k = 0; k < pieces.size(); ++k)
                if (!isKnown[k]) {
                    if (!whole)
                        whole = e.TightBox();
                    pieces[k].reach = *whole;
                }
            return pieces;
        }

        // whether a curve, of its degree in t from t0 to t1, runs in the surface there. On one patch, of degrees m and n, a surface of degree 2 m n at most, it
        // meets the surface in 2 m n times its degree points at most or lies in it: one more on it to rounding, its feet on one patch, tell. Where the
        // feet lie on several, each run of them and each stretch between two runs by itself, down to the fit
        template <class At>
        bool RunsIn(const BSplineMap &map, const At &at, size_t degree, double t0, double t1) {
            const size_t most = 2 * map.uDegree * map.vDegree * degree;
            // a foot within the fit of a knot line lies on both its patches: the first and the last span each way
            const auto spansOf = [](const std::vector<double> &knots, size_t p, size_t count, double scale, double x) {
                const auto at = [&](double y) { return std::upper_bound(knots.begin() + (std::ptrdiff_t)p + 1, knots.begin() + (std::ptrdiff_t)count, y / scale) - knots.begin(); };
                return std::array<std::ptrdiff_t, 2>{at(x - fitTolerance), at(x + fitTolerance)};
            };
            struct Foot {
                double t = 0.0;
                Vector3 x;
                std::array<std::array<std::ptrdiff_t, 2>, 2> spans{};
            };
            std::vector<std::pair<double, double>> open{{t0, t1}};
            // a curve along the seam of a closed surface changes sides without end: not told
            for (size_t asked = 0; !open.empty(); ++asked) {
                if (asked == 64)
                    return false;
                const auto [a, b] = open.back();
                open.pop_back();
                std::vector<Foot> feet(most + 1);
                // the middle one first: most edges are told by it
                for (size_t k = 0; k <= most; ++k) {
                    const size_t j = (k + most / 2) % (most + 1);
                    Foot &f = feet[j];
                    f.t = j == 0 ? a : j == most ? b : Node(a, b, most - j, most);
                    f.x = at(f.t);
                    const std::optional<Vertex> uv = map.FootWithin(f.x, PointRounding(Norm(f.x)));
                    if (!uv)
                        return false;
                    f.spans = {spansOf(map.uKnots, map.uDegree, map.UCount(), map.uScale, uv->x), spansOf(map.vKnots, map.vDegree, map.VCount(), map.vScale, uv->y)};
                }
                std::vector<std::pair<size_t, size_t>> runs;
                for (size_t i = 0; i <= most; i = runs.back().second + 1) {
                    std::array<std::array<std::ptrdiff_t, 2>, 2> common = feet[i].spans;
                    size_t j = i;
                    for (; j < most; ++j) {
                        auto with = common;
                        for (size_t d = 0; d < 2; ++d)
                            with[d] = {std::max(common[d][0], feet[j + 1].spans[d][0]), std::min(common[d][1], feet[j + 1].spans[d][1])};
                        if (with[0][0] > with[0][1] || with[1][0] > with[1][1])
                            break;
                        common = with;
                    }
                    runs.push_back({i, j});
                }
                const auto ask = [&](size_t i, size_t j) {
                    if (Norm(feet[j].x - feet[i].x) > fitTolerance)
                        open.push_back({feet[i].t, feet[j].t});
                };
                for (size_t r = 0; r < runs.size() && runs.size() > 1; ++r) {
                    ask(runs[r].first, runs[r].second);
                    if (r + 1 < runs.size())
                        ask(runs[r].second, runs[r + 1].first);
                }
            }
            return true;
        }

        // the touches of an edge (a line, an arc or a circle) and a B-spline face on a piece where the crossings' search did not
        // settle: their parameters appended to touches in order, each at a distance of a thousandfold rounding from the last; false
        // where the edge is of another kind, the search did not settle either or found none (the edge runs in the face)
        // where it runs in the face between two neighbours of its 17 points a tangency inside is no single point there, only the borders are asked
        bool TouchesAlong(const Edge3d &e, const BSplineMap &map, const PiercePiece &p, std::vector<double> &touches) {
            if (IsSplineEdge(e))
                return false;
            const auto at = [&](double t) { return PointOn(e, t); };
            bool isRunning = false;
            for (int k = 0; k < 16 && !isRunning; ++k)
                isRunning = RunsIn(map, at, p.degree, p.t0 + (p.t1 - p.t0) * k / 16.0, p.t0 + (p.t1 - p.t0) * (k + 1) / 16.0);
            const auto slope = [&](double t) { return EdgeDerivatives(e, t)[1]; };
            const BSplineMap::Crossings found = map.TouchesOf(at, slope, p.degree, p.t0, p.t1, p.reach, isRunning);
            for (const BSplineMap::Crossing &c : found.at)
                if (touches.empty() || c.t - touches.back() > 1e3 * std::numeric_limits<double>::epsilon())
                    touches.push_back(c.t);
            return found.isSettled && !found.at.empty();
        }

        // each piece against each patch near its reach (`PiercePieces`); a crossing at the joint of two pieces is found from
        // both (the end of one, the start of the next): kept once where both boxes hold the joint and meet in (U, V); the
        // pieces in order. A piece whose search did not settle: the edge's touches there (`TouchesAlong`), else out.isRunning
        std::vector<BSplineMap::Crossing> BSplinePiercesAlong(const Edge3d &e, const BSplineMap &map, const std::vector<PiercePiece> &pieces, Pierces &out) {
            const auto at = [&](double t) { return PointOn(e, t); };
            std::vector<BSplineMap::Crossing> kept;
            for (const PiercePiece &p : pieces) {
                std::vector<BSplineMap::KnownRoot> ends;
                if (p.t0 == 0.0)
                    ends.push_back({0.0, at(0.0)});
                if (p.t1 == 1.0)
                    ends.push_back({1.0, at(1.0)});
                // no crossing of it is a single point: no search could settle
                if (IsSplineEdge(e) && RunsIn(map, at, p.degree, p.t0, p.t1)) {
                    out.isRunning = true;
                    continue;
                }
                const BSplineMap::Crossings found = map.CrossingsOf(at, p.degree, p.t0, p.t1, p.reach, ends);
                if (!found.isSettled && !TouchesAlong(e, map, p, out.doubled))
                    out.isRunning = true;
                const size_t before = kept.size();
                for (const BSplineMap::Crossing &c : found.at)
                    if (std::none_of(kept.begin(), kept.begin() + (std::ptrdiff_t)before, [&](const BSplineMap::Crossing &o) {
                            return o.Holds(0, p.t0) && c.Holds(0, p.t0) && map.Meet(1, o, c) && map.Meet(2, o, c);
                        }))
                        kept.push_back(c);
            }
            return kept;
        }

        // a fillet face's surface searched as a moved face's is (`BallCrossingsOf`)
        struct BallSearch {
            const RollingBallSurface &surface;
            template <class Curve>
            BSplineMap::Crossings CrossingsOf(const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach) const {
                return BallCrossingsOf(surface, at, degree, t0, t1, reach);
            }
        };

        // a cone's equation holds both nappes, its slope at one their gap: near its tip or nearly flat a root is known to
        // rounding over that gap only (3e-10 at a half-angle of 89.9994 degrees). A root then bisected on the face's own nappe
        // where that changes sign about it, its distance from the nappe a slope of 1
        // nodes: the edge's points at its stretches' nodes (stretch k's node j at k (degree + 1) + j), computed once per edge
        // for all its faces' searches, unread for a B-spline face; pieces: its own (`PiercePieces`), read for a B-spline face
        Pierces PiercesAlong(const Edge3d &e, const std::vector<Vector3> &nodes, const std::vector<PiercePiece> &pieces, const SurfaceMap &map, const Equation &f) {
            static const Timer timing("planex brep pierces along");
            Region timed(timing);
            constexpr size_t stretches = pierceStretches, degree = pierceDegree;
            if (const BSplineMap *m = std::get_if<BSplineMap>(&map)) {
                Pierces out;
                out.isLying = false;
                for (const BSplineMap::Crossing &c : BSplinePiercesAlong(e, *m, pieces, out)) {
                    out.at.push_back(c.t);
                    out.uv.push_back({c.U * m->uScale, c.V * m->vScale});
                }
                return out;
            }
            // an offset face's crossings by its own search per piece (the normal's length an unknown more), a joint's
            // crossing kept once as `BSplinePiercesAlong`'s; a piece not settled: the edge running in it
            const auto movedPierces = [&](const auto *m, const auto &meet, double uScale, double vScale) {
                const auto at = [&](double t) { return PointOn(e, t); };
                std::vector<BSplineMap::Crossing> kept;
                Pierces out;
                out.isLying = false;
                for (const PiercePiece &p : pieces) {
                    const BSplineMap::Crossings found = m->CrossingsOf(at, p.degree, p.t0, p.t1, p.reach);
                    out.isRunning = out.isRunning || !found.isSettled;
                    const size_t before = kept.size();
                    for (const BSplineMap::Crossing &c : found.at)
                        if (std::none_of(kept.begin(), kept.begin() + (std::ptrdiff_t)before, [&](const BSplineMap::Crossing &o) {
                                return o.Holds(0, p.t0) && c.Holds(0, p.t0) && meet(o, c);
                            }))
                            kept.push_back(c);
                }
                for (const BSplineMap::Crossing &c : kept) {
                    out.at.push_back(c.t);
                    out.uv.push_back({c.U * uScale, c.V * vScale});
                }
                return out;
            };
            if (const OffsetMap *m = std::get_if<OffsetMap>(&map))
                return movedPierces(m, [&](const BSplineMap::Crossing &o, const BSplineMap::Crossing &c) { return m->base.Meet(1, o, c) && m->base.Meet(2, o, c); }, m->uScale, m->vScale);
            // a side face's by its own search (x along the line, w), a joint's crossing kept once where both boxes meet
            if (const NormalSweepMap *m = std::get_if<NormalSweepMap>(&map))
                return movedPierces(m, [](const BSplineMap::Crossing &o, const BSplineMap::Crossing &c) {
                    return o.lo[1] <= c.hi[1] && c.lo[1] <= o.hi[1] && o.lo[2] <= c.hi[2] && c.lo[2] <= o.hi[2];
                }, m->sScale, 1.0);
            // a fillet face's by its own search in (t, c) (`BallCrossingsOf`): a joint's crossing found from both pieces is
            // one point of the edge, kept once; its (u, v) the face's at the point
            if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map)) {
                const BallSearch ball{*m->surface};
                Pierces out = movedPierces(&ball, [](const BSplineMap::Crossing &, const BSplineMap::Crossing &) { return true; }, 1.0, 1.0);
                for (size_t i = 0; i < out.at.size(); ++i)
                    out.uv[i] = m->ToUV(PointOn(e, out.at[i]));
                return out;
            }
            const auto at = [&](double t) { return f.At(PointOn(e, t)); };
            const ConeMap *cone = std::get_if<ConeMap>(&map);
            const auto nappe = [&](double t) {
                const Vector3 x = PointOn(e, t);
                return Norm(cone->frame.ToHV(x)) * std::cos(cone->halfAngle) - cone->frame.Height(x) * std::sin(cone->halfAngle);
            };
            std::array<std::vector<double>, stretches> c, derivative;
            std::vector<EdgeBreak> row;
            Pierces out;
            const auto take = [&] {
                SnapDoubleRoots(row, out.doubled);
                for (size_t j = 0; j < row.size(); ++j) {
                    const EdgeBreak &p = row[j];
                    const bool isChange = j + 1 < row.size() && p.y != 0.0 && row[j + 1].y != 0.0 && (p.y > 0.0) != (row[j + 1].y > 0.0);
                    if (p.y != 0.0 && !isChange)
                        continue;
                    const double x = isChange && row[j + 1].stretch == p.stretch ? MonotoneRoot(c[p.stretch], derivative[p.stretch], {p.x, row[j + 1].x}) : p.x;
                    const double a = (double)p.stretch / (double)stretches, b = (double)(p.stretch + 1) / (double)stretches;
                    double t = 0.5 * (a + b) + 0.5 * (b - a) * x;
                    const double h = (b - a) / 64.0, lo = std::max(a, t - h), hi = std::min(b, t + h);
                    if (cone && (nappe(lo) >= 0.0) != (nappe(hi) >= 0.0))
                        t = Bisected(nappe, lo, hi);
                    else if ((at(lo) >= 0.0) != (at(hi) >= 0.0))
                        t = Bisected(at, lo, hi);
                    if (out.at.empty() || t - out.at.back() > 1e-12)
                        out.at.push_back(t);
                }
                row.clear();
            };
            for (size_t k = 0; k < stretches; ++k) {
                const double a = (double)k / (double)stretches, b = (double)(k + 1) / (double)stretches;
                std::vector<double> values(degree + 1);
                bool isOn = true;
                double rounding = 0.0, size = 0.0;
                for (size_t j = 0; j <= degree; ++j) {
                    const Vector3 &x = nodes[k * (degree + 1) + j];
                    values[j] = f.At(x);
                    isOn = isOn && DistanceToSurface(map, x) <= PrecisionOf(e, x);
                    rounding = std::max(rounding, f.Rounding(x));
                    size = std::max(size, std::abs(values[j]));
                }
                if (isOn) {
                    take();
                    continue;
                }
                out.isLying = false;
                c[k] = ChebyshevOf(values);
                derivative[k] = ChebyshevDerivative(c[k]);
                // the polynomial's value adds the rounding of its degree + 1 terms to the equation's own
                rounding += (double)(degree + 1) * std::numeric_limits<double>::epsilon() * size;
                // |T_k| <= 1: a first coefficient above the others' magnitudes and the rounding keeps the stretch farther than its
                // rounding from zero, no root and no double root in it: its ends alone in the row
                static const Timer breaking("planex brep pierce breaks", false);
                std::vector<double> x{-1.0, 1.0};
                if (!(std::abs(c[k][0]) > MagnitudeSum(c[k].data(), c[k].size()) - std::abs(c[k][0]) + rounding)) {
                    Region timedBreaks(breaking);
                    x = MonotoneBreaks(derivative[k]);
                }
                const std::vector<double> y = ValuesAt(c[k], x);
                for (size_t j = 0; j < x.size(); ++j)
                    row.push_back({0.5 * (a + b) + 0.5 * (b - a) * x[j], y[j], rounding, k, x[j]});
            }
            take();
            return out;
        }

        // the sizes a point's distance from a surface is worked out in: its place from the surface's origin and that from the world's
        double ReachOf(const SurfaceMap &map, const Vector3 &p) {
            return std::visit([&](const auto &m) {
                if constexpr (requires { m.frame.Origin(); })
                    return Norm(m.frame.Origin()) + Norm(p - m.frame.Origin());
                else
                    return Norm(p);
            }, map);
        }

        // precision: the point's own; a face's border may be a fitted picture: known to the fit tolerance, its two sides to twice it
        bool IsOn(const Face3d &f, const Vector3 &p, double precision) {
            return IsWithin(f.Map(), p, precision) && (f.Locate(p) != Where::Outside || f.IsOnBorder(p, 2.0 * fitTolerance));
        }

        // a cylinder of a torus's minor radius whose axis is tangent to the torus's centre circle (in its mid-plane, at the
        // centre circle's radius from its centre) touches the torus along its own circle there: the pair's cut, a contact.
        // Within the two faces' stored tubes, exact for planex's own data
        bool IsTouchingAlongCircle(const Face3d &f, const Face3d &g) {
            const bool isCylinderFirst = std::holds_alternative<CylinderMap>(f.Map());
            const Face3d &cylinder = isCylinderFirst ? f : g, &torus = isCylinderFirst ? g : f;
            if (!std::holds_alternative<CylinderMap>(cylinder.Map()) || !std::holds_alternative<TorusMap>(torus.Map()))
                return false;
            const CylinderMap &c = std::get<CylinderMap>(cylinder.Map());
            const TorusMap &t = std::get<TorusMap>(torus.Map());
            const double within = f.Tolerance() + g.Tolerance();
            const Vector3 a = c.frame.Normal(), z = t.frame.Normal(), o = c.frame.Origin() - t.frame.Origin(), foot = o - a * Dot(o, a);
            if (!(std::abs(c.radius - t.minorRadius) <= within && std::abs(Dot(foot, z)) <= within && std::abs(Norm(foot) - t.majorRadius) <= within &&
                  c.radius * std::abs(Dot(a, z)) <= within))
                return false;
            // the surfaces also cross along a curve through the circle's two points in the torus's mid-plane's normal
            // direction, on both sides of the circle's plane: the circle is the whole cut only where the faces lie on its
            // two sides (their tight boxes' corners)
            const Vector3 at = t.frame.Origin() + foot;
            const auto reach = [&](const Face3d &face) {
                const BBox3 box = face.TightBox();
                std::array<double, 2> out{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
                for (int k = 0; k < 8; ++k) {
                    const double d = Dot(Vector3{k & 1 ? box.hi.x : box.lo.x, k & 2 ? box.hi.y : box.lo.y, k & 4 ? box.hi.z : box.lo.z} - at, a);
                    out = {std::min(out[0], d), std::max(out[1], d)};
                }
                return out;
            };
            const std::array<double, 2> onCylinder = reach(cylinder), onTorus = reach(torus);
            return (onCylinder[0] >= -within && onTorus[1] <= within) || (onCylinder[1] <= within && onTorus[0] >= -within);
        }

        // a flat face on one side of another's plane, by its box laid in its own plane, farther off than two faces' boxes may
        // be: planes parallel to the last digits cross in a line without digits, and along the axes a slanted face's box
        // reaches far past it
        bool IsBeside(const Face3d &flat, const Face3d &other) {
            const PlaneMap *plane = std::get_if<PlaneMap>(&other.Map());
            if (!plane || !std::holds_alternative<PlaneMap>(flat.Map()))
                return false;
            const BBox box = flat.Domain().Box();
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            for (const Vertex &corner : {Vertex{box.x0, box.y0}, Vertex{box.x1, box.y0}, Vertex{box.x0, box.y1}, Vertex{box.x1, box.y1}}) {
                const double height = Dot(flat.PointAt(corner) - plane->frame.Origin(), plane->frame.Normal());
                lo = std::min(lo, height);
                hi = std::max(hi, height);
            }
            return lo > fitTolerance || hi < -fitTolerance;
        }

        // a plane at a sphere's radius from its centre touches it at one point: the pair's cut, a point contact. Within the
        // two faces' stored tubes, exact for planex's own data
        bool IsTouchingAtPoint(const Face3d &f, const Face3d &g) {
            const bool isPlaneFirst = std::holds_alternative<PlaneMap>(f.Map());
            const Face3d &plane = isPlaneFirst ? f : g, &sphere = isPlaneFirst ? g : f;
            if (!std::holds_alternative<PlaneMap>(plane.Map()) || !std::holds_alternative<SphereMap>(sphere.Map()))
                return false;
            const AxisSystem &p = std::get<PlaneMap>(plane.Map()).frame;
            const SphereMap &s = std::get<SphereMap>(sphere.Map());
            return std::abs(std::abs(Dot(s.frame.Origin() - p.Origin(), p.Normal())) - s.radius) <= f.Tolerance() + g.Tolerance();
        }

        // each point once, with the precision it is known to: two within the lesser known one's precision are one, the better
        // known one's place kept
        class Junctions {
            private:
                std::vector<Vector3> points;
                std::vector<bool> isFork;
                std::vector<double> precisions;
                std::vector<std::vector<std::pair<bool, uint32_t>>> foundOn;
                std::vector<std::vector<FaceUV>> uvs;

            public:
                // a point replaced drops the (u, v)s of the one before
                size_t Add(const Vector3 &p, bool fork, double precision) {
                    for (size_t k = 0; k < points.size(); ++k)
                        if (Norm(points[k] - p) <= std::max(precisions[k], precision)) {
                            isFork[k] = isFork[k] || fork;
                            if (precision < precisions[k]) {
                                points[k] = p;
                                precisions[k] = precision;
                                uvs[k].clear();
                            }
                            return k;
                        }
                    points.push_back(p);
                    isFork.push_back(fork);
                    precisions.push_back(precision);
                    foundOn.emplace_back();
                    uvs.emplace_back();
                    return points.size() - 1;
                }
                // p's (u, v) on a face, kept only where p is the junction's point
                void Known(size_t k, const Vector3 &p, const FaceUV &uv) {
                    if (points[k] == p)
                        uvs[k].push_back(uv);
                }
                void FoundOn(size_t k, bool isOfA, uint32_t edge) {
                    if (std::find(foundOn[k].begin(), foundOn[k].end(), std::pair{isOfA, edge}) == foundOn[k].end())
                        foundOn[k].emplace_back(isOfA, edge);
                }
                const Vector3 &At(size_t k) const { return points[k]; }
                bool IsFork(size_t k) const { return isFork[k]; }
                double Precision(size_t k) const { return precisions[k]; }
                size_t Size() const { return points.size(); }
                const std::vector<Vector3> &Points() const { return points; }
                const std::vector<bool> &Forks() const { return isFork; }
                const std::vector<double> &Precisions() const { return precisions; }
                const std::vector<std::vector<std::pair<bool, uint32_t>>> &FoundOn() const { return foundOn; }
                const std::vector<std::vector<FaceUV>> &UVs() const { return uvs; }
        };

        // a plane pair's plane is known only to its rounding: its branch's first point off the pair's own other surface by
        // more than the fit tolerance, if any
        std::optional<Vector3> OffOther(const FlatCut &cut, const std::vector<SeededPiece> &pieces) {
            for (const SeededPiece &piece : pieces)
                for (const Vertex &q : piece.uv)
                    if (!(std::abs(cut.DistanceToOther(q.x, q.y)) <= fitTolerance))
                        return cut.Point(q.x, q.y);
            return std::nullopt;
        }

        // a span below the band is no stretch of a cut: a shared point lies beside the end of a traced run (a seam beside
        // the turn line). Refused for now, so that it shows wherever it comes up
        std::optional<std::pair<double, Vector3>> ShortSpan(const FlatCut &cut, const std::vector<SeededPiece> &pieces) {
            for (const SeededPiece &piece : pieces)
                for (size_t k = 0; k + SeededPiece::degree < piece.uv.size(); k += SeededPiece::degree) {
                    double length = 0.0;
                    for (size_t j = k; j < k + SeededPiece::degree; ++j)
                        length += Norm(cut.Point(piece.uv[j + 1].x, piece.uv[j + 1].y) - cut.Point(piece.uv[j].x, piece.uv[j].y));
                    if (length < shortSpan)
                        return std::pair{length, cut.Point(piece.uv[k].x, piece.uv[k].y)};
                }
            return std::nullopt;
        }

        // the pair's cut from seed to seed (its junctions); two cones or cylinders whose difference is a pair of planes: the
        // flat face's cut with each plane, each plane's seeds the junctions nearer it than the other, the forks on both.
        // The pair's forks (their seed: the junction, none on neither face) events of its lines, one on neither face its
        // point added for its event. None where a cut is not clean or a point not placed: refused with its reason
        std::optional<std::vector<SeededPiece>> PiecesOf(const FlatCut &cut, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                                                         const std::vector<FoundEvent> &foundFolds, const std::optional<std::array<Quadric, 2>> &planes,
                                                         const std::vector<size_t> &between, const Junctions &junctions, std::string &why) {
            const auto renamed = [](SeededPiece piece, const std::vector<size_t> &own) {
                piece.start = piece.start == SeededPiece::none ? none : own[piece.start];
                piece.end = piece.end == SeededPiece::none ? none : own[piece.end];
                return piece;
            };
            const auto refused = [&](const std::optional<Vector3> &at) {
                why = at ? "a cut point not within the fit tolerance of both surfaces or with no place along its face, at " + PointText(*at) : "the cut of two faces is not clean";
                return std::nullopt;
            };
            const auto runsAlong = [&](const Vector3 &at) {
                why = "a cut that runs along the lines it is looked for on, through " + PointText(at) + ": not built yet";
                return std::nullopt;
            };
            const auto isShort = [&](const std::vector<SeededPiece> &pieces) {
                const std::optional<std::pair<double, Vector3>> span = ShortSpan(cut, pieces);
                if (span)
                    why = "a span of a cut only " + NumberText(span->first, 2) + " long (shorter than " + NumberText(shortSpan, 2) + "), at " + PointText(span->second);
                return span.has_value();
            };
            if (!planes) {
                std::vector<Vertex> seeds;
                for (const size_t g : between)
                    seeds.push_back(cut.ParametersOf(junctions.At(g)));
                std::vector<SeedFork> own;
                for (const SeedFork &f : forks) {
                    const size_t at = (size_t)(std::find(between.begin(), between.end(), f.seed) - between.begin());
                    if (f.seed == none || at == between.size()) {
                        own.push_back({seeds.size(), false, f.x, f.below, f.above});
                        seeds.push_back(cut.ParametersOf(f.x));
                    } else
                        own.push_back({at, true, f.x, f.below, f.above});
                }
                const SeededCut seeded = cut.SeededPieces(seeds, folds, own, foundFolds);
                if (seeded.unresolvedAt && !seeded.pieces) {
                    why = "a point of a cut next to a fork whose place on its line is not resolved (outside the fork's proven box, or no branch known on a "
                          "B-spline face), at " +
                          PointText(*seeded.unresolvedAt);
                    return std::nullopt;
                }
                if (!seeded.pieces && seeded.alongAt)
                    return runsAlong(*seeded.alongAt);
                if (!seeded.pieces)
                    return refused(seeded.unplacedAt);
                if (isShort(*seeded.pieces))
                    return std::nullopt;
                std::vector<SeededPiece> out;
                for (const SeededPiece &piece : *seeded.pieces)
                    out.push_back(renamed(piece, between));
                return out;
            }
            const std::array<FlatCut, 2> branches{cut.OnPlane((*planes)[0]), cut.OnPlane((*planes)[1])};
            std::vector<SeededPiece> out;
            for (size_t i = 0; i < 2; ++i) {
                std::vector<size_t> own;
                std::vector<Vertex> seeds;
                for (const size_t g : between)
                    if (junctions.IsFork(g) || branches[i].Gap(junctions.At(g)) <= branches[1 - i].Gap(junctions.At(g))) {
                        own.push_back(g);
                        seeds.push_back(cut.ParametersOf(junctions.At(g)));
                    }
                const std::optional<SpecialPoints> special = branches[i].SpecialPointsOf();
                const SeededCut branch = special ? branches[i].SeededPieces(seeds, special->folds, {}) : SeededCut{};
                if (!branch.pieces && branch.alongAt)
                    return runsAlong(*branch.alongAt);
                if (!branch.pieces)
                    return refused(branch.unplacedAt);
                if (const std::optional<Vector3> off = OffOther(cut, *branch.pieces))
                    return refused(off);
                if (isShort(*branch.pieces))
                    return std::nullopt;
                for (const SeededPiece &piece : *branch.pieces)
                    out.push_back(renamed(piece, own));
            }
            return out;
        }


        // the fit's refusal bar, the knots chosen against a hundredth of it: the SSI's tolerance, the band
        double FitTolerance() { return fitTolerance; }

        // the copy next to near of p's (u, v) on map: on a B-spline face the foot by Newton from near where it settles within
        // the fit of p, else (and on the closed-form maps) NearestCopy's
        Vertex CopyNear(const SurfaceMap &map, const Vector3 &p, const Vertex &near) {
            if (const BSplineMap *s = std::get_if<BSplineMap>(&map))
                if (const std::optional<Vertex> foot = s->FootNear(p, near, FitTolerance()))
                    return NearestCopy(map, *foot, near);
            return NearestCopy(map, p, near);
        }

        // what the copy after uv is found by: at a cone's tip the picture has no angle, the one a turn on is as near; the point beside it then
        const Vertex &Beside(const SurfaceMap &map, const Vertex &uv, const Vertex &beside) {
            const ConeMap *c = std::get_if<ConeMap>(&map);
            return c && Norm(uv) <= PointRounding(Norm(c->frame.Origin())) ? beside : uv;
        }

        // a span's points lie at tau_j = (1 - cos(pi j / degree)) / 2 of its own parameter: x = 1 - 2 tau in Chebyshev's
        struct SpanForm {
            std::vector<double> u, v;

            explicit SpanForm(const std::vector<Vertex> &span) {
                std::vector<double> us, vs;
                for (const Vertex &p : span) {
                    us.push_back(p.x);
                    vs.push_back(p.y);
                }
                u = ChebyshevOf(us);
                v = ChebyshevOf(vs);
            }
            Vertex At(double tau) const {
                const double x = 1.0 - 2.0 * tau;
                return {ChebyshevAt(u, x), ChebyshevAt(v, x)};
            }
        };

        // the piece cut in two at its middle: at the middle joint of its spans, a single span at its middle (resampled
        // exactly, a polynomial of the span's degree on half its range)
        std::array<SeededPiece, 2> Halves(const SeededPiece &piece) {
            std::array<SeededPiece, 2> out;
            if (piece.spans.size() >= 2) {
                const std::ptrdiff_t m = (std::ptrdiff_t)piece.spans.size() / 2;
                out[0].spans.assign(piece.spans.begin(), piece.spans.begin() + m);
                out[1].spans.assign(piece.spans.begin() + m, piece.spans.end());
                for (const size_t joint : piece.joints)
                    if ((std::ptrdiff_t)joint != m)
                        out[(std::ptrdiff_t)joint < m ? 0 : 1].joints.push_back((std::ptrdiff_t)joint < m ? joint : joint - (size_t)m);
            } else {
                const size_t d = piece.spans[0].size() - 1;
                const SpanForm whole(piece.spans[0]);
                for (size_t h = 0; h < 2; ++h)
                    for (size_t j = 0; j <= d; ++j) {
                        if (j == 0)
                            out[h].spans.emplace_back();
                        out[h].spans[0].push_back(whole.At(0.5 * ((double)h + 0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)d)))));
                    }
            }
            const Vertex middle = SpanForm(out[1].spans.front()).At(0.0);
            out[0].uv = {piece.uv.front(), middle};
            out[1].uv = {middle, piece.uv.back()};
            out[0].start = piece.start;
            out[1].end = piece.end;
            return out;
        }

        bool IsPoleOf(const SurfaceMap &map, const Vector3 &p) {
            const SphereMap *s = std::get_if<SphereMap>(&map);
            return s && Norm(s->frame.ToHV(p)) <= PointRounding(Norm(p));
        }

        // the picture of a cut that ends at a sphere's pole p, there: a pole has no angle, the cut leaves it along its tangent towards inner (a point of the cut beside
        // it), so its u is the tangent's. With s the arc length in space, in the pole's plane the cut is t s + k s^2 / 2 + j s^3 / 6 (t the tangent, k and j the second and third
        // derivatives' parts in that plane): its angle grows by (t x k) / 2, twice over by (t x j) / 3, its distance from the pole by s + O(s^3)
        struct PolePicture {
            Vertex uv, d1, d2;
        };
        std::optional<PolePicture> PoleLeft(const SurfaceMap &map, const SurfaceMap &a, const SurfaceMap &b, const Vector3 &p, const Vector3 &inner, const Vertex &near, bool isStart) {
            if (!IsPoleOf(map, p))
                return std::nullopt;
            const SphereMap &s = std::get<SphereMap>(map);
            const Vector3 way = isStart ? inner - p : p - inner;
            const std::optional<CutPoint> c = CutPointAt(a, b, p, way);
            if (!c)
                return std::nullopt;
            const double sign = Dot(c->tangent, way) < 0.0 ? -1.0 : 1.0, out = isStart ? 1.0 : -1.0;
            const auto flat = [&](const Vector3 &d) { return Vertex{Dot(d, s.frame.XDirection()), Dot(d, s.frame.YDirection())}; };
            const Vertex t = flat(c->tangent * sign), k = flat(c->curvature), j = flat(c->third * sign);
            const double isUp = s.frame.Height(p) < 0.0 ? -1.0 : 1.0;
            const double angle = std::atan2(t.y * out, t.x * out), turn = 2.0 * std::numbers::pi * s.radius, u = s.radius * angle;
            const Vertex c1{0.5 * s.radius * Cross(t, k), -isUp * out}, c2{s.radius * Cross(t, j) / 3.0, 0.0};
            const std::array<Vertex, 3> d = AlongArcLength(c1, c2, {0.0, 0.0});
            return PolePicture{{u + turn * std::round((near.x - u) / turn), isUp * 0.5 * std::numbers::pi * s.radius}, d[0], d[1]};
        }

        double DistanceTo(const Vertex &q, const std::vector<Edge> &curves) {
            double d = std::numeric_limits<double>::infinity();
            for (const Edge &e : curves)
                d = std::min(d, std::visit([&](const auto &c) { return c.Distance(q); }, e));
            return d;
        }

        // a line, else an arc, through from and to (closed: a circle) where every point lies on it within its own of known
        std::optional<std::vector<Edge>> ClosedForm(const std::vector<Vertex> &uv, const Vertex &from, const Vertex &to, bool isClosed, const std::vector<double> &known) {
            const auto isThroughAll = [&](const auto &off) {
                for (size_t k = 0; k < uv.size(); ++k)
                    if (!(off(uv[k]) <= known[k]))
                        return false;
                return true;
            };
            if (!isClosed) {
                const Line chord(from, to);
                if (isThroughAll([&](const Vertex &q) { return chord.Distance(q); }))
                    return std::vector<Edge>{chord};
            }
            const size_t n = uv.size();
            const Vertex a = uv.front(), b = isClosed ? uv[n / 3] : uv[n / 2], c = isClosed ? uv[2 * n / 3] : uv.back();
            const double det = 2.0 * Cross(b - a, c - a);
            if (det == 0.0)
                return std::nullopt;
            const double ab = Dot(b - a, b - a), ac = Dot(c - a, c - a);
            const Vertex centre = a + Vertex{(c - a).y * ab - (b - a).y * ac, (b - a).x * ac - (c - a).x * ab} * (1.0 / det);
            const double r = Norm(from - centre);
            if (!isThroughAll([&](const Vertex &q) { return std::abs(Norm(q - centre) - r); }))
                return std::nullopt;
            // an arc no higher over its chord than ten times what its points are known to is not told from a line
            if (!isClosed && Line(from, to).Distance(b) <= 10.0 * *std::max_element(known.begin(), known.end()))
                return std::nullopt;
            if (isClosed) {
                double area = 0.0;
                for (size_t k = 0; k < n; ++k)
                    area += Cross(uv[k] - centre, uv[(k + 1) % n] - centre);
                return std::vector<Edge>{Circle(centre, from, area > 0.0)};
            }
            return std::vector<Edge>{Arc(from, to, centre, Cross(to - from, uv[n / 2] - from) < 0.0)};
        }

        // the arc length along a curve in a face's (u, v), uvAt(t, near) at its parameters t, from the first break: on each
        // piece between two breaks the polynomials through its points at the Chebyshev points, halved where their last
        // coefficients pass a thousandth of the fit (the parameter's own error far below what the fit checks), their speed
        // integrated by Gauss-Legendre. A point's parameter then follows from where it lies on the cut alone, whichever
        // points the fit takes: chord lengths move with each point added and ring where the spacing changes
        class ArcLength {
            public:
                template <class At>
                ArcLength(const At &uvAt, const std::vector<double> &breaks, Vertex near, double fit) {
                    static Timer timing("planex brep cut arc length");
                    Region timed(timing);
                    for (size_t k = 0; k + 1 < breaks.size(); ++k)
                        Add(uvAt, breaks[k], breaks[k + 1], near, fit, 0);
                }

                double At(double t) const {
                    static Timer timing("planex brep cut arc length at", false);
                    Region timed(timing);
                    size_t k = 0;
                    while (k + 1 < pieces.size() && pieces[k].b <= t)
                        ++k;
                    const Piece &p = pieces[k];
                    return p.start + Integral(p, 1.0 - 2.0 * (t - p.a) / (p.b - p.a));
                }

                // the point at t, on the turn the curve has run to from its start
                Vertex UVAt(double t) const {
                    size_t k = 0;
                    while (k + 1 < pieces.size() && pieces[k].b <= t)
                        ++k;
                    const Piece &p = pieces[k];
                    const double x = 1.0 - 2.0 * (t - p.a) / (p.b - p.a);
                    return {ChebyshevAt(p.u, x), ChebyshevAt(p.v, x)};
                }

                // the first three derivatives along the arc length at t
                std::array<Vertex, 3> DerivativesAt(double t) const {
                    size_t k = 0;
                    while (k + 1 < pieces.size() && pieces[k].b <= t)
                        ++k;
                    const Piece &p = pieces[k];
                    const double x = 1.0 - 2.0 * (t - p.a) / (p.b - p.a);
                    // x runs against t: an odd derivative changes sign
                    return AlongArcLength(Vertex{ChebyshevAt(p.du, x), ChebyshevAt(p.dv, x)} * -1.0, {ChebyshevAt(p.ddu, x), ChebyshevAt(p.ddv, x)},
                                          Vertex{ChebyshevAt(p.dddu, x), ChebyshevAt(p.dddv, x)} * -1.0);
                }

            private:
                struct Piece {
                    double a = 0.0, b = 0.0, start = 0.0;
                    std::vector<double> du, dv, ddu, ddv, dddu, dddv, u, v;
                };
                std::vector<Piece> pieces;

                // from x to 1 in the piece's Chebyshev variable, 1 at its first break
                static double Integral(const Piece &p, double x) {
                    static constexpr std::array<double, 5> node{0.14887433898163121, 0.43339539412924719, 0.67940956829902441,
                                                                0.86506336668898451, 0.97390652851717172};
                    static constexpr std::array<double, 5> weight{0.29552422471475287, 0.26926671930999636, 0.21908636251598204,
                                                                  0.14945134915058059, 0.066671344308688138};
                    const double c = 0.5 * (x + 1.0), h = 0.5 * (1.0 - x);
                    double sum = 0.0;
                    for (size_t i = 0; i < node.size(); ++i)
                        for (const double y : {c - h * node[i], c + h * node[i]}) {
                            const double du = ChebyshevAt(p.du, y), dv = ChebyshevAt(p.dv, y);
                            sum += weight[i] * std::sqrt(du * du + dv * dv);
                        }
                    return h * sum;
                }

                template <class At>
                void Add(const At &uvAt, double a, double b, Vertex &near, double fit, int depth) {
                    const size_t d = SeededPiece::degree;
                    const Vertex from = near;
                    std::vector<double> u(d + 1), v(d + 1);
                    for (size_t j = 0; j <= d; ++j) {
                        near = uvAt(j == d ? b : a + (b - a) * 0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)d)), near);
                        u[j] = near.x;
                        v[j] = near.y;
                    }
                    const std::vector<double> cu = ChebyshevOf(u), cv = ChebyshevOf(v);
                    double tail = 0.0;
                    for (size_t k = d - 2; k <= d; ++k)
                        tail = std::max({tail, std::abs(cu[k]), std::abs(cv[k])});
                    // a curve whose (u, v) jumps settles nowhere: 1024 pieces, then the fit tells its miss
                    if (tail > 1e-3 * fit && depth < 20 && pieces.size() < 1024) {
                        near = from;
                        Add(uvAt, a, 0.5 * (a + b), near, fit, depth + 1);
                        Add(uvAt, 0.5 * (a + b), b, near, fit, depth + 1);
                        return;
                    }
                    const double start = pieces.empty() ? 0.0 : pieces.back().start + Integral(pieces.back(), -1.0);
                    const std::vector<double> du = ChebyshevDerivative(cu), dv = ChebyshevDerivative(cv);
                    const std::vector<double> ddu = ChebyshevDerivative(du), ddv = ChebyshevDerivative(dv);
                    pieces.push_back({a, b, start, du, dv, ddu, ddv, ChebyshevDerivative(ddu), ChebyshevDerivative(ddv), cu, cv});
                }
        };

        // the septic Hermite piece between two exact points over its own length: its parameter's span h set to the piece's
        // length until they agree to rounding. The points' derivatives are along the arc length; another h makes the piece
        // speed up or slow down, a curvature error that grows as h shrinks (the spans' arc length steps at their joints by
        // its rounding: knots closing in on a joint never met the curvature target, cone x torus seed 0). Where the rounds do
        // not close in, the piece bends too sharply to follow the cut yet: the cut's own length h between the two points
        double PieceLength(const PicturePoint &a, const PicturePoint &b, double h) {
            static Timer timing("planex brep fit piece length", false);
            Region timed(timing);
            static constexpr std::array<double, 5> node{0.14887433898163121, 0.43339539412924719, 0.67940956829902441, 0.86506336668898451,
                                                        0.97390652851717172};
            static constexpr std::array<double, 5> weight{0.29552422471475287, 0.26926671930999636, 0.21908636251598204, 0.14945134915058059,
                                                          0.066671344308688138};
            const double given = h;
            double last = std::numeric_limits<double>::infinity();
            for (int k = 0; k < 4; ++k) {
                const Curve<double, Vertex> c = SepticHermite({a.uv, b.uv}, {0.0, h}, {a.d1, b.d1}, {a.d2, b.d2}, {a.d3, b.d3});
                double length = 0.0;
                for (size_t i = 0; i < node.size(); ++i)
                    for (const double x : {-node[i], node[i]})
                        length += weight[i] * Norm(c.At(0.5 * h * (1.0 + x), 1));
                length *= 0.5 * h;
                const double moved = std::abs(length - h);
                const bool isSettled = moved <= 4.0 * std::numeric_limits<double>::epsilon() * h;
                h = length;
                if (isSettled)
                    break;
                if (!(moved < last || moved <= PointRounding(0.0) * h))
                    return given;
                last = moved;
            }
            return h;
        }

        // the cut's exact point near from (the tracer's point at t), or from itself where isShared (the shared point an end
        // lies on, its picture's and the cut's derivatives from near's side of it), on both surfaces a and b, in map (one of them): its picture with the derivatives along the picture's arc
        // length; where their normals are parallel (a touch) the spans' own (as exact as the spans: a thousandth of the
        // band). The guess taken in 3D, as the tracer gives it: a (u, v) read back may be another turn's (a cone's beyond
        // half a turn of its window). known: the shared point's (u, v)s on a and b where known (each B-spline
        // face's, from where the cut made the point or its one foot).
        // The (u, v)s known by construction go along, so no foot is searched for them: a B-spline surface's
        // Newton starts in map at the tracer's (u, v), on the face that traced the edge (traced) at its own picture's; the
        // picture takes the (u, v) the point was computed at; at a shared point only known is exact
        using EndUVs = std::array<std::optional<Vertex>, 2>;

        template <class At>
        PicturePoint ExactAt(const At &uvAt, const ArcLength &arc, const SurfaceMap &map, const SurfaceMap &a, const SurfaceMap &b, double t, const Vertex &near,
                             const Vector3 &from, bool isShared, const EndUVs &known, const Traced &traced) {
            static Timer timing("planex brep exact point"), guessing("planex brep exact point guess"), solving("planex brep exact point solve"),
                picturing("planex brep exact point picture");
            Region timed(timing);
            std::optional<Region> phase;
            phase.emplace(guessing);
            const Vertex guess = uvAt(t, near);
            const std::array<Vertex, 3> spans = arc.DerivativesAt(t);
            // on a knot line where the patches meet only tangent (their speeds differ) the partials of near's side
            const BSplineMap *spline = std::get_if<BSplineMap>(&map);
            const SurfacePartials s = spline ? spline->PartialsOnSide(guess, near) : Partials(map, guess);
            phase.emplace(solving);
            const Vector3 direction = s.u * spans[0].x + s.v * spans[0].y;
            const int own = &map == &a ? 0 : &map == &b ? 1 : -1;
            std::array<std::optional<Vertex>, 2> start{};
            if (!isShared && traced.curve)
                start[traced.isOfA ? 0 : 1] = MappedUVAt(*traced.curve, t);
            if (isShared)
                start = known;
            else if (own >= 0)
                start[(size_t)own] = guess;
            const std::optional<CutPoint> p = isShared ? CutPointAt(a, b, from, direction, start, ToXYZ(map, near) - from) : CutPointNear(a, b, from, direction, start);
            phase.emplace(picturing);
            if (!p)
                return {guess, spans[0], spans[1], spans[2], 1e-3 * fitTolerance};
            return own >= 0 && known[(size_t)own]    ? PictureAt(map, *p, NearestCopy(map, *known[(size_t)own], near), near, isShared)
                   : own >= 0 && p->uv[(size_t)own] ? PictureAt(map, *p, NearestCopy(map, *p->uv[(size_t)own], near), near, isShared)
                                                    : PictureOf(map, *p, near, isShared);
        }

        // a B-spline surface's or its offset's pole row whose point p is, within its rounding
        std::optional<BSplineMap::PoleRow> PoleRowAt(const SurfaceMap &map, const Vector3 &p) {
            const BSplineMap *m = std::get_if<BSplineMap>(&map);
            const OffsetMap *moved = std::get_if<OffsetMap>(&map);
            for (const BSplineMap::PoleRow &r : m ? m->PoleRows() : moved ? moved->PoleRows() : std::vector<BSplineMap::PoleRow>{})
                if (Norm(r.point - p) <= PointRounding(Norm(p)))
                    return r;
            return std::nullopt;
        }

        // the curve in map's (u, v) through the cut's exact points at the parameters gives (each the copy next to the one
        // before), its ends the shared points' copies (one point: closed, a loop inside the face) with the derivatives taken
        // at those points (two cuts tangent there leave them along one direction): a line, an arc or a circle
        // where every point and every exact point half way between two lies within a hundredth of fit of it (the target, as
        // the pieces': the two faces' pictures of one cut, each within fit, may lie twice fit apart), else septic Hermite pieces over
        // the arc length from each point's exact tangent, curvature and third derivative (a loop halved where its length is, so the split stays
        // put, where isHalved). The error chooses the knots: a point half way added where it misses its piece by more than a hundredth of fit;
        // eight times, then only where a point half way misses by more than fit, none below the shortest span (worst: the last round's largest
        // miss); none as well where a miss is not finite (points or lengths that are not numbers). known: per end its (u, v)s
        // on a and b where known (on a B-spline face's own edge the foot on the edge's picture; where
        // the cut made the point, else its one foot), else the shared point's copy
        template <class At, class Xyz>
        std::optional<std::vector<Edge>> FittedCurves(const At &uvAt, const Xyz &xyzAt, const ArcLength &arc, const SurfaceMap &map, const SurfaceMap &a,
                                                      const SurfaceMap &b, std::vector<double> at, const Vector3 &start, const Vector3 &end, const Vertex &near,
                                                      double fit, double &worst, bool isHalved, const std::array<bool, 2> &isAtFork,
                                                      const std::array<EndUVs, 2> &known, const Traced &traced = {},
                                                      const std::array<std::optional<PolePicture>, 2> &poles = {}) {
            static Timer timing("planex brep fitted curves");
            Region timed(timing);
            static Timer starting("planex brep fit first points"), halving("planex brep fit points between"), closing("planex brep fit closed form"),
                piecing("planex brep fit hermite"), drawing("planex brep fit spline edges"), missing("planex brep fit miss"), deciding("planex brep fit splits"),
                copying("planex brep fit end copies"), branching("planex brep fit fork branch");
            std::optional<Region> phase;
            phase.emplace(starting);
            // on the turn the arc length has followed the cut to: beside a pole u may run more than half a turn from one point to the
            // next, where the copy nearest the one before is a turn off (a cone's turns are counted about its axis in its window)
            const auto exactAt = [&](double t, const Vertex &from, const Vector3 &point, bool isShared, const EndUVs &end) {
                PicturePoint p = ExactAt(uvAt, arc, map, a, b, t, from, point, isShared, end, traced);
                if (!std::holds_alternative<ConeMap>(map))
                    p.uv = NearestCopy(map, p.uv, arc.UVAt(t));
                return p;
            };
            const double target = 0.01 * fit;
            // a line and an arc are taken for exact ever after (`PrecisionOf`)
            double size = 0.0;
            for (const double t : at)
                size = std::max(size, NormInf(uvAt(t, near)));
            // each point to its rounding, or to ten times its noise where the surfaces nearly touch: across the cut, along both of them
            const auto knownTo = [exact = PointRounding(size)](const PicturePoint &p) { return std::max(exact, 10.0 * p.noise); };
            // an end at a B-spline surface's pole: its place on the row (each a direction out of the pole) the tracer's, its derivatives left free on
            // both faces
            const std::array<bool, 2> isAtPole{PoleRowAt(a, start) || PoleRowAt(b, start), PoleRowAt(a, end) || PoleRowAt(b, end)};
            std::vector<PicturePoint> pts;
            for (size_t k = 0; k < at.size(); ++k) {
                if (const std::optional<PolePicture> *pole = k == 0 ? &poles[0] : k + 1 == at.size() ? &poles[1] : nullptr; pole && *pole) {
                    const double none = std::numeric_limits<double>::quiet_NaN();
                    const Vertex uv = k == 0 ? (*pole)->uv : NearestCopy(map, (*pole)->uv, pts.back().uv);
                    pts.push_back({uv, {none, none}, {none, none}, {none, none}, std::numeric_limits<double>::epsilon()});
                    continue;
                }
                const Vertex from = pts.empty() ? near : Beside(map, pts.back().uv, near);
                // at a fork the two surfaces touch: their normals give the cut neither a point nor a direction, the tracer does
                if ((k == 0 && (isAtFork[0] || isAtPole[0])) || (k + 1 == at.size() && (isAtFork[1] || isAtPole[1]))) {
                    const std::array<Vertex, 3> spans = arc.DerivativesAt(at[k]);
                    pts.push_back({uvAt(at[k], from), spans[0], spans[1], spans[2], 1e-3 * fitTolerance});
                } else
                    pts.push_back(exactAt(at[k], from, k == 0 ? start : k + 1 == at.size() ? end : xyzAt(at[k]), k == 0 || k + 1 == at.size(),
                                          k == 0 ? known[0] : k + 1 == at.size() ? known[1] : EndUVs{}));
            }
            phase.emplace(copying);
            // a pole (the map singular there, a sphere's) keeps the u its picture gave it, the v its shared point's
            const std::array<bool, 2> isPole{!std::isfinite(pts.front().d1.x), !std::isfinite(pts.back().d1.x)};
            const std::array<bool, 2> isFree{isPole[0] || isAtFork[0] || isAtPole[0], isPole[1] || isAtFork[1] || isAtPole[1]};
            const int own = &map == &a ? 0 : &map == &b ? 1 : -1;
            const std::optional<Vertex> ownFirst = own >= 0 ? known[0][(size_t)own] : std::nullopt, ownLast = own >= 0 ? known[1][(size_t)own] : std::nullopt;
            const Vertex first = ownFirst ? NearestCopy(map, *ownFirst, pts.front().uv) : NearestCopy(map, start, pts.front().uv);
            const Vertex last = ownLast ? NearestCopy(map, *ownLast, pts.back().uv) : NearestCopy(map, end, pts.back().uv);
            const auto endUV = [&](const Vertex &traced, const Vertex &shared, bool isSingular, const Vector3 &point) {
                if (const std::optional<BSplineMap::PoleRow> r = PoleRowAt(map, point))
                    return r->isAlongU ? Vertex{traced.x, r->at} : Vertex{r->at, traced.y};
                return isSingular ? Vertex{traced.x, shared.y} : shared;
            };
            pts.front().uv = endUV(pts.front().uv, first, isPole[0], start);
            pts.back().uv = endUV(pts.back().uv, last, isPole[1], end);
            // two planes meet in a line
            if (std::holds_alternative<PlaneMap>(a) && std::holds_alternative<PlaneMap>(b)) {
                worst = 0.0;
                return std::vector<Edge>{Line(pts.front().uv, pts.back().uv)};
            }
            const bool isClosed = pts.front().uv == pts.back().uv;
            // a fork's branch the one towards the next exact point: its tangent and curvature exact (reversed at the end, the
            // piece runs into the fork)
            phase.emplace(branching);
            std::array<bool, 2> isBranch{false, false};
            for (const size_t end : {0, 1})
                if (poles[end]) {
                    PicturePoint &p = end == 0 ? pts.front() : pts.back();
                    p.d1 = poles[end]->d1;
                    p.d2 = poles[end]->d2;
                    isBranch[end] = true;
                }
            for (const bool isStart : {true, false})
                if (isAtFork[isStart ? 0 : 1]) {
                    const size_t k = isStart ? 0 : pts.size() - 1;
                    // towards the tracer's own direction there: the next exact point may lie past a sharp bend, nearer to the other branch
                    const Vertex d = arc.DerivativesAt(at[k])[0];
                    const SurfacePartials m = Partials(map, pts[k].uv);
                    std::optional<CutPoint> c = ForkBranch(a, b, isStart ? start : end, (isStart ? start : end) + (m.u * d.x + m.v * d.y) * (isStart ? 1.0 : -1.0));
                    if (!c)
                        continue;
                    c->tangent = c->tangent * (isStart ? 1.0 : -1.0);
                    const PicturePoint p = PictureOf(map, *c, pts[k].uv, true);
                    if (!std::isfinite(p.d1.x) || !std::isfinite(p.d2.x))
                        continue;
                    pts[k].d1 = p.d1;
                    pts[k].d2 = p.d2;
                    isBranch[isStart ? 0 : 1] = true;
                }
            // kept: per interval the exact point half way carried over from the round before (an interval not split keeps its
            // ends, so its point half way is the same)
            std::vector<std::optional<PicturePoint>> kept;
            // per round how many intervals miss by more than the fit
            std::vector<size_t> missed;
            for (int round = 0;; ++round) {
                phase.emplace(halving);
                // a free end's (a pole's, a fork's) derivatives extrapolated over the spans' arc length from the two points
                // inward, which the refinement brings closer each round; a fork's branch only its third
                for (const bool isStart : {true, false})
                    if (isFree[isStart ? 0 : 1]) {
                        const size_t k = isStart ? 0 : pts.size() - 1, i = isStart ? 1 : k - 1, j = isStart ? 2 : k - 2;
                        const double w = (arc.At(at[k]) - arc.At(at[i])) / (arc.At(at[i]) - arc.At(at[j]));
                        if (!isBranch[isStart ? 0 : 1]) {
                            pts[k].d1 = pts[i].d1 + (pts[i].d1 - pts[j].d1) * w;
                            pts[k].d2 = pts[i].d2 + (pts[i].d2 - pts[j].d2) * w;
                        }
                        pts[k].d3 = pts[i].d3 + (pts[i].d3 - pts[j].d3) * w;
                    }
                std::vector<Vertex> uv, middles;
                std::vector<double> length;
                for (size_t k = 0; k < pts.size(); ++k) {
                    uv.push_back(pts[k].uv);
                    length.push_back(k == 0 ? arc.At(at[0]) : length.back() + PieceLength(pts[k - 1], pts[k], arc.At(at[k]) - arc.At(at[k - 1])));
                }
                std::vector<PicturePoint> between;
                for (size_t k = 0; k + 1 < pts.size(); ++k) {
                    between.push_back(k < kept.size() && kept[k] ? *kept[k]
                                                                  : exactAt(0.5 * (at[k] + at[k + 1]), Beside(map, pts[k].uv, near), xyzAt(0.5 * (at[k] + at[k + 1])), false, EndUVs{}));
                    middles.push_back(between.back().uv);
                }
                phase.emplace(closing);
                std::vector<double> miss(between.size()), noise(between.size(), 0.0);
                std::vector<double> known;
                for (const PicturePoint &p : pts)
                    known.push_back(knownTo(p));
                std::optional<std::vector<Edge>> curves = ClosedForm(uv, uv.front(), uv.back(), isClosed, known);
                bool isExact = curves.has_value();
                for (size_t k = 0; curves && k < between.size(); ++k) {
                    miss[k] = DistanceTo(middles[k], *curves);
                    isExact = isExact && miss[k] <= knownTo(between[k]);
                }
                std::vector<Curve<double, Vertex>> pieces;
                size_t split = uv.size() - 1;
                if (!isExact) {
                    phase.emplace(piecing);
                    if (isClosed && isHalved)
                        for (split = 1; split + 2 < uv.size() && length[split + 1] <= 0.5 * length.back();)
                            ++split;
                    const auto hermite = [&](size_t from, size_t to) {
                        std::vector<Vertex> p, d1, d2, d3;
                        for (size_t k = from; k <= to; ++k) {
                            p.push_back(pts[k].uv);
                            d1.push_back(pts[k].d1);
                            d2.push_back(pts[k].d2);
                            d3.push_back(pts[k].d3);
                        }
                        return SepticHermite(p, {length.begin() + (std::ptrdiff_t)from, length.begin() + (std::ptrdiff_t)to + 1}, d1, d2, d3);
                    };
                    pieces.push_back(hermite(0, split));
                    if (split + 1 < uv.size())
                        pieces.push_back(hermite(split, uv.size() - 1));
                    phase.emplace(missing);
                    for (size_t k = 0; k < between.size(); ++k) {
                        const Curve<double, Vertex> &c = pieces[k < split ? 0 : 1];
                        const double u = c.Project(middles[k], length[k], length[k + 1]);
                        const Vertex off = c.At(u) - middles[k];
                        // near a sphere's pole a step in u is worth less and less in space
                        const SphereMap *ball = std::get_if<SphereMap>(&map);
                        miss[k] = ball ? Norm(Vertex{off.x * std::abs(std::cos(middles[k].y / ball->radius)), off.y}) : Norm(off);
                        // a miss within ten times the points' own noise is noise: a split for it only makes the next worse
                        noise[k] = 10.0 * std::max({pts[k].noise, pts[k + 1].noise, between[k].noise});
                    }
                }
                phase.emplace(deciding);
                std::vector<char> isSplit(between.size(), 0);
                worst = 0.0;
                for (size_t k = 0; k < between.size(); ++k) {
                    if (!std::isfinite(miss[k]))
                        return std::nullopt;
                    worst = std::max(worst, miss[k]);
                    isSplit[k] = pieces.empty() ? miss[k] > fit : miss[k] > (round < 8 ? std::max(target, noise[k]) : fit);
                    if (isSplit[k] && length[k + 1] - length[k] < 2.0 * shortSpan)
                        return std::nullopt;
                }
                // a bend too sharp for its interval is in one half of it, or beside the joint in two; where no half has gained in two
                // rounds the points lie on no smooth curve
                missed.push_back((size_t)std::ranges::count_if(miss, [&](double m) { return m > fit; }));
                if (round >= 8 && missed[(size_t)round] >= 4 * std::max<size_t>(1, missed[(size_t)round - 2]))
                    return std::nullopt;
                // graded next to a split: an interval beside a halved one is halved too where it would be more than twice as
                // long as the halves, so that the error changes gradually there (a long one left beside halved ones stood out
                // on its own, cone x torus seed 0); the starting spacing is left as it is
                for (bool isChanged = !pieces.empty(); isChanged;) {
                    isChanged = false;
                    const auto after = [&](size_t k) { return (length[k + 1] - length[k]) * (isSplit[k] ? 0.5 : 1.0); };
                    const auto isTooLong = [&](size_t k, size_t beside) { return isSplit[beside] && after(k) > 2.0 * after(beside); };
                    for (size_t k = 0; k < isSplit.size(); ++k)
                        if (!isSplit[k] && ((k > 0 && isTooLong(k, k - 1)) || (k + 1 < isSplit.size() && isTooLong(k, k + 1)))) {
                            isSplit[k] = 1;
                            isChanged = true;
                        }
                }
                std::vector<double> denser{at.front()};
                std::vector<PicturePoint> morePts{pts.front()};
                std::vector<std::optional<PicturePoint>> carried;
                for (size_t k = 0; k < between.size(); ++k) {
                    if (isSplit[k]) {
                        denser.push_back(0.5 * (at[k] + at[k + 1]));
                        morePts.push_back(between[k]);
                        carried.resize(carried.size() + 2);
                    } else
                        carried.push_back(between[k]);
                    denser.push_back(at[k + 1]);
                    morePts.push_back(pts[k + 1]);
                }
                if (denser.size() != at.size() && round < 40) {
                    at = std::move(denser);
                    pts = std::move(morePts);
                    kept = std::move(carried);
                    continue;
                }
                if (denser.size() != at.size() && worst > fit) {
                    return std::nullopt;
                }
                if (pieces.empty())
                    return curves;
                phase.emplace(drawing);
                std::vector<Edge> edges;
                for (const Curve<double, Vertex> &c : pieces) {
                    // a loop kept whole gets a node in its middle: a spline from a point to itself is empty
                    const std::vector<double> u = isClosed && pieces.size() == 1 ? std::vector<double>{c.First(), 0.5 * (c.First() + c.Last()), c.Last()}
                                                                                 : std::vector<double>{c.First(), c.Last()};
                    std::vector<Vertex> nodes;
                    for (const double x : u)
                        nodes.push_back(c.At(x));
                    edges.push_back(Edge(Spline::FromSepticPieces(c, u, nodes).front()));
                }
                return edges;
            }
        }

        // uvAt's (u, v), at an end on a sphere's pole the picture's own there
        template <class At>
        Vertex PoleOr(const SurfaceMap &map, const std::array<std::optional<PolePicture>, 2> &poles, const std::vector<double> &at, double t, const Vertex &from, const At &uvAt) {
            if (t == at.front() && poles[0])
                return poles[0]->uv;
            if (t == at.back() && poles[1])
                return NearestCopy(map, poles[1]->uv, from);
            return uvAt(t, from);
        }

        // a part of a piece (no joint inside) on the flat face from its spans: span s at tau the parameter s + tau; four
        // intervals a span to start, the targets add the rest; known: the ends' (u, v)s on the flat face and the other
        // (FittedCurves)
        std::optional<std::vector<Edge>> PartCurves(const FlatCut &cut, const SeededPiece &piece, const Vector3 &start, const Vector3 &end,
                                                    const std::array<bool, 2> &isAtFork, double fit, double &worst, const std::array<EndUVs, 2> &known) {
            const size_t last = piece.spans.size() - 1;
            std::vector<double> at;
            for (size_t s = 0; s <= last; ++s)
                for (size_t j = s == 0 ? 0 : 1; j <= 4; ++j)
                    at.push_back((double)s + (double)j / 4.0);
            std::vector<SpanForm> forms;
            for (const std::vector<Vertex> &span : piece.spans)
                forms.emplace_back(span);
            Vertex past;
            const auto uvAt = [&](double t, const Vertex &near) {
                const size_t s = std::min((size_t)t, last);
                return cut.OwnUV(forms[s].At(t - (double)s), Beside(cut.FlatFace().Map(), near, past));
            };
            const auto xyzAt = [&](double t) {
                const size_t s = std::min((size_t)t, last);
                const Vertex angular = forms[s].At(t - (double)s);
                return cut.Point(angular.x, angular.y);
            };
            std::vector<double> breaks;
            for (size_t s = 0; s <= last + 1; ++s)
                breaks.push_back((double)s);
            // the copies chained from a point past the start: a start on a seam has two, half a turn from a cone's window middle.
            // On a B-spline face the point's (u, v) is the cut's own, its copy the one nearest the window's middle as UVOf's
            const BBox window = cut.FlatFace().Domain().Box();
            const Vertex near = IsParametric(cut.FlatFace().Map())
                                    ? uvAt(at[1], {0.5 * (window.x0 + window.x1), 0.5 * (window.y0 + window.y1)})
                                    : cut.FlatFace().UVOf(xyzAt(at[1]));
            past = near;
            const SurfaceMap &flat = cut.FlatFace().Map();
            const std::array<std::optional<PolePicture>, 2> poles{isAtFork[0] ? std::nullopt : PoleLeft(flat, flat, cut.OtherFace().Map(), start, xyzAt(at[1]), near, true),
                                                                  isAtFork[1] ? std::nullopt : PoleLeft(flat, flat, cut.OtherFace().Map(), end, xyzAt(at[at.size() - 2]), near, false)};
            const auto uvThere = [&](double t, const Vertex &from) { return PoleOr(flat, poles, at, t, from, uvAt); };
            const ArcLength arc(uvThere, breaks, near, fit);
            return FittedCurves(uvThere, xyzAt, arc, flat, flat, cut.OtherFace().Map(), at, start, end, near, fit, worst, true, isAtFork, known, {}, poles);
        }

        // the piece apart at each joint (a B-spline face's patch border), its parts one after another: up to the first
        // refused, worst their largest. ends: the piece's start, its joints' points and its end; known: their (u, v)s on the flat face and the
        // other; per part its curves
        std::optional<std::vector<std::vector<Edge>>> CurvesOf(const FlatCut &cut, const SeededPiece &piece, const std::vector<Vector3> &ends,
                                                               const std::vector<EndUVs> &known, const std::array<bool, 2> &isAtFork, double fit, double &worst) {
            std::vector<size_t> at{0};
            at.insert(at.end(), piece.joints.begin(), piece.joints.end());
            at.push_back(piece.spans.size());
            const size_t parts = at.size() - 1;
            std::vector<std::vector<Edge>> out;
            for (size_t k = 0; k < parts; ++k) {
                SeededPiece part;
                part.spans.assign(piece.spans.begin() + (std::ptrdiff_t)at[k], piece.spans.begin() + (std::ptrdiff_t)at[k + 1]);
                double own = 0.0;
                std::optional<std::vector<Edge>> curves =
                    PartCurves(cut, part, ends[k], ends[k + 1], {k == 0 && isAtFork[0], k + 1 == parts && isAtFork[1]}, fit, own, {known[k], known[k + 1]});
                worst = std::max(worst, own);
                if (!curves)
                    return std::nullopt;
                out.push_back(std::move(*curves));
            }
            return out;
        }

        const char *KindOf(const SurfaceMap &map) {
            static constexpr const char *kinds[] = {"plane", "cylinder", "cone", "sphere", "torus", "fillet face", "B-spline face", "offset face", "side face"};
            return kinds[map.index()];
        }

        // a cut's end p on a B-spline face (isOfA: a's) found on one of the face's own edges: its (u, v) the foot on that
        // edge's picture (a seam's nearer one), by knowing; none on other faces (their ToUV exact past the border) or ends
        std::optional<Vertex> EndOnEdge(const Face3d &face, bool isOfA, const std::vector<std::pair<bool, uint32_t>> &foundOn, const Vector3 &p) {
            if (!std::holds_alternative<BSplineMap>(face.Map()))
                return std::nullopt;
            std::optional<Vertex> out;
            double nearest = std::numeric_limits<double>::infinity();
            for (const Edge &e : face.Domain().Edges().Edges())
                if (const Properties &q = PropsOf(e); q && q->edge3d && std::find(foundOn.begin(), foundOn.end(), std::pair{isOfA, *q->edge3d}) != foundOn.end()) {
                    const Vertex uv = ExactPointAtFraction(e, CourseFoot(face.Map(), e, p));
                    if (const double off = Norm(ToXYZ(face.Map(), uv) - p); off < nearest) {
                        nearest = off;
                        out = uv;
                    }
                }
            return out;
        }
    }

    std::vector<BSplineMap::Crossing> BSplinePiercesAlong(const Edge3d &e, const BSplineMap &map) {
        Pierces touches;
        return BSplinePiercesAlong(e, map, PiercePieces(e), touches);
    }

    // the fractions along the edge where it crosses the face's surface, inside the face, in order
    std::vector<double> FaceCrossings(const Edge3d &e, const Face3d &face) {
        std::vector<Vector3> nodes;
        for (size_t s = 0; s < pierceStretches; ++s)
            for (size_t j = 0; j <= pierceDegree; ++j)
                nodes.push_back(PointOn(e, Node((double)s / (double)pierceStretches, (double)(s + 1) / (double)pierceStretches, j, pierceDegree)));
        const Pierces found = PiercesAlong(e, nodes, PiercePieces(e), face.Map(), EquationOf(face.Map(), PointOn(e, 0.5)));
        std::vector<double> out;
        for (size_t i = 0; i < found.at.size(); ++i)
            if ((found.uv.empty() ? face.Locate(PointOn(e, found.at[i])) : face.LocateAt(found.uv[i])) != Where::Outside)
                out.push_back(found.at[i]);
        return out;
    }

    // the pairs whose boxes meet; their junctions first (each edge of one shape against each face of the other once, every
    // pair's forks), then each pair's pieces from its seeds: the junctions found on an edge of one of its faces through
    // the other and its forks; a fork of another pair where it lies on both faces (on a border of its own pair's)
    Cuts CutsOf(const Shape3d &a, const Shape3d &b, Contacts contacts) {
        static Timer timer("planex brep cut pieces");
        Region reg(timer);
        static const Timer starting("planex brep cut pair starts"), asking("planex brep cut pierce asks"), searching("planex brep cut pierce searches"),
            taking("planex brep cut pairs taken"), piecing("planex brep cut pairs pieces"), joining("planex brep cut pieces taken");
        std::optional<Region> phase;
        struct Pending {
            uint32_t a, b;
            FlatCut cut;
            std::vector<double> folds;
            std::vector<SeedFork> forks;
            std::vector<FoundEvent> foundFolds;
            std::optional<std::array<Quadric, 2>> planes;
            std::vector<Vector3> contactPoints;
            std::vector<ContactCurve> contacts;
            bool isTouchingAtPoint = false;
            Clock::duration spent{};
        };
        struct Touch {
            bool isOfA;
            uint32_t edge, face;
            Vector3 point;
            double t;
        };
        std::vector<Touch> touches;
        // the exact graze junctions, by edge (isOfA: a's) and the face it grazes; isContact: a point contact (Glue's); isEndOnly: a
        // fork, where a contact line may end but which it need not have on its way
        struct Graze {
            bool isOfA;
            uint32_t edge, face;
            size_t junction;
            bool isContact = false;
            bool isEndOnly = false;
        };
        std::vector<Graze> grazes;
        // a vertex of one shape (isOfA: a's) on a face of the other, its junction
        struct Resting {
            bool isOfA;
            uint32_t vertex, face;
            size_t junction;
        };
        std::vector<Resting> resting;
        Cuts out;
        std::vector<BBox3> boxesA, boxesB;
        for (const Face3d &f : a.Faces())
            boxesA.push_back(f.Box());
        for (const Face3d &f : b.Faces())
            boxesB.push_back(f.Box());
        Junctions junctions;
        // (a's face, b's face, junction)
        std::set<std::tuple<uint32_t, uint32_t, size_t>> seeds;
        // a file's data lies anywhere within the tolerance it was stored with: a vertex within its ball and
        // the face's slab of the surface is on it, and a run of the edge within its tube and the slab touches the surface:
        // a root at the end of such a run is the end's touch (its vertex asked directly), two roots about one a graze, one
        // touch at the slope's zero. planex's own entities have none: exact
        // an edge's pierce search through a face: none where every face of the edge touches it at a point (without
        // contacts), none where the face is the twin (`BSplineMap::IsSame`) of one of the edge's (lying on it by knowing);
        // the searches made beforehand (searchOf: by (of a, edge, face))
        const auto isTouchingAll = [&](const Shape3d &s, const Edge3d &e, const Face3d &onto) {
            return contacts != Contacts::every && !e.faces.empty() && std::all_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return IsTouchingAtPoint(s.Faces()[f], onto); });
        };
        const auto isTwin = [&](const Shape3d &s, const Edge3d &e, const Face3d &onto) {
            const BSplineMap *m = std::get_if<BSplineMap>(&onto.Map());
            return m && std::any_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) {
                const BSplineMap *own = std::get_if<BSplineMap>(&s.Faces()[f].Map());
                return own && own->IsSame(*m);
            });
        };
        const auto isSearched = [&](const Shape3d &s, uint32_t edge, const Shape3d &other, uint32_t face) {
            return !isTouchingAll(s, s.Edges()[edge], other.Faces()[face]) && !isTwin(s, s.Edges()[edge], other.Faces()[face]);
        };
        // isCulled: no piece of the edge reaches the face's box (`found` then holds only isLying)
        struct PierceSearch {
            Pierces found;
            std::exception_ptr raised;
            bool isCulled = false;
        };
        std::map<std::tuple<bool, uint32_t, uint32_t>, size_t> searchOf;
        std::vector<PierceSearch> searches;
        // a vertex's distance to a face's surface, found once (by (of a, vertex x the other's faces + face)), every edge
        // ending there comparing against its own precision
        struct Foot {
            std::optional<double> distance;
        };
        std::vector<Foot> feet[2] = {std::vector<Foot>(a.Vertices().size() * b.Faces().size()), std::vector<Foot>(b.Vertices().size() * a.Faces().size())};
        // a pierce follow-up's outcome, computed on threads (each reads the shapes, the searches and the feet) and taken in
        // order where its pair asks for it: an end resting on the face, the edge lying on it, a root's junction (with the
        // face's (u, v) where the search gave it), a touch; raised: where the follow-up one after another would raise
        struct PierceStep {
            enum class Kind { rest, lying, root, touch } kind = Kind::root;
            uint32_t v = 0;
            Vector3 x;
            double precision = 0.0, t = 0.0;
            std::optional<Vertex> uv;
        };
        struct PierceTask {
            bool isOfA = false;
            uint32_t edge = 0, face = 0;
            std::vector<PierceStep> steps;
            std::exception_ptr raised;
        };
        // an end on the face: its foot lies in the face's box, or it lies within 2 x fitTolerance of a border in it (`IsOn`):
        // a vertex farther from the box cannot be on the face; a culled search (not lying on the surface) whose ends are both
        // far from the face adds nothing
        const auto endPrecision = [&](const PierceTask &task, uint32_t v) {
            const Shape3d &s = task.isOfA ? a : b, &other = task.isOfA ? b : a;
            return std::max(PrecisionOf(s.Edges()[task.edge], s.Vertices()[v].point), s.Vertices()[v].tolerance + other.Faces()[task.face].Tolerance());
        };
        const auto isNear = [&](const PierceTask &task, uint32_t v) {
            const Shape3d &s = task.isOfA ? a : b, &other = task.isOfA ? b : a;
            const Vector3 &p = s.Vertices()[v].point;
            return other.Faces()[task.face].Box().Overlaps(BBox3{p, p}, std::max(endPrecision(task, v), 2.0 * fitTolerance));
        };
        const auto isAskingEnds = [&](const PierceTask &task) {
            const Shape3d &s = task.isOfA ? a : b, &other = task.isOfA ? b : a;
            const Edge3d &e = s.Edges()[task.edge];
            if (const auto asked = searchOf.find({task.isOfA, task.edge, task.face}); asked != searchOf.end()) {
                const PierceSearch &search = searches[asked->second];
                if (search.isCulled && !search.raised && !search.found.isLying && !isNear(task, e.start) && !isNear(task, e.end))
                    return false;
            }
            return !isTouchingAll(s, e, other.Faces()[task.face]);
        };
        const auto pierceSteps = [&](PierceTask &task) {
            static const Timer piercing("planex brep pierce taken"), culled("planex brep pierce follow-ups culled", false);
            Region pierced(piercing);
            const Shape3d &s = task.isOfA ? a : b, &other = task.isOfA ? b : a;
            const uint32_t edge = task.edge, face = task.face;
            const Edge3d &e = s.Edges()[edge];
            const Face3d &onto = other.Faces()[face];
            if (!isAskingEnds(task)) {
                if (!isTouchingAll(s, e, onto))
                    Profiler::Get().Record(culled, Clock::now(), Clock::now());
                return;
            }
            const double tube = e.tolerance + onto.Tolerance();
            // an end on the face is a root at the very end of a stretch, found or not by its rounding, and none where the
            // stretch runs on the surface: asked directly, and first, so the junction is the vertex's own point
            for (const uint32_t v : {e.start, e.end}) {
                if (!isNear(task, v))
                    continue;
                const Vector3 &p = s.Vertices()[v].point;
                const double precision = endPrecision(task, v), off = *feet[task.isOfA ? 0 : 1][v * other.Faces().size() + face].distance;
                // a whole ball's pole (its seam's end, no edge of the body) the cut passes within the fit of, not through it: the
                // cut's picture turns half round there
                if (off > precision && e.faces.size() == 1 && IsPoleOf(s.Faces()[e.faces[0]].Map(), p) &&
                    off <= fitTolerance * Norm(Cross(Normalized(onto.NormalAt(onto.UVOf(p))), std::get<SphereMap>(s.Faces()[e.faces[0]].Map()).frame.Normal())) &&
                    (onto.Locate(p) != Where::Outside || onto.IsOnBorder(p, 2.0 * fitTolerance)))
                    throw SeamInTheWay("a cut passes " + NumberText(off, 2) + " beside the pole of a ball, at " + PointText(p) + ": not built yet", task.isOfA, e.faces[0], p);
                if (off > precision)
                    continue;
                if (onto.Locate(p) != Where::Outside || onto.IsOnBorder(p, 2.0 * fitTolerance))
                    task.steps.push_back({PierceStep::Kind::rest, v, p, precision});
            }
            // an edge of a B-spline face whose twin (`BSplineMap::IsSame`) the face is: lying on it by knowing
            if (isTwin(s, e, onto)) {
                task.steps.push_back({PierceStep::Kind::lying});
                return;
            }
            const PierceSearch &search = searches[searchOf.at({task.isOfA, edge, face})];
            if (search.raised)
                std::rethrow_exception(search.raised);
            const Pierces &found = search.found;
            if (found.isLying)
                task.steps.push_back({PierceStep::Kind::lying});
            if (search.isCulled)
                return;
            const auto isOnSurface = [&] {
                for (int k = 0; k <= 16; ++k) {
                    const Vector3 x = PointOn(e, k / 16.0);
                    if (!IsWithin(onto.Map(), x, std::max(PrecisionOf(e, x), tube)))
                        return false;
                }
                return true;
            };
            // where the search does not settle: an edge within its precision of the surface lies in it (its 17 points, as
            // the analytic faces' nodes); else it grazes the face, left out, told
            if (found.isRunning) {
                if (!isOnSurface()) {
                    Warning() << "edge " + s.EdgeText(edge) + " touches face " + other.FaceText(face) + " without crossing it: left out";
                    return;
                }
                task.steps.push_back({PierceStep::Kind::lying});
                return;
            }
            const auto isWithinTube = [&](double t0, double t1) {
                if (tube == 0.0)
                    return false;
                for (int k = 0; k <= 16; ++k)
                    if (!IsWithin(onto.Map(), PointOn(e, t0 + (t1 - t0) * k / 16.0), tube))
                        return false;
                return true;
            };
            // a fitted edge's point lies on its faces' surfaces to its fit only: where they and the face meet, within that fit
            const auto met = [&](const Vector3 &x) {
                if (PrecisionOf(e, x) != fitTolerance)
                    return x;
                std::vector<const SurfaceMap *> maps{&onto.Map()};
                for (const uint32_t f : e.faces)
                    if (const SurfaceMap *own = &s.Faces()[f].Map(); own != maps.back())
                        maps.push_back(own);
                const Vector3 y = Snapped(maps, x);
                return Norm(y - x) <= fitTolerance ? y : x;
            };
            for (size_t r = 0; r < found.at.size(); ++r) {
                const double t = found.at[r];
                if (isWithinTube(0.0, t) || isWithinTube(t, 1.0))
                    continue;
                if (r + 1 < found.at.size() && isWithinTube(t, found.at[r + 1])) {
                    const double middle = 0.5 * (t + found.at[++r]);
                    const Vector3 x = TouchPoint(e, onto.Map(), middle).value_or(PointOn(e, middle));
                    if (IsOn(onto, x, std::max(PrecisionOf(e, x), tube)))
                        task.steps.push_back({PierceStep::Kind::touch, 0, x, 0.0, middle});
                    continue;
                }
                const Vector3 x = met(PointOn(e, t));
                if (!std::isfinite(x.x) || !std::isfinite(x.y) || !std::isfinite(x.z))
                    throw std::invalid_argument("a crossing of an edge with a face is not a number");
                // a root lies on the surface to the rounding of its distance: beside the world's origin more than the point's own
                if (const double precision = std::max(PrecisionOf(e, x), tube); IsOn(onto, x, std::max(precision, PointRounding(ReachOf(onto.Map(), x)))))
                    task.steps.push_back({PierceStep::Kind::root, 0, x, precision, 0.0, r < found.uv.size() ? std::optional<Vertex>(found.uv[r]) : std::nullopt});
            }
            for (const double t : found.doubled) {
                const Vector3 x = TouchPoint(e, onto.Map(), t).value_or(PointOn(e, t));
                if (IsOn(onto, x, std::max(PrecisionOf(e, x), tube)))
                    task.steps.push_back({PierceStep::Kind::touch, 0, x, 0.0, t});
            }
        };
        // a task's steps in order: each root and resting end a junction (the vertex's own point first), its seeds on the
        // edge's faces paired with the face
        const auto take = [&](const PierceTask &task) {
            const Shape3d &s = task.isOfA ? a : b;
            const Edge3d &e = s.Edges()[task.edge];
            const auto add = [&](const Vector3 &x, double precision) {
                const size_t k = junctions.Add(x, false, precision);
                junctions.FoundOn(k, task.isOfA, task.edge);
                for (const uint32_t f : e.faces)
                    seeds.emplace(task.isOfA ? f : task.face, task.isOfA ? task.face : f, k);
                return k;
            };
            for (const PierceStep &step : task.steps)
                if (step.kind == PierceStep::Kind::rest)
                    resting.push_back({task.isOfA, step.v, task.face, add(step.x, step.precision)});
                else if (step.kind == PierceStep::Kind::lying)
                    out.lying.push_back({task.edge, task.face, task.isOfA});
                else if (step.kind == PierceStep::Kind::touch)
                    touches.push_back({task.isOfA, task.edge, task.face, step.x, step.t});
                else {
                    const size_t k = add(step.x, step.precision);
                    if (step.uv)
                        junctions.Known(k, step.x, {!task.isOfA, task.face, *step.uv});
                }
            if (task.raised)
                std::rethrow_exception(task.raised);
        };
        std::vector<Pending> pending;
        std::set<std::pair<uint32_t, uint32_t>> cutPairs;
        std::set<std::tuple<uint32_t, uint32_t, size_t>> forksOf;
        std::set<std::pair<uint32_t, uint32_t>> touchingPairs;
        // asked at one point of the line inside both faces, from its middle on (a sphere's pole is none): where b's surface came to
        // a's other side the line would end in a crossing. A line on a face's border has no such point: an edge of that shape already
        const auto isThin = [&](const ContactCurve &c, uint32_t fa, uint32_t fb) {
            const Face3d &faceA = a.Faces()[fa], &faceB = b.Faces()[fb];
            const size_t count = c.points.size();
            size_t m = count / 2, asked = 0;
            for (; asked < count && (faceA.Locate(c.points[m]) != Where::Inside || faceB.Locate(c.points[m]) != Where::Inside); ++asked)
                m = (m + 1) % count;
            if (asked == count)
                return false;
            const Vector3 &x = c.points[m], along = Normalized(c.points[std::min(m + 1, count - 1)] - c.points[m > 0 ? m - 1 : 0]);
            const Vector3 na = Normalized(faceA.NormalAt(faceA.UVOf(x))) * (a.IsTurned(fa) ? -1.0 : 1.0), nb = Normalized(faceB.NormalAt(faceB.UVOf(x))) * (b.IsTurned(fb) ? -1.0 : 1.0);
            if ((Dot(na, nb) > 0.0) != (contacts == Contacts::thinTakenOff))
                return false;
            const Vector3 across = Normalized(Cross(na, along));
            const double bendA = NormalCurvatureAlong(faceA.Map(), x, na, across), bendB = NormalCurvatureAlong(faceB.Map(), x, na, across);
            if (std::abs(bendA - bendB) <= PointRounding(0.0) * (std::abs(bendA) + std::abs(bendB)))
                throw std::invalid_argument("face " + a.FaceText(fa) + " and face " + b.FaceText(fb) + " touch along a line through " + PointText(x) +
                                            " and bend alike across it: not built yet");
            return bendB < bendA;
        };
        const auto contactsOf = [&](const FlatCut &cut, uint32_t fa, uint32_t fb, bool mayTouchAlong) {
            if (contacts == Contacts::leftOut || (contacts != Contacts::every && !(cut.HasContactLines() && mayTouchAlong)))
                return std::vector<ContactCurve>{};
            if (contacts == Contacts::every)
                return cut.Contacts();
            std::vector<ContactCurve> out = cut.SurfaceContacts();
            std::erase_if(out, [&](const ContactCurve &c) { return c.points.size() < 2 || !isThin(c, fa, fb); });
            return out;
        };
        // the pairs whose boxes meet first, each reading only the two shapes: its
        // one-surface test, flat cut and special points (a contact traced off the other surface, `FlatCut::Contacts` on the
        // search's way to its prism mesh: refused); then the pierce searches the pairs ask for, in the order they ask;
        // then the pairs in order as one after another, adding the junctions from those results (an exception or a
        // refusal where the pairs one after another would meet it)
        struct PairStart {
            uint32_t fa = 0, fb = 0;
            bool isOneSurface = false;
            std::optional<FlatCut> cut;
            std::optional<SpecialPoints> special;
            std::optional<std::string> offContact;
            // the faces touch (`Touching`): the pair left uncut, told
            std::optional<std::string> touching;
            std::exception_ptr raised;
            Clock::duration spent{};
        };
        std::vector<PairStart> starts;
        for (uint32_t fa = 0; fa < (uint32_t)a.Faces().size(); ++fa)
            for (uint32_t fb = 0; fb < (uint32_t)b.Faces().size(); ++fb)
                if (boxesA[fa].Overlaps(boxesB[fb], fitTolerance) && !IsBeside(a.Faces()[fa], b.Faces()[fb]) && !IsBeside(b.Faces()[fb], a.Faces()[fa]))
                    starts.push_back({fa, fb});
        phase.emplace(starting);
        // each pair's start on threads (it reads the two shapes, writes its own start)
        ForEachOnThreads(starts.size(), [&](size_t q) {
            PairStart &p = starts[q];
            const Face3d &faceA = a.Faces()[p.fa], &faceB = b.Faces()[p.fb];
            const Clock::time_point began = Clock::now();
            try {
                p.isOneSurface = IsOnOneSurface(faceA, faceB);
                if (p.isOneSurface)
                    return;
                p.cut = FlatCut::Of(faceA, faceB, 256);
                try {
                    p.special = p.cut->SpecialPointsOf();
                } catch (const Touching &e) {
                    p.touching = e.what();
                } catch (const std::invalid_argument &e) {
                    p.offContact = e.what();
                }
            } catch (const Touching &e) {
                p.touching = e.what();
            } catch (...) {
                p.raised = std::current_exception();
            }
            p.spent = Clock::now() - began;
        });
        phase.emplace(asking);
        {
            std::set<std::pair<uint32_t, uint32_t>> asks[2];
            for (const PairStart &p : starts) {
                if (p.raised || (!p.isOneSurface && !p.touching && (p.offContact || !p.special)))
                    break;
                if (p.isOneSurface || p.touching)
                    continue;
                for (const uint32_t e : a.Faces()[p.fa].Edges3d())
                    if (asks[0].emplace(e, p.fb).second && isSearched(a, e, b, p.fb))
                        searchOf.emplace(std::tuple{true, e, p.fb}, searchOf.size());
                for (const uint32_t e : b.Faces()[p.fb].Edges3d())
                    if (asks[1].emplace(e, p.fa).second && isSearched(b, e, a, p.fa))
                        searchOf.emplace(std::tuple{false, e, p.fa}, searchOf.size());
            }
        }
        phase.emplace(searching);
        searches.resize(searchOf.size());
        {
            std::vector<std::tuple<bool, uint32_t, uint32_t>> asked(searchOf.size());
            for (const auto &[key, k] : searchOf)
                asked[k] = key;
            // each search's time as one with roots or one without; each distinct edge searched counted once; an edge's
            // stretch nodes' points computed once, at its first search through a face that is not a B-spline's, its pieces
            // (`PiercePieces`) once. A search none of whose pieces' reaches meets the face's box grown by the tube (or by twice
            // the fit tolerance, `IsOn`'s border) finds no pierce on the face: culled, only whether the edge lies on the
            // surface asked (every node on it; out.lying takes such an edge off the face as well); a B-spline face's search
            // timed by the edge's course: a line, a round, a free B-spline, any other, a picture on a plane
            static const Timer rooted("planex brep pierce search with roots", false), rootless("planex brep pierce search without roots", false),
                edging("planex brep pierce search edges", false), pointing("planex brep pierce search edge points", false),
                culling("planex brep pierce searches culled", false);
            static const Timer byCourse[] = {Timer("planex brep pierce B-spline line"), Timer("planex brep pierce B-spline round"),
                                             Timer("planex brep pierce B-spline free"), Timer("planex brep pierce B-spline stretches"),
                                             Timer("planex brep pierce B-spline plane picture")};
            // per distinct edge searched its stretch nodes' points (where one of its searches is through a face that is not
            // a B-spline's) and its pieces, made on threads before its searches; then the searches on threads (each writes
            // its own), the nodes' failure raised by each search that reads them, the pieces' by each
            struct EdgeOwn {
                bool isOfA = false;
                uint32_t edge = 0;
                bool isNodesAsked = false;
                std::vector<Vector3> nodes;
                std::vector<PiercePiece> pieces;
                std::exception_ptr nodesRaised, piecesRaised;
            };
            std::vector<EdgeOwn> owns;
            std::map<std::pair<bool, uint32_t>, size_t> ownOf;
            std::vector<size_t> ownOfSearch(asked.size());
            for (size_t k = 0; k < asked.size(); ++k) {
                const auto &[isOfA, edge, face] = asked[k];
                const auto [at, isNew] = ownOf.emplace(std::pair{isOfA, edge}, owns.size());
                if (isNew)
                    owns.push_back({isOfA, edge});
                ownOfSearch[k] = at->second;
                owns[at->second].isNodesAsked = owns[at->second].isNodesAsked || HasEquation((isOfA ? b : a).Faces()[face].Map());
            }
            ForEachOnThreads(owns.size(), [&](size_t i) {
                EdgeOwn &own = owns[i];
                const Edge3d &e = (own.isOfA ? a : b).Edges()[own.edge];
                const Clock::time_point began = Clock::now();
                try {
                    if (own.isNodesAsked) {
                        for (size_t s = 0; s < pierceStretches; ++s)
                            for (size_t j = 0; j <= pierceDegree; ++j)
                                own.nodes.push_back(PointOn(e, Node((double)s / (double)pierceStretches, (double)(s + 1) / (double)pierceStretches, j, pierceDegree)));
                        Profiler::Get().Record(pointing, began, Clock::now());
                    }
                } catch (...) {
                    own.nodesRaised = std::current_exception();
                }
                try {
                    own.pieces = PiercePieces(e);
                } catch (...) {
                    own.piecesRaised = std::current_exception();
                }
                const Clock::time_point now = Clock::now();
                Profiler::Get().Record(edging, now, now);
            });
            ForEachOnThreads(asked.size(), [&](size_t k) {
                const auto &[isOfA, edge, face] = asked[k];
                const Face3d &onto = (isOfA ? b : a).Faces()[face];
                const Edge3d &e = (isOfA ? a : b).Edges()[edge];
                const EdgeOwn &own = owns[ownOfSearch[k]];
                const std::vector<Vector3> &nodes = own.nodes;
                const std::vector<PiercePiece> &pieces = own.pieces;
                const Clock::time_point began = Clock::now();
                try {
                    if (own.nodesRaised && HasEquation(onto.Map()))
                        std::rethrow_exception(own.nodesRaised);
                    if (own.piecesRaised)
                        std::rethrow_exception(own.piecesRaised);
                    const double margin = std::max(e.tolerance + onto.Tolerance(), 2.0 * fitTolerance);
                    searches[k].isCulled = std::none_of(pieces.begin(), pieces.end(), [&](const PiercePiece &p) { return p.reach.Overlaps(onto.Box(), margin); });
                    if (!searches[k].isCulled) {
                        std::optional<Region> course;
                        const Spline3d *picture = std::get_if<Spline3d>(&e.curve);
                        if (std::holds_alternative<BSplineMap>(onto.Map()))
                            course.emplace(byCourse[e.IsLine()                                                     ? 0
                                                    : e.Round()                                                    ? 1
                                                    : std::holds_alternative<FreeSpline3d>(e.curve)                ? 2
                                                    : picture && std::holds_alternative<PlaneMap>(picture->map) ? 4
                                                                                                                   : 3]);
                        searches[k].found = PiercesAlong(e, nodes, pieces, onto.Map(), EquationOf(onto.Map(), PointOn(e, 0.5)));
                    } else
                        searches[k].found.isLying = HasEquation(onto.Map()) &&
                                                    std::all_of(nodes.begin(), nodes.end(), [&](const Vector3 &x) { return DistanceToSurface(onto.Map(), x) <= PrecisionOf(e, x); });
                } catch (...) {
                    searches[k].raised = std::current_exception();
                }
                const Clock::time_point now = Clock::now();
                Profiler::Get().Record(searches[k].isCulled ? culling : searches[k].found.at.empty() && searches[k].found.doubled.empty() ? rootless : rooted, began, now);
            });
        }
        phase.emplace(taking);
        // the pierce follow-ups the pairs ask for, in the order they ask (up to the first pair that ends the taking: raised,
        // off contact, no special points), their ends' distances and steps on threads, each taken where its pair asks
        std::vector<PierceTask> tasks;
        std::vector<std::pair<size_t, size_t>> tasksOf(starts.size());
        {
            std::set<std::pair<uint32_t, uint32_t>> asked[2];
            for (size_t q = 0; q < starts.size(); ++q) {
                const PairStart &start = starts[q];
                tasksOf[q] = {tasks.size(), tasks.size()};
                if (start.raised)
                    break;
                if (start.isOneSurface || start.touching)
                    continue;
                if (start.offContact || !start.special)
                    break;
                for (const uint32_t e : a.Faces()[start.fa].Edges3d())
                    if (asked[0].emplace(e, start.fb).second)
                        tasks.push_back({true, e, start.fb});
                for (const uint32_t e : b.Faces()[start.fb].Edges3d())
                    if (asked[1].emplace(e, start.fa).second)
                        tasks.push_back({false, e, start.fa});
                tasksOf[q].second = tasks.size();
            }
            std::vector<std::tuple<bool, uint32_t, uint32_t>> ends;
            std::set<std::tuple<bool, uint32_t, uint32_t>> isAsked;
            for (const PierceTask &task : tasks)
                if (isAskingEnds(task)) {
                    const Edge3d &e = (task.isOfA ? a : b).Edges()[task.edge];
                    for (const uint32_t v : {e.start, e.end})
                        if (isNear(task, v) && isAsked.emplace(task.isOfA, v, task.face).second)
                            ends.emplace_back(task.isOfA, v, task.face);
                }
            ForEachOnThreads(ends.size(), [&](size_t k) {
                const auto [isOfA, v, face] = ends[k];
                const Shape3d &s = isOfA ? a : b, &other = isOfA ? b : a;
                feet[isOfA ? 0 : 1][v * other.Faces().size() + face].distance = DistanceToSurface(other.Faces()[face].Map(), s.Vertices()[v].point);
            });
            ForEachOnThreads(tasks.size(), [&](size_t k) {
                try {
                    pierceSteps(tasks[k]);
                } catch (...) {
                    tasks[k].raised = std::current_exception();
                }
            });
        }
        for (size_t q = 0; q < starts.size(); ++q) {
            const PairStart &start = starts[q];
            const uint32_t fa = start.fa, fb = start.fb;
            if (start.raised)
                std::rethrow_exception(start.raised);
            const Face3d &faceA = a.Faces()[fa], &faceB = b.Faces()[fb];
            if (start.isOneSurface) {
                out.onOneSurface.emplace_back(fa, fb);
                continue;
            }
            if (start.touching) {
                Warning() << "face " + a.FaceText(fa) + " and face " + b.FaceText(fb) + " touch without crossing (" + *start.touching + "): left uncut";
                continue;
            }
            const std::optional<FlatCut> &cut = start.cut;
            if (start.offContact) {
                out.refused = *start.offContact;
                return out;
            }
            const std::optional<SpecialPoints> &special = start.special;
            if (!special) {
                out.refused = "the points of a cut where its two faces' normals are parallel are not isolated";
                return out;
            }
            for (size_t i = tasksOf[q].first; i < tasksOf[q].second; ++i)
                take(tasks[i]);
            // a cylinder touching a torus along a circle: a contact, its circle no cut to trace
            if (IsTouchingAlongCircle(faceA, faceB))
                continue;
            const std::optional<std::array<Quadric, 2>> planes = cut->PlanePair();
            const std::vector<Vector3> found = planes ? cut->Forks(*planes) : special->forks;
            std::vector<SeedFork> forks;
            for (size_t q = 0; q < found.size(); ++q) {
                const Vector3 &x = found[q];
                if (!std::isfinite(x.x) || !std::isfinite(x.y) || !std::isfinite(x.z))
                    throw std::invalid_argument("a fork of a cut is not a number");
                size_t junction = none;
                if (const double precision = PointRounding(Norm(x)); IsOn(faceA, x, precision) && IsOn(faceB, x, precision)) {
                    junction = junctions.Add(x, true, precision);
                    seeds.emplace(fa, fb, junction);
                    forksOf.emplace(fa, fb, junction);
                }
                if (!planes)
                    forks.push_back({junction, junction != none, x, special->forkBoxes[q][0], special->forkBoxes[q][1]});
            }
            pending.push_back({fa, fb, *cut, special->folds, forks, special->foundFolds, planes,
                               contacts == Contacts::every ? cut->ContactPointsOf(*special) : std::vector<Vector3>{},
                               contactsOf(*cut, fa, fb, planes || !special || special->mayTouchAlong), IsTouchingAtPoint(faceA, faceB), start.spent});
            if (!pending.back().contacts.empty())
                touchingPairs.emplace(fa, fb);
            cutPairs.emplace(fa, fb);
        }
        // two faces that touch along a line touch at its end the edge of theirs it leaves them by: known there, though the
        // edge's own search may not have told it (its distance from the other face above the equation's rounding)
        for (const Pending &p : pending)
            for (const ContactCurve &c : p.contacts)
                for (int side = 0; !c.isClosed && side < 2; ++side) {
                    const ContactEnd &end = c.ends[side];
                    const Vector3 &here = side == 0 ? c.points.front() : c.points.back();
                    const double period = p.cut.LinesPeriod();
                    const auto isAtEnd = [&](const Vector3 &x) {
                        double at = p.cut.LineCoordinateOf(p.cut.ParametersOf(x));
                        if (period > 0.0)
                            at += period * std::round((0.5 * (end.lo + end.hi) - at) / period);
                        return at >= end.lo && at <= end.hi;
                    };
                    std::optional<Touch> nearest;
                    bool isTold = false;
                    for (const bool isOfA : {true, false}) {
                        const Shape3d &own = isOfA ? a : b, &other = isOfA ? b : a;
                        const uint32_t face = isOfA ? p.a : p.b, onto = isOfA ? p.b : p.a;
                        const std::vector<uint32_t> edges = own.Faces()[face].Edges3d();
                        const auto isEdge = [&](uint32_t e) { return std::ranges::find(edges, e) != edges.end(); };
                        isTold = isTold || std::ranges::any_of(touches, [&](const Touch &t) { return t.isOfA == isOfA && t.face == onto && isEdge(t.edge) && isAtEnd(t.point); }) ||
                                 std::ranges::any_of(resting, [&](const Resting &r) {
                                     return r.isOfA == isOfA && r.face == onto && isAtEnd(own.Vertices()[r.vertex].point) &&
                                            std::ranges::any_of(edges, [&](uint32_t e) { return own.Edges()[e].start == r.vertex || own.Edges()[e].end == r.vertex; });
                                 });
                        const SurfaceMap &surface = other.Faces()[onto].Map();
                        for (const uint32_t e : edges) {
                            // an edge that lies on the other face touches it all along: the line runs on it, it leaves by another
                            if (std::ranges::any_of(out.lying, [&](const LyingEdge &l) { return l.isOfA == isOfA && l.edge == e && l.face == onto; }))
                                continue;
                            const double t = own.Edges()[e].NearestFraction(here);
                            const std::optional<Vector3> x = TouchPoint(own.Edges()[e], surface, t, true);
                            if (x && isAtEnd(*x) && DistanceToSurface(surface, *x) <= PrecisionOf(own.Edges()[e], *x) && (!nearest || Norm(*x - here) < Norm(nearest->point - here)))
                                nearest = Touch{isOfA, e, onto, *x, t};
                        }
                    }
                    if (!isTold && nearest)
                        touches.push_back(*nearest);
                }
        // a point on an edge of a and on an edge of b lies on every face of either: it seeds each pair of them, also where the search through one of two faces
        // that share the edge did not find it (a root on their common border)
        for (size_t k = 0; k < junctions.FoundOn().size(); ++k)
            for (const auto &[isOfA, edge] : junctions.FoundOn()[k])
                for (const auto &[isOtherOfA, on] : junctions.FoundOn()[k])
                    if (isOfA && !isOtherOfA)
                        for (const uint32_t f : a.Edges()[edge].faces)
                            for (const uint32_t g : b.Edges()[on].faces)
                                seeds.emplace(f, g, k);
        // an edge tangent to the other face's surface runs through a fork of the cut of one of its own faces with that face,
        // or only grazes. The fork: the nearest; the two are one point computed twice, a thousandfold rounding of its size
        // apart at most; farther off refused where that own face's surface touches the other's at the edge's point, else no
        // fork of this place. A graze lies on both surfaces, so on the cut of each own face whose surface crosses the other's
        // there: its vertex on the edge and that cut's end. Unit normals parallel within a thousandfold rounding: the
        // surfaces touch there, no cut through it. A graze where an own face lies on one surface with a face of the other
        // shape that holds the point: the two outlines touch there, a shared point. Else a point contact: left out, with the
        // contacts a shared point
        for (const Touch &touch : touches) {
            const Edge3d &edge = (touch.isOfA ? a : b).Edges()[touch.edge];
            const std::vector<uint32_t> &own = edge.faces;
            const Shape3d &other = touch.isOfA ? b : a;
            const double precision = PrecisionOf(edge, touch.point);
            const auto isSeedOf = [&](uint32_t f, size_t k) { return seeds.contains(touch.isOfA ? std::tuple{f, touch.face, k} : std::tuple{touch.face, f, k}); };
            const SurfaceMap &onto = other.Faces()[touch.face].Map();
            const auto pairOf = [&](uint32_t f) { return touch.isOfA ? std::pair{f, touch.face} : std::pair{touch.face, f}; };
            const auto isTouching = [&](uint32_t f) {
                const SurfaceMap &map = (touch.isOfA ? a : b).Faces()[f].Map();
                return Norm(Cross(Normalized(Normal(map, ToUV(map, touch.point))), Normalized(Normal(onto, ToUV(onto, touch.point))))) <= PointRounding(0.0);
            };
            const auto nearest = [&](const auto &isAsked) {
                size_t fork = none;
                for (size_t k = 0; k < junctions.Size(); ++k)
                    if (junctions.IsFork(k) && std::any_of(own.begin(), own.end(), [&](uint32_t f) { return isAsked(f, k); }) &&
                        (fork == none || Norm(junctions.At(k) - touch.point) < Norm(junctions.At(fork) - touch.point)))
                        fork = k;
                return fork;
            };
            size_t fork = nearest(isSeedOf);
            if (fork != none && Norm(junctions.At(fork) - touch.point) > PointRounding(Norm(touch.point))) {
                fork = nearest([&](uint32_t f, size_t k) { return forksOf.contains({pairOf(f).first, pairOf(f).second, k}) && isTouching(f); });
                if (fork != none) {
                    out.refused = "an edge tangent to a face at " + PointText(touch.point) + " lies " + NumberText(Norm(junctions.At(fork) - touch.point), 2) +
                                  " off the nearest point where the two faces' cut crosses itself, at " + PointText(junctions.At(fork));
                    return out;
                }
            }
            if (fork == none) {
                const bool isShared = std::any_of(out.onOneSurface.begin(), out.onOneSurface.end(), [&](const std::pair<uint32_t, uint32_t> &pair) {
                    const auto [f, g] = touch.isOfA ? pair : std::pair{pair.second, pair.first};
                    return std::count(own.begin(), own.end(), f) > 0 && IsOn(other.Faces()[g], touch.point, precision);
                });
                std::vector<uint32_t> crossing;
                for (const uint32_t f : own)
                    if (cutPairs.contains(pairOf(f)) && !isTouching(f))
                        crossing.push_back(f);
                if (!isShared && crossing.empty() && contacts != Contacts::every && std::none_of(own.begin(), own.end(), [&](uint32_t f) { return touchingPairs.contains(pairOf(f)); }))
                    continue;
                // a contact line of the two faces ends at the graze: its point on a spline edge as well
                const std::optional<Vector3> x = TouchPoint(edge, onto, touch.t, std::ranges::any_of(own, [&](uint32_t f) { return touchingPairs.contains(pairOf(f)); }));
                // a graze whose point of contact is not built for the edge's kind (a spline edge): left out, told
                if (!x) {
                    Warning() << "edge " + (touch.isOfA ? a : b).EdgeText(touch.edge) + " touches face " + other.FaceText(touch.face) + " at " +
                                     PointText(touch.point) + " without crossing it: left out";
                    continue;
                }
                const size_t k = junctions.Add(*x, false, precision);
                grazes.push_back({touch.isOfA, touch.edge, touch.face, k, !isShared && crossing.empty()});
                for (const uint32_t f : crossing) {
                    const auto [fa, fb] = pairOf(f);
                    seeds.emplace(fa, fb, k);
                }
                continue;
            }
            for (const uint32_t f : own)
                seeds.emplace(touch.isOfA ? f : touch.face, touch.isOfA ? touch.face : f, fork);
            out.atForks.push_back({touch.edge, touch.isOfA, fork});
            // the same point the end of a contact line of a face of the edge (a wall that runs on smoothly into a fillet)
            if (std::ranges::any_of(own, [&](uint32_t f) { return touchingPairs.contains(pairOf(f)); }))
                grazes.push_back({touch.isOfA, touch.edge, touch.face, fork, false, true});
        }
        // an edge that lies in such a face on a stretch only (a pocket's wall ends at its bottom, the block's edge runs on): between two shared points
        // next to each other on the edge, its 17 points on the face, the middle one inside it (or on its seam, `LocateAt`)
        // the shared points on an edge with their places, once for all the faces it may lie in; only those in all its own faces' boxes asked
        struct OnEdge {
            size_t junction;
            double at, off;
            bool isStart, isEnd;
        };
        std::map<std::pair<bool, uint32_t>, std::vector<OnEdge>> onEdges;
        const auto placesOn = [&](bool isOfA, uint32_t edge) -> const std::vector<OnEdge> & {
            const auto [it, isNew] = onEdges.try_emplace({isOfA, edge});
            if (!isNew)
                return it->second;
            const Shape3d &s = isOfA ? a : b;
            const Edge3d &e = s.Edges()[edge];
            for (size_t k = 0; k < junctions.Size(); ++k) {
                const Vector3 &p = junctions.At(k);
                // the largest a face's tolerance may be (a file's)
                const double most = std::max({PrecisionOf(e, p), junctions.Precision(k), fitTolerance});
                if (!std::all_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) { return s.Faces()[f].Box().Overlaps(BBox3{p, p}, most); }))
                    continue;
                // the edge's own ends by knowing (a closed edge's start its end as well)
                const double toStart = Norm(PointOn(e, 0.0) - p), toEnd = Norm(PointOn(e, 1.0) - p);
                const bool isStart = toStart <= most, isEnd = toEnd <= most;
                const double t = isStart || isEnd ? 0.0 : e.NearestFraction(p), off = isStart || isEnd ? std::min(toStart, toEnd) : Norm(PointOn(e, t) - p);
                if (off <= most)
                    it->second.push_back({k, t, off, isStart, isEnd});
            }
            return it->second;
        };
        for (const PierceTask &task : tasks) {
            const Shape3d &s = task.isOfA ? a : b;
            const Edge3d &e = s.Edges()[task.edge];
            const Face3d &onto = (task.isOfA ? b : a).Faces()[task.face];
            if (!IsParametric(onto.Map()) || std::any_of(out.lying.begin(), out.lying.end(), [&](const LyingEdge &l) {
                    return l.edge == task.edge && l.face == task.face && l.isOfA == task.isOfA;
                }))
                continue;
            std::vector<double> at;
            const std::vector<OnEdge> &places = placesOn(task.isOfA, task.edge);
            if (places.size() < 2 && !std::any_of(places.begin(), places.end(), [](const OnEdge &x) { return x.isStart && x.isEnd; }))
                continue;
            for (const OnEdge &x : places) {
                const Vector3 &p = junctions.At(x.junction);
                const double precision = std::max({PrecisionOf(e, p), junctions.Precision(x.junction), onto.Tolerance()});
                if (x.off > precision || !IsOn(onto, p, precision))
                    continue;
                if (x.isStart)
                    at.push_back(0.0);
                if (x.isEnd)
                    at.push_back(1.0);
                if (!x.isStart && !x.isEnd)
                    at.push_back(x.at);
            }
            std::sort(at.begin(), at.end());
            for (size_t k = 0; k + 1 < at.size(); ++k) {
                bool isLying = at[k + 1] - at[k] > 1e-9;
                for (int j = 1; isLying && j < 16; ++j) {
                    const Vector3 x = PointOn(e, at[k] + (at[k + 1] - at[k]) * j / 16.0);
                    isLying = IsOn(onto, x, std::max(PrecisionOf(e, x), e.tolerance + onto.Tolerance())) && (j != 8 || onto.Locate(x) == Where::Inside);
                }
                if (isLying)
                    out.lying.push_back({task.edge, task.face, task.isOfA, at[k], at[k + 1]});
            }
        }
        // every pair's seeds and pieces first (each reads the junctions, none adds one), then taken in order: up to the
        // first that raised or was refused
        phase.emplace(piecing);
        std::vector<std::vector<size_t>> betweens(pending.size());
        std::vector<std::optional<std::vector<SeededPiece>>> piecesOf(pending.size());
        std::vector<std::string> whys(pending.size());
        std::vector<std::exception_ptr> raised(pending.size());
        std::vector<std::optional<std::string>> touching(pending.size());
        std::vector<Clock::duration> spentPieces(pending.size());
        ForEachOnThreads(pending.size(), [&](size_t q) {
            const Pending &p = pending[q];
            const Face3d &faceA = a.Faces()[p.a], &faceB = b.Faces()[p.b];
            const Clock::time_point began = Clock::now();
            try {
                for (size_t k = 0; k < junctions.Size(); ++k)
                    if (seeds.contains({p.a, p.b, k}) ||
                        (junctions.IsFork(k) && IsOn(faceA, junctions.At(k), junctions.Precision(k)) && IsOn(faceB, junctions.At(k), junctions.Precision(k))))
                        betweens[q].push_back(k);
                // a plane touching a sphere at a point: a point contact, no cut to trace
                piecesOf[q] = p.isTouchingAtPoint ? std::optional(std::vector<SeededPiece>{})
                                                  : PiecesOf(p.cut, p.folds, p.forks, p.foundFolds, p.planes, betweens[q], junctions, whys[q]);
            } catch (const Touching &e) {
                touching[q] = e.what();
                piecesOf[q] = std::vector<SeededPiece>{};
            } catch (...) {
                raised[q] = std::current_exception();
            }
            spentPieces[q] = Clock::now() - began;
        });
        phase.emplace(joining);
        for (size_t q = 0; q < pending.size(); ++q) {
            if (raised[q])
                std::rethrow_exception(raised[q]);
            const Pending &p = pending[q];
            // the faces' cut is an edge of one of them that lies in the other: known, no touch to tell
            if (touching[q] && std::any_of(out.lying.begin(), out.lying.end(), [&](const LyingEdge &l) {
                    const std::vector<uint32_t> &own = (l.isOfA ? a : b).Edges()[l.edge].faces;
                    return l.face == (l.isOfA ? p.b : p.a) && std::count(own.begin(), own.end(), l.isOfA ? p.a : p.b) > 0;
                }))
                continue;
            if (touching[q]) {
                Warning() << "face " + a.FaceText(p.a) + " and face " + b.FaceText(p.b) + " touch without crossing (" + *touching[q] + "): left uncut";
                continue;
            }
            const Face3d &faceA = a.Faces()[p.a], &faceB = b.Faces()[p.b];
            const std::vector<size_t> &between = betweens[q];
            const std::string &why = whys[q];
            std::optional<std::vector<SeededPiece>> &pieces = piecesOf[q];
            if (!pieces) {
                // two shared points of the pair within twice the fit of each other, one on a seam and the other not on it
                for (const size_t i : between)
                    for (const size_t j : between)
                        if (i != j && Norm(junctions.At(i) - junctions.At(j)) <= 2.0 * fitTolerance)
                            for (const auto &on : junctions.FoundOn()[i])
                                if (const Edge3d &e = (on.first ? a : b).Edges()[on.second]; e.faces.size() == 1 && std::ranges::count(junctions.FoundOn()[j], on) == 0)
                                    throw SeamInTheWay(why, on.first, e.faces[0], junctions.At(i));
                out.refused = why;
                return out;
            }
            // a pair's own time (its start and its pieces) as one with a cut or one without
            {
                static const Timer cutting("planex brep pair with a cut", false), empty("planex brep pair without a cut", false);
                const Clock::time_point now = Clock::now();
                Profiler::Get().Record(pieces->empty() ? empty : cutting, now - (p.spent + spentPieces[q]), now);
            }
            // an edge of one shape lying in the other's face, drawn there as the cut of its own face and that face: its other face
            // flush with that face (the carried outline draws it), or the edge closed (drawn whole, the cut in halves). The pieces
            // that run along it go: piece and edge lie both within the fit tolerance of the two surfaces, so apart by it over the
            // sine of their angle. Any other piece of the pair stays (the rest of a circle an arc of which is the edge)
            for (const LyingEdge &l : out.lying) {
                const Edge3d &e = (l.isOfA ? a : b).Edges()[l.edge];
                const uint32_t onto = l.isOfA ? p.b : p.a, own = l.isOfA ? p.a : p.b;
                if (l.face != onto || std::find(e.faces.begin(), e.faces.end(), own) == e.faces.end())
                    continue;
                const bool isFlush = std::any_of(e.faces.begin(), e.faces.end(), [&](uint32_t f) {
                    return f != own && std::count(out.onOneSurface.begin(), out.onOneSurface.end(), l.isOfA ? std::pair{f, l.face} : std::pair{l.face, f}) > 0;
                });
                const bool isWhole = isFlush || e.start == e.end;
                if (!isWhole && std::ranges::all_of(e.faces, [&](uint32_t f) { return f == own; }))
                    continue;
                const auto isOnEdge = [&](size_t k) { return k != none && std::ranges::count(junctions.FoundOn()[k], std::pair{l.isOfA, l.edge}) > 0; };
                std::erase_if(*pieces, [&](const SeededPiece &s) {
                    if (!isWhole && !(isOnEdge(s.start) && isOnEdge(s.end)))
                        return false;
                    return std::ranges::all_of(std::array<size_t, 3>{1, 2, 3}, [&](size_t k) {
                        const Vertex &uv = s.uv[k * (s.uv.size() - 1) / 4];
                        const Vector3 q = p.cut.Point(uv.x, uv.y), na = Normalized(faceA.NormalAt(faceA.UVOf(q))), nb = Normalized(faceB.NormalAt(faceB.UVOf(q)));
                        return Norm(e.PointAtFraction(e.NearestFraction(q)) - q) * Norm(Cross(na, nb)) <= 2.0 * fitTolerance;
                    });
                });
            }
            out.pairs.push_back({p.a, p.b, p.cut, std::move(*pieces)});
            if (p.contacts.empty() && p.contactPoints.empty())
                continue;
            std::vector<ContactCurve> curves = p.contacts;
            // a contact along an edge of one of the two faces that lies in the other: no line inside a face, the edge itself is there (a
            // seam is none)
            for (const LyingEdge &l : out.lying) {
                const Edge3d &e = (l.isOfA ? a : b).Edges()[l.edge];
                if (contacts == Contacts::every || l.face != (l.isOfA ? p.b : p.a) || e.faces.size() != 2 || e.faces[0] == e.faces[1] ||
                    std::ranges::find(e.faces, l.isOfA ? p.a : p.b) == e.faces.end())
                    continue;
                std::erase_if(curves, [&](const ContactCurve &c) {
                    return std::ranges::all_of(std::array<size_t, 3>{1, 2, 3}, [&](size_t k) {
                        const Vector3 &q = c.points[k * (c.points.size() - 1) / 4];
                        return Norm(e.PointAtFraction(e.NearestFraction(q)) - q) <= 2.0 * fitTolerance;
                    });
                });
            }
            // an open end is the graze of an edge of one of the two faces on the other, or a vertex of one of them resting on
            // the other (a cylinder's seam vertex, a sphere's pole), the one whose place along the lines lies where
            // the end leaves the faces (round the face its turn nearest that stretch): one, else refused
            const double period = p.cut.LinesPeriod();
            for (ContactCurve &c : curves)
                for (int side = 0; !c.isClosed && side < 2; ++side) {
                    ContactEnd &end = c.ends[side];
                    std::vector<size_t> found;
                    const auto take = [&](size_t junction) {
                        double at = p.cut.LineCoordinateOf(p.cut.ParametersOf(junctions.At(junction)));
                        if (period > 0.0)
                            at += period * std::round((0.5 * (end.lo + end.hi) - at) / period);
                        if (at >= end.lo && at <= end.hi && std::find(found.begin(), found.end(), junction) == found.end())
                            found.push_back(junction);
                    };
                    for (const Graze &g : grazes) {
                        const std::vector<uint32_t> &own = g.isOfA ? faceA.Edges3d() : faceB.Edges3d();
                        if (g.face == (g.isOfA ? p.b : p.a) && std::find(own.begin(), own.end(), g.edge) != own.end())
                            take(g.junction);
                    }
                    for (const Resting &r : resting) {
                        const Shape3d &shape = r.isOfA ? a : b;
                        const std::vector<uint32_t> own = r.isOfA ? faceA.Edges3d() : faceB.Edges3d();
                        if (r.face == (r.isOfA ? p.b : p.a) && std::any_of(own.begin(), own.end(), [&](uint32_t e) {
                                return shape.Edges()[e].start == r.vertex || shape.Edges()[e].end == r.vertex;
                            }))
                            take(r.junction);
                    }
                    const Vector3 &here = side == 0 ? c.points.front() : c.points.back();
                    if (found.size() != 1) {
                        out.refused = "a contact of two faces ends at " + PointText(here) + (found.empty() ? " where no edge's touch with the other face was found"
                                                                                                           : " where two edges' touches with the other face lie");
                        return out;
                    }
                    end.junction = found.front();
                    const Vector3 &x = junctions.At(found.front());
                    const Vertex uv = p.cut.ParametersOf(x);
                    if (side == 0 && end.isOnBorder) {
                        c.uv.front() = uv;
                        c.points.front() = x;
                    } else if (side == 0) {
                        c.uv.insert(c.uv.begin(), uv);
                        c.points.insert(c.points.begin(), x);
                        for (ContactFoldMark &mark : c.folds)
                            ++mark.at;
                    } else if (end.isOnBorder) {
                        c.uv.back() = uv;
                        c.points.back() = x;
                    } else
                        c.Add(uv, x);
                }
            // a graze between a chain's ends: an edge of one face touching the other where the two faces touch, whose place
            // along the lines lies between two of its points (round the face its turn nearest them), or on a point's own
            // line (that point is the graze, computed twice: replaced); in one stretch, else refused. A junction two edges
            // graze (two seams through one point) is taken once
            for (const Graze &g : grazes) {
                const std::vector<uint32_t> &own = g.isOfA ? faceA.Edges3d() : faceB.Edges3d();
                if (g.isEndOnly || g.face != (g.isOfA ? p.b : p.a) || std::find(own.begin(), own.end(), g.edge) == own.end())
                    continue;
                const Vector3 &x = junctions.At(g.junction);
                const Vector3 na = Normalized(Normal(faceA.Map(), ToUV(faceA.Map(), x))), nb = Normalized(Normal(faceB.Map(), ToUV(faceB.Map(), x)));
                if (Norm(Cross(na, nb)) > PointRounding(0.0))
                    continue;
                const Vertex graze = p.cut.ParametersOf(x);
                const double at = p.cut.LineCoordinateOf(graze);
                const std::optional<std::pair<double, double>> bracket = p.cut.ContactBracketOf(graze);
                // along: the stretch's place along the graze's line, its ends' interpolated
                struct Place {
                    ContactCurve *curve;
                    size_t at;
                    bool isOnLine;
                    double turn, along;
                };
                std::vector<Place> found, folds;
                const auto alongOf = [&](const Vertex &uv) { return p.cut.IsAcrossCircles() ? uv.x : uv.y; };
                const auto nearAt = [&](double coordinate) { return period > 0.0 ? at + period * std::round((coordinate - at) / period) : at; };
                for (ContactCurve &c : curves) {
                    if (c.ends[0].junction == g.junction || c.ends[1].junction == g.junction ||
                        std::any_of(c.through.begin(), c.through.end(), [&](const std::pair<size_t, size_t> &t) { return t.second == g.junction; }))
                        continue;
                    const size_t n = c.points.size();
                    for (size_t k = 0; k + (c.isClosed ? 0 : 1) < n; ++k) {
                        const double lo = p.cut.LineCoordinateOf(c.uv[k]);
                        double hi = p.cut.LineCoordinateOf(c.uv[(k + 1) % n]);
                        if (k + 1 == n)
                            hi += period;
                        const double here = nearAt(0.5 * (lo + hi));
                        const double a0 = alongOf(c.uv[k]), a1 = alongOf(c.uv[(k + 1) % n]);
                        if (here == lo && (k > 0 || c.isClosed))
                            found.push_back({&c, k, true, here - at, a0});
                        else if (here > std::min(lo, hi) && here < std::max(lo, hi))
                            found.push_back({&c, k + 1, false, here - at, a0 + (a1 - a0) * ((here - lo) / (hi - lo))});
                    }
                    // a fold the chain's runs were joined at, whose box holds the graze's line
                    for (const ContactFoldMark &mark : c.folds) {
                        const double here = nearAt(0.5 * (mark.lo + mark.hi)), along = alongOf(c.uv[mark.at]);
                        if (here >= mark.lo && here <= mark.hi && (!bracket || (along >= bracket->first && along <= bracket->second)))
                            folds.push_back({&c, mark.at, true, here - at, along});
                    }
                }
                // the graze on the polynomial lines: in the stretch whose place along its line lies in its touch's bracket;
                // where its line does not tell the stretches apart (none holds it, or one touch's bracket holds the pair
                // meeting at a fold) on that fold, its point computed twice
                if (bracket && found.size() > 1)
                    found.erase(std::remove_if(found.begin(), found.end(), [&](const Place &place) {
                        return place.along < bracket->first || place.along > bracket->second;
                    }), found.end());
                if (found.size() != 1 && folds.size() > 1) {
                    out.refused = "an edge touches a contact of two faces at " + PointText(x) + " by more than one of its folds";
                    return out;
                }
                if (found.size() != 1 && folds.size() == 1)
                    found = folds;
                if (found.empty())
                    continue;
                if (found.size() > 1) {
                    out.refused = "an edge touches a contact of two faces at " + PointText(x) + " in more than one stretch of it";
                    return out;
                }
                const auto [c, k, isOnLine, turn, along] = found.front();
                if (isOnLine)
                    c->points[k] = x;
                else {
                    Vertex uv = p.cut.ParametersOf(x);
                    (p.cut.IsAcrossCircles() ? uv.y : uv.x) += turn;
                    c->uv.insert(c->uv.begin() + (std::ptrdiff_t)k, uv);
                    c->points.insert(c->points.begin() + (std::ptrdiff_t)k, x);
                    for (auto &[i, j] : c->through)
                        i += i >= k ? 1 : 0;
                    for (ContactFoldMark &mark : c->folds)
                        mark.at += mark.at >= k ? 1 : 0;
                }
                c->through.emplace_back(k, g.junction);
            }
            // a contact point on an edge of either face (a seam too: its domain holds it on its border, where Locate, the
            // face going on across its seam, says inside) is that edge's graze on the other face, its junction: no inner
            // vertex; none or two such grazes refused
            std::vector<Vector3> points;
            for (const Vector3 &x : p.contactPoints) {
                bool isOnEdge = false;
                std::vector<size_t> on;
                for (const bool isOfA : {true, false}) {
                    const Face3d &f = isOfA ? faceA : faceB;
                    if (planex2d::Locate(Planar{f.Domain().Edges(), Wire()}, f.UVOf(x)) != Where::Boundary)
                        continue;
                    isOnEdge = true;
                    const std::vector<uint32_t> own = f.Edges3d();
                    for (const Graze &g : grazes)
                        if (g.isOfA == isOfA && g.face == (isOfA ? p.b : p.a) && std::count(own.begin(), own.end(), g.edge) > 0 &&
                            std::find(on.begin(), on.end(), g.junction) == on.end())
                            on.push_back(g.junction);
                }
                if (!isOnEdge)
                    points.push_back(x);
                else if (on.size() != 1) {
                    out.refused = "a contact point of two faces at " + PointText(x) + " lies on an edge of one " +
                                  (on.empty() ? "where no edge's touch with the other face was found" : "where two edges' touches with the other face lie");
                    return out;
                }
            }
            if (!curves.empty() || !points.empty())
                out.contacts.push_back({p.a, p.b, std::move(curves), points});
        }
        // the cut of two faces runs from one shared point to another: a pierce ends it as often as the edge's own face uses the
        // edge (a seam twice), else the cut was lost. 2 fit: a point nearer to the edge's end or to the face's border is told by
        // the vertex or the edge there
        {
            std::map<std::pair<uint32_t, uint32_t>, const PairCut *> cutOf;
            for (const PairCut &pair : out.pairs)
                cutOf[{pair.a, pair.b}] = &pair;
            // per junction the other shape's face it lies inside
            std::map<size_t, std::map<uint32_t, bool>> isThrough;
            for (const auto &[fa, fb, k] : seeds) {
                if (junctions.IsFork(k) || junctions.FoundOn()[k].size() != 1 || std::ranges::count(out.onOneSurface, std::pair{fa, fb}) > 0)
                    continue;
                const auto [isOfA, edge] = junctions.FoundOn()[k].front();
                const Shape3d &own = isOfA ? a : b;
                const uint32_t from = isOfA ? fa : fb, onto = isOfA ? fb : fa;
                const Edge3d &e = own.Edges()[edge];
                const Vector3 &p = junctions.At(k);
                const auto [through, isNew] = isThrough[k].try_emplace(onto, false);
                if (isNew) {
                    const Face3d &face = (isOfA ? b : a).Faces()[onto];
                    // an edge that lies in the face, or in its surface with one of its own faces, goes through it nowhere: a root there is rounding
                    const bool isIn = std::ranges::any_of(out.lying, [&](const LyingEdge &l) { return l.isOfA == isOfA && l.edge == edge && l.face == onto; }) ||
                                      std::ranges::any_of(e.faces, [&](uint32_t f) { return std::ranges::count(out.onOneSurface, isOfA ? std::pair{f, onto} : std::pair{onto, f}) > 0; });
                    through->second = !isIn && std::min(Norm(PointOn(e, 0.0) - p), Norm(PointOn(e, 1.0) - p)) > 2.0 * fitTolerance && face.Locate(p) == Where::Inside && !face.IsOnBorder(p, 2.0 * fitTolerance);
                    if (through->second) {
                        const auto normalOf = [&](uint32_t f) { return Normalized(own.Faces()[f].NormalAt(own.Faces()[f].UVOf(p))); };
                        out.pierces.push_back({p, e.faces.size() == 2 && e.faces[0] != e.faces[1] && Norm(Cross(normalOf(e.faces[0]), normalOf(e.faces[1]))) > 1e-6});
                    }
                }
                if (!through->second)
                    continue;
                const auto uses = std::ranges::count_if(own.Faces()[from].Domain().Edges().Edges(), [&](const Edge &x) { return PropsOf(x) && PropsOf(x)->edge3d == edge; });
                size_t ends = 0;
                if (const auto pair = cutOf.find({fa, fb}); pair != cutOf.end())
                    for (const SeededPiece &piece : pair->second->pieces)
                        ends += (size_t)(piece.start == k) + (size_t)(piece.end == k);
                if (ends != (size_t)uses) {
                    out.refused = "the cut of face " + a.FaceText(fa) + " and face " + b.FaceText(fb) + " is lost at " + PointText(p) + ": not built yet";
                    return out;
                }
            }
        }
        // a point contact of an edge with a face's inside on no contact curve, and a vertex resting inside a face where no
        // cut piece, contact curve or edge lying on the face ends: that face's inner vertex
        if (contacts == Contacts::every) {
            std::set<size_t> onCurves;
            for (const PairCut &pair : out.pairs)
                for (const SeededPiece &piece : pair.pieces)
                    onCurves.insert({piece.start, piece.end});
            for (const PairContacts &pc : out.contacts)
                for (const ContactCurve &c : pc.curves) {
                    for (const ContactEnd &end : c.ends)
                        if (end.junction)
                            onCurves.insert(*end.junction);
                    for (const auto &[i, j] : c.through)
                        onCurves.insert(j);
                }
            for (const Graze &g : grazes) {
                const Face3d &touched = (g.isOfA ? b : a).Faces()[g.face];
                if (g.isContact && !onCurves.contains(g.junction) && touched.Locate(junctions.At(g.junction)) == Where::Inside)
                    out.touches.push_back({g.face, !g.isOfA, junctions.At(g.junction)});
            }
            for (const Resting &r : resting) {
                const Shape3d &own = r.isOfA ? a : b;
                const Face3d &touched = (r.isOfA ? b : a).Faces()[r.face];
                const bool isLyingEnd = std::any_of(out.lying.begin(), out.lying.end(), [&](const LyingEdge &l) {
                    const Edge3d &e = own.Edges()[l.edge];
                    return l.isOfA == r.isOfA && l.face == r.face && (e.start == r.vertex || e.end == r.vertex);
                });
                const bool isOnOneSurface = std::any_of(out.onOneSurface.begin(), out.onOneSurface.end(), [&](const std::pair<uint32_t, uint32_t> &pair) {
                    return (r.isOfA ? pair.second : pair.first) == r.face;
                });
                if (!isLyingEnd && !isOnOneSurface && !onCurves.contains(r.junction) && touched.Locate(junctions.At(r.junction)) == Where::Inside &&
                    std::none_of(out.touches.begin(), out.touches.end(), [&](const FaceTouch &t) { return t.face == r.face && t.isOfA != r.isOfA && t.point == junctions.At(r.junction); }))
                    out.touches.push_back({r.face, !r.isOfA, junctions.At(r.junction)});
            }
        }
        out.junctions = junctions.Points();
        out.isFork = junctions.Forks();
        out.precision = junctions.Precisions();
        out.foundOn = junctions.FoundOn();
        out.uvs = junctions.UVs();
        return out;
    }

}

namespace planex2d::ssi {

    std::optional<Vertex> UVOn(const std::vector<FaceUV> &uvs, bool isOfA, uint32_t face) {
        for (const FaceUV &u : uvs)
            if (u.isOfA == isOfA && u.face == face)
                return u.uv;
        return std::nullopt;
    }

    std::optional<Edge> CutPicture(const SurfaceMap &map, const SurfaceMap &a, const SurfaceMap &b, const SurfaceMap &guideMap, const Edge &guide,
                                   const Vector3 &start, const Vector3 &end, const Vertex &near, double fit, const std::array<bool, 2> &isAtFork) {
        const auto xyzAt = [&](double t) { return ToXYZ(guideMap, ExactPointAtFraction(guide, t)); };
        // the guide drawn on the same map: its own (u, v), no foot
        const auto uvAt = [&](double t, const Vertex &from) { return &map == &guideMap ? NearestCopy(map, ExactPointAtFraction(guide, t), from) : CopyNear(map, xyzAt(t), from); };
        // eight intervals to start: the fit adds points where its pieces miss
        std::vector<double> at;
        for (int k = 0; k <= 8; ++k)
            at.push_back((double)k / 8.0);
        const std::array<std::optional<PolePicture>, 2> poles{isAtFork[0] ? std::nullopt : PoleLeft(map, a, b, start, xyzAt(at[1]), near, true),
                                                              isAtFork[1] ? std::nullopt : PoleLeft(map, a, b, end, xyzAt(at[7]), near, false)};
        const auto uvThere = [&](double t, const Vertex &from) { return PoleOr(map, poles, at, t, from, uvAt); };
        const ArcLength arc(uvThere, {0.0, 1.0}, near, fit);
        double worst = 0.0;
        const std::optional<std::vector<Edge>> curves = FittedCurves(uvThere, xyzAt, arc, map, a, b, at, start, end, near, fit, worst, false, isAtFork, {}, {}, poles);
        if (!curves || curves->size() != 1)
            return std::nullopt;
        return curves->front();
    }

    // one span of a curve (a smooth stretch between its knots): its (u, v) at its parameters by the foot point (each the copy next
    // to the one before, the ends by knowing: the first given, the last the copy of closing where given), the derivatives along the parameter from the surface's partials
    // (X = S(u(t), v(t)) differentiated three times, solved in the tangent plane), septic Hermite over the intervals, one halved
    // where the exact point half way misses by more than a hundredth of fit (eight rounds), refused where a miss or a node's
    // distance from the surface exceeds fit
    std::optional<Edge> SpanPicture(const SurfaceMap &map, const Curve<double, Vector3> &curve, const Vertex &first, const std::optional<Vertex> &closing) {
        struct Picture {
            Vertex uv, d1, d2, d3;
        };
        const double fit = FitTolerance(), target = 0.01 * fit, t0 = curve.First(), t1 = curve.Last();
        const auto pictureAt = [&](double t, const Vertex &near) {
            const Vector3 x = curve.At(t);
            Vertex uv = t == t0 ? first : closing && t == t1 ? NearestCopy(map, *closing, near) : CopyNear(map, x, near);
            const SurfacePartials s = Partials(map, uv);
            const auto solve = [&](const Vector3 &r) {
                const double a = Dot(s.u, s.u), b = Dot(s.u, s.v), c = Dot(s.v, s.v), det = a * c - b * b;
                return Vertex{(Dot(r, s.u) * c - Dot(r, s.v) * b) / det, (a * Dot(r, s.v) - b * Dot(r, s.u)) / det};
            };
            const Vertex d1 = solve(curve.At(t, 1));
            const Vertex d2 = solve(curve.At(t, 2) - (s.uu * (d1.x * d1.x) + s.uv * (2.0 * d1.x * d1.y) + s.vv * (d1.y * d1.y)));
            const Vector3 bend = s.uu * (d1.x * d2.x) + s.uv * (d1.x * d2.y + d2.x * d1.y) + s.vv * (d1.y * d2.y);
            const Vector3 cube = s.uuu * (d1.x * d1.x * d1.x) + s.uuv * (3.0 * d1.x * d1.x * d1.y) + s.uvv * (3.0 * d1.x * d1.y * d1.y) + s.vvv * (d1.y * d1.y * d1.y);
            return std::pair{Picture{uv, d1, d2, solve(curve.At(t, 3) - bend * 3.0 - cube)}, Norm(ToXYZ(map, uv) - x)};
        };
        std::vector<double> at;
        std::vector<Picture> pts;
        for (int k = 0; k <= 8; ++k) {
            at.push_back(t0 + (t1 - t0) * (double)k / 8.0);
            const auto [p, off] = pictureAt(at.back(), pts.empty() ? first : pts.back().uv);
            if (!(off <= fit))
                return std::nullopt;
            pts.push_back(p);
        }
        Curve<double, Vertex> c;
        for (int round = 0;; ++round) {
            std::vector<Vertex> uv, d1, d2, d3;
            for (const Picture &p : pts) {
                uv.push_back(p.uv);
                d1.push_back(p.d1);
                d2.push_back(p.d2);
                d3.push_back(p.d3);
            }
            c = SepticHermite(uv, at, d1, d2, d3);
            std::vector<double> denser{at.front()};
            std::vector<Picture> morePts{pts.front()};
            double worst = 0.0;
            for (size_t k = 0; k + 1 < pts.size(); ++k) {
                const double t = 0.5 * (at[k] + at[k + 1]);
                const auto [m, off] = pictureAt(t, pts[k].uv);
                const double miss = Norm(c.At(t) - m.uv);
                if (!std::isfinite(miss) || !(off <= fit))
                    return std::nullopt;
                worst = std::max(worst, miss);
                if (miss > target) {
                    denser.push_back(t);
                    morePts.push_back(m);
                }
                denser.push_back(at[k + 1]);
                morePts.push_back(pts[k + 1]);
            }
            if (denser.size() == at.size())
                break;
            if (round == 8) {
                if (worst > fit)
                    return std::nullopt;
                break;
            }
            at = std::move(denser);
            pts = std::move(morePts);
        }
        const bool isClosed = pts.front().uv == pts.back().uv;
        const std::vector<double> u = isClosed ? std::vector<double>{c.First(), 0.5 * (c.First() + c.Last()), c.Last()} : std::vector<double>{c.First(), c.Last()};
        std::vector<Vertex> nodes;
        for (const double x : u)
            nodes.push_back(c.At(x));
        return Edge(Spline::FromSepticPieces(c, u, nodes).front());
    }

    // the pictures of a 3D curve lying on the surface, one edge per span between its knots (a rational circle's speed jumps at
    // its knots), each starting where the one before ended, from the first span's picture first; none where one span is
    // refused (the curve off the surface by more than the fit, or a picture missing its exact points by more)
    std::optional<std::vector<Edge>> CurvePicture(const SurfaceMap &map, const Curve<double, Vector3> &curve, const Vertex &first) {
        std::vector<double> at{curve.First()};
        for (size_t i = curve.degree + 1; i + curve.degree + 1 < curve.knots.size(); ++i)
            if (curve.knots[i] > at.back())
                at.push_back(curve.knots[i]);
        at.push_back(curve.Last());
        const bool isLoop = curve.At(curve.First()) == curve.At(curve.Last());
        std::vector<Edge> out;
        Vertex from = first;
        for (size_t k = 0; k + 1 < at.size(); ++k) {
            const std::optional<Edge> span = SpanPicture(map, at.size() == 2 ? curve : curve.Segment(at[k], at[k + 1]), from,
                                                         isLoop && k + 2 == at.size() ? std::optional<Vertex>(first) : std::nullopt);
            if (!span)
                return std::nullopt;
            from = ExactPointAtFraction(*span, 1.0);
            out.push_back(*span);
        }
        return out;
    }

    // the cut's round item 3: of one kind, each face's points within the band of the other's surface (5 by 5 over its
    // domain's box)
    bool IsOnOneSurface(const Face3d &a, const Face3d &b) {
        static Timer timing("planex brep one surface test");
        Region timed(timing);
        if (a.Map().index() != b.Map().index())
            return false;
        // two B-spline faces by knowing: their surfaces' definitions the same
        // else as the analytic faces: each face's points, 5 by 5 over its domain's box,
        // within rounding of the other's surface where their foot falls inside its parameter range (a B-spline surface ends
        // at its border), at least one such point each way
        if (const BSplineMap *m = std::get_if<BSplineMap>(&a.Map())) {
            if (m->IsSame(std::get<BSplineMap>(b.Map())))
                return true;
            const auto isOn = [](const Face3d &p, const Face3d &q) {
                const BSplineMap &onto = std::get<BSplineMap>(q.Map());
                const double U0 = onto.uKnots[onto.uDegree] * onto.uScale, U1 = onto.uKnots[onto.UCount()] * onto.uScale;
                const double V0 = onto.vKnots[onto.vDegree] * onto.vScale, V1 = onto.vKnots[onto.VCount()] * onto.vScale;
                const double inU = 1e-9 * (U1 - U0), inV = 1e-9 * (V1 - V0);
                const BBox box = p.Domain().Box();
                size_t counted = 0;
                for (int i = 0; i <= 4; ++i)
                    for (int j = 0; j <= 4; ++j) {
                        const Vector3 x = p.PointAt({box.x0 + (box.x1 - box.x0) * i / 4.0, box.y0 + (box.y1 - box.y0) * j / 4.0});
                        const Vertex foot = onto.ToUV(x);
                        if (!(foot.x > U0 + inU && foot.x < U1 - inU && foot.y > V0 + inV && foot.y < V1 - inV))
                            continue;
                        if (Norm(x - onto.ToXYZ(foot)) > PointRounding(Norm(x)))
                            return false;
                        ++counted;
                    }
                return counted > 0;
            };
            return isOn(a, b) && isOn(b, a);
        }
        // two offset faces by knowing too: one base moved by one distance; side faces and fillet faces are not compared
        if (const OffsetMap *m = std::get_if<OffsetMap>(&a.Map()))
            return m->distance == std::get<OffsetMap>(b.Map()).distance && m->base.IsSame(std::get<OffsetMap>(b.Map()).base);
        if (std::holds_alternative<NormalSweepMap>(a.Map()) || std::holds_alternative<RollingBallMap>(a.Map()))
            return false;
        for (const auto &[p, q] : {std::pair{&a, &b}, std::pair{&b, &a}}) {
            const BBox box = p->Domain().Box();
            for (int i = 0; i <= 4; ++i)
                for (int j = 0; j <= 4; ++j)
                    if (const Vector3 x = p->PointAt({box.x0 + (box.x1 - box.x0) * i / 4.0, box.y0 + (box.y1 - box.y0) * j / 4.0});
                        DistanceToSurface(q->Map(), x) > PointRounding(Norm(x)))
                        return false;
        }
        return true;
    }

    // the picture of a stretch of a circle in space through points, all on it: the cut of the surface with the circle's plane, exact where the picture
    // is no line and no arc (a leaning circle on a sphere). None where they lie on no circle
    static std::optional<Edge> CirclePicture(const SurfaceMap &map, const std::vector<Vector3> &points, const Vertex &near) {
        const Vector3 &a = points.front(), &m = points[points.size() / 2], &b = points.back();
        if (points.size() < 3 || Norm(Cross(m - a, b - a)) <= PointRounding(Norm(a)) * Norm(b - a))
            return std::nullopt;
        const Arc3d circle = FreeArcThrough(a, m, b);
        const PlaneMap &plane = std::get<PlaneMap>(circle.map);
        const double radius = circle.curve.Radius();
        for (const Vector3 &x : points)
            if (std::abs(plane.frame.Height(x)) > 0.01 * fitTolerance || std::abs(Norm(plane.ToUV(x) - circle.curve.Center()) - radius) > 0.01 * fitTolerance)
                return std::nullopt;
        return CutPicture(map, map, plane, plane, circle.curve, a, b, near, fitTolerance);
    }

    // each piece one edge or more on the face that traced it, its ends the shared points: a junction, else a fold's corner
    // or a loop's start, each once. A loop (its ends one point) is cut in two at its middle, that point shared: no face
    // gets a closed picture, and both shapes split it at the same point
    CutEdges Intersection(const Shape3d &a, const Shape3d &b, Contacts contacts) {
        static Timer timer("planex brep cut"), fitting("planex brep cut fit");
        Region reg(timer);
        const Cuts cuts = CutsOf(a, b, contacts);
        CutEdges out{cuts.junctions, cuts.isFork, {}, cuts.onOneSurface, cuts.refused, cuts.lying, cuts.atForks, {}, cuts.touches, cuts.pierces, cuts.foundOn, cuts.uvs};
        if (cuts.refused)
            return out;
        const double fit = FitTolerance();
        std::vector<double> precision = cuts.precision;
        const auto pointOf = [&](const Vector3 &p) {
            for (size_t k = 0; k < out.points.size(); ++k)
                if (Norm(out.points[k] - p) <= std::max(precision[k], PointRounding(Norm(p))))
                    return k;
            out.points.push_back(p);
            out.isFork.push_back(false);
            out.foundOn.emplace_back();
            out.uvs.emplace_back();
            precision.push_back(PointRounding(Norm(p)));
            return out.points.size() - 1;
        };
        // a point of the traced cut lies on the flat face, off the other surface by the trace's rounding: put on both
        const auto onBoth = [](const PairCut &pair, const Vector3 &p) { return Snapped({&pair.cut.FlatFace().Map(), &pair.cut.OtherFace().Map()}, p); };
        // a point the cut made at the flat cut's own parameters q (a joint, a loose end), toward its next point, on both
        // surfaces: where a face is a B-spline face by the cut point's Newton from the point itself (the flat face's (u, v)
        // its own parameters', a B-spline other's its one foot), the point and its (u, v)s (flat, other) from that solve;
        // else, or where it gives none, put on both
        const auto made = [&](const PairCut &pair, const Vertex &q, const Vertex &toward) -> std::pair<Vector3, EndUVs> {
            const SurfaceMap &flat = pair.cut.FlatFace().Map(), &other = pair.cut.OtherFace().Map();
            // an offset face as a B-spline face: no equation, its (u, v) by its foot
            const bool isFlatSpline = IsParametric(flat), isOtherSpline = IsParametric(other);
            const Vector3 x = pair.cut.Point(q.x, q.y);
            if (!isFlatSpline && !isOtherSpline)
                return {onBoth(pair, x), {}};
            const EndUVs start{isFlatSpline ? std::optional(pair.cut.OwnUV(q, q)) : std::nullopt, isOtherSpline ? std::optional(ToUV(other, x)) : std::nullopt};
            if (const std::optional<CutPoint> p = CutPointNear(flat, other, x, pair.cut.Point(toward.x, toward.y) - x, start))
                return {p->x, {isFlatSpline ? p->uv[0] : std::nullopt, isOtherSpline ? p->uv[1] : std::nullopt}};
            return {onBoth(pair, x), {}};
        };
        // a made point added once (pointOf), its (u, v)s kept only where it is the point added
        const auto pointMade = [&](const PairCut &pair, const std::pair<Vector3, EndUVs> &m) {
            const size_t before = out.points.size(), k = pointOf(m.first);
            const bool isFlatOfA = &pair.cut.FlatFace() == &a.Faces()[pair.a];
            if (k == before) {
                if (m.second[0])
                    out.uvs[k].push_back({isFlatOfA, isFlatOfA ? pair.a : pair.b, *m.second[0]});
                if (m.second[1])
                    out.uvs[k].push_back({!isFlatOfA, isFlatOfA ? pair.b : pair.a, *m.second[1]});
            }
            return k;
        };
        struct Fit {
            const PairCut *pair;
            SeededPiece piece;
            size_t start, end;
            std::vector<size_t> joints;
            double worst = 0.0;
            std::optional<std::vector<std::vector<Edge>>> curves;
        };
        // the pieces' loose ends (no junction) made, then taken in order (pointMade adds
        // each once): the wholes' first, then the parts' (a loop's halves meet at its middle)
        const auto snapped = [&](const std::vector<std::vector<SeededPiece>> &pieces) {
            std::vector<std::tuple<const PairCut *, Vertex, Vertex>> loose;
            for (size_t q = 0; q < cuts.pairs.size(); ++q)
                for (const SeededPiece &piece : pieces[q]) {
                    if (piece.start == none)
                        loose.emplace_back(&cuts.pairs[q], piece.uv.front(), piece.uv[1]);
                    if (piece.end == none)
                        loose.emplace_back(&cuts.pairs[q], piece.uv.back(), piece.uv[piece.uv.size() - 2]);
                }
            std::vector<std::pair<Vector3, EndUVs>> out(loose.size());
            for (size_t k = 0; k < loose.size(); ++k)
                out[k] = made(*std::get<0>(loose[k]), std::get<1>(loose[k]), std::get<2>(loose[k]));
            return out;
        };
        std::vector<std::vector<SeededPiece>> wholes, parts(cuts.pairs.size());
        for (const PairCut &pair : cuts.pairs)
            wholes.push_back(pair.pieces);
        const std::vector<std::pair<Vector3, EndUVs>> wholeEnds = snapped(wholes);
        size_t next = 0;
        for (size_t q = 0; q < cuts.pairs.size(); ++q)
            for (const SeededPiece &whole : wholes[q]) {
                const size_t start = whole.start != none ? whole.start : pointMade(cuts.pairs[q], wholeEnds[next++]);
                const size_t end = whole.end != none ? whole.end : pointMade(cuts.pairs[q], wholeEnds[next++]);
                if (start == end) {
                    const std::array<SeededPiece, 2> halves = Halves(whole);
                    parts[q].insert(parts[q].end(), halves.begin(), halves.end());
                } else
                    parts[q].push_back(whole);
            }
        const std::vector<std::pair<Vector3, EndUVs>> partEnds = snapped(parts);
        next = 0;
        std::vector<Fit> fits;
        for (size_t q = 0; q < cuts.pairs.size(); ++q)
            for (const SeededPiece &piece : parts[q]) {
                const size_t start = piece.start != none ? piece.start : pointMade(cuts.pairs[q], partEnds[next++]);
                const size_t end = piece.end != none ? piece.end : pointMade(cuts.pairs[q], partEnds[next++]);
                fits.push_back({&cuts.pairs[q], piece, start, end});
            }
        // each piece's joints made before the fits (both parts' shared end), taken in order
        std::vector<std::pair<size_t, size_t>> jointOf;
        for (size_t k = 0; k < fits.size(); ++k)
            for (const size_t joint : fits[k].piece.joints)
                jointOf.emplace_back(k, joint);
        std::vector<std::pair<Vector3, EndUVs>> joints(jointOf.size());
        for (size_t i = 0; i < joints.size(); ++i) {
            const auto [k, joint] = jointOf[i];
            const std::vector<Vertex> &span = fits[k].piece.spans[joint];
            joints[i] = made(*fits[k].pair, span.front(), span[1]);
        }
        for (size_t i = 0; i < joints.size(); ++i)
            fits[jointOf[i].first].joints.push_back(pointMade(*fits[jointOf[i].first].pair, joints[i]));
        // the fits' points' (u, v)s on each B-spline face of their pair once: on the face's own edge the foot on its picture
        // (`EndOnEdge`), else where the cut made the point, else its one foot; taken in order
        std::vector<std::tuple<size_t, bool, uint32_t>> needed;
        std::set<std::tuple<size_t, bool, uint32_t>> isNeeded;
        for (const Fit &f : fits) {
            std::vector<size_t> points{f.start};
            points.insert(points.end(), f.joints.begin(), f.joints.end());
            points.push_back(f.end);
            for (const size_t p : points)
                for (const auto &[isOfA, face] : {std::pair{true, f.pair->a}, std::pair{false, f.pair->b}})
                    if (std::holds_alternative<BSplineMap>((isOfA ? a : b).Faces()[face].Map()) && isNeeded.emplace(p, isOfA, face).second)
                        needed.emplace_back(p, isOfA, face);
        }
        std::vector<Vertex> found(needed.size());
        for (size_t k = 0; k < needed.size(); ++k) {
            const auto [p, isOfA, face] = needed[k];
            const Face3d &f = (isOfA ? a : b).Faces()[face];
            if (const std::optional<Vertex> onEdge = EndOnEdge(f, isOfA, out.foundOn[p], out.points[p]))
                found[k] = *onEdge;
            else if (const std::optional<Vertex> own = UVOn(out.uvs[p], isOfA, face))
                found[k] = *own;
            else
                found[k] = ToUV(f.Map(), out.points[p]);
        }
        for (size_t k = 0; k < needed.size(); ++k) {
            const auto [p, isOfA, face] = needed[k];
            std::vector<FaceUV> &uvs = out.uvs[p];
            uvs.erase(std::remove_if(uvs.begin(), uvs.end(), [&](const FaceUV &u) { return u.isOfA == isOfA && u.face == face; }), uvs.end());
            uvs.push_back({isOfA, face, found[k]});
        }
        // the fits: each reads the points, none adds one (on threads)
        ForEachOnThreads(fits.size(), [&](size_t k) {
            Fit &f = fits[k];
            const PairCut &pair = *f.pair;
            Region timed(fitting);
            const bool isOfA = &pair.cut.FlatFace() == &a.Faces()[pair.a];
            std::vector<Vector3> ends{out.points[f.start]};
            std::vector<EndUVs> known;
            for (const size_t p : f.joints)
                ends.push_back(out.points[p]);
            ends.push_back(out.points[f.end]);
            std::vector<size_t> points{f.start};
            points.insert(points.end(), f.joints.begin(), f.joints.end());
            points.push_back(f.end);
            for (const size_t p : points)
                known.push_back({UVOn(out.uvs[p], isOfA, isOfA ? pair.a : pair.b), UVOn(out.uvs[p], !isOfA, isOfA ? pair.b : pair.a)});
            f.curves = CurvesOf(pair.cut, f.piece, ends, known, {out.isFork[f.start], out.isFork[f.end]}, fit, f.worst);
        });
        for (const Fit &f : fits) {
            const PairCut &pair = *f.pair;
            const SurfaceMap &map = pair.cut.FlatFace().Map();
            const bool isOnA = &pair.cut.FlatFace() == &a.Faces()[pair.a];
            if (!f.curves) {
                out.refused = "a cut on a " + std::string(KindOf(map)) + " not within its fit tolerance of " + NumberText(fit, 2) + ", however finely it is divided (" +
                              NumberText(f.worst, 2) + " off), from " + PointText(out.points[f.start]);
                out.edges.clear();
                return out;
            }
            size_t from = f.start;
            for (size_t part = 0; part < f.curves->size(); ++part) {
                const std::vector<Edge> &curves = (*f.curves)[part];
                for (size_t k = 0; k < curves.size(); ++k) {
                    const Edge &e = curves[k];
                    const size_t to = k + 1 < curves.size()                  ? pointOf(onBoth(pair, ToXYZ(map, EndOf(e))))
                                      : part + 1 == f.curves->size()         ? f.end
                                                                             : f.joints[part];
                    const Curve3d curve = std::visit([&](const auto &c) -> Curve3d { return Mapped<std::decay_t<decltype(c)>>{map, c}; }, e);
                    out.edges.push_back({curve, pair.a, pair.b, isOnA, from, to});
                    from = to;
                }
            }
        }
        // a contact chain's pieces between its junctions (a closed one with fewer than two halved, as a loop): in each face
        // the points taken onto it one by one, each within the fit tolerance in 3D, a line or an arc through them all
        // (each a fixed point: the cut's own nearest-point step is ill-posed where the faces are tangent); else refused
        for (const PairContacts &pc : cuts.contacts) {
            const std::array<const Face3d *, 2> faces{&a.Faces()[pc.a], &b.Faces()[pc.b]};
            for (const Vector3 &p : pc.points) {
                out.touches.push_back({pc.a, true, p});
                out.touches.push_back({pc.b, false, p});
            }
            for (const ContactCurve &c : pc.curves) {
                const size_t n = c.points.size();
                std::vector<std::pair<size_t, size_t>> at = c.through;
                if (!c.isClosed) {
                    at.emplace_back(0, *c.ends[0].junction);
                    at.emplace_back(n - 1, *c.ends[1].junction);
                }
                std::sort(at.begin(), at.end());
                if (c.isClosed && at.size() < 2) {
                    const size_t first = at.empty() ? 0 : at.front().first, middle = (first + n / 2) % n;
                    if (at.empty())
                        at.emplace_back(first, pointOf(c.points[first]));
                    at.emplace_back(middle, pointOf(c.points[middle]));
                    std::sort(at.begin(), at.end());
                }
                for (size_t k = 0; k + (c.isClosed ? 0 : 1) < at.size(); ++k) {
                    const auto [i, from] = at[k];
                    const auto [j, to] = at[(k + 1) % at.size()];
                    std::vector<Vector3> q;
                    for (size_t m = i;; m = (m + 1) % n) {
                        q.push_back(m == i ? out.points[from] : m == j ? out.points[to] : c.points[m]);
                        if (m == j && q.size() > 1)
                            break;
                    }
                    std::vector<Edge> pictures;
                    for (int side = 0; side < 2; ++side) {
                        const Face3d &face = *faces[side];
                        std::vector<Vertex> uv;
                        for (const Vector3 &x : q) {
                            uv.push_back(NearestCopy(face.Map(), x, uv.empty() ? face.UVOf(q[1]) : uv.back()));
                            if (const double off = Norm(face.PointAt(uv.back()) - x); !(off <= fitTolerance)) {
                                out.refused = "a contact's point " + PointText(x) + " lies " + NumberText(off, 2) + " off a " + KindOf(face.Map());
                                return out;
                            }
                        }
                        const std::optional<std::vector<Edge>> curve = ClosedForm(uv, uv.front(), uv.back(), false, std::vector<double>(uv.size(), 0.01 * fit));
                        const std::optional<Edge> picture = curve && curve->size() == 1 ? curve->front() : CirclePicture(face.Map(), q, uv[1]);
                        if (!picture) {
                            out.refused = "a contact on a " + std::string(KindOf(face.Map())) + " from " + PointText(q.front()) +
                                          " is no circle and no line in its (u, v): not imprinted yet";
                            return out;
                        }
                        pictures.push_back(*picture);
                    }
                    out.contacts.push_back({pc.a, pc.b, {pictures[0], pictures[1]}, from, to});
                }
            }
        }
        return out;
    }

}

namespace planex2d::ssi {

    // the face that traced an edge its own curve, the other face its picture fitted from it, ends on the shared points
    // with their (u, v)s on both faces where kept (`CutEdges::uvs`)
    std::optional<std::array<std::vector<FaceCurve>, 2>> FaceCurvesOf(const Shape3d &a, const Shape3d &b, const CutEdges &cuts) {
        static Timer timer("planex brep cut pictures");
        Region reg(timer);
        const double fit = FitTolerance();
        std::array<std::vector<FaceCurve>, 2> out;
        std::vector<std::optional<std::vector<Edge>>> pictures(cuts.edges.size());
        // each edge's picture on threads (each reads the shapes and the cut, none writes another's)
        ForEachOnThreads(cuts.edges.size(), [&](size_t k) {
            static Timer one("planex brep cut picture");
            Region timedOne(one);
            const CutEdge &e = cuts.edges[k];
            const Face3d &other = e.isOnA ? b.Faces()[e.b] : a.Faces()[e.a];
            std::vector<double> at, breaks;
            for (int j = 0; j <= 8; ++j)
                at.push_back((double)j / 8.0);
            for (int j = 0; j <= 16; ++j)
                breaks.push_back((double)j / 16.0);
            const auto xyzAt = [&](double t) { return PointOn(e.curve, t); };
            const Vertex near = other.UVOf(xyzAt(at[1]));
            const auto uvAt = [&](double t, const Vertex &from) { return CopyNear(other.Map(), PointOn(e.curve, t), Beside(other.Map(), from, near)); };
            const SurfaceMap &mapA = a.Faces()[e.a].Map(), &mapB = b.Faces()[e.b].Map();
            const std::array<std::optional<PolePicture>, 2> poles{cuts.isFork[e.start] ? std::nullopt : PoleLeft(other.Map(), mapA, mapB, cuts.points[e.start], xyzAt(at[1]), near, true),
                                                                  cuts.isFork[e.end] ? std::nullopt : PoleLeft(other.Map(), mapA, mapB, cuts.points[e.end], xyzAt(at[at.size() - 2]), near, false)};
            const auto uvThere = [&](double t, const Vertex &from) { return PoleOr(other.Map(), poles, at, t, from, uvAt); };
            const ArcLength arc(uvThere, breaks, near, fit);
            double worst = 0.0;
            pictures[k] = FittedCurves(uvThere, xyzAt, arc, other.Map(), a.Faces()[e.a].Map(), b.Faces()[e.b].Map(), at, cuts.points[e.start], cuts.points[e.end], near,
                                       fit, worst, true, {cuts.isFork[e.start], cuts.isFork[e.end]},
                                       {EndUVs{UVOn(cuts.uvs[e.start], true, e.a), UVOn(cuts.uvs[e.start], false, e.b)},
                                        EndUVs{UVOn(cuts.uvs[e.end], true, e.a), UVOn(cuts.uvs[e.end], false, e.b)}},
                                       Traced{&e.curve, e.isOnA}, poles);
        });
        for (uint32_t k = 0; k < (uint32_t)cuts.edges.size(); ++k) {
            const CutEdge &e = cuts.edges[k];
            const auto marked = [&](Edge c) {
                SetProps(c, ChangedProperties(PropsOf(c), [&](ShapeProperties &q) { q.cut = k; }));
                return c;
            };
            const Edge own = std::visit([](const auto &c) -> Edge {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                    return Line(Vertex{}, Vertex{});
                else
                    return c.curve;
            }, e.curve);
            out[e.isOnA ? 0 : 1].push_back({e.isOnA ? e.a : e.b, marked(own), FaceCurve::Kind::Cut});
            if (!pictures[k])
                return std::nullopt;
            for (const Edge &p : *pictures[k])
                out[e.isOnA ? 1 : 0].push_back({e.isOnA ? e.b : e.a, marked(p), FaceCurve::Kind::Cut});
        }
        for (size_t k = 0; k < cuts.contacts.size(); ++k) {
            const ContactEdge &c = cuts.contacts[k];
            for (int side = 0; side < 2; ++side) {
                Edge picture = c.pictures[side];
                SetProps(picture, ChangedProperties(PropsOf(picture), [&](ShapeProperties &q) { q.cut = (uint32_t)(cuts.edges.size() + k); }));
                out[side].push_back({side == 0 ? c.a : c.b, picture, FaceCurve::Kind::Contact});
            }
        }
        return out;
    }

}
