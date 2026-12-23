// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/flatcut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <numbers>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

#include "planex/brep/exactsplines.hpp"
#include "planex/brep/normalsweepmap.hpp"
#include "planex/brep/ssi/ballcrossings.hpp"
#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/ssi/crossinglines.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/newtonform.hpp"
#include "planex/brep/ssi/polynomialbox.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/timer.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d::ssi {

    namespace {

        // a surface's frame and sizes as its angular parameters read them
        struct Placed {
            FlatCut::Kind kind;
            Vector3 origin, x, y, z;
            double r1 = 0.0, r2 = 0.0;
        };

        Placed PlacedOf(const SurfaceMap &map) {
            return std::visit([](const auto &m) -> Placed {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, RollingBallMap>)
                    throw std::invalid_argument("a cut with a fillet face is not built yet");
                else if constexpr (std::is_same_v<M, BSplineMap>)
                    throw std::invalid_argument("a cut with a B-spline face is not built yet");
                else if constexpr (std::is_same_v<M, OffsetMap>)
                    throw std::invalid_argument("a cut with an offset face is not built yet");
                else if constexpr (std::is_same_v<M, NormalSweepMap>)
                    throw std::invalid_argument("a cut with a thickened surface's side face is not built yet");
                else {
                const AxisSystem &f = m.frame;
                Placed p{FlatCut::Kind::plane, f.Origin(), f.XDirection(), f.YDirection(), f.Normal()};
                if constexpr (std::is_same_v<M, CylinderMap>) {
                    p.kind = FlatCut::Kind::cylinder;
                    p.r1 = m.radius;
                } else if constexpr (std::is_same_v<M, ConeMap>) {
                    p.kind = FlatCut::Kind::cone;
                    p.r2 = m.halfAngle;
                } else if constexpr (std::is_same_v<M, SphereMap>) {
                    p.kind = FlatCut::Kind::sphere;
                    p.r1 = m.radius;
                } else if constexpr (std::is_same_v<M, TorusMap>) {
                    p.kind = FlatCut::Kind::torus;
                    p.r1 = m.majorRadius;
                    p.r2 = m.minorRadius;
                }
                return p;
                }
            }, map);
        }

        bool IsQuadric(FlatCut::Kind k) { return k != FlatCut::Kind::torus; }

        // a cylinder or cone flattened before a plane (where its rulings cross the plane steeply), a plane before a sphere, a
        // sphere before a torus: a ruled face's cut is a quadratic in v (against a torus a quartic), a circle about a
        // cylinder's or cone's axis one v; a sphere's along its meridians a polynomial in tan(v / 2); a torus
        // flattened only against a torus
        int Rank(FlatCut::Kind k) {
            return k == FlatCut::Kind::cylinder || k == FlatCut::Kind::cone ? 3 : k == FlatCut::Kind::plane ? 2 : k == FlatCut::Kind::sphere ? 1 : 0;
        }

        bool IsRuledKind(FlatCut::Kind k) { return k == FlatCut::Kind::cylinder || k == FlatCut::Kind::cone; }

        // the sine of the shallowest angle between the plane and a ruling of the cylinder or cone (below 0: a ruling parallel
        // to the plane)
        double ShallowestRuling(const Vector3 &n, const Placed &ruled) {
            if (ruled.kind == FlatCut::Kind::cylinder)
                return std::abs(Dot(n, ruled.z));
            return std::cos(ruled.r2) * std::abs(Dot(n, ruled.z)) - std::sin(ruled.r2) * Norm(Cross(n, ruled.z));
        }

        // every ruling of the cone at 45 degrees or more to its cut with a plane of this normal, measured on the cone: at the
        // angle u about the axis (cos(alpha) nz + sin(alpha) nr cos(u))^2 >= (nr sin(u))^2, nz and nr the normal's parts along
        // and across the axis; for all u where the square's least value over cos(u) holds it
        bool IsCrossingRulings(const Vector3 &n, const Placed &cone) {
            const double nz = Dot(n, cone.z), nr = Norm(Cross(n, cone.z)), along = std::cos(cone.r2) * nz, across = std::sin(cone.r2) * nr;
            return along * along - across * across >= nr * nr;
        }

        double DistanceToSurface(const SurfaceMap &map, const Vector3 &p) { return Norm(p - ToXYZ(map, ToUV(map, p))); }

        bool IsApexOn(const SurfaceMap &cone, const SurfaceMap &other) {
            const ConeMap *c = std::get_if<ConeMap>(&cone);
            return c && DistanceToSurface(other, c->frame.Origin()) <= PointRounding(Norm(c->frame.Origin()));
        }

        // a cone whose apex lies on the other surface never: flattened, its whole apex row would lie on the cut, while on the
        // other face flattened the apex is a point of the cut where the normals are parallel, a fork or a touch. Two cones
        // each with its apex on the other and all else by rank; between a plane and a cylinder or cone the ruled face only
        // where every ruling crosses the plane at 45 degrees or more: rulings nearly along the plane run along the cut
        bool IsFlattenedBefore(const SurfaceMap &x, const SurfaceMap &y) {
            if (const bool isApexOfYOnX = IsApexOn(y, x); isApexOfYOnX != IsApexOn(x, y))
                return isApexOfYOnX;
            const Placed px = PlacedOf(x), py = PlacedOf(y);
            if (px.kind == FlatCut::Kind::plane && IsRuledKind(py.kind))
                return ShallowestRuling(px.z, py) < std::sqrt(0.5);
            if (IsRuledKind(px.kind) && py.kind == FlatCut::Kind::plane)
                return ShallowestRuling(py.z, px) >= std::sqrt(0.5);
            return Rank(px.kind) > Rank(py.kind);
        }

        Vector3 Perpendicular(const Vector3 &d) {
            const Vector3 a = std::abs(d.x) <= std::abs(d.y) && std::abs(d.x) <= std::abs(d.z) ? Vector3{1.0, 0.0, 0.0}
                              : std::abs(d.y) <= std::abs(d.z)                                 ? Vector3{0.0, 1.0, 0.0}
                                                                                                : Vector3{0.0, 0.0, 1.0};
            return Normalized(Cross(d, a));
        }

        // a sphere's axis may point anywhere through its centre: along the line to the other surface's centre, a plane's
        // normal, or an axis through it, the cut is a circle about that axis, a line of one v in (u, v), away from the poles
        std::optional<Vector3> CommonAxis(const Placed &sphere, const SurfaceMap &other) {
            const Vector3 c = sphere.origin;
            const double near = 1e-12 * (sphere.r1 + Norm(c));
            const Placed o = PlacedOf(other);
            if (o.kind == FlatCut::Kind::plane)
                return o.z;
            if (o.kind == FlatCut::Kind::sphere)
                return Norm(o.origin - c) > near ? std::optional(Normalized(o.origin - c)) : std::nullopt;
            const Vector3 off = c - o.origin;
            return Norm(off - o.z * Dot(off, o.z)) <= near ? std::optional(o.z) : std::nullopt;
        }

        // the way a plane's cut runs: along the other plane, or along a cylinder's or cone's axis seen in the plane; none where
        // it runs no one way. A cone's equation in the plane, cos^2 |q|^2 - (a.q)^2, has the lines' leading coefficient
        // cos^2 across the axis seen in the plane (p) and cos^2 - |p|^2 along it: a cone wide beyond |p|^2 = 2 cos^2 runs
        // across p, its lines along p (half-angle 89.9994 degrees, axis in the plane: 1e-10 against -1). A torus's quartic
        // along a line of direction d, (|q|^2 + R^2 - r^2)^2 - 4 R^2 (|q|^2 - (a.q)^2), is even about the foot of its centre
        // but for the terms of d.a: across p (d.a = 0) the cut crosses the plane through the centre across d along the
        // lines; its lines along p
        std::optional<Vector3> CutDirection(const Placed &plane, const SurfaceMap &other) {
            const Placed o = PlacedOf(other);
            Vector3 d;
            if (o.kind == FlatCut::Kind::plane)
                d = Cross(plane.z, o.z);
            else if (IsRuledKind(o.kind) || o.kind == FlatCut::Kind::torus)
                d = o.z;
            else
                return std::nullopt;
            d = d - plane.z * Dot(plane.z, d);
            if (const double c = std::cos(o.r2); o.kind == FlatCut::Kind::torus || (o.kind == FlatCut::Kind::cone && Dot(d, d) > 2.0 * c * c))
                d = Cross(plane.z, d);
            return Norm(d) > std::numeric_limits<double>::min() ? std::optional(Normalized(d)) : std::nullopt;
        }

        // the angle about z of p, in [0, 2 pi)
        double AngleOf(const Vector3 &p, const Placed &f) {
            const double a = std::atan2(Dot(p, f.y), Dot(p, f.x));
            return a < 0.0 ? a + 2.0 * std::numbers::pi : a;
        }

        // a face's (u, v) in its surface's angular ones: a scaling but on a cone, whose angle and distance from the tip its
        // polar (u, v) holds
        Vertex AngularOf(const SurfaceMap &map, const Vertex &uv) {
            return std::visit([&](const auto &m) -> Vertex {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, CylinderMap>)
                    return {uv.x / m.radius, uv.y};
                else if constexpr (std::is_same_v<M, ConeMap>)
                    return {m.AngleAboutAxis(uv), Norm(uv)};
                else if constexpr (std::is_same_v<M, SphereMap>)
                    return {uv.x / m.radius, uv.y / m.radius};
                else if constexpr (std::is_same_v<M, TorusMap>)
                    return {uv.x / (m.majorRadius + m.minorRadius), uv.y / m.minorRadius};
                else
                    return uv;
            }, map);
        }

        // two B-spline patches at x = (s, t, U, V): s across and t along the flat patch's lines (along U where isAlongU), (U, V)
        // the other's own. Each surface its weighted poles' sum P over its weight w, the weights multiplied through: the gap
        // w_b P_a - w_a P_b (S_a - S_b times w_a w_b) and each slope's numerator P_x w - P w_x, all polynomials
        // a moved surface's patch lies within the distance of its base's: hull and fat plane grown by it
        BSplineMap::Patch MovedPatch(BSplineMap::Patch p, double distance) {
            const double d = std::abs(distance);
            p.hull.lo = p.hull.lo - Vector3{d, d, d};
            p.hull.hi = p.hull.hi + Vector3{d, d, d};
            p.box = p.hull;
            p.low -= d * Norm(p.normal);
            p.high += d * Norm(p.normal);
            return p;
        }

        struct SplinePair {
            struct At {
                Vector3 gap, alongS, alongT, alongU, alongV;
            };

            const BSplineMap &flat, &other;
            const BSplineMap::Patch &flatPatch, &otherPatch;
            bool isAlongU;

            BSplineMap::Lifted FlatAt(double s, double t) const { return flat.LiftedAt(flatPatch, isAlongU ? t : s, isAlongU ? s : t, 1); }
            static Vector3 Slope(const BSplineMap::Lifted &l, size_t k) { return l.p[k] * l.w[0] - l.p[0] * l.w[k]; }
            At Of(const BSplineMap::Lifted &a, const BSplineMap::Lifted &b) const {
                const Vector3 du = Slope(a, 1), dv = Slope(a, 2);
                return {a.p[0] * b.w[0] - b.p[0] * a.w[0], isAlongU ? dv : du, isAlongU ? du : dv, Slope(b, 1), Slope(b, 2)};
            }
            At Of(const std::vector<double> &x) const { return Of(FlatAt(x[0], x[1]), other.LiftedAt(otherPatch, x[2], x[3], 1)); }
            // the box search's grid (`BoxSearch`): the flat patch once per node pair of (s, t), the other once per node pair
            // of (U, V); each point's equations by the system's ValuesOf
            template <class System>
            std::vector<std::vector<double>> GridOf(const System &system, const std::vector<std::vector<double>> &nodes) const {
                std::vector<Vertex> flatAt, otherAt;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        flatAt.push_back(isAlongU ? Vertex{t, s} : Vertex{s, t});
                for (const double v : nodes[3])
                    for (const double u : nodes[2])
                        otherAt.push_back({u, v});
                const std::vector<BSplineMap::Lifted> a = flat.LiftedAt(flatPatch, flatAt, 1), b = other.LiftedAt(otherPatch, otherAt, 1);
                const size_t count = system.ValuesOf(Of(a[0], b[0])).size();
                std::vector<std::vector<double>> out(count, std::vector<double>(a.size() * b.size()));
                for (size_t j = 0; j < b.size(); ++j)
                    for (size_t i = 0; i < a.size(); ++i) {
                        const auto values = system.ValuesOf(Of(a[i], b[j]));
                        for (size_t e = 0; e < count; ++e)
                            out[e][i + a.size() * j] = values[e];
                    }
                return out;
            }
            // the normal-cone test over the box lo to hi of (s, t, U, V) grown by an eighth each way (the box search's first
            // box): the flat patch's slopes along t and along s lie in balls about their Chebyshev forms' constant terms, of
            // radius the other terms' sizes and the transform's rounding (as the box search's); likewise the other's normal
            // B_U x B_V. Where the balls hold det(S_t, B_U, B_V) off 0 (beyond the product's own rounding) there is no fold and
            // no point with parallel normals in the box ([0]); where they hold det(S_s, B_U, B_V) off 0 there is no point with
            // parallel normals (both slopes across N_b), folds or not ([1])
            std::array<bool, 2> ClearOf(const std::vector<double> &lo, const std::vector<double> &hi) const {
                const double eps = std::numeric_limits<double>::epsilon();
                std::array<double, 4> from{}, to{};
                for (size_t j = 0; j < 4; ++j) {
                    from[j] = lo[j] - 0.125 * (hi[j] - lo[j]);
                    to[j] = hi[j] + 0.125 * (hi[j] - lo[j]);
                }
                const auto ball = [&](size_t j, size_t dx, size_t dy, const auto &at) {
                    dx = std::max<size_t>(dx, 1);
                    dy = std::max<size_t>(dy, 1);
                    std::array<Chebyshev2, 3> values{Chebyshev2(dx + 1, dy + 1), Chebyshev2(dx + 1, dy + 1), Chebyshev2(dx + 1, dy + 1)};
                    for (size_t i = 0; i <= dx; ++i)
                        for (size_t k = 0; k <= dy; ++k) {
                            const Vector3 p = at(Node(from[j], to[j], i, dx), Node(from[j + 1], to[j + 1], k, dy));
                            values[0].At(i, k) = p.x;
                            values[1].At(i, k) = p.y;
                            values[2].At(i, k) = p.z;
                        }
                    const Chebyshev2 ws = ChebyshevWeights(dx), wy = ChebyshevWeights(dy);
                    std::array<Chebyshev2, 3> c{Chebyshev2Of(values[0], ws, wy), Chebyshev2Of(values[1], ws, wy), Chebyshev2Of(values[2], ws, wy)};
                    double radius = 4.0 * 16.0 * eps * Norm(Vector3{c[0].Mass(), c[1].Mass(), c[2].Mass()});
                    for (size_t m = 1; m < c[0].c.size(); ++m)
                        radius += Norm(Vector3{c[0].c[m], c[1].c[m], c[2].c[m]});
                    return std::pair{Vector3{c[0].c[0], c[1].c[0], c[2].c[0]}, radius};
                };
                const auto [a, ra] = ball(0, SlopeDegree(false, 0), SlopeDegree(false, 1), [&](double s, double t) {
                    const BSplineMap::Lifted l = FlatAt(s, t);
                    return isAlongU ? Slope(l, 1) : Slope(l, 2);
                });
                const auto [c, rc] = ball(0, SlopeDegree(true, 0), SlopeDegree(true, 1), [&](double s, double t) {
                    const BSplineMap::Lifted l = FlatAt(s, t);
                    return isAlongU ? Slope(l, 2) : Slope(l, 1);
                });
                const auto [b, rb] = ball(2, NormalDegree(2), NormalDegree(3), [&](double u, double v) {
                    const BSplineMap::Lifted l = other.LiftedAt(otherPatch, u, v, 1);
                    return Cross(Slope(l, 1), Slope(l, 2));
                });
                const auto isOff = [&](const Vector3 &x, double rx) {
                    const double reach = Norm(x) * rb + rx * Norm(b) + rx * rb;
                    return std::abs(Dot(x, b)) - reach > 8.0 * eps * (Norm(x) * Norm(b) + reach);
                };
                const bool isClearOfFolds = isOff(a, ra);
                return {isClearOfFolds, isClearOfFolds || isOff(c, rc)};
            }
            size_t AcrossDegree() const { return isAlongU ? flat.vDegree : flat.uDegree; }
            size_t AlongDegree() const { return isAlongU ? flat.uDegree : flat.vDegree; }
            // a slope numerator's degree along its own direction (p) and across it (q)
            static size_t Own(size_t p, bool isRational) { return isRational ? 2 * p - 1 : p - 1; }
            static size_t Aside(size_t q, bool isRational) { return isRational ? 2 * q : q; }
            // the degrees of gap, slope along s, slope along t, the other's normal B_U x B_V, in unknown j
            size_t GapDegree(size_t j) const { return j == 0 ? AcrossDegree() : j == 1 ? AlongDegree() : j == 2 ? other.uDegree : other.vDegree; }
            size_t SlopeDegree(bool isAlongS, size_t j) const {
                const bool a = !flat.weights.empty();
                if (j >= 2)
                    return 0;
                return (j == 0) == isAlongS ? Own(j == 0 ? AcrossDegree() : AlongDegree(), a) : Aside(j == 0 ? AcrossDegree() : AlongDegree(), a);
            }
            size_t NormalDegree(size_t j) const {
                const bool b = !other.weights.empty();
                if (j < 2)
                    return 0;
                const size_t p = j == 2 ? other.uDegree : other.vDegree;
                return Own(p, b) + Aside(p, b);
            }
        };

        // a fold of the flat patch's lines against the other surface: a point of both (the gap 0) where the line's slope lies
        // in the other's tangent plane, det(S_t, B_U, B_V) = 0
        struct FoldSystem {
            const SplinePair &pair;
            size_t Unknowns() const { return 4; }
            size_t Degree(size_t e, size_t j) const { return e < 3 ? pair.GapDegree(j) : pair.SlopeDegree(false, j) + pair.NormalDegree(j); }
            static std::array<double, 4> ValuesOf(const SplinePair::At &at) { return {at.gap.x, at.gap.y, at.gap.z, Dot(at.alongT, Cross(at.alongU, at.alongV))}; }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(pair.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return pair.GridOf(*this, nodes); }
        };

        // the points where the normals are parallel and the gap runs along them: S_s.N_b = S_t.N_b = 0 and gap.B_U = gap.B_V = 0
        // (a square system), kept on the cut: the gap's three components its filters (where the normal vanishes, at a pole
        // row, or one direction lies in the other's tangent planes all over, its solutions off the cut are not isolated)
        struct NormalSystem {
            const SplinePair &pair;
            size_t Unknowns() const { return 4; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const {
                if (e >= 4)
                    return pair.GapDegree(j);
                if (e < 2)
                    return pair.SlopeDegree(e == 0, j) + pair.NormalDegree(j);
                const bool b = !pair.other.weights.empty();
                const size_t p = j == 2 ? pair.other.uDegree : pair.other.vDegree;
                const bool isOwn = (e == 2) == (j == 2);
                return pair.GapDegree(j) + (j < 2 ? 0 : isOwn ? SplinePair::Own(p, b) : SplinePair::Aside(p, b));
            }
            static std::array<double, 7> ValuesOf(const SplinePair::At &at) {
                const Vector3 n = Cross(at.alongU, at.alongV);
                return {Dot(at.alongS, n), Dot(at.alongT, n), Dot(at.gap, at.alongU), Dot(at.gap, at.alongV), at.gap.x, at.gap.y, at.gap.z};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(pair.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return pair.GridOf(*this, nodes); }
        };

        // both patches ruled along s (det(S_s, B_U, B_V) zero all over): S_s.N_b, zero everywhere, left out, s held at one
        // value, the rest of `NormalSystem` in (t, U, V). A fold is then such a point too (S_s and S_t both across N_b)
        struct RuledNormalSystem {
            const NormalSystem &normal;
            double s;
            size_t Unknowns() const { return 3; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const { return normal.Degree(e + 1, j + 1); }
            double Value(size_t e, const std::vector<double> &x) const { return normal.Value(e + 1, {s, x[0], x[1], x[2]}); }
            std::vector<std::vector<double>> Grid(std::vector<std::vector<double>> nodes) const {
                nodes.insert(nodes.begin(), {s});
                std::vector<std::vector<double>> out = normal.Grid(nodes);
                out.erase(out.begin());
                return out;
            }
        };

        // a B-spline patch against a patch of a moved surface (the base S_b moved by d along its normal, the offset kind) at
        // x = (s, t, U, V, mu): the gap mu (w_b P_a - w_a P_b) - d w_a w_b N, N = B_U x B_V the base's normal (the moved
        // surface's normal is the base's), mu its length (mu^2 = N.N); the gap is the moved gap times w_a w_b |N|
        struct MovedPair {
            struct At {
                SplinePair::At base;
                Vector3 gap, normal;
                double mu;
            };

            const SplinePair &pair;
            double distance;

            At Of(const std::vector<double> &x) const {
                const BSplineMap::Lifted a = pair.FlatAt(x[0], x[1]), b = pair.other.LiftedAt(pair.otherPatch, x[2], x[3], 1);
                const SplinePair::At at = pair.Of(a, b);
                const Vector3 n = b.Normal();
                return {at, at.gap * x[4] - n * (distance * a.w[0] * b.w[0]), n, x[4]};
            }
            size_t GapDegree(size_t j) const {
                if (j == 4)
                    return 1;
                if (j < 2)
                    return pair.GapDegree(j);
                const size_t w = pair.other.weights.empty() ? 0 : j == 2 ? pair.other.uDegree : pair.other.vDegree;
                return std::max(pair.GapDegree(j), w + pair.NormalDegree(j));
            }
            size_t LengthDegree(size_t j) const { return j == 4 ? 2 : j < 2 ? 0 : 2 * pair.NormalDegree(j); }
        };

        // `FoldSystem` against a moved surface: the gap 0 and S_t.N = 0 (its tangent plane the base's), mu^2 = N.N
        struct MovedFoldSystem {
            const MovedPair &moved;
            size_t Unknowns() const { return 5; }
            size_t Degree(size_t e, size_t j) const {
                if (e < 3)
                    return moved.GapDegree(j);
                if (e == 4)
                    return moved.LengthDegree(j);
                return j == 4 ? 0 : moved.pair.SlopeDegree(false, j) + moved.pair.NormalDegree(j);
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const MovedPair::At at = moved.Of(x);
                const double values[5] = {at.gap.x, at.gap.y, at.gap.z, Dot(at.base.alongT, at.normal), at.mu * at.mu - Dot(at.normal, at.normal)};
                return values[e];
            }
        };

        // `NormalSystem` against a moved surface: S_s.N = S_t.N = 0, gap.B_U = gap.B_V = 0, mu^2 = N.N, the gap its filters
        struct MovedNormalSystem {
            const MovedPair &moved;
            size_t Unknowns() const { return 5; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const {
                if (e >= 5)
                    return moved.GapDegree(j);
                if (e == 4)
                    return moved.LengthDegree(j);
                if (e < 2)
                    return j == 4 ? 0 : moved.pair.SlopeDegree(e == 0, j) + moved.pair.NormalDegree(j);
                const bool b = !moved.pair.other.weights.empty();
                const size_t p = j == 2 ? moved.pair.other.uDegree : moved.pair.other.vDegree;
                const bool isOwn = (e == 2) == (j == 2);
                return moved.GapDegree(j) + (j < 2 || j == 4 ? 0 : isOwn ? SplinePair::Own(p, b) : SplinePair::Aside(p, b));
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const MovedPair::At at = moved.Of(x);
                const double values[8] = {Dot(at.base.alongS, at.normal), Dot(at.base.alongT, at.normal), Dot(at.gap, at.base.alongU), Dot(at.gap, at.base.alongV),
                                          at.mu * at.mu - Dot(at.normal, at.normal), at.gap.x, at.gap.y, at.gap.z};
                return values[e];
            }
        };

        // two moved surfaces: x = (s, t, U, V, mu_b, mu_a), the gap mu_a mu_b (w_b P_a - w_a P_b) +
        // da w_a w_b mu_b N_a - db w_a w_b mu_a N_b, N the homogeneous normal (w P_U - w_U P) x (w P_V - w_V P) = w^4 S_U x S_V.
        // The flat point's N_t (for the folds) from the base's second partials on the patch's own polynomial: N_t = 4 w^3 w_t
        // S_U x S_V + w^4 (S_Ut x S_V + S_U x S_Vt)
        struct TwoMovedPair {
            struct Flat {
                BSplineMap::Lifted a;
                Vector3 normal, normalAlongT;
            };
            struct At {
                SplinePair::At base;
                Vector3 gap, na, nb, naAlongT;
                double wa, mub, mua;
            };

            const SplinePair &pair;
            double da, db;
            bool isFold;

            static size_t Normal(size_t p, bool isRational) { return isRational ? 4 * p - 1 : 2 * p - 1; }
            Flat FlatOf(double s, double t) const {
                const BSplineMap::Lifted a = pair.FlatAt(s, t);
                Flat out{a, a.Normal(), {}};
                if (isFold)
                    out.normalAlongT = pair.flat.NormalOn(pair.flatPatch, pair.isAlongU ? t : s, pair.isAlongU ? s : t, 1)[pair.isAlongU ? 1 : 2];
                return out;
            }
            At Of(const Flat &f, const BSplineMap::Lifted &b, double mub, double mua) const {
                const SplinePair::At base = pair.Of(f.a, b);
                const Vector3 nb = b.Normal();
                const double wab = f.a.w[0] * b.w[0];
                return {base, base.gap * (mua * mub) + f.normal * (da * wab * mub) - nb * (db * wab * mua), f.normal, nb, f.normalAlongT, f.a.w[0], mub, mua};
            }
            At Of(const std::vector<double> &x) const { return Of(FlatOf(x[0], x[1]), pair.other.LiftedAt(pair.otherPatch, x[2], x[3], 1), x[4], x[5]); }
            size_t FlatNormalDegree(size_t j) const { return j == 0 ? Normal(pair.AcrossDegree(), !pair.flat.weights.empty()) : j == 1 ? Normal(pair.AlongDegree(), !pair.flat.weights.empty()) : 0; }
            size_t FlatWeightDegree(size_t j) const { return pair.flat.weights.empty() || j > 1 ? 0 : j == 0 ? pair.AcrossDegree() : pair.AlongDegree(); }
            size_t GapDegree(size_t j) const {
                if (j >= 4)
                    return 1;
                if (j < 2)
                    return std::max(j == 0 ? pair.AcrossDegree() : pair.AlongDegree(), FlatWeightDegree(j) + FlatNormalDegree(j));
                const size_t w = pair.other.weights.empty() ? 0 : j == 2 ? pair.other.uDegree : pair.other.vDegree;
                return std::max(pair.GapDegree(j), w + pair.NormalDegree(j));
            }
            size_t LengthDegree(bool isFlat, size_t j) const {
                if (isFlat)
                    return j == 5 ? 2 : j < 2 ? 2 * FlatNormalDegree(j) : 0;
                return j == 4 ? 2 : j == 2 || j == 3 ? 2 * pair.NormalDegree(j) : 0;
            }
            // every equation of the system on the grid of nodes (s fastest, then t, U, V, mu_b, mu_a): the flat once per (s, t),
            // the other once per (U, V) in lanes
            template <class System>
            std::vector<std::vector<double>> GridOf(const System &system, const std::vector<std::vector<double>> &nodes) const {
                std::vector<Flat> flat;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        flat.push_back(FlatOf(s, t));
                std::vector<Vertex> otherAt;
                for (const double v : nodes[3])
                    for (const double u : nodes[2])
                        otherAt.push_back({u, v});
                const std::vector<BSplineMap::Lifted> b = pair.other.LiftedAt(pair.otherPatch, otherAt, 1);
                const size_t count = system.ValuesOf(Of(flat[0], b[0], nodes[4][0], nodes[5][0])).size();
                std::vector<std::vector<double>> out(count, std::vector<double>(flat.size() * b.size() * nodes[4].size() * nodes[5].size()));
                size_t k = 0;
                for (const double mua : nodes[5])
                    for (const double mub : nodes[4])
                        for (const BSplineMap::Lifted &l : b)
                            for (const Flat &a : flat) {
                                const auto values = system.ValuesOf(Of(a, l, mub, mua));
                                for (size_t e = 0; e < count; ++e)
                                    out[e][k] = values[e];
                                ++k;
                            }
                return out;
            }
        };

        // `NormalSystem` for two moved surfaces: the slopes the bases' (a moved surface's tangent plane is its base's), the
        // gap moved, both lengths, the gap its filters
        struct TwoMovedNormalSystem {
            const TwoMovedPair &moved;
            size_t Unknowns() const { return 6; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const {
                const SplinePair &pair = moved.pair;
                if (e >= 6)
                    return moved.GapDegree(j);
                if (e == 4 || e == 5)
                    return moved.LengthDegree(e == 5, j);
                if (e < 2)
                    return j >= 4 ? 0 : pair.SlopeDegree(e == 0, j) + pair.NormalDegree(j);
                const bool b = !pair.other.weights.empty();
                const size_t p = j == 2 ? pair.other.uDegree : pair.other.vDegree;
                const bool isOwn = (e == 2) == (j == 2);
                return moved.GapDegree(j) + (j < 2 || j >= 4 ? 0 : isOwn ? SplinePair::Own(p, b) : SplinePair::Aside(p, b));
            }
            static std::array<double, 9> ValuesOf(const TwoMovedPair::At &at) {
                return {Dot(at.base.alongS, at.nb), Dot(at.base.alongT, at.nb), Dot(at.gap, at.base.alongU), Dot(at.gap, at.base.alongV), at.mub * at.mub - Dot(at.nb, at.nb),
                        at.mua * at.mua - Dot(at.na, at.na), at.gap.x, at.gap.y, at.gap.z};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(moved.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return moved.GridOf(*this, nodes); }
        };

        // a fold of a moved flat line against a moved surface: the gap 0 and the moved line's tangent in the other's tangent
        // plane, X_t w_a^2 mu_a^3 = (w P_t - w_t P) mu_a^3 + da w_a^2 (N_t mu_a^2 - N (N.N_t)), dotted with N_b; both lengths
        struct TwoMovedFoldSystem {
            const TwoMovedPair &moved;
            size_t Unknowns() const { return 6; }
            size_t Degree(size_t e, size_t j) const {
                const SplinePair &pair = moved.pair;
                if (e < 3)
                    return moved.GapDegree(j);
                if (e == 4 || e == 5)
                    return moved.LengthDegree(e == 5, j);
                if (j == 4)
                    return 0;
                if (j == 5)
                    return 3;
                if (j >= 2)
                    return pair.NormalDegree(j);
                return std::max(pair.SlopeDegree(false, j), 2 * moved.FlatWeightDegree(j) + 3 * moved.FlatNormalDegree(j));
            }
            std::array<double, 6> ValuesOf(const TwoMovedPair::At &at) const {
                const double mua2 = at.mua * at.mua;
                const Vector3 tangent = at.base.alongT * (mua2 * at.mua) + (at.naAlongT * mua2 - at.na * Dot(at.na, at.naAlongT)) * (moved.da * at.wa * at.wa);
                return {at.gap.x, at.gap.y, at.gap.z, Dot(tangent, at.nb), at.mub * at.mub - Dot(at.nb, at.nb), mua2 - Dot(at.na, at.na)};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(moved.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return moved.GridOf(*this, nodes); }
        };

        // a side face's line on one patch of its base: its point, homogeneous normal N and N's derivative along x (from the base's second
        // partials on the patch's own polynomial); the tangent along x at w, times mu^3: T = (W P_x - W_x P) mu^3 + side w W^2 (N_x mu^2 - N (N.N_x))
        struct SideLine {
            struct At {
                BSplineMap::Lifted l;
                Vector3 normal, normalAlongX;
            };
            const NormalSweepMap &sweep;
            const BSplineMap::Patch &patch;

            At Of(double x) const {
                const BSplineMap &b = sweep.base;
                const double U = sweep.isAlongV ? sweep.at : x, V = sweep.isAlongV ? x : sweep.at;
                const BSplineMap::Lifted l = b.LiftedAt(patch, U, V, 1);
                return {l, l.Normal(), b.NormalOn(patch, U, V, 1)[sweep.isAlongV ? 2 : 1]};
            }
            Vector3 TangentOf(const At &a, double w, double mu) const {
                const double W = a.l.w[0], mu2 = mu * mu;
                return SplinePair::Slope(a.l, sweep.isAlongV ? 2 : 1) * (mu2 * mu) +
                       (a.normalAlongX * mu2 - a.normal * Dot(a.normal, a.normalAlongX)) * (sweep.side * w * W * W);
            }
            size_t P() const { return sweep.isAlongV ? sweep.base.vDegree : sweep.base.uDegree; }
            bool IsRational() const { return !sweep.base.weights.empty(); }
            size_t NormalDegree() const { return IsRational() ? 4 * P() - 1 : 2 * P() - 1; }
            size_t GapDegree() const { return std::max(P(), (IsRational() ? P() : 0) + NormalDegree()); }
            size_t TangentDegree() const { return std::max(SplinePair::Own(P(), IsRational()), 2 * (IsRational() ? P() : 0) + 3 * NormalDegree()); }
        };

        // two side faces: x = (s, t, x_b, w_b, mu_b, mu_a), (s, t) = (x_a, w_a) or, the lines along x, (w_a, x_a);
        // the gap mu_a mu_b (W_b P_a - W_a P_b) + side w_a W_a W_b mu_b N_a - side w_b W_a W_b mu_a N_b, each face's tangents T along x and N along w
        struct TwoSidePair {
            struct At {
                Vector3 gap, tangentA, normalA, tangentB, normalB, sideNormalB;
                double mub, mua;
            };
            const SideLine &a, &b;
            bool isAlongU;

            At Of(const SideLine::At &p, double wa, double mua, const SideLine::At &q, double wb, double mub) const {
                const double Wa = p.l.w[0], Wb = q.l.w[0], W = Wa * Wb;
                const Vector3 tb = b.TangentOf(q, wb, mub);
                return {(p.l.p[0] * Wb - q.l.p[0] * Wa) * (mua * mub) + p.normal * (a.sweep.side * wa * W * mub) - q.normal * (b.sweep.side * wb * W * mua),
                        a.TangentOf(p, wa, mua), p.normal, tb, q.normal, Cross(tb, q.normal), mub, mua};
            }
            At Of(const std::vector<double> &x) const { return Of(a.Of(x[isAlongU ? 1 : 0]), x[isAlongU ? 0 : 1], x[5], b.Of(x[2]), x[3], x[4]); }
            bool IsX(size_t j) const { return j == (isAlongU ? 1u : 0u); }
            size_t GapDegree(size_t j) const { return j == 2 ? b.GapDegree() : j < 2 && IsX(j) ? a.GapDegree() : 1; }
            size_t LengthDegree(bool isFlat, size_t j) const {
                return isFlat ? (j == 5 ? 2 : j < 2 && IsX(j) ? 2 * a.NormalDegree() : 0) : j == 4 ? 2 : j == 2 ? 2 * b.NormalDegree() : 0;
            }
            // a's tangent along x or along w dotted with b's normal T_b x N_b
            size_t SlopeDegree(bool isAlongX, size_t j) const {
                if (j < 2)
                    return IsX(j) ? (isAlongX ? a.TangentDegree() : a.NormalDegree()) : isAlongX ? 1 : 0;
                return j == 2 ? b.TangentDegree() + b.NormalDegree() : j == 3 ? 1 : j == 4 ? 3 : isAlongX ? 3 : 0;
            }
            // every equation on the grid of nodes (s fastest, then t, x_b, w_b, mu_b, mu_a): each face's line once per x
            template <class System>
            std::vector<std::vector<double>> GridOf(const System &system, const std::vector<std::vector<double>> &nodes) const {
                std::vector<SideLine::At> p, q;
                for (const double x : nodes[isAlongU ? 1 : 0])
                    p.push_back(a.Of(x));
                for (const double x : nodes[2])
                    q.push_back(b.Of(x));
                const size_t count = system.ValuesOf(Of(p[0], 0.0, 1.0, q[0], 0.0, 1.0)).size();
                std::vector<std::vector<double>> out(count, std::vector<double>(nodes[0].size() * nodes[1].size() * q.size() * nodes[3].size() * nodes[4].size() * nodes[5].size()));
                size_t k = 0;
                for (const double mua : nodes[5])
                    for (const double mub : nodes[4])
                        for (const double wb : nodes[3])
                            for (const SideLine::At &other : q)
                                for (size_t j = 0; j < nodes[1].size(); ++j)
                                    for (size_t i = 0; i < nodes[0].size(); ++i) {
                                        const auto values = system.ValuesOf(Of(p[isAlongU ? j : i], isAlongU ? nodes[0][i] : nodes[1][j], mua, other, wb, mub));
                                        for (size_t e = 0; e < count; ++e)
                                            out[e][k] = values[e];
                                        ++k;
                                    }
                return out;
            }
        };

        // a fold of the flat side face's lines (straight along w, or along x at one w): the gap 0, the line's tangent across the other's normal
        struct TwoSideFoldSystem {
            const TwoSidePair &pair;
            size_t Unknowns() const { return 6; }
            size_t Degree(size_t e, size_t j) const {
                return e < 3 ? pair.GapDegree(j) : e == 3 ? pair.SlopeDegree(pair.isAlongU, j) : pair.LengthDegree(e == 5, j);
            }
            std::array<double, 6> ValuesOf(const TwoSidePair::At &at) const {
                return {at.gap.x, at.gap.y, at.gap.z, Dot(pair.isAlongU ? at.tangentA : at.normalA, at.sideNormalB), at.mub * at.mub - Dot(at.normalB, at.normalB),
                        at.mua * at.mua - Dot(at.normalA, at.normalA)};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(pair.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return pair.GridOf(*this, nodes); }
        };

        // both tangents of the flat side face across the other's normal, the gap across the other's tangents, both lengths; the gap its filters
        struct TwoSideNormalSystem {
            const TwoSidePair &pair;
            size_t Unknowns() const { return 6; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const {
                if (e >= 6)
                    return pair.GapDegree(j);
                if (e >= 4)
                    return pair.LengthDegree(e == 5, j);
                if (e < 2)
                    return pair.SlopeDegree(e == 0, j);
                const size_t along = j == 2 ? (e == 2 ? pair.b.TangentDegree() : pair.b.NormalDegree()) : e == 3 ? 0 : j == 3 ? 1 : j == 4 ? 3 : 0;
                return pair.GapDegree(j) + along;
            }
            static std::array<double, 9> ValuesOf(const TwoSidePair::At &at) {
                return {Dot(at.tangentA, at.sideNormalB), Dot(at.normalA, at.sideNormalB), Dot(at.gap, at.tangentB), Dot(at.gap, at.normalB),
                        at.mub * at.mub - Dot(at.normalB, at.normalB), at.mua * at.mua - Dot(at.normalA, at.normalA), at.gap.x, at.gap.y, at.gap.z};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(pair.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return pair.GridOf(*this, nodes); }
        };

        // a B-spline patch against a thickened surface's side face: x = (s, t, x, w, mu), the side
        // point B(x) + side w n(x) on the base's line, the gap mu (W P_a - w_a P) - side w w_a W N (N the homogeneous normal,
        // mu its length). The side face's tangent along x moved: T = (W P_x - W_x P) mu^3 + side w W^2 (N_x mu^2 - N (N.N_x))
        // (N_x from the base's second partials on the patch's own polynomial), its normal T x N, its tangent along w N
        struct SidePair {
            using Side = SideLine::At;
            struct At {
                Vector3 gap, alongS, alongT, tangent, normal, sideNormal;
                double mu;
            };

            const SplinePair &pair;
            const NormalSweepMap &sweep;

            static size_t Normal(size_t p, bool isRational) { return isRational ? 4 * p - 1 : 2 * p - 1; }
            Side SideOf(double x) const { return SideLine{sweep, pair.otherPatch}.Of(x); }
            At Of(const BSplineMap::Lifted &a, const Side &b, double w, double mu) const {
                const Vector3 du = SplinePair::Slope(a, 1), dv = SplinePair::Slope(a, 2), alongX = SplinePair::Slope(b.l, sweep.isAlongV ? 2 : 1);
                const double W = b.l.w[0], mu2 = mu * mu;
                const Vector3 gap = (a.p[0] * W - b.l.p[0] * a.w[0]) * mu - b.normal * (sweep.side * w * a.w[0] * W);
                const Vector3 tangent = alongX * (mu2 * mu) + (b.normalAlongX * mu2 - b.normal * Dot(b.normal, b.normalAlongX)) * (sweep.side * w * W * W);
                return {gap, pair.isAlongU ? dv : du, pair.isAlongU ? du : dv, tangent, b.normal, Cross(tangent, b.normal), mu};
            }
            At Of(const std::vector<double> &x) const { return Of(pair.FlatAt(x[0], x[1]), SideOf(x[2]), x[3], x[4]); }
            size_t P() const { return sweep.isAlongV ? pair.other.vDegree : pair.other.uDegree; }
            bool IsRational() const { return !pair.other.weights.empty(); }
            size_t NormalDegree() const { return Normal(P(), IsRational()); }
            size_t GapDegree(size_t j) const {
                if (j < 2)
                    return pair.GapDegree(j);
                return j == 2 ? std::max(P(), (IsRational() ? P() : 0) + NormalDegree()) : 1;
            }
            size_t TangentDegree(size_t j) const {
                const size_t w = IsRational() ? P() : 0;
                return j == 2 ? std::max(SplinePair::Own(P(), IsRational()), 2 * w + 3 * NormalDegree()) : j == 3 ? 1 : j == 4 ? 3 : 0;
            }
            size_t SideNormalDegree(size_t j) const { return j == 2 ? TangentDegree(j) + NormalDegree() : TangentDegree(j); }
            size_t LengthDegree(size_t j) const { return j == 2 ? 2 * NormalDegree() : j == 4 ? 2 : 0; }
            // every equation of the system on the grid of nodes (s fastest, then t, x, w, mu): the flat once per (s, t) in
            // lanes, the side's line once per x
            template <class System>
            std::vector<std::vector<double>> GridOf(const System &system, const std::vector<std::vector<double>> &nodes) const {
                std::vector<Vertex> flatAt;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        flatAt.push_back(pair.isAlongU ? Vertex{t, s} : Vertex{s, t});
                const std::vector<BSplineMap::Lifted> a = pair.flat.LiftedAt(pair.flatPatch, flatAt, 1);
                std::vector<Side> side;
                for (const double x : nodes[2])
                    side.push_back(SideOf(x));
                const size_t count = system.ValuesOf(Of(a[0], side[0], nodes[3][0], nodes[4][0])).size();
                std::vector<std::vector<double>> out(count, std::vector<double>(a.size() * side.size() * nodes[3].size() * nodes[4].size()));
                size_t k = 0;
                for (const double mu : nodes[4])
                    for (const double w : nodes[3])
                        for (const Side &b : side)
                            for (const BSplineMap::Lifted &l : a) {
                                const auto values = system.ValuesOf(Of(l, b, w, mu));
                                for (size_t e = 0; e < count; ++e)
                                    out[e][k] = values[e];
                                ++k;
                            }
                return out;
            }
        };

        // a fold of the flat patch's lines against a side face: the gap 0, the line's slope across the side face's normal
        struct SideFoldSystem {
            const SidePair &side;
            size_t Unknowns() const { return 5; }
            size_t Degree(size_t e, size_t j) const {
                if (e < 3)
                    return side.GapDegree(j);
                if (e == 4)
                    return side.LengthDegree(j);
                return j < 2 ? side.pair.SlopeDegree(false, j) : side.SideNormalDegree(j);
            }
            static std::array<double, 5> ValuesOf(const SidePair::At &at) {
                return {at.gap.x, at.gap.y, at.gap.z, Dot(at.alongT, at.sideNormal), at.mu * at.mu - Dot(at.normal, at.normal)};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(side.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return side.GridOf(*this, nodes); }
        };

        // `NormalSystem` against a side face: both of the flat's slopes across its normal, the gap across its tangents (T
        // along x, N along w), the length; the gap its filters
        struct SideNormalSystem {
            const SidePair &side;
            size_t Unknowns() const { return 5; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const {
                if (e >= 5)
                    return side.GapDegree(j);
                if (e == 4)
                    return side.LengthDegree(j);
                if (e < 2)
                    return j < 2 ? side.pair.SlopeDegree(e == 0, j) : side.SideNormalDegree(j);
                if (j < 2)
                    return side.GapDegree(j);
                if (e == 2)
                    return side.GapDegree(j) + side.TangentDegree(j);
                return side.GapDegree(j) + (j == 2 ? side.NormalDegree() : 0);
            }
            static std::array<double, 8> ValuesOf(const SidePair::At &at) {
                return {Dot(at.alongS, at.sideNormal), Dot(at.alongT, at.sideNormal), Dot(at.gap, at.tangent), Dot(at.gap, at.normal),
                        at.mu * at.mu - Dot(at.normal, at.normal), at.gap.x, at.gap.y, at.gap.z};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(side.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return side.GridOf(*this, nodes); }
        };

        // a moved B-spline patch (an offset face's base, moved by da) against a side face: x = (s, t, x, w, mu_b, mu_a), the
        // gap mu_a mu_b (W P_a - w_a P_B) + da w_a W mu_b N_a - side w w_a W mu_a N_B (`SidePair`'s with the flat moved as
        // `TwoMovedPair`'s), the side's tangents and normal as `SidePair`'s, the moved line's tangent along t as
        // `TwoMovedFoldSystem`'s
        struct MovedSidePair {
            struct At {
                Vector3 gap, alongS, alongT, foldTangent, tangent, normal, sideNormal, flatNormal;
                double mub, mua;
            };

            const SidePair &side;
            const TwoMovedPair &flat;

            At Of(const TwoMovedPair::Flat &f, const SidePair::Side &b, double w, double mub, double mua) const {
                const SplinePair &pair = side.pair;
                const NormalSweepMap &sweep = side.sweep;
                const Vector3 du = SplinePair::Slope(f.a, 1), dv = SplinePair::Slope(f.a, 2), alongX = SplinePair::Slope(b.l, sweep.isAlongV ? 2 : 1);
                const Vector3 alongS = pair.isAlongU ? dv : du, alongT = pair.isAlongU ? du : dv;
                const double W = b.l.w[0], wa = f.a.w[0], mub2 = mub * mub, mua2 = mua * mua;
                const Vector3 gap = (f.a.p[0] * W - b.l.p[0] * wa) * (mua * mub) + f.normal * (flat.da * wa * W * mub) - b.normal * (sweep.side * w * wa * W * mua);
                const Vector3 tangent = alongX * (mub2 * mub) + (b.normalAlongX * mub2 - b.normal * Dot(b.normal, b.normalAlongX)) * (sweep.side * w * W * W);
                const Vector3 foldTangent = alongT * (mua2 * mua) + (f.normalAlongT * mua2 - f.normal * Dot(f.normal, f.normalAlongT)) * (flat.da * wa * wa);
                return {gap, alongS, alongT, foldTangent, tangent, b.normal, Cross(tangent, b.normal), f.normal, mub, mua};
            }
            At Of(const std::vector<double> &x) const { return Of(flat.FlatOf(x[0], x[1]), side.SideOf(x[2]), x[3], x[4], x[5]); }
            size_t GapDegree(size_t j) const { return j < 2 ? flat.GapDegree(j) : j < 4 ? side.GapDegree(j) : 1; }
            size_t TangentDegree(size_t j) const { return j < 5 ? side.TangentDegree(j) : 0; }
            size_t SideNormalDegree(size_t j) const { return j < 5 ? side.SideNormalDegree(j) : 0; }
            size_t LengthDegree(bool isFlat, size_t j) const {
                if (isFlat)
                    return j == 5 ? 2 : j < 2 ? 2 * flat.FlatNormalDegree(j) : 0;
                return j < 5 ? side.LengthDegree(j) : 0;
            }
            // every equation of the system on the grid of nodes (s fastest, then t, x, w, mu_b, mu_a): the flat once per (s, t),
            // the side's line once per x
            template <class System>
            std::vector<std::vector<double>> GridOf(const System &system, const std::vector<std::vector<double>> &nodes) const {
                std::vector<TwoMovedPair::Flat> a;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        a.push_back(flat.FlatOf(s, t));
                std::vector<SidePair::Side> b;
                for (const double x : nodes[2])
                    b.push_back(side.SideOf(x));
                const size_t count = system.ValuesOf(Of(a[0], b[0], nodes[3][0], nodes[4][0], nodes[5][0])).size();
                std::vector<std::vector<double>> out(count, std::vector<double>(a.size() * b.size() * nodes[3].size() * nodes[4].size() * nodes[5].size()));
                size_t k = 0;
                for (const double mua : nodes[5])
                    for (const double mub : nodes[4])
                        for (const double w : nodes[3])
                            for (const SidePair::Side &l : b)
                                for (const TwoMovedPair::Flat &f : a) {
                                    const auto values = system.ValuesOf(Of(f, l, w, mub, mua));
                                    for (size_t e = 0; e < count; ++e)
                                        out[e][k] = values[e];
                                    ++k;
                                }
                return out;
            }
        };

        // `SideNormalSystem` for a moved flat: the slopes the base's, the gap moved, both lengths, the gap its filters
        struct MovedSideNormalSystem {
            const MovedSidePair &moved;
            size_t Unknowns() const { return 6; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const {
                if (e >= 6)
                    return moved.GapDegree(j);
                if (e == 4 || e == 5)
                    return moved.LengthDegree(e == 5, j);
                if (e < 2)
                    return j < 2 ? moved.side.pair.SlopeDegree(e == 0, j) : moved.SideNormalDegree(j);
                if (j < 2)
                    return moved.GapDegree(j);
                if (e == 2)
                    return moved.GapDegree(j) + moved.TangentDegree(j);
                return moved.GapDegree(j) + (j == 2 ? moved.side.NormalDegree() : 0);
            }
            static std::array<double, 9> ValuesOf(const MovedSidePair::At &at) {
                return {Dot(at.alongS, at.sideNormal), Dot(at.alongT, at.sideNormal), Dot(at.gap, at.tangent), Dot(at.gap, at.normal),
                        at.mub * at.mub - Dot(at.normal, at.normal), at.mua * at.mua - Dot(at.flatNormal, at.flatNormal), at.gap.x, at.gap.y, at.gap.z};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(moved.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return moved.GridOf(*this, nodes); }
        };

        // a fold of a moved flat line against a side face: the gap 0, the moved line's tangent across the side's normal
        struct MovedSideFoldSystem {
            const MovedSidePair &moved;
            size_t Unknowns() const { return 6; }
            size_t Degree(size_t e, size_t j) const {
                if (e < 3)
                    return moved.GapDegree(j);
                if (e == 4 || e == 5)
                    return moved.LengthDegree(e == 5, j);
                if (j == 5)
                    return 3;
                if (j >= 2)
                    return moved.SideNormalDegree(j);
                return std::max(moved.side.pair.SlopeDegree(false, j), 2 * moved.flat.FlatWeightDegree(j) + 3 * moved.flat.FlatNormalDegree(j));
            }
            static std::array<double, 6> ValuesOf(const MovedSidePair::At &at) {
                return {at.gap.x, at.gap.y, at.gap.z, Dot(at.foldTangent, at.sideNormal), at.mub * at.mub - Dot(at.normal, at.normal),
                        at.mua * at.mua - Dot(at.flatNormal, at.flatNormal)};
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(moved.Of(x))[e]; }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const { return moved.GridOf(*this, nodes); }
        };

        // a box search's result whatever its system
        struct Searched {
            std::vector<std::vector<double>> solutions;
            std::vector<std::array<std::vector<double>, 2>> bounds;
            std::vector<std::vector<double>> unsettled;
            bool isComplete = true;
        };

        template <class System>
        Searched SearchedBy(const System &system, const std::vector<double> &from, const std::vector<double> &to, size_t budget) {
            auto f = BoxSearch<System>(system, from, to).Solutions(budget);
            return {std::move(f.solutions), std::move(f.bounds), std::move(f.unsettled), f.isComplete};
        }

        // `RuledNormalSystem` against a moved surface: s held, the rest of `MovedNormalSystem` in (t, U, V, mu)
        struct MovedRuledNormalSystem {
            const MovedNormalSystem &normal;
            double s;
            size_t Unknowns() const { return 4; }
            size_t Filters() const { return 3; }
            size_t Degree(size_t e, size_t j) const { return normal.Degree(e + 1, j + 1); }
            double Value(size_t e, const std::vector<double> &x) const { return normal.Value(e + 1, {s, x[0], x[1], x[2], x[3]}); }
        };

        // det(S_t, B_U, B_V) 0 within its rounding over the box lo to hi of (s, t, U, V): at every node of the tensor of
        // Chebyshev points of its degrees (a polynomial of those degrees zero at all of them is zero)
        bool IsTangentAlong(const SplinePair &pair, const std::vector<double> &lo, const std::vector<double> &hi) {
            const FoldSystem system{pair};
            const TangentRounding rounding(pair.flat, pair.flatPatch, pair.AlongDegree(), hi[1] - lo[1], pair.other, pair.otherPatch, hi[2] - lo[2], hi[3] - lo[3]);
            std::array<size_t, 4> count{};
            size_t total = 1;
            for (size_t j = 0; j < 4; ++j)
                total *= (count[j] = system.Degree(3, j) + 1);
            std::vector<double> x(4);
            for (size_t k = 0; k < total; ++k) {
                for (size_t j = 0, rest = k; j < 4; rest /= count[j], ++j) {
                    const size_t i = rest % count[j], d = count[j] - 1;
                    x[j] = 0.5 * (lo[j] + hi[j]) + (d == 0 ? 0.0 : 0.5 * (hi[j] - lo[j]) * std::cos(std::numbers::pi * (double)i / (double)d));
                }
                const SplinePair::At at = pair.Of(x);
                if (!rounding.IsZero(at.alongT, at.alongU, at.alongV))
                    return false;
            }
            return true;
        }

        // the second form of a surface (its partials p) along the unit normal n in the orthonormal tangent frame e1, e2: its
        // entries (11, 12, 22)
        std::array<double, 3> SecondFormIn(const SurfacePartials &p, const Vector3 &n, const Vector3 &e1, const Vector3 &e2) {
            const double e = Dot(p.u, p.u), f = Dot(p.u, p.v), g = Dot(p.v, p.v), det = e * g - f * f;
            const auto coefficients = [&](const Vector3 &d) {
                const double a = Dot(p.u, d), b = Dot(p.v, d);
                return Vertex{(g * a - f * b) / det, (e * b - f * a) / det};
            };
            const double l = Dot(p.uu, n), m = Dot(p.uv, n), k = Dot(p.vv, n);
            const auto form = [&](const Vertex &x, const Vertex &y) { return l * x.x * y.x + m * (x.x * y.y + x.y * y.x) + k * x.y * y.y; };
            const Vertex c1 = coefficients(e1), c2 = coefficients(e2);
            return {form(c1, c1), form(c1, c2), form(c2, c2)};
        }

    }

    Vector3 FlatCut::Local(double u, double v) const {
        const Vector3 round = x * std::cos(u) + y * std::sin(u);
        switch (kind) {
            case Kind::plane:
                return x * u + y * v;
            case Kind::cylinder:
                return round * r1 + z * v;
            case Kind::cone:
                return round * (v * std::sin(r2)) + z * (v * std::cos(r2));
            case Kind::sphere:
                return round * (r1 * std::cos(v)) + z * (r1 * std::sin(v));
            case Kind::ball:
                return flatBall->surface->PointAt({u, v}) - origin;
            case Kind::bspline:
                if (flatSwept)
                    return flatSwept->ToXYZ({u * flatSwept->sScale, v}) - origin;
                if (flatOffset)
                    return flatOffset->ToXYZ({u * flatOffset->uScale, v * flatOffset->vScale}) - origin;
                return spline->ToXYZ({u * spline->uScale, v * spline->vScale}) - origin;
            default:
                return round * (r1 + r2 * std::cos(v)) + z * (r2 * std::sin(v));
        }
    }

    // against a B-spline surface: from its foot point
    double FlatCut::DistanceToOther(double u, double v) const {
        const Vector3 p = Local(u, v);
        if (otherOffset)
            return Norm(origin + p - otherOffset->ToXYZ(otherOffset->ToUV(origin + p)));
        // against a fillet face: its equation's value over its slope (|x - c|^2 - r^2 over 2 |x - c|)
        if (otherBall) {
            const Implicit f = otherBall->surface->EquationAt(origin + p);
            return f.value / Norm(f.gradient);
        }
        if (otherSweep)
            return Norm(origin + p - otherSweep->ToXYZ(otherSweep->ToUV(origin + p)));
        if (otherSpline)
            return Norm(origin + p - otherSpline->ToXYZ(otherSpline->ToUV(origin + p)));
        if (torus) {
            const Vector3 q = p - torus->at;
            const double h = Dot(q, torus->axis), round = std::sqrt(std::max(0.0, Dot(q, q) - h * h)), rho = round - torus->major;
            const double off = std::sqrt(rho * rho + h * h) - torus->minor;
            if (torus->minor < torus->major)
                return off;
            // a spindle's equation, and so the lines, hold its other part as well: from the nearer one (a point of the other lies on no face, `Locate`)
            const double other = std::hypot(round + torus->major, h) - torus->minor;
            return std::abs(other) < std::abs(off) ? other : off;
        }
        const double g = cut.Value(p), n = Norm(other.Gradient(p));
        return n > 0.0 ? g / n : g;
    }

    // where both faces are of one kind the other's equation less the flat one's, which is 0 on it: nearly equal surfaces then
    // leave only their small differences (the difference form). The window: the flat face's domain in angular (u, v) (its
    // pictures at 64 points each); a turned sphere the whole sphere; a plane turned along its cut its box's corners
    std::optional<FlatCut> FlatCut::Of(const Face3d &flat, const Face3d &other, size_t cells) {
        const SurfaceMap &a = flat.Map(), &b = other.Map();
        // a fillet face the other face always, on two faces of the five kinds, B-spline or offset
        // faces; against an offset face or a side face not yet
        if (std::holds_alternative<RollingBallMap>(a) && !std::holds_alternative<RollingBallMap>(b))
            return Of(other, flat, cells);
        if (const RollingBallMap *ball = std::get_if<RollingBallMap>(&b)) {
            // two fillet faces: the flat one along its section arcs
            if (const RollingBallMap *own = std::get_if<RollingBallMap>(&a)) {
                const BBox3 box = flat.Box();
                FlatCut c;
                c.kind = Kind::ball;
                c.flatBall = own;
                c.otherBall = ball;
                c.origin = (box.lo + box.hi) * 0.5;
                c.flatFace = &flat;
                c.otherFace = &other;
                c.nu = c.nv = cells;
                c.u1 = own->surface->Length();
                c.v1 = own->surface->Across();
                return c;
            }
            // an offset face against a fillet face: the offset face flat, its base's lines moved
            if (const OffsetMap *ma = std::get_if<OffsetMap>(&a)) {
                const BBox3 box = flat.Box();
                FlatCut c;
                c.kind = Kind::bspline;
                c.spline = &ma->base;
                c.flatOffset = ma;
                c.otherBall = ball;
                c.origin = (box.lo + box.hi) * 0.5;
                c.flatFace = &flat;
                c.otherFace = &other;
                c.nu = c.nv = cells;
                c.u0 = ma->base.uKnots[ma->base.uDegree];
                c.u1 = ma->base.uKnots[ma->base.UCount()];
                c.v0 = ma->base.vKnots[ma->base.vDegree];
                c.v1 = ma->base.vKnots[ma->base.VCount()];
                return c;
            }
            if (std::holds_alternative<NormalSweepMap>(a))
                throw std::invalid_argument("a cut of a thickened surface's side face with a fillet face is not built yet");
            if (std::holds_alternative<NormalSweepMap>(ball->surface->Ball().A()) || std::holds_alternative<NormalSweepMap>(ball->surface->Ball().B()))
                throw std::invalid_argument("a cut with a fillet face on a thickened surface's side face is not built yet");
        }
        if (std::holds_alternative<BSplineMap>(b) && !std::holds_alternative<BSplineMap>(a))
            return Of(other, flat, cells);
        // a B-spline face against a plane, cylinder, cone, sphere or torus the flattened one, the
        // other's equation about its box's middle; its window its surface's own (U, V) range
        // a plane, cylinder, cone, sphere or torus against an offset face by its exact B-spline form over its window
        if (std::holds_alternative<OffsetMap>(a) && !std::holds_alternative<OffsetMap>(b) && !std::holds_alternative<BSplineMap>(b) &&
            !std::holds_alternative<NormalSweepMap>(b))
            return Of(other, flat, cells);
        // a side face the other face, but against another side face: both then, the flat one in its own (x, w)
        if (std::holds_alternative<NormalSweepMap>(a) && !std::holds_alternative<NormalSweepMap>(b))
            return Of(other, flat, cells);
        if (const NormalSweepMap *own = std::get_if<NormalSweepMap>(&a)) {
            const NormalSweepMap &swept = std::get<NormalSweepMap>(b);
            const BBox3 box = flat.Box();
            FlatCut c;
            c.kind = Kind::bspline;
            c.spline = &own->base;
            c.flatSwept = own;
            c.otherSpline = &swept.base;
            c.otherSweep = &swept;
            c.origin = (box.lo + box.hi) * 0.5;
            c.flatFace = &flat;
            c.otherFace = &other;
            c.nu = c.nv = cells;
            c.u0 = c.RangeOf(true)[0];
            c.u1 = c.RangeOf(true)[1];
            c.v0 = own->w0;
            c.v1 = own->w1;
            return c;
        }
        // two offset faces: the one of fewer patches flat, moved too; an offset face against a side face the offset face flat,
        // its base's lines moved
        const OffsetMap *ma = std::get_if<OffsetMap>(&a), *mb = std::get_if<OffsetMap>(&b);
        const NormalSweepMap *sw = std::get_if<NormalSweepMap>(&b);
        if (ma && (mb || sw)) {
            if (mb && mb->base.PatchCount() < ma->base.PatchCount())
                return Of(other, flat, cells);
            const BBox3 box = flat.Box();
            FlatCut c;
            c.kind = Kind::bspline;
            c.spline = &ma->base;
            c.flatOffset = ma;
            c.otherSpline = mb ? &mb->base : &sw->base;
            c.otherOffset = mb;
            c.otherSweep = sw;
            c.origin = (box.lo + box.hi) * 0.5;
            c.flatFace = &flat;
            c.otherFace = &other;
            c.nu = c.nv = cells;
            c.u0 = ma->base.uKnots[ma->base.uDegree];
            c.u1 = ma->base.uKnots[ma->base.UCount()];
            c.v0 = ma->base.vKnots[ma->base.vDegree];
            c.v1 = ma->base.vKnots[ma->base.VCount()];
            return c;
        }
        std::shared_ptr<const BSplineMap> converted;
        if ((std::holds_alternative<OffsetMap>(b) || std::holds_alternative<NormalSweepMap>(b) || std::holds_alternative<RollingBallMap>(b)) &&
            (std::holds_alternative<PlaneMap>(a) || std::holds_alternative<CylinderMap>(a) ||
                                                     std::holds_alternative<ConeMap>(a) || std::holds_alternative<SphereMap>(a) || std::holds_alternative<TorusMap>(a)))
            converted = std::make_shared<const BSplineMap>(ExactBSplineOf(a, flat.Domain().Box()));
        if (const BSplineMap *s = converted ? converted.get() : std::get_if<BSplineMap>(&a)) {
            // against a B-spline face the face with fewer patches flattened
            const BSplineMap *o = std::get_if<BSplineMap>(&b);
            const OffsetMap *moved = std::get_if<OffsetMap>(&b);
            const NormalSweepMap *swept = std::get_if<NormalSweepMap>(&b);
            const RollingBallMap *ball = std::get_if<RollingBallMap>(&b);
            if (o && o->PatchCount() < s->PatchCount())
                return Of(other, flat, cells);
            const BBox3 box = flat.Box();
            FlatCut c;
            c.kind = Kind::bspline;
            c.spline = s;
            c.ownSpline = converted;
            c.origin = (box.lo + box.hi) * 0.5;
            const std::optional<Quadric> qb = o || moved || swept || ball          ? std::optional<Quadric>()
                                              : std::holds_alternative<ConeMap>(b) ? std::optional(ConeAboutApex(std::get<ConeMap>(b), c.origin))
                                                                                   : QuadricOf(b, c.origin);
            if (o)
                c.otherSpline = o;
            else if (moved) {
                c.otherSpline = &moved->base;
                c.otherOffset = moved;
            } else if (swept) {
                c.otherSpline = &swept->base;
                c.otherSweep = swept;
            } else if (ball)
                c.otherBall = ball;
            else if (qb)
                c.cut = c.other = *qb;
            else {
                const TorusMap &t = std::get<TorusMap>(b);
                c.torus = Torus{t.frame.Origin() - c.origin, t.frame.Normal(), t.majorRadius, t.minorRadius};
            }
            c.flatFace = &flat;
            c.otherFace = &other;
            c.nu = c.nv = cells;
            c.u0 = s->uKnots[s->uDegree];
            c.u1 = s->uKnots[s->UCount()];
            c.v0 = s->vKnots[s->vDegree];
            c.v1 = s->vKnots[s->VCount()];
            return c;
        }
        if (IsFlattenedBefore(b, a))
            return Of(other, flat, cells);
        Placed placed = PlacedOf(a);
        const Placed with = PlacedOf(b);
        bool isSphereTurned = false;
        if (placed.kind == Kind::sphere && with.kind == Kind::cone) {
            const Vector3 d = Normalized(placed.origin - with.origin);
            placed.x = d;
            placed.z = Perpendicular(d);
            placed.y = Cross(placed.z, placed.x);
            isSphereTurned = true;
        } else if (placed.kind == Kind::sphere)
            if (const std::optional<Vector3> axis = CommonAxis(placed, b)) {
                placed.z = *axis;
                placed.x = Perpendicular(*axis);
                placed.y = Cross(placed.z, placed.x);
                isSphereTurned = true;
            }
        const std::optional<Vector3> along = placed.kind == Kind::plane ? CutDirection(placed, b) : std::nullopt;
        if (along) {
            placed.x = *along;
            placed.y = Cross(placed.z, placed.x);
        }
        const Vector3 origin = placed.origin;
        const std::optional<Quadric> qb = with.kind == Kind::cone && placed.kind != Kind::cone ? std::optional(ConeAboutApex(std::get<ConeMap>(b), origin)) : QuadricOf(b, origin);
        const std::optional<Quadric> qa = placed.kind == with.kind ? QuadricOf(a, origin) : std::nullopt;
        FlatCut c;
        c.kind = placed.kind;
        c.x = placed.x;
        c.y = placed.y;
        c.z = placed.z;
        c.origin = origin;
        c.r1 = placed.r1;
        c.r2 = placed.r2;
        if (qb) {
            c.other = *qb;
            c.cut = qa ? qb->Minus(*qa) : *qb;
            c.isDifference = qa.has_value();
        } else {
            const TorusMap &t = std::get<TorusMap>(b);
            c.torus = Torus{t.frame.Origin() - origin, t.frame.Normal(), t.majorRadius, t.minorRadius};
        }
        c.flatFace = &flat;
        c.otherFace = &other;
        c.isTurned = isSphereTurned || along.has_value();
        c.nu = c.nv = cells;
        if (isSphereTurned) {
            c.u0 = 0.0;
            c.u1 = 2.0 * std::numbers::pi;
            c.v0 = -0.5 * std::numbers::pi;
            c.v1 = 0.5 * std::numbers::pi;
            return c;
        }
        BBox window;
        if (along) {
            const BBox3 box = flat.Box();
            c.u0 = c.v0 = 0.0;
            c.u1 = c.v1 = 0.0;
            for (int k = 0; k < 8; ++k)
                window.Grow(c.ParametersOf({k & 1 ? box.hi.x : box.lo.x, k & 2 ? box.hi.y : box.lo.y, k & 4 ? box.hi.z : box.lo.z}));
        } else
            for (const Edge &e : flat.Domain().Edges().Edges())
                for (int k = 0; k <= 64; ++k)
                    window.Grow(AngularOf(a, ExactPointAtFraction(e, (double)k / 64.0)));
        // no further along a direction the face may be long in (a plane's both, a cylinder's and a cone's rulings) than the other face's box reaches, a
        // hundredth of it more: the lines' polynomials over a plate a hundred times the other's size lose their roots' digits
        if (placed.kind == Kind::plane || placed.kind == Kind::cylinder || placed.kind == Kind::cone) {
            const BBox3 reach = other.Box();
            const double stretch = placed.kind == Kind::cone ? 1.0 / std::cos(c.r2) : 1.0;
            const auto held = [&](const Vector3 &direction, double &lo, double &hi) {
                double from = std::numeric_limits<double>::infinity(), to = -from;
                for (int k = 0; k < 8; ++k) {
                    const double at = Dot(Vector3{k & 1 ? reach.hi.x : reach.lo.x, k & 2 ? reach.hi.y : reach.lo.y, k & 4 ? reach.hi.z : reach.lo.z} - origin, direction) * stretch;
                    from = std::min(from, at);
                    to = std::max(to, at);
                }
                const double margin = 0.01 * (to - from);
                if (std::max(lo, from - margin) < std::min(hi, to + margin)) {
                    lo = std::max(lo, from - margin);
                    hi = std::min(hi, to + margin);
                }
            };
            if (placed.kind == Kind::plane)
                held(c.x, window.x0, window.x1);
            held(placed.kind == Kind::plane ? c.y : c.z, window.y0, window.y1);
        }
        c.u0 = window.x0;
        c.u1 = window.x1;
        c.v0 = window.y0;
        c.v1 = window.y1;
        return c;
    }

    // round the surface the turn about the middle of the face's window: a point on the edge of a quarter cylinder at u 0 came
    // out a whole turn on, its seed outside the face (fuzz seeds 3000, 3060, 3100)
    Vertex FlatCut::ParametersOf(const Vector3 &p) const {
        if (kind == Kind::ball)
            return flatBall->surface->UVOf(p);
        if (kind == Kind::bspline && flatSwept) {
            const Vertex uv = flatSwept->ToUV(p);
            return {uv.x / flatSwept->sScale, uv.y};
        }
        if (kind == Kind::bspline && flatOffset) {
            const Vertex uv = flatOffset->ToUV(p);
            return {uv.x / flatOffset->uScale, uv.y / flatOffset->vScale};
        }
        if (kind == Kind::bspline) {
            const Vertex uv = spline->ToUV(p);
            return {uv.x / spline->uScale, uv.y / spline->vScale};
        }
        const Vector3 q = p - origin;
        const double h = Dot(q, z), a = std::atan2(Dot(q, y), Dot(q, x)), round = std::sqrt(std::max(0.0, Dot(q, q) - h * h));
        const double u = a < 0.0 ? a + 2.0 * std::numbers::pi : a;
        double pu = u, pv = 0.0;
        switch (kind) {
            case Kind::plane:
                pu = Dot(q, x);
                pv = Dot(q, y);
                break;
            case Kind::cylinder:
                pv = h;
                break;
            case Kind::cone:
                pv = round * std::sin(r2) + h * std::cos(r2);
                break;
            case Kind::sphere:
                pv = std::atan2(h, round);
                break;
            default:
                pv = std::atan2(h, round - r1);
        }
        const double turn = 2.0 * std::numbers::pi;
        return {Nearest(pu, 0.5 * (u0 + u1), kind == Kind::plane ? 0.0 : turn), Nearest(pv, 0.5 * (v0 + v1), kind == Kind::torus ? turn : 0.0)};
    }

    // the window's reading undone: a scaling, moved by whole periods next to near (the tracer's window may lie a period
    // off the face's domain); a cone through its point, since its polar (u, v) holds an angle about the axis only within
    // half a turn of the face's window (beyond it the angle read back wraps by the wrong amount)
    Vertex FlatCut::OwnUV(const Vertex &angular, const Vertex &near) const {
        if (isTurned || kind == Kind::cone || kind == Kind::ball || ownSpline)
            return NearestCopy(flatFace->Map(), Point(angular.x, angular.y), near);
        return NearestCopy(flatFace->Map(), std::visit([&](const auto &m) -> Vertex {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, CylinderMap>)
                return {m.radius * angular.x, angular.y};
            else if constexpr (std::is_same_v<M, SphereMap>)
                return {m.radius * angular.x, m.radius * angular.y};
            else if constexpr (std::is_same_v<M, TorusMap>)
                return {(m.majorRadius + m.minorRadius) * angular.x, m.minorRadius * angular.y};
            else if constexpr (std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap>)
                return {m.uScale * angular.x, m.vScale * angular.y};
            else if constexpr (std::is_same_v<M, NormalSweepMap>)
                return {m.sScale * angular.x, angular.y};
            else
                return angular;
        }, flatFace->Map()), near);
    }

    double FlatCut::Gap(const Vector3 &p) const {
        const Vertex uv = ParametersOf(p);
        return std::max(Norm(p - Point(uv.x, uv.y)), std::abs(DistanceToOther(uv.x, uv.y)));
    }

    // a ruling's quadratic differentiated by u: a point of a surface about an axis turns about it, a plane's moves along its x
    Quadratic FlatCut::AcrossRulings(double u) const {
        const Vector3 p = Local(u, 0.0), d = Local(u, 1.0) - p;
        const Vector3 pu = kind == Kind::plane ? x : Cross(z, p), du = kind == Kind::plane ? Vector3{0.0, 0.0, 0.0} : Cross(z, d);
        const Vector3 dq = cut.q.Times(d);
        return {2.0 * Dot(du, dq), 2.0 * (Dot(pu, dq) + Dot(p - cut.c, cut.q.Times(du)) + Dot(cut.b, du)), Dot(cut.Gradient(p), pu)};
    }

    // a ruled face's cut lies at (u, v) to the rounding of the other's equation over its slope along the flat face (along the
    // ruling and across the rulings, by length); against a torus and on a sphere or torus its equation's rounding over its
    // slope in the flat surface's tangent plane
    double FlatCut::PlacedTo(double u, double v) const {
        // against a B-spline surface: both points' rounding over the sine of the angle between the normals
        if (otherSpline || otherBall) {
            const Vector3 at = Local(u, v), n = Normalized(flatBall    ? flatBall->surface->NormalAt({u, v})
                                                                  : flatSwept ? flatSwept->Normal({u * flatSwept->sScale, v})
                                                                              : spline->Normal({u * spline->uScale, v * spline->vScale}));
            const Vector3 g = otherBall   ? Normalized(otherBall->surface->EquationAt(origin + at).gradient)
                            : otherOffset ? otherOffset->Normal(otherOffset->ToUV(origin + at))
                            : otherSweep  ? otherSweep->Normal(otherSweep->ToUV(origin + at))
                                          : otherSpline->Normal(otherSpline->ToUV(origin + at));
            return 32.0 * std::numeric_limits<double>::epsilon() * (Norm(at) + Norm(origin)) / Norm(g - n * Dot(g, n));
        }
        if (kind == Kind::bspline) {
            const Vector3 at = Local(u, v), n = Normalized(spline->Normal({u * spline->uScale, v * spline->vScale}));
            const Vector3 g = torus ? TorusGradient(at) : cut.Gradient(at);
            return SplineRounding(at) / Norm(g - n * Dot(g, n));
        }
        if (torus && (kind == Kind::plane || kind == Kind::cylinder || kind == Kind::cone)) {
            const Vector3 p = Local(u, 0.0), d = Local(u, 1.0) - p, at = p + d * v, g = TorusGradient(at);
            const Vector3 across = kind == Kind::plane ? x : Cross(z, p) + Cross(z, d) * v;
            const double alongD = Dot(g, d) / Norm(d), aside = Norm(across) > 0.0 ? Dot(g, across) / Norm(across) : 0.0;
            return TorusRounding(at) / std::sqrt(alongD * alongD + aside * aside);
        }
        if (kind == Kind::sphere) {
            const Vector3 at = Local(u, v), n = at * (1.0 / Norm(at)), g = torus ? TorusGradient(at) : cut.Gradient(at);
            return (torus ? TorusRounding(at) : QuadricRounding(at)) / Norm(g - n * Dot(g, n));
        }
        if (kind == Kind::torus) {
            const Vector3 at = Local(u, v), ring = at - z * Dot(at, z), n = Normalized(at - Normalized(ring) * r1);
            const Vector3 g = torus ? TorusGradient(at) : cut.Gradient(at);
            return (torus ? TorusRounding(at) : QuadricRounding(at)) / Norm(g - n * Dot(g, n));
        }
        const Vector3 p = Local(u, 0.0);
        const Quadratic q = cut.Along(p, Local(u, 1.0) - p);
        const double alongRuling = 2.0 * q.a * v + q.b;
        const double acrossRulings = AcrossRulings(u).At(v) / (kind == Kind::plane ? 1.0 : Norm(Cross(z, Local(u, v))));
        return q.AtRounding(v) / std::sqrt(alongRuling * alongRuling + acrossRulings * acrossRulings);
    }

    // a cylinder against a surface the same all along each ruling (a cylinder on a parallel axis), a cone against a plane
    // whose cut some ruling crosses within 45 degrees, a torus against a plane within 45 degrees of its axis: the face's own lines run
    // along the cut. A cylinder against a torus whose axis lies within 45 degrees of its rulings' normal plane: along a
    // ruling across the axis the torus's quartic is even about the plane through its centre across the ruling (a quadratic
    // in |q|^2), so the cut crosses that plane along the rulings and a root pair leaves the face's mirrored window at both
    // ends at one u (generator: a disc revolved and extruded in one frame)
    bool FlatCut::IsAcrossCircles() const {
        if (torus)
            return kind == Kind::cylinder && std::abs(Dot(z, torus->axis)) < std::sqrt(0.5);
        switch (kind) {
            case Kind::cylinder: {
                const Vector3 p = Local(u0, 0.0);
                const Quadratic q = cut.Along(p, Local(u0, 1.0) - p);
                return std::abs(q.a) <= q.errA && std::abs(q.b) <= q.errB;
            }
            case Kind::cone:
                return cut.IsPlane() && !IsCrossingRulings(Normalized(cut.b), Placed{kind, origin, x, y, z, r1, r2});
            case Kind::torus:
                return cut.IsPlane() && std::abs(Dot(Normalized(cut.b), z)) < std::sqrt(0.5);
            default:
                return false;
        }
    }

    // a torus turned about its centre (centre and radii kept bit for bit): its two mirror planes, each the difference of two
    // planes through the centre along the axes, so that it keeps their rounding
    // a plane through a cone's tip: the cone's equation on it a product of two lines, each its cut with the plane across it
    // through one of the two rulings in it (their angle about the axis' foot: cos = cos(half angle) / |foot|). None where it
    // meets the cone in the tip only or touches it along one ruling
    std::optional<std::array<Quadric, 2>> FlatCut::PlanePair() const {
        if (const ConeMap *cone = kind == Kind::plane ? std::get_if<ConeMap>(&otherFace->Map()) : nullptr) {
            const Vector3 tip = cone->frame.Origin() - origin, axis = cone->frame.Normal(), foot = axis - z * Dot(axis, z);
            const double c = std::cos(cone->halfAngle) / Norm(foot);
            if (std::abs(Dot(z, tip)) > PointRounding(Norm(origin) + Norm(cone->frame.Origin())) || !(1.0 - c > PointRounding(0.0)))
                return std::nullopt;
            const Vector3 along = Normalized(foot), side = Cross(z, along) * c, across = along * std::sqrt((1.0 - c) * (1.0 + c));
            return std::array<Quadric, 2>{PlaneQuadric(side - across, -Dot(side - across, tip)), PlaneQuadric(side + across, -Dot(side + across, tip))};
        }
        // a plane through a spindle's axis: two circles of the tube's radius, each its cut with the ball about the circle's centre, crossing at the
        // spindle's two points on the axis
        if (kind == Kind::plane && torus && !(torus->minor < torus->major)) {
            const double rounding = PointRounding(Norm(origin) + Norm(torus->at));
            const Vector3 across = Cross(z, torus->axis);
            if (std::abs(Dot(z, torus->axis)) > PointRounding(0.0) || std::abs(Dot(z, torus->at)) > rounding || !(std::abs(torus->major) < torus->minor))
                return std::nullopt;
            const auto ball = [&](double side) {
                const Vector3 centre = origin + torus->at + Normalized(across) * (side * torus->major);
                return *QuadricOf(SphereMap{AxisSystem(centre, torus->axis, across), torus->minor}, origin);
            };
            return std::array<Quadric, 2>{ball(1.0), ball(-1.0)};
        }
        if (kind == Kind::torus && torus) {
            if (Dot(torus->at, torus->at) != 0.0 || torus->major != r1 || torus->minor != r2 || !(r2 < r1))
                return std::nullopt;
            const Vector3 zb = torus->axis;
            return std::array<Quadric, 2>{PlaneQuadric(zb, 0.0).Minus(PlaneQuadric(z, 0.0)), PlaneQuadric(zb, 0.0).Minus(PlaneQuadric(-z, 0.0))};
        }
        if (!isDifference || (kind != Kind::cylinder && kind != Kind::cone))
            return std::nullopt;
        return cut.CrossingPlanes();
    }

    FlatCut FlatCut::OnPlane(const Quadric &plane) const {
        FlatCut c = *this;
        c.cut = plane;
        c.other = plane;
        c.isDifference = false;
        c.torus.reset();
        return c;
    }

    // a torus's mirror planes meet in a line through its centre across both axes: on its equator, at R - r and R + r either
    // side; a plane through a cone's tip: the tip; through a spindle's axis: its two points there
    std::vector<Vector3> FlatCut::Forks(const std::array<Quadric, 2> &planes) const {
        if (kind == Kind::plane && torus) {
            const Vector3 up = torus->axis * std::sqrt((torus->minor - torus->major) * (torus->minor + torus->major));
            return {origin + torus->at + up, origin + torus->at - up};
        }
        if (kind == Kind::plane)
            return {std::get<ConeMap>(otherFace->Map()).frame.Origin()};
        if (kind == Kind::torus) {
            const Vector3 d = Normalized(Cross(planes[0].b, planes[1].b));
            std::vector<Vector3> out;
            for (const double at : {r1 + r2, r1 - r2, r2 - r1, -r1 - r2})
                out.push_back(origin + d * at);
            return out;
        }
        const Vector3 n0 = planes[0].b * 2.0, n1 = planes[1].b * 2.0, d = Cross(n0, n1);
        const double a00 = Dot(n0, n0), a01 = Dot(n0, n1), a11 = Dot(n1, n1), det = a00 * a11 - a01 * a01;
        const double s = (-planes[0].k * a11 + planes[1].k * a01) / det, t = (-planes[1].k * a00 + planes[0].k * a01) / det;
        const Vector3 p = n0 * s + n1 * t;
        const Quadratic q = other.Minus(cut).Along(p, d);
        std::vector<Vector3> out;
        if (q.Discriminant() < 0.0)
            return out;
        for (const double r : q.Roots())
            if (std::isfinite(r))
                out.push_back(origin + p + d * r);
        return out;
    }

    // the torus's equation about its centre, (|q|^2 + R^2 - r^2)^2 - 4 R^2 (|q|^2 - (q.a)^2)
    double FlatCut::TorusEquation(const Vector3 &p) const {
        const Vector3 q = p - torus->at;
        const double big = torus->major, small = torus->minor, qq = Dot(q, q), h = Dot(q, torus->axis);
        const double s = qq + big * big - small * small;
        return s * s - 4.0 * big * big * (qq - h * h);
    }

    Vector3 FlatCut::TorusGradient(const Vector3 &p) const {
        const Vector3 q = p - torus->at, a = torus->axis;
        const double big = torus->major, s = Dot(q, q) + big * big - torus->minor * torus->minor;
        return q * (4.0 * s) - (q - a * Dot(q, a)) * (8.0 * big * big);
    }

    // its terms' sizes (a difference keeps the larger of the two)
    double FlatCut::QuadricRounding(const Vector3 &p) const {
        const double r = Norm(p - cut.c);
        return 8.0 * std::numeric_limits<double>::epsilon() * (cut.qSize * r * r + 2.0 * cut.bSize * r + cut.kSize);
    }

    // of its largest term, and of the point's own coordinates through its slope
    double FlatCut::TorusRounding(const Vector3 &p) const {
        const Vector3 q = p - torus->at;
        const double big = Dot(q, q) + torus->major * torus->major + torus->minor * torus->minor;
        return 16.0 * std::numeric_limits<double>::epsilon() * (big * big + (Norm(p) + Norm(torus->at)) * Norm(TorusGradient(p)));
    }

    double FlatCut::SplineRounding(const Vector3 &p) const {
        const double own = 16.0 * std::numeric_limits<double>::epsilon() * (Norm(p) + Norm(origin));
        return torus ? TorusRounding(p) + own * Norm(TorusGradient(p)) : QuadricRounding(p) + own * Norm(cut.Gradient(p));
    }

    FlatCut FlatCut::OnPatch(const BSplineMap::Patch &p) const {
        FlatCut c = *this;
        c.patch = p;
        c.u0 = p.U0;
        c.u1 = p.U1;
        c.v0 = p.V0;
        c.v1 = p.V1;
        if (flatSwept)
            for (const BSplineMap::Patch &q : flatSwept->LinePatches())
                if (!c.basePatch && (flatSwept->isAlongV ? q.V0 : q.U0) == p.U0)
                    c.basePatch = q;
        if (!c.otherSpline && !c.otherBall)
            c.zero = c.ZeroBordersOf(p);
        c.isAlongU = c.otherSpline ? c.IsCutAlongVOfSpline() : c.otherBall ? c.IsCutAlongVOfBall() : c.IsCutAlongV();
        return c;
    }

    bool FlatCut::IsZeroAlong(const BSplineMap::Patch &p, bool isAlongV, double border) const {
        const double from = isAlongV ? p.V0 : p.U0, to = isAlongV ? p.V1 : p.U1;
        const size_t degree = EquationDegree() * (isAlongV ? spline->vDegree : spline->uDegree);
        for (size_t j = 0; j <= degree; ++j) {
            const double x = 0.5 * (from + to) + 0.5 * (to - from) * std::cos(std::numbers::pi * (double)j / (double)degree);
            const BSplineMap::Lifted at = spline->LiftedAt(p, isAlongV ? border : x, isAlongV ? x : border, 0);
            const Vector3 q = at.p[0] / at.w[0] - origin;
            if (!(std::abs(torus ? TorusEquation(q) : cut.Value(q)) <= SplineRounding(q)))
                return false;
        }
        return true;
    }

    // 33 points of the knot line, each on the other surface within its rounding or past the other's end (its foot on an end of the other's
    // range), two at least on it
    bool FlatCut::IsKnotLying(bool isAlongV, double at, double from, double to) const {
        const auto isPastEnd = [&](const Vector3 &p) {
            if (!otherSpline)
                return false;
            const Vertex uv = otherOffset ? otherOffset->ToUV(p) : otherSweep ? otherSweep->ToUV(p) : otherSpline->ToUV(p);
            const BSplineMap &s = *otherSpline;
            const auto isEnd = [](double x, double first, double last) { return x <= first || x >= last; };
            const auto isEndU = [&](double x, double scale) { return !s.isUClosed && isEnd(x, scale * s.uKnots[s.uDegree], scale * s.uKnots[s.UCount()]); };
            const auto isEndV = [&](double x, double scale) { return !s.isVClosed && isEnd(x, scale * s.vKnots[s.vDegree], scale * s.vKnots[s.VCount()]); };
            if (otherSweep)
                return otherSweep->isAlongV ? isEndV(uv.x, otherSweep->sScale) : isEndU(uv.x, otherSweep->sScale);
            return isEndU(uv.x, otherOffset ? otherOffset->uScale : s.uScale) || isEndV(uv.y, otherOffset ? otherOffset->vScale : s.vScale);
        };
        size_t on = 0;
        for (size_t j = 0; j <= 32; ++j) {
            const double t = Node(from, to, j, 32);
            const Vertex uv = isAlongV ? Vertex{at, t} : Vertex{t, at};
            const Vector3 p = Point(uv.x, uv.y);
            if (std::abs(DistanceToOther(uv.x, uv.y)) <= PointRounding(Norm(p)))
                ++on;
            else if (!isPastEnd(p))
                return false;
        }
        return on >= 2;
    }

    bool FlatCut::IsPoleRow(bool isAlongV, double at) const {
        const std::vector<BSplineMap::PoleRow> rows = spline->PoleRows();
        return std::any_of(rows.begin(), rows.end(), [&](const BSplineMap::PoleRow &r) { return r.isAlongU != isAlongV && r.at == at * (isAlongV ? spline->uScale : spline->vScale); });
    }

    // the face's own outer borders left out: its edges carry a cut there
    FlatCut::ZeroBorders FlatCut::ZeroBordersOf(const BSplineMap::Patch &p) const {
        const BSplineMap &s = *spline;
        ZeroBorders out;
        for (const bool isAlongV : {true, false})
            for (const double at : isAlongV ? std::array{p.U0, p.U1} : std::array{p.V0, p.V1}) {
                const bool isOuter = isAlongV ? at == s.uKnots[s.uDegree] || at == s.uKnots[s.UCount()] : at == s.vKnots[s.vDegree] || at == s.vKnots[s.VCount()];
                if (IsZeroAlong(p, isAlongV, at) && (!isOuter || (isAlongV ? s.isUClosed : s.isVClosed) || IsPoleRow(isAlongV, at)))
                    (isAlongV ? out.u : out.v).push_back(at);
            }
        return out;
    }

    // the lifted equation computed on Newton's forms, its value left as the coefficient behind the zero borders
    double FlatCut::DividedValue(double U, double V) const {
        using Inner = NewtonForm<double>;
        using Form = NewtonForm<Inner>;
        const BSplineMap::NewtonPoint point = spline->NewtonAt(*patch, zero.u, zero.v, U, V);
        const auto nodes = [](const std::vector<double> &at, double x) {
            return NewtonNodes{at.size(), at.empty() ? 0.0 : x - at[0], at.size() < 2 ? 0.0 : x - at[1], at.size() < 2 ? 0.0 : at[1] - at[0]};
        };
        const NewtonNodes across = nodes(zero.u, U), along = nodes(zero.v, V);
        const Vector3 center = torus ? torus->at : cut.c;
        std::array<Form, 3> z;
        Form w;
        for (Form *f : {&z[0], &z[1], &z[2], &w}) {
            f->nodes = across;
            for (Inner &c : f->c)
                c.nodes = along;
        }
        for (size_t k = 0; k <= across.count; ++k)
            for (size_t l = 0; l <= along.count; ++l) {
                const double weight = point.w[k][l];
                const Vector3 p = point.p[k][l] - origin * weight - center * weight;
                z[0].c[k].c[l] = p.x;
                z[1].c[k].c[l] = p.y;
                z[2].c[k].c[l] = p.z;
                w.c[k].c[l] = weight;
            }
        const auto dot = [&](const Vector3 &n) { return z[0] * n.x + z[1] * n.y + z[2] * n.z; };
        if (torus) {
            const double big = torus->major;
            const Form zz = z[0] * z[0] + z[1] * z[1] + z[2] * z[2], ww = w * w, h = dot(torus->axis), a = zz + ww * (big * big - torus->minor * torus->minor);
            return (a * a + ww * (zz + h * h * -1.0) * (-4.0 * big * big)).Divided().Divided();
        }
        const Form linear = dot(cut.b * 2.0) + w * (cut.k - cut.r * cut.r);
        if (cut.IsPlane())
            return linear.Divided().Divided();
        const std::array<std::array<double, 3>, 3> &q = cut.q.m;
        const Form square = z[0] * dot({q[0][0], q[0][1], q[0][2]}) + z[1] * dot({q[1][0], q[1][1], q[1][2]}) + z[2] * dot({q[2][0], q[2][1], q[2][2]});
        return (square + w * linear).Divided().Divided();
    }

    // where the divided equation is 0 on a border from one of its other coordinate's values to another
    std::vector<double> FlatCut::ZerosOnBorder(bool isAlongV, double border, double from, double to) const {
        const size_t degree = std::max<size_t>(2, EquationDegree() * (isAlongV ? spline->vDegree : spline->uDegree));
        std::vector<double> values(degree + 1), out;
        for (size_t j = 0; j <= degree; ++j) {
            const double x = 0.5 * (from + to) + 0.5 * (to - from) * std::cos(std::numbers::pi * (double)j / (double)degree);
            values[j] = DividedValue(isAlongV ? border : x, isAlongV ? x : border);
        }
        for (const double r : ChebyshevRoots(ChebyshevOf(values)))
            out.push_back(0.5 * (from + to) + 0.5 * (to - from) * r);
        return out;
    }

    double FlatCut::DividedScale() const {
        double out = 1.0;
        for (const bool isAlongV : {true, false}) {
            const double n = (double)(EquationDegree() * (isAlongV ? spline->uDegree : spline->vDegree));
            for (size_t k = 0; k < zero.Of(isAlongV).size(); ++k)
                out *= 2.0 * n * n / (isAlongV ? u1 - u0 : v1 - v0);
        }
        return out;
    }

    // a Chebyshev coefficient of values each known to its rounding is known to twice the largest. Else asked where the cut crosses
    // the patch's middle line across (as far as the lines go): along V where it stays within a line's spacing of that crossing
    // over the whole patch, the lines along V then no way to part it from one of them
    bool FlatCut::IsCutAlongV() const {
        const size_t d = EquationDegree();
        const double h = (u1 - u0) / (double)(4 * nu), middle = 0.5 * (v0 + v1);
        struct Series {
            std::vector<double> c;
            double rounding = 0.0;
        };
        Lines l;
        l.kind = Lines::Kind::bspline;
        const auto along = [&](bool isAlongV, double fixed, double from, double to) {
            const size_t degree = std::max<size_t>(2, d * (isAlongV ? spline->vDegree : spline->uDegree));
            std::vector<double> values(degree + 1);
            Series out;
            for (size_t j = 0; j <= degree; ++j) {
                const double x = 0.5 * (from + to) + 0.5 * (to - from) * std::cos(std::numbers::pi * (double)j / (double)degree);
                values[j] = LineValue(l, isAlongV ? fixed : x, isAlongV ? x : fixed);
                out.rounding = std::max(out.rounding, LineRounding(l, isAlongV ? fixed : x, isAlongV ? x : fixed));
            }
            out.c = ChebyshevOf(values);
            return out;
        };
        const Series own = along(true, 0.5 * (u0 + u1), v0, v1);
        if (std::all_of(own.c.begin() + 1, own.c.end(), [&](double x) { return std::abs(x) <= 2.0 * own.rounding; }))
            return true;
        const Series across = along(false, middle, u0 - h, u1 + h);
        if (std::all_of(across.c.begin(), across.c.end(), [&](double x) { return std::abs(x) <= 2.0 * across.rounding; }))
            return false;
        const double reach = 0.5 * (u1 - u0) + h;
        const std::vector<double> slopes = ChebyshevDerivative(across.c);
        for (const double r : ChebyshevRoots(across.c)) {
            const double u = 0.5 * (u0 + u1) + reach * r, slope = ChebyshevAt(slopes, r) / reach;
            const Series there = along(true, u, v0, v1);
            if (std::accumulate(there.c.begin(), there.c.end(), 0.0, [](double sum, double x) { return sum + std::abs(x); }) <= std::abs(slope) * h)
                return true;
        }
        return false;
    }

    bool FlatCut::IsCutAlongVOfBall() const {
        const Vertex m{0.5 * (u0 + u1) * spline->uScale, 0.5 * (v0 + v1) * spline->vScale};
        const Vector3 at = spline->ToXYZ(m), along = spline->Partials(m).v;
        const RollingBallSurface &s = *otherBall->surface;
        double nearest = std::numeric_limits<double>::infinity();
        Vector3 chord;
        for (const RollingBallSurface::CentrePiece &piece : s.CentrePieces()) {
            const Vector3 q{std::clamp(at.x, piece.box.lo.x, piece.box.hi.x), std::clamp(at.y, piece.box.lo.y, piece.box.hi.y),
                            std::clamp(at.z, piece.box.lo.z, piece.box.hi.z)};
            if (const double d = Norm(at - q); d < nearest) {
                nearest = d;
                chord = s.CentreAt(piece.u1) - s.CentreAt(piece.u0);
            }
        }
        return std::abs(Dot(Normalized(along), Normalized(chord))) > std::sqrt(0.5);
    }

    std::vector<BSplineMap::Patch> FlatCut::PatchesNearOther() const {
        static const Timer timer("planex brep spline patches near other", false);
        Region timed(timer);
        std::vector<BSplineMap::Patch> out;
        // a side face's: the line's stretches between the base's knots (one of the base's two patches where the line runs on a knot), each over w0 to w1
        if (flatSwept)
            for (const BSplineMap::Patch &q : flatSwept->LinePatches()) {
                BSplineMap::Patch p = MovedPatch(q, std::max(std::abs(flatSwept->w0), std::abs(flatSwept->w1)));
                p.U0 = flatSwept->isAlongV ? q.V0 : q.U0;
                p.U1 = flatSwept->isAlongV ? q.V1 : q.U1;
                p.V0 = flatSwept->w0;
                p.V1 = flatSwept->w1;
                if (std::none_of(out.begin(), out.end(), [&](const BSplineMap::Patch &o) { return o.U0 == p.U0; }))
                    out.push_back(p);
            }
        else
            out = spline->Patches();
        const BBox3 reach = otherFace->Box();
        if (flatOffset)
            for (BSplineMap::Patch &p : out)
                p = MovedPatch(p, flatOffset->distance);
        std::erase_if(out, [&](const BSplineMap::Patch &p) { return !p.hull.Overlaps(reach, fitTolerance) || p.IsClearOf(reach, fitTolerance); });
        return out;
    }

    SurfacePartials FlatCut::FlatPartials(const Vertex &uv) const {
        return flatSwept    ? flatSwept->Partials({uv.x * flatSwept->sScale, uv.y})
               : flatOffset ? flatOffset->Partials({uv.x * flatOffset->uScale, uv.y * flatOffset->vScale})
                            : spline->Partials({uv.x * spline->uScale, uv.y * spline->vScale});
    }

    std::array<double, 2> FlatCut::RangeOf(bool isU) const {
        if (flatSwept && !isU)
            return {flatSwept->w0, flatSwept->w1};
        return (flatSwept ? !flatSwept->isAlongV : isU) ? std::array{spline->uKnots[spline->uDegree], spline->uKnots[spline->UCount()]}
                                                        : std::array{spline->vKnots[spline->vDegree], spline->vKnots[spline->VCount()]};
    }

    bool FlatCut::IsClosedAlong(bool isU) const {
        if (flatSwept && !isU)
            return false;
        return (flatSwept ? !flatSwept->isAlongV : isU) ? spline->isUClosed : spline->isVClosed;
    }

    std::vector<BSplineMap::Patch> FlatCut::OtherPatchesNear() const {
        static const Timer timer("planex brep spline pair skip");
        Region timed(timer);
        std::vector<BSplineMap::Patch> out = otherSweep ? otherSweep->LinePatches() : otherSpline->Patches();
        const BBox3 reach = otherFace->Box();
        if (otherOffset)
            for (BSplineMap::Patch &p : out)
                p = MovedPatch(p, otherOffset->distance);
        if (otherSweep)
            for (BSplineMap::Patch &p : out)
                p = MovedPatch(p, std::max(std::abs(otherSweep->w0), std::abs(otherSweep->w1)));
        const BSplineMap::Patch own = flatOffset ? MovedPatch(*patch, flatOffset->distance) : *patch;
        std::erase_if(out, [&](const BSplineMap::Patch &p) {
            return !p.hull.Overlaps(reach, fitTolerance) || !p.hull.Overlaps(own.hull, fitTolerance) || p.IsClearOf(own.hull, fitTolerance) ||
                   own.IsClearOf(p.hull, fitTolerance);
        });
        return out;
    }

    bool FlatCut::IsCutAlongVOfSpline() const {
        static const Timer timer("planex brep spline pair direction");
        Region timed(timer);
        // against a side face: the cut's direction at the patch's middle across both normals (the side's at its foot), the
        // lines across it; normals parallel there: not along V (as before)
        if (otherSweep) {
            const Vertex m{0.5 * (u0 + u1), 0.5 * (v0 + v1)};
            const SurfacePartials p = flatSwept ? FlatPartials(m) : spline->Partials({m.x * spline->uScale, m.y * spline->vScale});
            const Vector3 at = flatSwept ? Point(m.x, m.y) : spline->ToXYZ({m.x * spline->uScale, m.y * spline->vScale});
            const Vector3 cut = Cross(Cross(p.u, p.v), otherSweep->Normal(otherSweep->ToUV(at)));
            return Norm(cut) > 0.0 && std::abs(Dot(Normalized(p.v), Normalized(cut))) > std::sqrt(0.5);
        }
        for (const BSplineMap::Patch &q : OtherPatchesNear())
            if (IsTangentAlong({*spline, *otherSpline, *patch, q, false}, {u0, v0, q.U0, q.V0}, {u1, v1, q.U1, q.V1})) {
                if (IsTangentAlong({*spline, *otherSpline, *patch, q, true}, {v0, u0, q.U0, q.V0}, {v1, u1, q.U1, q.V1})) {
                    // the bases on one another over an area: moved apart (by different distances), the faces parallel and
                    // no cut; else they lie on one another
                    const double u = 0.5 * (u0 + u1), v = 0.5 * (v0 + v1);
                    if (DistanceToOther(u, v) <= PointRounding(Norm(origin + Local(u, v))))
                        throw std::invalid_argument("two B-spline faces lying on one another over an area (of different definitions) are not built yet");
                    return false;
                }
                return true;
            }
        return false;
    }

    // per patch of the other's near this one, over the lines' window: the folds (each found once: two of the other's patches'
    // where both boxes hold one knot, or a closed direction's two ends, and meet, as `BSplineMap::IsOneCrossing`), the points of the cut in the patch's rectangle where the normals
    // are parallel, a fork where the difference of the two second forms in a common tangent frame has a determinant below
    // 0, else a touch. A fold search's box it could not settle lies in a parallel-normal point's box, else the solutions are
    // not isolated (the faces touch along a stretch): refused, as a search that spent its budget. A patch pair both ruled along
    // s: searched at the window's middle s in (t, U, V); a point on the cut is the faces touching along
    // a whole ruling, refused; none, no special points
    std::optional<SpecialPoints> FlatCut::SplinePairPoints() const {
        static const Timer folding("planex brep spline pair folds"), normals("planex brep spline pair parallel normals"), cone("planex brep spline pair cone");
        constexpr size_t budget = 4096;
        const Lines l = LinesOf();
        const double h = l.span / (double)l.n, lo = l.first - h, hi = l.first + l.span + h;
        struct Found {
            std::vector<double> x, lo, hi;
            size_t patch;
        };
        const std::vector<BSplineMap::Patch> near = OtherPatchesNear();
        const auto isOne = [&](const Found &a, const Found &b) {
            if (a.patch == b.patch || !(a.lo[1] <= b.hi[1] && b.lo[1] <= a.hi[1]))
                return false;
            const auto crossing = [](const Found &f) {
                return BSplineMap::Crossing{f.x[0], f.x[2], f.x[3], {f.lo[0], f.lo[2], f.lo[3]}, {f.hi[0], f.hi[2], f.hi[3]}};
            };
            if (otherSweep)
                return a.lo[0] <= b.hi[0] && b.lo[0] <= a.hi[0] && a.lo[2] <= b.hi[2] && b.lo[2] <= a.hi[2] && a.lo[3] <= b.hi[3] && b.lo[3] <= a.hi[3];
            return otherSpline->IsOneCrossing(crossing(a), crossing(b));
        };
        const auto contact = [&] { return Unsettled(flatOffset || otherOffset || otherSweep || flatSwept); };
        // the other surface's point and partials at its own (U, V): the moved surface's where it is one
        const auto otherAt = [&](double U, double V) {
            return otherOffset ? otherOffset->ToXYZ({U * otherOffset->uScale, V * otherOffset->vScale})
                 : otherSweep  ? otherSweep->ToXYZ({U * otherSweep->sScale, V})
                               : otherSpline->ToXYZ({U * otherSpline->uScale, V * otherSpline->vScale});
        };
        const auto otherPartials = [&](double U, double V) {
            return otherOffset ? otherOffset->Partials({U * otherOffset->uScale, V * otherOffset->vScale})
                 : otherSweep  ? otherSweep->Partials({U * otherSweep->sScale, V})
                               : otherSpline->Partials({U * otherSpline->uScale, V * otherSpline->vScale});
        };
        std::vector<Found> folds, points;
        std::vector<std::vector<double>> unsettled;
        for (size_t k = 0; k < near.size(); ++k) {
            const SplinePair pair{*spline, *otherSpline, *patch, near[k], isAlongU};
            const std::vector<double> from{lo, l.w0, near[k].U0, near[k].V0}, to{hi, l.w1, near[k].U1, near[k].V1};
            std::optional<Region> timed(std::in_place, cone);
            // against a side face: its folds and parallel-normal points searched on its line's patch (no cone test yet)
            if (otherSweep) {
                const SidePair side{pair, *otherSweep};
                const double x0 = otherSweep->isAlongV ? near[k].V0 : near[k].U0, x1 = otherSweep->isAlongV ? near[k].V1 : near[k].U1;
                std::vector<double> sideFrom{lo, l.w0, x0, otherSweep->w0, 0.0}, sideTo{hi, l.w1, x1, otherSweep->w1, NormalBoundOf(*otherSpline, near[k])};
                // both side faces: the flat one's lines straight along w, or along x at one w, a length more
                if (flatSwept) {
                    const SideLine ownLine{*flatSwept, *basePatch}, otherLine{*otherSweep, near[k]};
                    const TwoSidePair two{ownLine, otherLine, isAlongU};
                    sideFrom.push_back(0.0);
                    sideTo.push_back(NormalBoundOf(*spline, *basePatch));
                    timed.emplace(normals);
                    const Searched n = SearchedBy(TwoSideNormalSystem{two}, sideFrom, sideTo, budget);
                    if (!n.isComplete || !n.unsettled.empty())
                        throw contact();
                    for (size_t i = 0; i < n.solutions.size(); ++i)
                        points.push_back({n.solutions[i], n.bounds[i][0], n.bounds[i][1], k});
                    timed.emplace(folding);
                    const Searched f = SearchedBy(TwoSideFoldSystem{two}, sideFrom, sideTo, budget);
                    if (!f.isComplete)
                        throw contact();
                    unsettled.insert(unsettled.end(), f.unsettled.begin(), f.unsettled.end());
                    for (size_t i = 0; i < f.solutions.size(); ++i)
                        folds.push_back({f.solutions[i], f.bounds[i][0], f.bounds[i][1], k});
                    continue;
                }
                // an offset face flat: its folds and parallel-normal points of the moved patch, a length more
                if (flatOffset) {
                    const TwoMovedPair normalFlat{pair, flatOffset->distance, 0.0, false}, foldFlat{pair, flatOffset->distance, 0.0, true};
                    const MovedSidePair normalPair{side, normalFlat}, foldPair{side, foldFlat};
                    sideFrom.push_back(0.0);
                    sideTo.push_back(flatOffset->NormalBound(*patch));
                    timed.emplace(normals);
                    const Searched n = SearchedBy(MovedSideNormalSystem{normalPair}, sideFrom, sideTo, budget);
                    if (!n.isComplete || !n.unsettled.empty())
                        throw contact();
                    for (size_t i = 0; i < n.solutions.size(); ++i)
                        points.push_back({n.solutions[i], n.bounds[i][0], n.bounds[i][1], k});
                    timed.emplace(folding);
                    const Searched f = SearchedBy(MovedSideFoldSystem{foldPair}, sideFrom, sideTo, budget);
                    if (!f.isComplete)
                        throw contact();
                    unsettled.insert(unsettled.end(), f.unsettled.begin(), f.unsettled.end());
                    for (size_t i = 0; i < f.solutions.size(); ++i)
                        folds.push_back({f.solutions[i], f.bounds[i][0], f.bounds[i][1], k});
                    continue;
                }
                timed.emplace(normals);
                const Searched n = SearchedBy(SideNormalSystem{side}, sideFrom, sideTo, budget);
                if (!n.isComplete || !n.unsettled.empty())
                    throw contact();
                for (size_t i = 0; i < n.solutions.size(); ++i)
                    points.push_back({n.solutions[i], n.bounds[i][0], n.bounds[i][1], k});
                timed.emplace(folding);
                const Searched f = SearchedBy(SideFoldSystem{side}, sideFrom, sideTo, budget);
                if (!f.isComplete)
                    throw contact();
                unsettled.insert(unsettled.end(), f.unsettled.begin(), f.unsettled.end());
                for (size_t i = 0; i < f.solutions.size(); ++i)
                    folds.push_back({f.solutions[i], f.bounds[i][0], f.bounds[i][1], k});
                continue;
            }
            const std::array<bool, 2> clear = pair.ClearOf(from, to);
            // a moved flat: the cone test clears its parallel normals only (its slopes the base's), its folds always searched
            if (flatOffset) {
                const TwoMovedPair normalPair{pair, flatOffset->distance, otherOffset->distance, false}, foldPair{pair, flatOffset->distance, otherOffset->distance, true};
                std::vector<double> movedFrom = from, movedTo = to;
                movedFrom.insert(movedFrom.end(), {0.0, 0.0});
                movedTo.insert(movedTo.end(), {otherOffset->NormalBound(near[k]), flatOffset->NormalBound(*patch)});
                timed.emplace(normals);
                if (!clear[0] && !clear[1]) {
                    const Searched n = SearchedBy(TwoMovedNormalSystem{normalPair}, movedFrom, movedTo, budget);
                    if (!n.isComplete || !n.unsettled.empty())
                        throw contact();
                    for (size_t i = 0; i < n.solutions.size(); ++i)
                        points.push_back({n.solutions[i], n.bounds[i][0], n.bounds[i][1], k});
                }
                timed.emplace(folding);
                const Searched f = SearchedBy(TwoMovedFoldSystem{foldPair}, movedFrom, movedTo, budget);
                if (!f.isComplete)
                    throw contact();
                unsettled.insert(unsettled.end(), f.unsettled.begin(), f.unsettled.end());
                for (size_t i = 0; i < f.solutions.size(); ++i)
                    folds.push_back({f.solutions[i], f.bounds[i][0], f.bounds[i][1], k});
                continue;
            }
            if (clear[0])
                continue;
            static const Timer skipped("planex brep spline pair normal searches skipped", false);
            if (clear[1])
                Profiler::Get().Record(skipped, Clock::now(), Clock::now());
            timed.emplace(normals);
            const NormalSystem normal{pair};
            const std::vector<double> across0 = isAlongU ? std::vector<double>{u0, v0, near[k].U0, near[k].V0} : std::vector<double>{v0, u0, near[k].U0, near[k].V0};
            const std::vector<double> across1 = isAlongU ? std::vector<double>{u1, v1, near[k].U1, near[k].V1} : std::vector<double>{v1, u1, near[k].U1, near[k].V1};
            // against a moved surface the systems with mu, its box from 0 to the base patch's normal bound
            const MovedPair moved{pair, otherOffset ? otherOffset->distance : 0.0};
            const MovedNormalSystem movedNormal{moved};
            const double bound = otherOffset ? otherOffset->NormalBound(near[k]) : 0.0;
            std::vector<double> movedFrom = from, movedTo = to;
            movedFrom.push_back(0.0);
            movedTo.push_back(bound);
            if (!clear[1] && IsTangentAlong({*spline, *otherSpline, *patch, near[k], !isAlongU}, across0, across1)) {
                const double s = l.first + 0.5 * l.span;
                const Searched n = otherOffset ? SearchedBy(MovedRuledNormalSystem{movedNormal, s}, {l.w0, near[k].U0, near[k].V0, 0.0}, {l.w1, near[k].U1, near[k].V1, bound}, budget)
                                               : SearchedBy(RuledNormalSystem{normal, s}, {l.w0, near[k].U0, near[k].V0}, {l.w1, near[k].U1, near[k].V1}, budget);
                if (!n.isComplete || !n.unsettled.empty())
                    throw contact();
                for (const std::vector<double> &x : n.solutions) {
                    const double along0 = isAlongU ? u0 : v0, along1 = isAlongU ? u1 : v1;
                    const Vector3 p = isAlongU ? Point(x[0], s) : Point(s, x[0]);
                    if (along0 <= x[0] && x[0] <= along1 && Norm(p - otherAt(x[1], x[2])) <= PointRounding(Norm(p)))
                        throw contact();
                }
                continue;
            }
            // a point of the cut with parallel normals is a fold as well: none, and no fold, where the fold search ends with nothing
            if (!otherOffset) {
                timed.emplace(folding);
                const Searched f = SearchedBy(FoldSystem{pair}, from, to, budget / 4);
                if (f.isComplete && f.unsettled.empty() && f.solutions.empty())
                    continue;
                timed.emplace(normals);
            }
            if (!clear[1]) {
                const Searched n = otherOffset ? SearchedBy(movedNormal, movedFrom, movedTo, budget) : SearchedBy(normal, from, to, budget);
                if (!n.isComplete || !n.unsettled.empty())
                    throw contact();
                for (size_t i = 0; i < n.solutions.size(); ++i)
                    points.push_back({n.solutions[i], n.bounds[i][0], n.bounds[i][1], k});
            }
            timed.emplace(folding);
            const FoldSystem fold{pair};
            // a point of the cut with parallel normals is a double root of the fold's system by nature: known, left out with the box it is alone in
            const auto folded = [&]() -> Searched {
                if (otherOffset)
                    return SearchedBy(MovedFoldSystem{moved}, movedFrom, movedTo, budget);
                BoxSearch<FoldSystem> search(fold, from, to);
                for (const Found &p : points)
                    if (p.patch == k) {
                        const Vector3 x = isAlongU ? Point(p.x[1], p.x[0]) : Point(p.x[0], p.x[1]);
                        if (Norm(x - otherAt(p.x[2], p.x[3])) <= PointRounding(Norm(x)))
                            search.ExcludeDouble(p.x);
                    }
                auto g = search.Solutions(budget);
                return {std::move(g.solutions), std::move(g.bounds), std::move(g.unsettled), g.isComplete};
            };
            const Searched f = folded();
            if (!f.isComplete)
                throw contact();
            unsettled.insert(unsettled.end(), f.unsettled.begin(), f.unsettled.end());
            for (size_t i = 0; i < f.solutions.size(); ++i)
                folds.push_back({f.solutions[i], f.bounds[i][0], f.bounds[i][1], k});
        }
        for (const std::vector<double> &x : unsettled)
            if (std::none_of(points.begin(), points.end(), [&](const Found &p) {
                    for (size_t j = 0; j < 4; ++j)
                        if (!(p.lo[j] <= x[j] && x[j] <= p.hi[j]))
                            return false;
                    return true;
                }))
                throw contact();
        SpecialPoints out;
        std::vector<Found> kept;
        for (const Found &f : folds)
            if (std::none_of(kept.begin(), kept.end(), [&](const Found &g) { return isOne(f, g); })) {
                kept.push_back(f);
                out.folds.push_back(f.x[0]);
                out.foundFolds.push_back({f.x[0], f.lo[0], f.hi[0], f.x[1]});
            }
        std::sort(out.folds.begin(), out.folds.end());
        std::sort(out.foundFolds.begin(), out.foundFolds.end(), [](const FoundEvent &a, const FoundEvent &b) { return a.u < b.u; });
        kept.clear();
        const double along0 = isAlongU ? u0 : v0, along1 = isAlongU ? u1 : v1;
        for (Found p : points) {
            // a point within its rounding of the patch's border is on it: the patch across finds it a rounding past it as well, and neither kept it
            const Vector3 at = isAlongU ? Point(p.x[1], p.x[0]) : Point(p.x[0], p.x[1]);
            const double s = std::clamp(p.x[0], l.first, l.first + l.span), t = std::clamp(p.x[1], along0, along1);
            if ((s != p.x[0] || t != p.x[1]) && Norm((isAlongU ? Point(t, s) : Point(s, t)) - at) <= PointRounding(Norm(at))) {
                p.x[0] = s;
                p.x[1] = t;
            }
            if (p.x[0] < l.first || p.x[0] > l.first + l.span || p.x[1] < along0 || p.x[1] > along1 ||
                std::any_of(kept.begin(), kept.end(), [&](const Found &g) { return isOne(p, g); }))
                continue;
            const Vertex own = isAlongU ? Vertex{p.x[1], p.x[0]} : Vertex{p.x[0], p.x[1]};
            const Vector3 x = Point(own.x, own.y);
            if (!(Norm(x - otherAt(p.x[2], p.x[3])) <= PointRounding(Norm(x))))
                continue;
            kept.push_back(p);
            const SurfacePartials pa = FlatPartials(own), pb = otherPartials(p.x[2], p.x[3]);
            const Vector3 n = Normalized(Cross(pa.u, pa.v)), e1 = Normalized(pa.u), e2 = Cross(n, e1);
            const std::array<double, 3> fa = SecondFormIn(pa, n, e1, e2), fb = SecondFormIn(pb, n, e1, e2);
            const double d11 = fa[0] - fb[0], d12 = fa[1] - fb[1], d22 = fa[2] - fb[2];
            const bool isFork = d11 * d22 - d12 * d12 < 0.0;
            (isFork ? out.forks : out.touches).push_back(x);
            if (isFork)
                out.forkBoxes.push_back({p.lo[0] - p.x[0], p.hi[0] - p.x[0]});
        }
        return out;
    }

    // against a fillet face, over the lines' window on this patch: the folds and the points of
    // the cut where the normals are parallel by the box search in (s, t, c) (`BallPatchPointsOf`, the centre within the
    // radius of the patch's hull grown by two lines' widths), a parallel-normal point kept where it lies the radius from its
    // centre; a fork where the difference of the two second forms in a common tangent frame has a determinant below 0, else
    // a touch. A fold search's box it could not settle lies in a parallel-normal point's box, else the faces touch along a
    // stretch: refused, as a search that spent its budget
    std::optional<SpecialPoints> FlatCut::BallPairPoints() const {
        static const Timer folding("planex brep fillet pair folds"), normals("planex brep fillet pair parallel normals");
        constexpr size_t budget = ballBudget;
        const Lines l = LinesOf();
        const double h = l.span / (double)l.n, lo = l.first - h, hi = l.first + l.span + h;
        const RollingBallSurface &ball = *otherBall->surface;
        const auto contact = [] { return Touching("a contact of a B-spline face and a fillet face"); };
        const Vector3 size = patch->hull.hi - patch->hull.lo;
        const double near = 2.0 / (double)l.n * std::max({size.x, size.y, size.z});
        BBox3 reach = patch->hull;
        const double grow = near + (flatOffset ? std::abs(flatOffset->distance) : 0.0);
        reach.lo = reach.lo - Vector3{grow, grow, grow};
        reach.hi = reach.hi + Vector3{grow, grow, grow};
        // a point of the cut with parallel normals is a fold as well: none where the fold search ends with nothing
        std::optional<Region> timed(std::in_place, folding);
        const BallPatchPoints folds = BallPatchPointsOf(ball, BallPatchKind::fold, *spline, *patch, isAlongU, {lo, l.w0}, {hi, l.w1}, reach, budget, flatOffset);
        if (!folds.isComplete)
            throw contact();
        if (folds.found.empty() && folds.unsettled.empty())
            return SpecialPoints{};
        timed.emplace(normals);
        const BallPatchPoints points = BallPatchPointsOf(ball, BallPatchKind::normals, *spline, *patch, isAlongU, {lo, l.w0}, {hi, l.w1}, reach, 4096, flatOffset);
        if (!points.isComplete || !points.unsettled.empty())
            throw contact();
        for (const std::vector<double> &x : folds.unsettled)
            if (std::none_of(points.found.begin(), points.found.end(), [&](const BallPatchPoint &p) {
                    for (size_t j = 0; j < 2; ++j)
                        if (!(p.lo[j] <= x[j] && x[j] <= p.hi[j]))
                            return false;
                    return true;
                }))
                throw contact();
        timed.reset();
        SpecialPoints out;
        for (const BallPatchPoint &f : folds.found) {
            out.folds.push_back(f.x[0]);
            out.foundFolds.push_back({f.x[0], f.lo[0], f.hi[0], f.x[1]});
        }
        std::sort(out.folds.begin(), out.folds.end());
        std::sort(out.foundFolds.begin(), out.foundFolds.end(), [](const FoundEvent &a, const FoundEvent &b) { return a.u < b.u; });
        const double along0 = isAlongU ? u0 : v0, along1 = isAlongU ? u1 : v1;
        for (const BallPatchPoint &p : points.found) {
            if (p.x[0] < l.first || p.x[0] > l.first + l.span || p.x[1] < along0 || p.x[1] > along1 ||
                !(std::abs(Norm(p.point - p.centre) - ball.Ball().Radius()) <= PointRounding(Norm(p.point))))
                continue;
            const Vertex own = isAlongU ? Vertex{p.x[1], p.x[0]} : Vertex{p.x[0], p.x[1]};
            const SurfacePartials pa = flatOffset ? flatOffset->Partials({own.x * flatOffset->uScale, own.y * flatOffset->vScale})
                                                  : spline->Partials({own.x * spline->uScale, own.y * spline->vScale});
            const Vector3 n = Normalized(Cross(pa.u, pa.v)), e1 = Normalized(pa.u), e2 = Cross(n, e1);
            const std::array<double, 3> fa = SecondFormIn(pa, n, e1, e2), fb = BallSecondForm(ball, p.point, p.centre, n, e1, e2);
            const double d11 = fa[0] - fb[0], d12 = fa[1] - fb[1], d22 = fa[2] - fb[2];
            const bool isFork = d11 * d22 - d12 * d12 < 0.0;
            (isFork ? out.forks : out.touches).push_back(p.point);
            if (isFork)
                out.forkBoxes.push_back({p.lo[0] - p.x[0], p.hi[0] - p.x[0]});
        }
        return out;
    }

    // two fillet faces' surfaces within each of their reaches (`TwoBallReaches`): the points where the normals are parallel
    // (forks and touches by both balls' second forms in a frame about the flat one's normal) by the box search of both
    // balls over the reach's region (`TwoBallPointsOf`), one that does not settle a contact; the folds by the sampled lines
    std::optional<SpecialPoints> FlatCut::TwoBallPairPoints() const {
        static const Timer normals("planex brep fillet pair parallel normals");
        Region timed(normals);
        constexpr size_t budget = 4096;
        const RollingBallSurface &flat = *flatBall->surface, &ball = *otherBall->surface;
        SpecialPoints out;
        for (const TwoBallReach &reach : TwoBallReaches(flat, ball)) {
            const TwoBallPoints points = TwoBallPointsOf(flat, ball, TwoBallKind::normals, reach.region, budget);
            if (!points.isComplete || points.unsettled > 0)
                throw Touching("a contact of two fillet faces");
            for (const TwoBallPoint &p : points.found) {
                if (p.u < u0 || p.u > u1)
                    continue;
                const Vector3 n = Normalized(p.x - p.c1), e1 = Perpendicular(n), e2 = Cross(n, e1);
                const std::array<double, 3> fa = BallSecondForm(flat, p.x, p.c1, n, e1, e2), fb = BallSecondForm(ball, p.x, p.c2, n, e1, e2);
                const double d11 = fa[0] - fb[0], d12 = fa[1] - fb[1], d22 = fa[2] - fb[2];
                const bool isFork = d11 * d22 - d12 * d12 < 0.0;
                (isFork ? out.forks : out.touches).push_back(p.x);
                if (isFork)
                    out.forkBoxes.push_back({0.0, 0.0});
            }
        }
        return out;
    }

    // two fillet faces: from each seed not yet reached, along the cut into both faces (both balls' equations: the point in
    // the plane a step ahead across the cut's tangent, `CutPointNear`), each step an eighth of a radian of the cut's
    // turning and at most half the smaller radius, to the seed the step passes as the cut leaves the faces (within a
    // twentieth of the step of its chord: the chord's sag over an eighth of a radian is a sixtieth of the step). A span per
    // step, its points in the planes across its chord at the Chebyshev fractions. None where a step does not settle or the
    // cut leaves the faces at no seed (unplacedAt there); a seed whose cut runs into neither face no piece
    SeededCut FlatCut::BallPieces(const std::vector<Vertex> &seeds) const {
        static const Timer marching("planex brep fillet pair march");
        Region timed(marching);
        const SurfaceMap &a = flatFace->Map(), &b = otherFace->Map();
        const double reach = 0.5 * std::min(flatBall->surface->Ball().Radius(), otherBall->surface->Ball().Radius());
        constexpr size_t most = 4096;
        std::vector<Vector3> at;
        for (const Vertex &q : seeds)
            at.push_back(Point(q.x, q.y));
        const auto isInside = [&](const Vector3 &x) { return IsOnBothFaces({ParametersOf(x)}) == Where::Inside; };
        const auto stepOf = [&](const CutPoint &p) {
            const double k = Norm(p.curvature);
            return k > 0.0 ? std::min(reach, 0.125 / k) : reach;
        };
        std::vector<bool> isReached(seeds.size(), false);
        std::vector<SeededPiece> pieces;
        for (size_t k = 0; k < seeds.size(); ++k) {
            if (isReached[k])
                continue;
            const std::optional<CutPoint> first = CutPointAt(a, b, at[k], Vector3{1.0, 0.0, 0.0});
            if (!first)
                return {std::nullopt, at[k]};
            std::optional<CutPoint> start;
            for (const double sign : {1.0, -1.0}) {
                CutPoint p = *first;
                p.tangent = p.tangent * sign;
                p.third = p.third * sign;
                const std::optional<CutPoint> ahead = CutPointNear(a, b, p.x + p.tangent * stepOf(p), p.tangent);
                if (ahead && isInside(ahead->x)) {
                    start = p;
                    break;
                }
            }
            if (!start)
                continue;
            std::vector<CutPoint> nodes{*start};
            size_t end = SeededPiece::none;
            for (size_t n = 0; n < most && end == SeededPiece::none; ++n) {
                const CutPoint &prev = nodes.back();
                const double h = stepOf(prev);
                std::optional<CutPoint> next = CutPointNear(a, b, prev.x + prev.tangent * h, prev.tangent);
                if (!next)
                    return {std::nullopt, prev.x};
                if (Dot(next->tangent, prev.tangent) < 0.0) {
                    next->tangent = next->tangent * -1.0;
                    next->third = next->third * -1.0;
                }
                const Vector3 chord = next->x - prev.x;
                for (size_t j = 0; j < seeds.size(); ++j) {
                    const double along = Dot(at[j] - prev.x, chord) / Dot(chord, chord);
                    if (j == k || !(along > 0.0 && along <= 1.0) || Norm(at[j] - prev.x - chord * along) > 0.05 * h)
                        continue;
                    next = CutPointAt(a, b, at[j], prev.tangent);
                    if (!next)
                        return {std::nullopt, at[j]};
                    end = j;
                    break;
                }
                if (end == SeededPiece::none && !isInside(next->x))
                    return {std::nullopt, next->x};
                nodes.push_back(*next);
            }
            if (end == SeededPiece::none)
                return {std::nullopt, nodes.back().x};
            SeededPiece piece;
            piece.start = k;
            piece.end = end;
            piece.uv.push_back(ParametersOf(nodes.front().x));
            for (size_t n = 0; n + 1 < nodes.size(); ++n) {
                const Vector3 from = nodes[n].x, chord = nodes[n + 1].x - from, across = Normalized(chord);
                std::vector<Vertex> span{ParametersOf(from)};
                for (size_t j = 1; j < SeededPiece::degree; ++j) {
                    const double share = 0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)SeededPiece::degree));
                    const std::optional<CutPoint> q = CutPointNear(a, b, from + chord * share, across);
                    if (!q)
                        return {std::nullopt, from + chord * share};
                    span.push_back(ParametersOf(q->x));
                }
                span.push_back(ParametersOf(nodes[n + 1].x));
                piece.uv.insert(piece.uv.end(), span.begin() + 1, span.end());
                piece.spans.push_back(std::move(span));
            }
            isReached[k] = isReached[end] = true;
            pieces.push_back(std::move(piece));
        }
        return {pieces, std::nullopt};
    }

    FlatCut::Lines FlatCut::LinesOf() const {
        const double turn = 2.0 * std::numbers::pi;
        Lines l;
        // a B-spline patch's: at least 2 each way (a plane against a ruled patch is linear along it), the box search's
        // second derivatives taken
        if (kind == Kind::bspline) {
            const size_t d = EquationDegree();
            const double margin = (v1 - v0) / (double)nv;
            l.kind = Lines::Kind::bspline;
            l.isAlongU = isAlongU;
            l.degree = std::max<size_t>(2, d * (isAlongU ? spline->uDegree : spline->vDegree));
            l.acrossDegree = std::max<size_t>(2, d * (isAlongU ? spline->vDegree : spline->uDegree));
            l.first = isAlongU ? v0 : u0;
            l.span = isAlongU ? v1 - v0 : u1 - u0;
            l.n = 4 * (isAlongU ? nv : nu);
            l.w0 = isAlongU ? u0 - (u1 - u0) / (double)nu : v0 - margin;
            l.w1 = isAlongU ? u1 + (u1 - u0) / (double)nu : v1 + margin;
            return l;
        }
        if (IsAcrossCircles()) {
            const double margin = (u1 - u0) / (double)nu;
            const bool isTube = kind == Kind::torus && r2 < r1 && v1 - v0 >= turn - 1e-9;
            l.kind = Lines::Kind::circles;
            l.degree = 8;
            l.acrossDegree = kind == Kind::torus ? 8 : torus ? 4 : 2;
            l.isAcrossAngle = kind == Kind::torus;
            l.c = 0.5 * (u0 + u1);
            l.w0 = std::tan(0.25 * (u0 - margin - l.c));
            l.w1 = std::tan(0.25 * (u1 + margin - l.c));
            l.first = v0;
            l.span = isTube ? turn : v1 - v0;
            l.isPeriodic = isTube;
            l.n = 4 * nv;
            return l;
        }
        if (IsRuled())
            return l;
        l.first = u0;
        l.isPeriodic = IsPeriodic();
        l.span = l.isPeriodic ? turn : u1 - u0;
        l.n = 4 * nu;
        if (torus && (kind == Kind::plane || kind == Kind::cylinder || kind == Kind::cone)) {
            const double margin = (v1 - v0) / (double)nv;
            l.kind = Lines::Kind::ruledTorus;
            l.degree = 4;
            l.acrossDegree = kind == Kind::plane ? 4 : 16;
            l.isAcrossAngle = kind != Kind::plane;
            l.w0 = v0 - margin;
            l.w1 = v1 + margin;
        } else if (kind == Kind::sphere) {
            const double margin = (std::tan(0.5 * v1) - std::tan(0.5 * v0)) / (double)nv;
            l.kind = Lines::Kind::sphere;
            l.degree = torus ? 8 : 4;
            l.acrossDegree = torus ? 16 : 8;
            l.isAcrossAngle = true;
            l.w0 = std::max(-1.0, std::tan(0.5 * v0) - margin);
            l.w1 = std::min(1.0, std::tan(0.5 * v1) + margin);
        } else if (kind == Kind::torus) {
            const double margin = (v1 - v0) / (double)nv;
            l.kind = Lines::Kind::torus;
            l.degree = 16;
            l.acrossDegree = torus ? 16 : 8;
            l.isAcrossAngle = true;
            l.c = 0.5 * (v0 + v1);
            l.w0 = std::tan(0.25 * (v0 - margin - l.c));
            l.w1 = std::tan(0.25 * (v1 + margin - l.c));
        }
        return l;
    }

    double FlatCut::LineV(const Lines &l, double t) const {
        switch (l.kind) {
            case Lines::Kind::sphere:
                return 2.0 * std::atan(t);
            case Lines::Kind::ruledTorus:
            case Lines::Kind::bspline:
                return t;
            default:
                return l.c + 4.0 * std::atan(t);
        }
    }

    double FlatCut::LineT(const Lines &l, double v) const {
        switch (l.kind) {
            case Lines::Kind::sphere:
                return std::tan(0.5 * v);
            case Lines::Kind::ruledTorus:
            case Lines::Kind::bspline:
                return v;
            default:
                return std::tan(0.25 * (v - l.c));
        }
    }

    // the lift (1 + t^2)^(degree / 2), a rational parametrisation's denominator, so that the other's equation along a line is a
    // polynomial of the line's degree in t; along a ruling of a ruled face against a torus it is one as it stands
    FlatCut::LinePoint FlatCut::LinePointOf(const Lines &l, double across, double t) const {
        if (l.kind == Lines::Kind::bspline) {
            const BSplineMap::Lifted at = spline->LiftedAt(*patch, l.isAlongU ? t : across, l.isAlongU ? across : t, 0);
            LinePoint p{at.p[0] / at.w[0] - origin};
            for (size_t k = 0; k < EquationDegree(); ++k)
                p.lift *= at.w[0];
            return p;
        }
        LinePoint p{l.kind == Lines::Kind::circles ? Local(LineV(l, t), across) : Local(across, LineV(l, t))};
        for (size_t k = 0; l.kind != Lines::Kind::ruledTorus && k < l.degree / 2; ++k)
            p.lift *= 1.0 + t * t;
        return p;
    }

    double FlatCut::LineValue(const Lines &l, double across, double t) const {
        if (zero.IsAny())
            return DividedValue(l.isAlongU ? t : across, l.isAlongU ? across : t);
        const LinePoint p = LinePointOf(l, across, t);
        return (torus ? TorusEquation(p.x) : cut.Value(p.x)) * p.lift;
    }

    double FlatCut::LineRounding(const Lines &l, double across, double t) const {
        const LinePoint p = LinePointOf(l, across, t);
        return (kind == Kind::bspline ? SplineRounding(p.x) : torus ? TorusRounding(p.x) : QuadricRounding(p.x)) * p.lift * (zero.IsAny() ? DividedScale() : 1.0);
    }

    // to first order what the equation along a line takes a point the band off the other surface: the other's own gradient
    // there (where the equation is the difference form as well)
    double FlatCut::LineTolerance(const Lines &l, double across, double t) const {
        const LinePoint p = LinePointOf(l, across, t);
        return PointRounding(Norm(p.x)) * Norm(torus ? TorusGradient(p.x) : other.Gradient(p.x)) * p.lift * (zero.IsAny() ? DividedScale() : 1.0);
    }

    // the single combined search: the folds and the points of the cut where the faces' normals are parallel in one pass of the
    // box search, in the line machine's own variables (across the lines s, along them t). A point of the cut a fork where the
    // Hessian's determinant is below 0 (a saddle: two branches crossing), else a touch (an extremum). A ruled face against a
    // quadric: along each ruling a quadratic, its parallel-normal points of the cut the discriminant's double zeros, at v =
    // -b / 2a, in closed form. None where the points are not isolated
    std::optional<SpecialPoints> FlatCut::SpecialPointsOf() const {
        // a B-spline face's per patch, its lines' own: the folds where its lines run (past its rectangle by their margin),
        // the points of the cut in its rectangle
        if (kind == Kind::bspline && !patch) {
            SpecialPoints out;
            for (const BSplineMap::Patch &patch : PatchesNearOther()) {
                const std::optional<SpecialPoints> own = OnPatch(patch).SpecialPointsOf();
                if (!own)
                    return std::nullopt;
                out.folds.insert(out.folds.end(), own->folds.begin(), own->folds.end());
                out.forks.insert(out.forks.end(), own->forks.begin(), own->forks.end());
                out.forkBoxes.insert(out.forkBoxes.end(), own->forkBoxes.begin(), own->forkBoxes.end());
                out.touches.insert(out.touches.end(), own->touches.begin(), own->touches.end());
                out.foundFolds.insert(out.foundFolds.end(), own->foundFolds.begin(), own->foundFolds.end());
            }
            std::sort(out.folds.begin(), out.folds.end());
            std::sort(out.foundFolds.begin(), out.foundFolds.end(), [](const FoundEvent &a, const FoundEvent &b) { return a.u < b.u; });
            return out;
        }
        static Timer finding("planex brep cut special points");
        Region reg(finding);
        if (flatBall)
            return TwoBallPairPoints();
        if (otherBall)
            return BallPairPoints();
        if (otherSpline)
            return SplinePairPoints();
        const Lines l = LinesOf();
        const auto fold = [](const Bounded &f) { return std::array{f, f.AlongX()}; };
        const auto isClearOfFolds = [](const Bounded &f) { return f.IsZero() || f.AlongS().IsZero(); };
        const auto slopes = [](const Bounded &f) { return std::array{f.AlongS(), f.AlongX()}; };
        const auto isClearOfPoints = [](const Bounded &f) { return f.Values().IsOfOneSign() || f.IsZero() || f.AlongS().IsZero() || f.AlongX().IsZero(); };
        SpecialPoints out;
        if (l.kind == Lines::Kind::none) {
            const bool isPeriodic = IsPeriodic();
            const double span = isPeriodic ? 2.0 * std::numbers::pi : u1 - u0, h = span / (double)(4 * nu);
            const auto along = [&](double u) {
                const Vector3 p = Local(u, 0.0);
                return cut.Along(p, Local(u, 1.0) - p);
            };
            const Across across{kind == Kind::plane ? (size_t)2 : kind == Kind::cylinder ? (size_t)8 : (size_t)16, kind != Kind::plane, u0 + 0.5 * span};
            for (const auto &[u, isFork] : DiscriminantOf(along, across, u0 - h, u0 + span + h).doubled) {
                const Quadratic q = along(u);
                const double v = -0.5 * q.b / q.a;
                if (!(v >= v0 && v <= v1) || (isPeriodic ? u < u0 || u >= u0 + span : u < u0 || u > u1))
                    continue;
                (isFork ? out.forks : out.touches).push_back(Point(u, v));
                if (isFork)
                    out.forkBoxes.push_back({0.0, 0.0});
            }
            return out;
        }
        const double h = l.span / (double)l.n, lo = l.isPeriodic ? l.first : l.first - h, hi = l.isPeriodic ? l.first + l.span : l.first + l.span + h;
        const auto value = [&](double s, double t) { return LineValue(l, s, t); };
        const auto rounding = [&](double s, double t) { return LineRounding(l, s, t); };
        const auto tolerance = [&](double s, double t) { return LineTolerance(l, s, t); };
        const PolynomialBox box(value, rounding, tolerance, Across{l.acrossDegree, l.isAcrossAngle, 0.5 * (lo + hi)}, Across{l.degree, false}, lo, hi, l.w0, l.w1);
        auto found = box.SolvedTogether(fold, isClearOfFolds, slopes, isClearOfPoints);
        out.mayTouchAlong = !found;
        // the budget spent along contacts: each traced one over the whole window (not clipped to the faces) in the search's
        // (across, t), split where it jumps across a seam (a closed one then opened there), and searched again about them;
        // none traced: the points not isolated
        if (!found) {
            const bool isCircles = l.kind == Lines::Kind::circles;
            std::vector<PrismChain> chains;
            for (const ContactCurve &contact : ContactRuns(false)) {
                std::vector<Point2> points;
                std::vector<size_t> jumps;
                for (size_t i = 0; i < contact.uv.size(); ++i) {
                    const Vertex &p = contact.uv[i];
                    const double across = isCircles ? p.y : p.x, along = isCircles ? p.x : p.y;
                    points.push_back({l.isPeriodic ? lo + std::fmod(std::fmod(across - lo, l.span) + l.span, l.span) : across, along});
                }
                for (size_t i = 0; i < points.size(); ++i) {
                    const Point2 &p = points[i], &q = points[(i + 1) % points.size()];
                    if ((i + 1 < points.size() || contact.isClosed) &&
                        ((l.isPeriodic && std::abs(q[0] - p[0]) > 0.5 * l.span) || std::abs(q[1] - p[1]) > std::numbers::pi))
                        jumps.push_back(i + 1);
                }
                for (Point2 &p : points)
                    p[1] = LineT(l, p[1]);
                if (jumps.empty()) {
                    chains.push_back({points, contact.isClosed});
                    continue;
                }
                const size_t start = contact.isClosed ? jumps.back() % points.size() : 0;
                const size_t count = contact.isClosed ? points.size() : points.size() - start;
                PrismChain open;
                for (size_t i = 0; i < count; ++i) {
                    const size_t at = (start + i) % points.size();
                    if (i > 0 && std::find(jumps.begin(), jumps.end(), at == 0 ? points.size() : at) != jumps.end()) {
                        chains.push_back(std::move(open));
                        open = {};
                    }
                    open.points.push_back(points[at]);
                }
                chains.push_back(std::move(open));
            }
            std::erase_if(chains, [](const PrismChain &c) { return c.points.size() < 2; });
            const auto isOnContact = [&](double across, double t) {
                const double v = LineV(l, t);
                return std::abs(isCircles ? DistanceToOther(v, across) : DistanceToOther(across, v)) <= fitTolerance;
            };
            if (!chains.empty())
                found = box.SolvedAroundContacts(chains, isOnContact, fold, isClearOfFolds, slopes, isClearOfPoints);
        }
        if (!found)
            return std::nullopt;
        for (const auto &p : (*found)[0])
            out.folds.push_back(p.u);
        for (const auto &p : (*found)[1])
            if (std::abs(value(p.u, p.v)) <= rounding(p.u, p.v)) {
                const double v = LineV(l, p.v);
                const Vertex uv = l.kind == Lines::Kind::circles || l.isAlongU ? Vertex{v, p.u} : Vertex{p.u, v};
                if (patch && !(uv.x >= u0 && uv.x <= u1 && uv.y >= v0 && uv.y <= v1))
                    continue;
                const Vertex at = p.det < 0.0 ? ForkNear(uv) : uv;
                (p.det < 0.0 ? out.forks : out.touches).push_back(Point(at.x, at.y));
                if (p.det < 0.0)
                    out.forkBoxes.push_back({p.uLo - p.u, p.uHi - p.u});
            }
        return out;
    }

    SurfacePartials FlatCut::SlopesAt(const Vertex &uv) const {
        const Vector3 round = x * std::cos(uv.x) + y * std::sin(uv.x), side = y * std::cos(uv.x) - x * std::sin(uv.x);
        const double cv = std::cos(uv.y), sv = std::sin(uv.y);
        SurfacePartials out;
        switch (kind) {
            case Kind::plane:
                out.u = x;
                out.v = y;
                break;
            case Kind::cylinder:
                out.u = side * r1;
                out.v = z;
                out.uu = round * -r1;
                break;
            case Kind::cone:
                out.u = side * (uv.y * std::sin(r2));
                out.v = round * std::sin(r2) + z * std::cos(r2);
                out.uu = round * (-uv.y * std::sin(r2));
                out.uv = side * std::sin(r2);
                break;
            case Kind::sphere:
                out.u = side * (r1 * cv);
                out.v = round * (-r1 * sv) + z * (r1 * cv);
                out.uu = round * (-r1 * cv);
                out.uv = side * (-r1 * sv);
                out.vv = round * (-r1 * cv) + z * (-r1 * sv);
                break;
            default:
                out.u = side * (r1 + r2 * cv);
                out.v = round * (-r2 * sv) + z * (r2 * cv);
                out.uu = round * -(r1 + r2 * cv);
                out.uv = side * (-r2 * sv);
                out.vv = round * (-r2 * cv) + z * (-r2 * sv);
        }
        return out;
    }

    // a fork from the two surfaces themselves: there the other's equation has no slope along the face, by Newton from uv until
    // the step no longer shrinks. The search's own place is the zero of polynomials fitted over its box, known to their values'
    // rounding over their second slope (4e-12 to 8e-12 on a wheel of 19)
    Vertex FlatCut::ForkNear(const Vertex &uv) const {
        if (kind == Kind::bspline || kind == Kind::ball)
            return uv;
        Vertex out = uv;
        double last = std::numeric_limits<double>::infinity();
        for (int k = 0; k < 8; ++k) {
            const SurfacePartials at = SlopesAt(out);
            const Vector3 p = Local(out.x, out.y), g = torus ? TorusGradient(p) : cut.Gradient(p);
            // the gradient's change along d
            const auto bend = [&](const Vector3 &d) {
                if (!torus)
                    return cut.Gradient(p + d) - g;
                const Vector3 q = p - torus->at, a = torus->axis;
                const double big = torus->major, s = Dot(q, q) + big * big - torus->minor * torus->minor;
                return d * (4.0 * s) + q * (8.0 * Dot(q, d)) - (d - a * Dot(d, a)) * (8.0 * big * big);
            };
            const Vector3 bu = bend(at.u), bv = bend(at.v);
            const double fu = Dot(g, at.u), fv = Dot(g, at.v), a = Dot(at.u, bu) + Dot(g, at.uu), b = Dot(at.u, bv) + Dot(g, at.uv), c = Dot(at.v, bv) + Dot(g, at.vv);
            const double det = a * c - b * b, du = (c * fu - b * fv) / det, dv = (a * fv - b * fu) / det, step = Norm(at.u * du + at.v * dv);
            if (!std::isfinite(step) || step >= last)
                break;
            out = {out.x - du, out.y - dv};
            last = step;
        }
        return Norm(Point(out.x, out.y) - Point(uv.x, uv.y)) <= fitTolerance ? out : uv;
    }

    // a curve with no point inside both faces cuts nothing (two caps' planes meet in a line that only touches both discs);
    // Boundary where no point is inside both and none outside either: each on a face's border. A cone's equation and its
    // lines hold its two nappes: a point behind its tip lies on no face of it (its (u, v) read back would be another point's).
    // A B-spline flat face's point at the cut's own (u, v), its copy the one nearest the window's middle as UVOf's
    Where FlatCut::IsOnBothFaces(const std::vector<Vertex> &curve) const {
        const auto locate = [](const Face3d &f, const Vector3 &at) {
            const ConeMap *cone = std::get_if<ConeMap>(&f.Map());
            return cone && cone->frame.Height(at) < 0.0 ? Where::Outside : f.Locate(at);
        };
        const BBox window = flatFace->Domain().Box();
        const Vertex middle{0.5 * (window.x0 + window.x1), 0.5 * (window.y0 + window.y1)};
        const bool isFlatSpline = std::holds_alternative<BSplineMap>(flatFace->Map()) || std::holds_alternative<OffsetMap>(flatFace->Map()) || flatSwept;
        bool isOut = false;
        for (const Vertex &p : curve) {
            const Vector3 at = Point(p.x, p.y);
            const Where a = isFlatSpline ? flatFace->LocateAt(OwnUV(p, middle)) : locate(*flatFace, at), b = locate(*otherFace, at);
            if (a == Where::Inside && b == Where::Inside)
                return Where::Inside;
            isOut = isOut || a == Where::Outside || b == Where::Outside;
        }
        return isOut ? Where::Outside : Where::Boundary;
    }

    // 16 to a line's spacing; a ruled face against a quadric touches along the double root only where the discriminant is 0
    // all along (E1), one touch per line: no folds
    FlatCut::ContactSampling FlatCut::ContactSamples() const {
        const Lines l = LinesOf();
        ContactSampling out;
        if (l.kind == Lines::Kind::none) {
            const auto along = [&](double u) {
                const Vector3 p = Local(u, 0.0);
                return cut.Along(p, Local(u, 1.0) - p);
            };
            const bool isPeriodic = IsPeriodic();
            const double span = isPeriodic ? 2.0 * std::numbers::pi : u1 - u0;
            const Across across{kind == Kind::plane ? (size_t)2 : kind == Kind::cylinder ? (size_t)8 : (size_t)16, kind != Kind::plane};
            const QuadraticLines lines(along, across, u0, span, isPeriodic, 4 * nu);
            if (!lines.IsTouchingAlong())
                return out;
            const size_t count = 64 * nu;
            out.spacing = span / (double)count;
            out.isPeriodic = isPeriodic;
            for (size_t k = 0; k <= count; ++k) {
                const double u = u0 + span * (double)k / (double)count;
                out.at.push_back({{u, lines.ContactV(u)}});
            }
            return out;
        }
        const auto value = [&](double s, double t) { return LineValue(l, s, t); };
        const auto rounding = [&](double s, double t) { return LineRounding(l, s, t); };
        const auto tolerance = [&](double s, double t) { return LineTolerance(l, s, t); };
        const auto toV = [&](double t) { return LineV(l, t); };
        const auto uvOf = [&](double s, double t) { return l.kind == Lines::Kind::circles ? Vertex{LineV(l, t), s} : Vertex{s, LineV(l, t)}; };
        const std::vector<double> none;
        const std::vector<LineFork> noForks;
        const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n,
                                    kind == Kind::sphere && isTurned, none, noForks);
        // a window round the face holds the stretch by its seam twice: a touch kept in the turn from the face's start
        const double turn = 2.0 * std::numbers::pi, from = l.kind == Lines::Kind::circles ? u0 : v0;
        const bool isRound = (l.kind == Lines::Kind::circles ? u1 - u0 : l.kind == Lines::Kind::torus ? v1 - v0 : 0.0) >= turn - 1e-9;
        const size_t count = 16 * l.n;
        const double h = l.span / (double)count;
        out.spacing = h;
        out.isPeriodic = l.isPeriodic;
        std::vector<std::vector<double>> ts;
        for (size_t k = 0; k <= count; ++k) {
            const double s = l.first + h * (double)k;
            std::vector<Vertex> &at = out.at.emplace_back();
            std::vector<double> &t = ts.emplace_back();
            for (const double x : lines.TouchesAt(s))
                if (const double w = LineV(l, x); !isRound || (w >= from && w < from + turn)) {
                    at.push_back(uvOf(s, x));
                    t.push_back(x);
                }
        }
        // the pair rounding no longer tells apart is lost a little before its fold (or found a little after): the box
        // reaches one spacing past the sample without it
        for (size_t k = 0; k < count; ++k) {
            const size_t n = ts[k].size(), m = ts[k + 1].size();
            if (n == m || (n > m ? n - m : m - n) % 2 != 0)
                continue;
            const bool isLoss = n > m;
            const std::vector<double> &more = isLoss ? ts[k] : ts[k + 1];
            const double s0 = l.first + h * (isLoss ? (double)k : (double)k - 1.0), s1 = l.first + h * (isLoss ? (double)k + 2.0 : (double)k + 1.0);
            for (size_t j = 0; j + 1 < more.size(); ++j) {
                const PolynomialBox box(value, rounding, tolerance, Across{l.acrossDegree, l.isAcrossAngle, 0.5 * (s0 + s1)}, Across{l.degree, false}, s0, s1, more[j],
                                        more[j + 1]);
                if (const auto fold = box.ContactFold())
                    out.folds.push_back({k, j, uvOf(fold->u, fold->v), s0, s1});
            }
        }
        return out;
    }

    double FlatCut::LinesPeriod() const {
        const Lines l = LinesOf();
        if (l.kind == Lines::Kind::none)
            return IsPeriodic() ? 2.0 * std::numbers::pi : 0.0;
        return l.isPeriodic ? l.span : 0.0;
    }

    std::optional<std::pair<double, double>> FlatCut::ContactBracketOf(const Vertex &uv) const {
        const Lines l = LinesOf();
        if (l.kind == Lines::Kind::none)
            return std::nullopt;
        const auto value = [&](double s, double t) { return LineValue(l, s, t); };
        const auto rounding = [&](double s, double t) { return LineRounding(l, s, t); };
        const auto toV = [&](double t) { return LineV(l, t); };
        const std::vector<double> none;
        const std::vector<LineFork> noForks;
        const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n,
                                    kind == Kind::sphere && isTurned, none, noForks);
        const bool isAcross = l.kind == Lines::Kind::circles;
        const std::optional<std::pair<double, double>> t = lines.TouchBracketAt(isAcross ? uv.y : uv.x, LineT(l, isAcross ? uv.x : uv.y));
        if (!t)
            return std::nullopt;
        return std::pair{LineV(l, t->first), LineV(l, t->second)};
    }

    // each point checked in 3D within the cut's bound; the k-th contact of a sample joined to the k-th of
    // the next while their counts agree or folds make up the change (a fold's pair ends, or starts, at its point, marked
    // with it); isInsideFacesOnly (Glue's): kept inside both faces, a run's ends at the samples on a face's border; else
    // every sample of the window (the prism chains of the search). Runs meeting one fold, and round a periodic
    // face the last line's run and the first line's of the same track (one line), joined by knowing. An end between two
    // samples is an edge's touch (E4, `CutsOf`); a run of one sample is an isolated contact point, E3's
    std::vector<ContactCurve> FlatCut::ContactRuns(bool isInsideFacesOnly, bool isOffLeftOut) const {
        if (kind == Kind::bspline)
            throw Touching("a contact of a B-spline face with another face");
        if (kind == Kind::ball)
            throw Touching("a contact of two fillet faces");
        struct Track {
            std::optional<size_t> run;
            std::optional<std::pair<Vertex, size_t>> border;
        };
        // the samples and tracks of a run's first and last points
        struct Span {
            size_t first = 0, last = 0, firstTrack = 0, lastTrack = 0;
        };
        const ContactSampling sampled = ContactSamples();
        std::vector<ContactCurve> runs;
        std::vector<Span> spans;
        const auto step = [&](Track &track, const Vertex &p, size_t k, size_t j) {
            const double off = std::abs(DistanceToOther(p.x, p.y));
            const bool isOff = !(off <= fitTolerance);
            if (isOff && !isOffLeftOut)
                throw std::invalid_argument("a contact line at " + PointText(Point(p.x, p.y)) + " lies " + NumberText(off, 2) + " off the other surface");
            const Where where = isOff ? Where::Outside : isInsideFacesOnly ? IsOnBothFaces({p}) : Where::Inside;
            if (where == Where::Inside && !track.run) {
                track.run = runs.size();
                runs.emplace_back();
                spans.push_back({k, k, j, j});
                if (track.border) {
                    runs.back().Add(track.border->first, Point(track.border->first.x, track.border->first.y));
                    runs.back().ends[0].isOnBorder = true;
                    spans.back().first = track.border->second;
                }
            }
            std::optional<size_t> added;
            if (track.run && where != Where::Outside) {
                runs[*track.run].Add(p, Point(p.x, p.y));
                spans[*track.run].last = k;
                spans[*track.run].lastTrack = j;
                runs[*track.run].ends[1].isOnBorder = where == Where::Boundary;
                added = track.run;
            }
            if (where != Where::Inside)
                track.run.reset();
            track.border = where == Where::Boundary ? std::optional<std::pair<Vertex, size_t>>({p, k}) : std::nullopt;
            return added;
        };
        std::vector<Track> tracks;
        size_t next = 0;
        for (size_t k = 0; k < sampled.at.size(); ++k) {
            const std::vector<Vertex> &sample = sampled.at[k];
            const size_t first = next;
            while (next < sampled.folds.size() && sampled.folds[next].after + 1 == k)
                ++next;
            if (sample.size() != tracks.size()) {
                const bool isLoss = tracks.size() > sample.size();
                const size_t change = isLoss ? tracks.size() - sample.size() : sample.size() - tracks.size();
                if (k == 0 || 2 * (next - first) != change) {
                    tracks.assign(sample.size(), Track{});
                } else {
                    std::vector<Track> carried;
                    size_t f = first, old = 0;
                    for (size_t j = 0; j < std::max(tracks.size(), sample.size()); ++j) {
                        if (f < next && j == sampled.folds[f].first) {
                            const size_t id = f++;
                            const Vertex &at = sampled.folds[id].uv;
                            for (int side = 0; side < 2; ++side, ++j) {
                                if (isLoss) {
                                    if (const std::optional<size_t> run = step(tracks[j], at, k, j)) {
                                        runs[*run].ends[1] = ContactEnd{id};
                                    }
                                    continue;
                                }
                                Track &born = carried.emplace_back();
                                if (const std::optional<size_t> run = step(born, at, k, j))
                                    runs[*run].ends[0] = ContactEnd{id};
                            }
                            --j;
                            continue;
                        }
                        if (isLoss)
                            carried.push_back(tracks[j]);
                        else if (old < tracks.size())
                            carried.push_back(tracks[old++]);
                    }
                    if (carried.size() == sample.size())
                        tracks = std::move(carried);
                    else
                        tracks.assign(sample.size(), Track{});
                }
            }
            for (size_t j = 0; j < sample.size(); ++j)
                step(tracks[j], sample[j], k, j);
        }
        // where each run leaves the faces: from a border sample to the next inside, else a spacing beyond the last inside
        for (size_t r = 0; r < runs.size(); ++r) {
            const std::vector<Vertex> &uv = runs[r].uv;
            const size_t n = uv.size();
            ContactEnd &start = runs[r].ends[0], &end = runs[r].ends[1];
            start.lo = LineCoordinateOf(uv[0]) - sampled.spacing;
            start.hi = LineCoordinateOf(uv[start.isOnBorder && n > 1 ? 1 : 0]);
            end.lo = LineCoordinateOf(uv[end.isOnBorder && n > 1 ? n - 2 : n - 1]);
            end.hi = LineCoordinateOf(uv[n - 1]) + sampled.spacing;
        }
        std::vector<std::array<std::optional<std::pair<size_t, int>>, 2>> link(runs.size());
        const auto join = [&](size_t a, int sa, size_t b, int sb) {
            link[a][sa] = std::pair{b, sb};
            link[b][sb] = std::pair{a, sa};
        };
        for (size_t r = 0; r < runs.size(); ++r)
            for (int side = 0; side < 2; ++side)
                for (size_t q = r; runs[r].ends[side].fold && q < runs.size(); ++q)
                    for (int other = 0; other < 2; ++other)
                        if ((q != r || other != side) && runs[q].ends[other].fold == runs[r].ends[side].fold && !link[r][side] && !link[q][other])
                            join(r, side, q, other);
        const size_t last = sampled.at.empty() ? 0 : sampled.at.size() - 1;
        for (size_t r = 0; sampled.isPeriodic && r < runs.size(); ++r)
            for (size_t q = 0; spans[r].last == last && q < runs.size(); ++q)
                if (spans[q].first == 0 && spans[q].firstTrack == spans[r].lastTrack && !link[r][1] && !link[q][0])
                    join(r, 1, q, 0);
        std::vector<ContactCurve> out;
        std::vector<bool> isUsed(runs.size(), false);
        const auto chainFrom = [&](size_t r, int entry) {
            ContactCurve chain;
            chain.ends[0] = runs[r].ends[entry];
            for (std::optional<std::pair<size_t, int>> at{{r, entry}}; at && !isUsed[at->first];) {
                const auto [q, in] = *at;
                isUsed[q] = true;
                const ContactCurve &run = runs[q];
                for (size_t i = 0; i < run.uv.size(); ++i) {
                    const size_t k = in == 0 ? i : run.uv.size() - 1 - i;
                    if (i == 0 && !chain.uv.empty())
                        continue;
                    chain.Add(run.uv[k], run.points[k]);
                }
                chain.ends[1] = run.ends[1 - in];
                at = link[q][1 - in];
                if (const std::optional<size_t> fold = run.ends[1 - in].fold; at && fold)
                    chain.folds.push_back({chain.uv.size() - 1, sampled.folds[*fold].lo, sampled.folds[*fold].hi});
                chain.isClosed = at && at->first == r;
            }
            if (chain.isClosed) {
                chain.uv.pop_back();
                chain.points.pop_back();
                for (ContactFoldMark &mark : chain.folds)
                    mark.at = mark.at == chain.uv.size() ? 0 : mark.at;
            }
            return chain;
        };
        for (size_t r = 0; r < runs.size(); ++r)
            if (!isUsed[r] && runs[r].uv.size() > 1 && !link[r][0])
                out.push_back(chainFrom(r, 0));
        for (size_t r = 0; r < runs.size(); ++r)
            if (!isUsed[r] && runs[r].uv.size() > 1 && !link[r][1])
                out.push_back(chainFrom(r, 1));
        for (size_t r = 0; r < runs.size(); ++r)
            if (!isUsed[r] && runs[r].uv.size() > 1)
                out.push_back(chainFrom(r, 0));
        return out;
    }

    // E3: the touches are isolated (on a curve of contact `DiscriminantOf` and the box search find none), each checked in
    // 3D within the cut's bound; one on a face's border is an edge's graze (unit B), not kept here
    std::vector<Vector3> FlatCut::ContactPointsOf(const SpecialPoints &special) const {
        std::vector<Vector3> out;
        for (const Vector3 &p : special.touches) {
            const Vertex uv = ParametersOf(p);
            if (const double off = std::abs(DistanceToOther(uv.x, uv.y)); !(off <= fitTolerance))
                throw std::invalid_argument("a contact point at " + PointText(p) + " lies " + NumberText(off, 2) + " off the other surface");
            if (IsOnBothFaces({uv}) == Where::Inside)
                out.push_back(p);
        }
        return out;
    }

    // each fork at each of its seed's places on the lines (placed, in the lines' own (u, v); sourceOf: the seed each is), its
    // two branches as v along u to second order:
    // each branch's tangent and curvature taken into the flat (u, v) through the map's first and second derivatives at the
    // fork (solved in the tangent plane), then into the lines' (u, v)
    std::vector<LineFork> FlatCut::LineForksOf(const Lines &l, const std::vector<SeedFork> &forks, const std::vector<Vertex> &placed,
                                               const std::vector<size_t> &sourceOf, bool isSwapped) const {
        std::vector<LineFork> out;
        for (const SeedFork &f : forks) {
            // a fork on the border of two patches, found from both: once
            if (std::any_of(out.begin(), out.end(), [&](const LineFork &x) { return x.seed != SeededPiece::none && sourceOf[x.seed] == f.seed; }))
                continue;
            std::optional<std::array<std::array<double, 2>, 2>> branches;
            const SurfaceMap &a = flatFace->Map(), &b = otherFace->Map();
            const bool isOwn = kind == Kind::bspline || kind == Kind::ball;
            const Vector3 n = isOwn ? Vector3{} : ImplicitOf(a, f.x).gradient;
            const std::optional<CutPoint> first = isOwn ? std::nullopt : ForkBranch(a, b, f.x, f.x + n);
            const std::optional<CutPoint> second = first ? ForkBranch(a, b, f.x, f.x + Cross(n, first->tangent)) : std::nullopt;
            if (second) {
                const SurfacePartials at = SlopesAt(ParametersOf(f.x));
                const Vector3 &pu = at.u, &pv = at.v, &puu = at.uu, &puv = at.uv, &pvv = at.vv;
                const double e = Dot(pu, pu), g = Dot(pu, pv), h = Dot(pv, pv), det = e * h - g * g;
                const auto solved = [&](const Vector3 &r) {
                    const double ru = Dot(pu, r), rv = Dot(pv, r);
                    const Vertex d{(h * ru - g * rv) / det, (e * rv - g * ru) / det};
                    return isSwapped ? Vertex{d.y, d.x} : d;
                };
                branches.emplace();
                for (size_t i = 0; i < 2; ++i) {
                    const CutPoint &c = i == 0 ? *first : *second;
                    const Vertex d1 = solved(c.tangent), c1 = isSwapped ? Vertex{d1.y, d1.x} : d1;
                    const Vertex d2 = solved(c.curvature - (puu * (c1.x * c1.x) + puv * (2.0 * c1.x * c1.y) + pvv * (c1.y * c1.y)));
                    (*branches)[i] = {d1.y / d1.x, (d2.y * d1.x - d2.x * d1.y) / (2.0 * d1.x * d1.x * d1.x)};
                }
                if ((*branches)[0][0] < (*branches)[1][0])
                    std::swap((*branches)[0], (*branches)[1]);
            }
            // two B-spline faces: the directions the two second forms agree in, as v along u of the lines, the steeper first
            if (kind == Kind::bspline && otherSpline && !otherOffset && !otherSweep && !flatOffset && !flatSwept) {
                const SurfacePartials pa = FlatPartials(ParametersOf(f.x)), pb = otherSpline->Partials(otherSpline->ToUV(f.x));
                const Vector3 n = Normalized(Cross(pa.u, pa.v)), e1 = Normalized(pa.u), e2 = Cross(n, e1);
                const std::array<double, 3> fa = SecondFormIn(pa, n, e1, e2), fb = SecondFormIn(pb, n, e1, e2);
                const double d11 = fa[0] - fb[0], d12 = fa[1] - fb[1], d22 = fa[2] - fb[2], root = std::sqrt(std::max(0.0, d12 * d12 - d11 * d22));
                // d11 x^2 + 2 d12 x y + d22 y^2 = 0
                const double m = -(d12 + (d12 < 0.0 ? -root : root));
                std::array<Vertex, 2> at{Vertex{m, d11}, Vertex{d22, m}};
                branches.emplace();
                for (size_t i = 0; i < 2; ++i) {
                    const Vector3 t = e1 * at[i].x + e2 * at[i].y;
                    const double e = Dot(pa.u, pa.u), g = Dot(pa.u, pa.v), h = Dot(pa.v, pa.v), ru = Dot(pa.u, t), rv = Dot(pa.v, t);
                    const double du = (h * ru - g * rv) / spline->uScale, dv = (e * rv - g * ru) / spline->vScale;
                    (*branches)[i] = {isSwapped ? du / dv : dv / du, 0.0};
                }
                if ((*branches)[0][0] < (*branches)[1][0])
                    std::swap((*branches)[0], (*branches)[1]);
            }
            for (size_t j = 0; j < placed.size(); ++j)
                if (sourceOf[j] == f.seed)
                    out.push_back({placed[j].x, placed[j].y, LineT(l, placed[j].y), j, f.isSeed, f.below, f.above, branches});
        }
        return out;
    }

    // none where the pair has no lines of known degree or the cut is not clean; its forks events of the polynomial lines
    SeededCut FlatCut::SeededPieces(const std::vector<Vertex> &seeds, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                                    const std::vector<FoundEvent> &foundFolds) const {
        return PiecesOn(seeds, folds, forks, foundFolds, false);
    }

    SeededCut FlatCut::PiecesOn(const std::vector<Vertex> &seeds, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                                const std::vector<FoundEvent> &foundFolds, bool isAnywhere) const {
        if (kind == Kind::bspline && !patch)
            return SplinePieces(seeds, folds, forks, foundFolds);
        std::vector<size_t> itself(seeds.size());
        for (size_t k = 0; k < seeds.size(); ++k)
            itself[k] = k;
        const auto isInside = [&](const std::vector<Vertex> &probes) { return IsOnBothFaces(probes); };
        // a point is taken where it lies within the band of the other surface, however poorly its place along the face is
        // known (in a band its placement is then only the noise the spans' polynomials are tested against)
        std::optional<Vector3> unplacedAt;
        const auto placedTo = [&](double u, double v) {
            const double off = PlacedTo(u, v);
            if (std::isfinite(off) && std::abs(DistanceToOther(u, v)) <= fitTolerance)
                return off;
            if (!unplacedAt)
                unplacedAt = Point(u, v);
            return std::numeric_limits<double>::infinity();
        };
        const auto at = [&](double u, double v) { return Point(u, v); };
        // the equation's rounding at the point at (u, v)
        const auto roundingAt = [&](double u, double v) {
            const Vector3 p = Local(u, v);
            return kind == Kind::bspline ? SplineRounding(p) : torus ? TorusRounding(p) : QuadricRounding(p);
        };
        const auto ended = [&](std::optional<std::vector<SeededPiece>> pieces, const auto &lines, const auto &pointOf) {
            const auto placeOf = [&](const std::optional<Vertex> &x) { return !pieces && x ? std::optional(pointOf(x->x, x->y)) : std::nullopt; };
            const std::optional<Vector3> unresolvedAt = placeOf(lines.UnresolvedAt()), alongAt = placeOf(lines.AlongAt());
            return SeededCut{std::move(pieces), unplacedAt, unresolvedAt, alongAt};
        };
        if (kind == Kind::ball)
            return BallPieces(seeds);
        const bool isPeriodic = IsPeriodic();
        const double span = isPeriodic ? 2.0 * std::numbers::pi : u1 - u0;
        // where the face's own lines run along the cut its circles about its axis cross it. Along a circle u = c + 4 atan(t)
        // about the middle c of the face's u, the other's equation times (1 + t^2)^4 a polynomial of degree 8 in t; the circles
        // the lines, (u, v) swapped for them and back for the pieces; round the face each seed also a turn on where that lies
        // in the window, a piece taken in the turn from u0 its middle lies in
        if (IsAcrossCircles()) {
            const double c = 0.5 * (u0 + u1), margin = (u1 - u0) / (double)nu, turn = 2.0 * std::numbers::pi;
            const bool isRound = u1 - u0 >= turn - 1e-9;
            const Lines l = LinesOf();
            const auto toU = [&](double t) { return LineV(l, t); };
            const auto value = [&](double v, double t) { return LineValue(l, v, t); };
            const auto rounding = [&](double v, double t) { return LineRounding(l, v, t); };
            std::vector<Vertex> placed;
            std::vector<size_t> sourceOf;
            for (size_t k = 0; k < seeds.size(); ++k) {
                const double u = Nearest(seeds[k].x, c, turn);
                for (const double shift : {0.0, -turn, turn})
                    if (shift == 0.0 || (isRound && u + shift >= u0 - margin && u + shift <= u1 + margin)) {
                        placed.push_back({seeds[k].y, u + shift});
                        sourceOf.push_back(k);
                    }
            }
            const std::vector<LineFork> lineForks = LineForksOf(l, forks, placed, sourceOf, true);
            const PolynomialLines circles(value, rounding, toU, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n,
                                          false, folds, lineForks);
            const auto placedToAcross = [&](double v, double u) { return placedTo(u, v); };
            const auto atAcross = [&](double v, double u) { return Point(u, v); };
            const auto equationAcross = [&](double v, double u) { return torus ? TorusEquation(Local(u, v)) : cut.Value(Local(u, v)); };
            const auto roundingAcross = [&](double v, double u) { return roundingAt(u, v); };
            const auto isOnce = [&](const std::vector<Vertex> &probes) {
                std::vector<Vertex> uv;
                for (const Vertex &p : probes)
                    uv.push_back({p.y, p.x});
                return !isRound || (probes[1].y >= u0 && probes[1].y < u0 + turn) ? IsOnBothFaces(uv) : Where::Outside;
            };
            std::optional<std::vector<SeededPiece>> pieces = LineCut(circles, placedToAcross, atAcross, equationAcross, roundingAcross).Pieces(placed, lineForks, isOnce);
            if (pieces)
                for (SeededPiece &piece : *pieces) {
                    piece.start = piece.start == SeededPiece::none ? piece.start : sourceOf[piece.start];
                    piece.end = piece.end == SeededPiece::none ? piece.end : sourceOf[piece.end];
                    for (Vertex &p : piece.uv)
                        p = {p.y, p.x};
                    for (std::vector<Vertex> &spanned : piece.spans)
                        for (Vertex &p : spanned)
                            p = {p.y, p.x};
                }
            return ended(std::move(pieces), circles, atAcross);
        }
        if (IsRuled()) {
            const auto along = [&](double u) {
                const Vector3 p = Local(u, 0.0);
                return cut.Along(p, Local(u, 1.0) - p);
            };
            const auto equation = [&](double u, double v) { return cut.Value(Local(u, v)); };
            // the discriminant along u: of degree 2 on a plane; trigonometric of degree 2 on a cylinder (the ruling's point of
            // degree 1, its direction fixed), 4 on a cone (both of degree 1)
            const Across across{kind == Kind::plane ? (size_t)2 : kind == Kind::cylinder ? (size_t)8 : (size_t)16, kind != Kind::plane};
            const QuadraticLines lines(along, across, u0, span, isPeriodic, 4 * nu);
            // no events here (the roots in closed form at a fork): a fork's point on neither face no seed
            std::vector<LineFork> seedsOnly;
            for (const SeedFork &f : forks)
                seedsOnly.push_back({0.0, 0.0, 0.0, f.seed, f.isSeed});
            return {LineCut(lines, placedTo, at, equation, roundingAt).Pieces(seeds, seedsOnly, isInside), unplacedAt};
        }
        // a ruled face against a torus: a quartic along each ruling, over the face's v and a line's width beyond
        if (torus && (kind == Kind::plane || kind == Kind::cylinder || kind == Kind::cone)) {
            const Lines l = LinesOf();
            const auto value = [&](double u, double v) { return LineValue(l, u, v); };
            const auto rounding = [&](double u, double v) { return LineRounding(l, u, v); };
            const auto toV = [](double t) { return t; };
            const std::vector<LineFork> lineForks = LineForksOf(l, forks, seeds, itself, false);
            const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n, false,
                                        folds, lineForks);
            return ended(LineCut(lines, placedTo, at, value, rounding).Pieces(seeds, lineForks, isInside), lines, at);
        }
        // a sphere against a sphere or a torus: along each meridian, t = tan(v / 2), the other's equation times (1 + t^2)^2 (a
        // quadric) or ^4 (a torus) is a polynomial of degree 4 or 8 in t; the window the face's v as t, within the poles
        if (kind == Kind::sphere) {
            const Lines l = LinesOf();
            const auto value = [&](double u, double t) { return LineValue(l, u, t); };
            const auto rounding = [&](double u, double t) { return LineRounding(l, u, t); };
            const auto toV = [&](double t) { return LineV(l, t); };
            const std::vector<LineFork> lineForks = LineForksOf(l, forks, seeds, itself, false);
            const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n, isTurned,
                                        folds, lineForks);
            const auto equation = [&](double u, double v) {
                const Vector3 p = Local(u, v);
                return torus ? TorusEquation(p) : cut.Value(p);
            };
            return ended(LineCut(lines, placedTo, at, equation, roundingAt).Pieces(seeds, lineForks, isInside), lines, at);
        }
        // a torus against a torus (or one of their mirror planes): along each tube circle, v = c + 4 atan(t) about the middle c
        // of the face's v, the other's equation times (1 + t^2)^8 a polynomial of degree 16 in t; the window the face's v and a
        // line's width beyond. Round the tube the window holds the stretch by the seam twice: each seed also a turn on where
        // that lies in it, a piece taken in the turn from v0 its middle lies in
        if (kind == Kind::torus) {
            const double c = 0.5 * (v0 + v1), margin = (v1 - v0) / (double)nv, turn = 2.0 * std::numbers::pi;
            const bool isRound = r2 < r1 && v1 - v0 >= turn - 1e-9;
            const Lines l = LinesOf();
            const auto toV = [&](double t) { return LineV(l, t); };
            const auto value = [&](double u, double t) { return LineValue(l, u, t); };
            const auto rounding = [&](double u, double t) { return LineRounding(l, u, t); };
            std::vector<Vertex> placed;
            std::vector<size_t> sourceOf;
            for (size_t k = 0; k < seeds.size(); ++k) {
                const double v = Nearest(seeds[k].y, c, turn);
                for (const double shift : {0.0, -turn, turn})
                    if (shift == 0.0 || (isRound && v + shift >= v0 - margin && v + shift <= v1 + margin)) {
                        placed.push_back({seeds[k].x, v + shift});
                        sourceOf.push_back(k);
                    }
            }
            const std::vector<LineFork> lineForks = LineForksOf(l, forks, placed, sourceOf, false);
            const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, l.isAcrossAngle}, l.w0, l.w1, l.first, l.span, l.isPeriodic, l.n, false,
                                        folds, lineForks);
            const auto isOnce = [&](const std::vector<Vertex> &probes) {
                return !isRound || (probes[1].y >= v0 && probes[1].y < v0 + turn) ? IsOnBothFaces(probes) : Where::Outside;
            };
            const auto equation = [&](double u, double v) {
                const Vector3 p = Local(u, v);
                return torus ? TorusEquation(p) : cut.Value(p);
            };
            std::optional<std::vector<SeededPiece>> pieces = LineCut(lines, placedTo, at, equation, roundingAt).Pieces(placed, lineForks, isOnce);
            if (pieces)
                for (SeededPiece &piece : *pieces) {
                    piece.start = piece.start == SeededPiece::none ? piece.start : sourceOf[piece.start];
                    piece.end = piece.end == SeededPiece::none ? piece.end : sourceOf[piece.end];
                }
            return ended(std::move(pieces), lines, at);
        }
        // a B-spline patch: along V the other's equation times w^d, a polynomial of degree d times the surface's, over the
        // patch's V and a line's width beyond; against a B-spline surface its crossings along each line (`CrossingLines`); a
        // piece kept where its middle lies in the patch's rectangle (beyond it the patch across holds it)
        if (kind == Kind::bspline) {
            const Lines l = LinesOf();
            const auto own = [&](double a, double b) { return isAlongU ? Vertex{b, a} : Vertex{a, b}; };
            std::vector<Vertex> placed;
            for (const Vertex &q : seeds)
                placed.push_back(own(q.x, q.y));
            const std::vector<LineFork> lineForks = LineForksOf(l, forks, placed, itself, isAlongU);
            const auto placedLine = [&](double a, double b) {
                const Vertex q = own(a, b);
                return placedTo(q.x, q.y);
            };
            const auto atLine = [&](double a, double b) {
                const Vertex q = own(a, b);
                return Point(q.x, q.y);
            };
            const auto equation = [&](double a, double b) {
                const Vertex q = own(a, b);
                const Vector3 p = Local(q.x, q.y);
                return torus ? TorusEquation(p) : cut.Value(p);
            };
            const auto roundingLine = [&](double a, double b) {
                const Vertex q = own(a, b);
                return roundingAt(q.x, q.y);
            };
            const auto isInPatch = [&](const std::vector<Vertex> &probes) {
                std::vector<Vertex> uv;
                for (const Vertex &p : probes)
                    uv.push_back(own(p.x, p.y));
                const Vertex &m = uv[1];
                const auto isAt = [&](const Vertex &q) {
                    const Vector3 x = Point(m.x, m.y);
                    return Norm(Point(q.x, q.y) - x) <= PointRounding(Norm(x));
                };
                const auto isBetween = [&](bool isAlongV, double x, double lo, double hi) {
                    const auto on = [&](double at) { return lying.Has(isAlongV, at) && isAt(isAlongV ? Vertex{at, m.y} : Vertex{m.x, at}); };
                    return (x >= lo || on(lo)) && x <= hi && !on(hi);
                };
                return !isBetween(true, m.x, u0, u1) || !isBetween(false, m.y, v0, v1) ? Where::Outside : isAnywhere ? Where::Inside : IsOnBothFaces(uv);
            };
            std::optional<std::vector<SeededPiece>> pieces;
            std::optional<Vertex> unresolved;
            if (otherSpline || otherBall) {
                const CrossingLines lines(*spline, *patch, isAlongU, otherSpline, otherOffset, flatOffset, otherSweep, flatSwept, basePatch, otherBall ? otherBall->surface.get() : nullptr,
                                          otherFace->Box(), l.w0, l.w1, l.first, l.span, l.n, foundFolds, lineForks);
                pieces = LineCut(lines, placedLine, atLine, equation, roundingLine).Pieces(placed, lineForks, isInPatch);
            } else {
                const auto value = [&](double u, double t) { return LineValue(l, u, t); };
                const auto rounding = [&](double u, double t) { return LineRounding(l, u, t); };
                const auto toV = [](double t) { return t; };
                const PolynomialLines lines(value, rounding, toV, l.degree, Across{l.acrossDegree, false}, l.w0, l.w1, l.first, l.span, false, l.n, false, folds,
                                            lineForks);
                pieces = LineCut(lines, placedLine, atLine, equation, roundingLine).Pieces(placed, lineForks, isInPatch);
                unresolved = pieces ? std::nullopt : lines.UnresolvedAt();
            }
            if (pieces)
                for (SeededPiece &piece : *pieces) {
                    for (Vertex &p : piece.uv)
                        p = own(p.x, p.y);
                    for (std::vector<Vertex> &spanned : piece.spans)
                        for (Vertex &p : spanned)
                            p = own(p.x, p.y);
                }
            const std::optional<Vertex> back = unresolved ? std::optional(own(unresolved->x, unresolved->y)) : std::nullopt;
            return {pieces, unplacedAt, back ? std::optional(Point(back->x, back->y)) : std::nullopt};
        }
        return {};
    }

    // per patch near the other face, from the seeds in its rectangle grown by its lines' margins (a closed direction's a
    // turn on as well) and the cut's crossings of the inner knot lines: each found once on its knot line, along which
    // the other's equation times w^d is a polynomial of degree d times the surface's (its roots in each span, a span's
    // end the next span's start), a seed of both patches beside it. Each piece then ends at such a crossing as the piece
    // of the patch across starts there: joined by the crossing's index. A knot line on the cut all along (the equation
    // within its rounding at every point) has no crossings: a piece of its own, the patches beside it cut without it (`zero`).
    // A crossing within its point's rounding of a seed is that seed (as two junctions are one, `Junctions::Add`): a pierce
    // on the knot line (a profile's point at a knot on a revolved face's seam), whose pieces end there on both patches
    SeededCut FlatCut::SplinePieces(const std::vector<Vertex> &seeds, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                                    const std::vector<FoundEvent> &foundFolds) const {
        const BSplineMap &s = *spline;
        const size_t d = EquationDegree();
        const std::vector<BSplineMap::Patch> patches = PatchesNearOther();
        std::vector<Vertex> all = seeds;
        const auto add = [&](const Vertex &q) {
            const Vector3 x = Point(q.x, q.y);
            // against a surface with no equation a crossing at a corner of two knot lines is found on both: one
            for (const Vertex &seed : otherSpline || otherBall ? all : seeds)
                if (Norm(Point(seed.x, seed.y) - x) <= PointRounding(Norm(x)))
                    return;
            all.push_back(q);
        };
        std::vector<FlatCut> onPatches;
        for (const BSplineMap::Patch &p : patches)
            onPatches.push_back(OnPatch(p));
        Lines knotLines;
        knotLines.kind = Lines::Kind::bspline;
        for (size_t item = 0; item < 2 * patches.size(); ++item) {
            const BSplineMap::Patch &p = patches[item / 2];
            const FlatCut &onPatch = onPatches[item / 2];
            const bool isAlongV = item % 2 == 0;
            const double at = isAlongV ? p.U0 : p.V0;
            if (at == RangeOf(isAlongV)[0] || onPatch.zero.Has(isAlongV, at))
                continue;
            const double from = isAlongV ? p.V0 : p.U0, to = isAlongV ? p.V1 : p.U1;
            // against a B-spline surface the knot line's crossings by the box search, a span's end the next span's start
            if (otherSpline || otherBall) {
                static const Timer timer("planex brep spline pair borders");
                Region timed(timer);
                const BSplineMap::PatchLine curve{s, p, isAlongV, at};
                // the cut's forks on this knot line
                std::vector<BSplineMap::KnownRoot> knownOn;
                for (const SeedFork &f : forks)
                    if (f.isSeed) {
                        const double t = isAlongV ? seeds[f.seed].y : seeds[f.seed].x;
                        if (Norm(Point(isAlongV ? at : t, isAlongV ? t : at) - f.x) <= PointRounding(Norm(f.x)) &&
                            std::none_of(knownOn.begin(), knownOn.end(), [&](const BSplineMap::KnownRoot &k) { return k.t == t; }))
                            knownOn.push_back({t, f.x, true});
                    }
                const BSplineMap::Crossings found = flatSwept ? otherSweep->CrossingsOf([&](double w) { return Point(at, w); }, 1, from, to, otherFace->Box())
                                                    : otherBall && flatOffset ? BallCrossingsOf(*otherBall->surface, *flatOffset, curve, from, to, otherFace->Box())
                                                    : otherBall     ? BallCrossingsOf(*otherBall->surface, curve, isAlongV ? s.vDegree : s.uDegree, from, to, otherFace->Box())
                                                    : otherSweep && flatOffset ? otherSweep->CrossingsOf(*flatOffset, curve, from, to, otherFace->Box())
                                                    : otherSweep  ? otherSweep->CrossingsOf(curve, isAlongV ? s.vDegree : s.uDegree, from, to, otherFace->Box())
                                                    : flatOffset  ? otherOffset->CrossingsOf(*flatOffset, curve, from, to, otherFace->Box())
                                                    : otherOffset ? otherOffset->CrossingsOf(curve, isAlongV ? s.vDegree : s.uDegree, from, to, otherFace->Box())
                                                                  : otherSpline->CrossingsOf(curve, isAlongV ? s.vDegree : s.uDegree, from, to, otherFace->Box(), knownOn);
                // (none found is no proof of none where the line lies in the other surface: asked of its points then)
                if ((!found.isSettled || found.at.empty()) && IsKnotLying(isAlongV, at, from, to)) {
                    for (size_t j = 0; j < patches.size(); ++j)
                        if (const BSplineMap::Patch &q = patches[j]; (isAlongV ? q.V0 == from : q.U0 == from) && (isAlongV ? q.U0 == at || q.U1 == at : q.V0 == at || q.V1 == at))
                            (isAlongV ? onPatches[j].lying.u : onPatches[j].lying.v).push_back(at);
                    continue;
                }
                if (!found.isSettled)
                    throw Unsettled(flatOffset || otherOffset || otherSweep || flatSwept);
                for (const BSplineMap::Crossing &c : found.at)
                    if (c.t < to)
                        add(isAlongV ? Vertex{at, c.t} : Vertex{c.t, at});
                continue;
            }
            const size_t degree = d * (isAlongV ? s.vDegree : s.uDegree);
            std::vector<double> values(degree + 1);
            for (size_t j = 0; j <= degree; ++j) {
                const double x = 0.5 * (from + to) + 0.5 * (to - from) * std::cos(std::numbers::pi * (double)j / (double)degree);
                values[j] = onPatch.LineValue(knotLines, isAlongV ? at : x, isAlongV ? x : at);
            }
            for (const double r : ChebyshevRoots(ChebyshevOf(values)))
                if (r < 1.0) {
                    const double y = 0.5 * (from + to) + 0.5 * (to - from) * r;
                    add(isAlongV ? Vertex{at, y} : Vertex{y, at});
                }
        }
        std::vector<double> shiftsU{0.0}, shiftsV{0.0};
        for (const bool isU : {true, false})
            if (const std::array<double, 2> range = RangeOf(isU); IsClosedAlong(isU))
                for (const double turn : {range[0] - range[1], range[1] - range[0]})
                    (isU ? shiftsU : shiftsV).push_back(turn);
        std::vector<SeededPiece> pieces;
        // a knot line on the cut: its stretches between the seeds on it and its patches' corners (each a crossing, where the piece of the next
        // patch goes on), kept inside both faces; made once, by the patch above it
        const auto isOne = [&](const Vertex &q, const Vertex &r) {
            const Vector3 x = Point(q.x, q.y);
            return Norm(Point(r.x, r.y) - x) <= PointRounding(Norm(x));
        };
        for (size_t k = 0; k < 2 * patches.size(); ++k) {
            const BSplineMap::Patch &p = patches[k / 2];
            const FlatCut &onPatch = onPatches[k / 2];
            const bool isAlongV = k % 2 == 0;
            const double border = isAlongV ? p.U0 : p.V0, from = isAlongV ? p.V0 : p.U0, to = isAlongV ? p.V1 : p.U1;
            if (!onPatch.zero.Has(isAlongV, border) || border == RangeOf(isAlongV)[0])
                continue;
            const auto on = [&](double t) { return isAlongV ? Vertex{border, t} : Vertex{t, border}; };
            // another branch crosses it: a fork on a knot line, refused
            for (const double t : onPatch.ZerosOnBorder(isAlongV, border, from, to))
                if (IsOnBothFaces({on(t)}) != Where::Outside)
                    return {};
            std::vector<std::pair<double, size_t>> stops;
            for (const double end : {from, to}) {
                size_t id = 0;
                while (id < all.size() && !isOne(on(end), all[id]))
                    ++id;
                if (id == all.size()) {
                    if (IsPoleRow(!isAlongV, end))
                        return {};
                    all.push_back(on(end));
                }
                stops.push_back({end, id});
            }
            for (size_t id = 0; id < seeds.size(); ++id)
                for (const double turn : isAlongV ? shiftsV : shiftsU)
                    if (const double t = (isAlongV ? seeds[id].y : seeds[id].x) + turn; t > from && t < to && id != stops[0].second && id != stops[1].second && isOne(on(t), seeds[id]))
                        stops.push_back({t, id});
            std::sort(stops.begin(), stops.end());
            for (size_t i = 0; i + 1 < stops.size(); ++i) {
                const double lo = stops[i].first, hi = stops[i + 1].first;
                const auto at = [&](double share) { return on(lo + (hi - lo) * share); };
                Where where = Where::Boundary;
                for (const auto &[a, b] : {std::pair{0.25, 0.75}, std::pair{0.125, 0.875}, std::pair{0.375, 0.625}, std::pair{0.0625, 0.9375}})
                    if (where == Where::Boundary)
                        where = IsOnBothFaces({at(a), at(0.5), at(b)});
                if (where != Where::Inside)
                    continue;
                SeededPiece piece{{}, stops[i].second, stops[i + 1].second, {}};
                for (size_t j = 0; j <= SeededPiece::degree; ++j)
                    piece.uv.push_back(at(0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)SeededPiece::degree))));
                piece.uv.back() = on(hi);
                piece.spans.push_back(piece.uv);
                pieces.push_back(std::move(piece));
            }
        }
        // what each patch was asked, and the points its pieces end at
        struct Asked {
            std::vector<Vertex> in;
            std::vector<size_t> sourceOf;
            std::vector<double> folds;
            std::vector<SeedFork> forks;
            std::vector<FoundEvent> found;
            std::set<size_t> ends;
        };
        std::vector<Asked> asked;
        for (size_t patchAt = 0; patchAt < patches.size(); ++patchAt) {
            const BSplineMap::Patch &p = patches[patchAt];
            const FlatCut &onPatch = onPatches[patchAt];
            const double mu = (p.U1 - p.U0) / (double)(4 * nu), mv = (p.V1 - p.V0) / (double)nv;
            std::vector<Vertex> in;
            std::vector<size_t> sourceOf;
            const auto isOnZero = [&](const Vertex &q) {
                return std::any_of(onPatch.zero.u.begin(), onPatch.zero.u.end(), [&](double at) { return isOne(q, {at, q.y}); }) ||
                       std::any_of(onPatch.zero.v.begin(), onPatch.zero.v.end(), [&](double at) { return isOne(q, {q.x, at}); });
            };
            // the cut leaves a pole in the directions the divided equation is 0 on its row
            for (const bool isAlongV : {true, false})
                for (const double border : onPatch.zero.Of(isAlongV)) {
                    if (!IsPoleRow(isAlongV, border))
                        continue;
                    const std::vector<double> leaving = onPatch.ZerosOnBorder(isAlongV, border, isAlongV ? p.V0 - mv : p.U0 - mu, isAlongV ? p.V1 + mv : p.U1 + mu);
                    size_t pole = 0;
                    while (pole < seeds.size() && !isOne(isAlongV ? Vertex{border, p.V0} : Vertex{p.U0, border}, seeds[pole]))
                        ++pole;
                    if (!leaving.empty() && pole == seeds.size())
                        return {};
                    for (const double t : leaving) {
                        in.push_back(isAlongV ? Vertex{border, t} : Vertex{t, border});
                        sourceOf.push_back(pole);
                    }
                }
            for (size_t k = 0; k < all.size(); ++k)
                for (const double su : shiftsU)
                    for (const double sv : shiftsV)
                        if (const Vertex q{all[k].x + su, all[k].y + sv}; q.x >= p.U0 - mu && q.x <= p.U1 + mu && q.y >= p.V0 - mv && q.y <= p.V1 + mv) {
                            if (isOnZero(q))
                                continue;
                            in.push_back(q);
                            sourceOf.push_back(k);
                        }
            const Lines l = onPatch.LinesOf();
            const double h = l.span / (double)l.n;
            std::vector<double> own;
            for (const double f : folds)
                if (f >= l.first - h && f <= l.first + l.span + h)
                    own.push_back(f);
            std::vector<SeedFork> ownForks;
            for (const SeedFork &f : forks)
                for (size_t j = 0; j < in.size(); ++j)
                    if (sourceOf[j] == f.seed)
                        ownForks.push_back({j, f.isSeed, f.x, f.below, f.above});
            std::vector<FoundEvent> ownFound;
            for (const FoundEvent &f : foundFolds)
                if (f.u >= l.first - h && f.u <= l.first + l.span + h)
                    ownFound.push_back(f);
            // a cut in the patch ends on its rectangle (a shared point, a knot line's crossing) or turns back inside it (a fold): neither, no cut
            if ((otherSpline || otherBall) && in.empty() && own.empty() && ownFound.empty())
                continue;
            const SeededCut found = onPatch.SeededPieces(in, own, ownForks, ownFound);
            if (!found.pieces)
                return found;
            std::set<size_t> ends;
            for (SeededPiece piece : *found.pieces) {
                piece.start = piece.start == SeededPiece::none ? piece.start : sourceOf[piece.start];
                piece.end = piece.end == SeededPiece::none ? piece.end : sourceOf[piece.end];
                ends.insert({piece.start, piece.end});
                pieces.push_back(std::move(piece));
            }
            asked.push_back({std::move(in), std::move(sourceOf), std::move(own), std::move(ownForks), std::move(ownFound), std::move(ends)});
        }
        // a cut that runs on a face's border lies inside on one patch and on the border on the next by its last digits only: a chain between two
        // shared points is wholly the one or the other. The next patch's piece from a crossing, left out there, where it runs on a border
        const auto leftOut = [&](size_t crossing) -> std::optional<SeededPiece> {
            for (size_t k = 0; k < asked.size(); ++k) {
                Asked &x = asked[k];
                if (x.ends.contains(crossing) || std::ranges::find(x.sourceOf, crossing) == x.sourceOf.end())
                    continue;
                const SeededCut found = onPatches[k].PiecesOn(x.in, x.folds, x.forks, x.found, true);
                if (!found.pieces)
                    continue;
                for (SeededPiece piece : *found.pieces) {
                    piece.start = piece.start == SeededPiece::none ? piece.start : x.sourceOf[piece.start];
                    piece.end = piece.end == SeededPiece::none ? piece.end : x.sourceOf[piece.end];
                    if (piece.start != crossing && piece.end != crossing)
                        continue;
                    const auto isOnBorder = [&](const Vertex &uv) {
                        const Vector3 at = Point(uv.x, uv.y);
                        return flatFace->IsOnBorder(at, 2.0 * fitTolerance) || otherFace->IsOnBorder(at, 2.0 * fitTolerance);
                    };
                    const size_t last = piece.uv.size() - 1;
                    if (!isOnBorder(piece.uv[last / 4]) || !isOnBorder(piece.uv[last / 2]) || !isOnBorder(piece.uv[3 * last / 4]))
                        continue;
                    x.ends.insert({piece.start, piece.end});
                    return piece;
                }
            }
            return std::nullopt;
        };
        const auto reverse = [](SeededPiece &piece) {
            std::reverse(piece.uv.begin(), piece.uv.end());
            std::reverse(piece.spans.begin(), piece.spans.end());
            for (std::vector<Vertex> &span : piece.spans)
                std::reverse(span.begin(), span.end());
            for (size_t &joint : piece.joints)
                joint = piece.spans.size() - joint;
            std::reverse(piece.joints.begin(), piece.joints.end());
            std::swap(piece.start, piece.end);
        };
        const auto isCrossing = [&](size_t id) { return id != SeededPiece::none && id >= seeds.size(); };
        for (size_t i = 0; i < pieces.size();) {
            SeededPiece &a = pieces[i];
            if (!isCrossing(a.start) && !isCrossing(a.end)) {
                ++i;
                continue;
            }
            if (a.start == a.end) {
                a.start = a.end = SeededPiece::none;
                continue;
            }
            if (!isCrossing(a.end))
                reverse(a);
            const size_t crossing = a.end;
            size_t j = 0;
            while (j < pieces.size() && (j == i || (pieces[j].start != crossing && pieces[j].end != crossing)))
                ++j;
            if (j == pieces.size()) {
                std::optional<SeededPiece> next = leftOut(crossing);
                if (!next)
                    return {};
                pieces.push_back(std::move(*next));
                continue;
            }
            if (pieces[j].end == crossing)
                reverse(pieces[j]);
            SeededPiece &b = pieces[j];
            a.joints.push_back(a.spans.size());
            for (const size_t joint : b.joints)
                a.joints.push_back(a.spans.size() + joint);
            a.spans.insert(a.spans.end(), b.spans.begin(), b.spans.end());
            a.uv.insert(a.uv.end(), b.uv.begin() + 1, b.uv.end());
            a.end = b.end;
            pieces.erase(pieces.begin() + (std::ptrdiff_t)j);
            if (j < i)
                --i;
        }
        // shared points but no piece between them: a cut the line runs did not find, told (as a touch is) rather than lost
        if (pieces.empty() && seeds.size() >= 2)
            throw Touching("their cut between the points they share was not found by the lines");
        return {pieces, std::nullopt};
    }

}
