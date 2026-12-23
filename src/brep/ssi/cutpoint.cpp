// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/cutpoint.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/quadric.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/timer.hpp"

namespace planex2d::ssi {

    namespace {

        // the third derivative of a surface's F at x along t: a quadric's vanishes, a torus's quartic gives 24 (y.t)(t.t), a
        // fillet face's is its own
        double ThirdAlong(const SurfaceMap &map, const Vector3 &x, const Vector3 &t) {
            if (const TorusMap *m = std::get_if<TorusMap>(&map))
                return 24.0 * Dot(x - m->frame.Origin(), t) * Dot(t, t);
            if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map))
                return m->surface->ThirdAlong(x, t);
            return 0.0;
        }

        // the equation a Newton steps on: the signed distance from the surface, straight along its normal, where the squared equation bends (a
        // torus's quartic), has no gradient (on an axis, at a tip) or holds on a cone's other half as well: an almost flat cone moved by a radius
        // has its tip beside the start, or past it. On an axis and for a spindle torus the squared one
        Implicit EquationToSettle(const SurfaceMap &map, const Vector3 &x) {
            return std::visit([&](const auto &m) -> Implicit {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, SphereMap>) {
                    const Vector3 y = x - m.frame.Origin();
                    if (const double reach = Norm(y); reach > 0.0)
                        return {reach - m.radius, y * (1.0 / reach), {}};
                } else if constexpr (std::is_same_v<M, CylinderMap> || std::is_same_v<M, ConeMap> || std::is_same_v<M, TorusMap>) {
                    const Vector3 y = x - m.frame.Origin(), axis = m.frame.Normal();
                    const double height = Dot(y, axis);
                    Vector3 out = y - axis * height;
                    if (const double distance = Norm(out); distance > 0.0) {
                        out = out * (1.0 / distance);
                        if constexpr (std::is_same_v<M, CylinderMap>)
                            return {distance - m.radius, out, {}};
                        else if constexpr (std::is_same_v<M, ConeMap>)
                            return {distance * std::cos(m.halfAngle) - height * std::sin(m.halfAngle), out * std::cos(m.halfAngle) - axis * std::sin(m.halfAngle), {}};
                        else if (const double off = distance - m.majorRadius, reach = std::hypot(off, height); reach > 0.0 && !m.IsSpindle())
                            return {reach - m.minorRadius, (out * off + axis * height) * (1.0 / reach), {}};
                    }
                }
                return EquationNear(map, x);
            }, map);
        }

        // the x with a.x = p, b.x = q, c.x = w
        std::optional<Vector3> Solved(const Vector3 &a, const Vector3 &b, const Vector3 &c, double p, double q, double w) {
            const Vector3 bc = Cross(b, c), ca = Cross(c, a), ab = Cross(a, b);
            const double det = Dot(a, bc);
            if (!(det != 0.0))
                return std::nullopt;
            return (bc * p + ca * q + ab * w) * (1.0 / det);
        }

        // across a knot line a B-spline surface's partials may differ (patches meeting only tangent): at a point on one,
        // those of the side the 3D direction inside points into (a cut's end where its part runs on)
        SurfacePartials PartialsInside(const BSplineMap &s, const Vertex &uv, const std::optional<Vector3> &inside) {
            const SurfacePartials p = s.Partials(uv);
            if (!inside)
                return p;
            const double e = Dot(p.u, p.u), f = Dot(p.u, p.v), g = Dot(p.v, p.v), det = e * g - f * f, a = Dot(p.u, *inside), b = Dot(p.v, *inside);
            if (!(det > 0.0))
                return p;
            return s.PartialsOnSide(uv, {uv.x + (g * a - f * b) / det, uv.y + (e * b - f * a) / det});
        }

        // a moved surface's partials at the point (no one-sided partials of the base yet)
        SurfacePartials PartialsInside(const OffsetMap &s, const Vertex &uv, const std::optional<Vector3> &) { return s.Partials(uv); }
        SurfacePartials PartialsInside(const NormalSweepMap &s, const Vertex &uv, const std::optional<Vector3> &) { return s.Partials(uv); }

        // a B-spline surface S has no equation: at a point known on both, (u, v) its own on S, no Newton step; the cut's
        // derivatives through S's partials, each two equations in the picture's derivative, along grad G and t: J c' = t
        // (grad G.t = 0, t.t = 1); k = J c'' + S''(c', c') with grad G.k = -t.H.t and t.k = 0; x''' = J c''' + 3 S''(c', c'')
        // + S'''(c', c', c') with grad G.x''' = -(G'''(t, t, t) + 3 t.H.k) and t.x''' = -k.k
        template <class S>
        std::optional<CutPoint> SplineCutPointAt(const S &s, const SurfaceMap &other, const Vertex &uv, const Vector3 &direction,
                                                 const std::optional<Vector3> &inside = std::nullopt) {
            static const Timer timing("planex brep cut point derivatives");
            Region timed(timing);
            const Vector3 x = s.ToXYZ(uv);
            const SurfacePartials p = PartialsInside(s, uv, inside);
            const Implicit f = ImplicitOf(other, x);
            const Vector3 normal = Cross(p.u, p.v), along = Cross(normal, f.gradient);
            const Vector3 t = Normalized(along) * (Dot(along, direction) < 0.0 ? -1.0 : 1.0);
            const double a = Dot(f.gradient, p.u), b = Dot(f.gradient, p.v), c = Dot(t, p.u), d = Dot(t, p.v), det = a * d - b * c;
            if (!(det != 0.0))
                return std::nullopt;
            const auto solved = [&](double r0, double r1) { return Vertex{(d * r0 - b * r1) / det, (a * r1 - c * r0) / det}; };
            const auto twice = [&](const Vertex &m, const Vertex &n) { return p.uu * (m.x * n.x) + p.uv * (m.x * n.y + m.y * n.x) + p.vv * (m.y * n.y); };
            const Vertex c1 = solved(0.0, 1.0);
            const Vector3 bend = twice(c1, c1);
            const Vertex c2 = solved(-Dot(t, f.hessian.Times(t)) - Dot(f.gradient, bend), -Dot(t, bend));
            const Vector3 k = p.u * c2.x + p.v * c2.y + bend;
            const Vector3 rest = twice(c1, c2) * 3.0 + p.uuu * (c1.x * c1.x * c1.x) + p.uuv * (3.0 * c1.x * c1.x * c1.y) + p.uvv * (3.0 * c1.x * c1.y * c1.y) +
                                 p.vvv * (c1.y * c1.y * c1.y);
            const Vertex c3 = solved(-(ThirdAlong(other, x, t) + 3.0 * Dot(t, f.hessian.Times(k))) - Dot(f.gradient, rest), -Dot(k, k) - Dot(t, rest));
            return CutPoint{x, t, k, p.u * c3.x + p.v * c3.y + rest, Norm(along) / (Norm(normal) * Norm(f.gradient)), {uv, std::nullopt}};
        }

        // Newton in S's (u, v) from the guess's foot (start where known) on G(S(u, v)) = 0 and the plane across the cut
        // through the guess, as `CutPointNear`'s
        template <class S>
        std::optional<CutPoint> SplineCutPointNear(const S &s, const SurfaceMap &other, const Vector3 &guess, const Vector3 &direction,
                                                   const std::optional<Vertex> &start, const std::optional<Vector3> &plane = std::nullopt) {
            static const Timer founding("planex brep cut point start"), stepping("planex brep cut point newton"), settling("planex brep cut point settled");
            std::optional<Region> phase(std::in_place, founding);
            Vertex uv = start ? *start : s.ToUV(guess);
            phase.emplace(stepping);
            const Vector3 across = plane ? *plane : Cross(s.Normal(uv), ImplicitOf(other, guess).gradient);
            double previous = std::numeric_limits<double>::infinity();
            for (int k = 0;; ++k) {
                const Vector3 x = s.ToXYZ(uv);
                const SurfacePartials p = s.Partials(uv);
                const Implicit f = ImplicitOf(other, x);
                const double a = Dot(f.gradient, p.u), b = Dot(f.gradient, p.v), c = Dot(across, p.u), d = Dot(across, p.v), det = a * d - b * c;
                if (!(det != 0.0) || k == 16)
                    return std::nullopt;
                const double r0 = f.value, r1 = Dot(x - guess, across);
                const Vertex step{(d * r0 - b * r1) / det, (a * r1 - c * r0) / det};
                uv = uv - step;
                const double length = Norm(p.u * step.x + p.v * step.y);
                if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x)) || length >= 0.5 * previous)
                    break;
                previous = length;
            }
            phase.emplace(settling);
            const Vector3 x = s.ToXYZ(uv);
            const SurfacePartials p = s.Partials(uv);
            const Implicit f = ImplicitOf(other, x);
            // the equation's rounding grows with the point's distance from the frame's origin it is taken about (a cone's
            // tip 1300 off: 6e-12 against 3.3e-12 for the nacelle's intake lip)
            if (!(std::abs(f.value) <= 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x) + EquationReach(other, x)) * Norm(f.gradient)))
                return std::nullopt;
            phase.reset();
            return SplineCutPointAt(s, other, uv, direction);
        }

        // a tangent vector d in the surface's (u, v), by the normal equations of its partials
        Vertex InUV(const SurfacePartials &p, const Vector3 &d) {
            const double e = Dot(p.u, p.u), f = Dot(p.u, p.v), g = Dot(p.v, p.v), det = e * g - f * f, a = Dot(p.u, d), b = Dot(p.v, d);
            return {(g * a - f * b) / det, (e * b - f * a) / det};
        }

        Vector3 Twice(const SurfacePartials &p, const Vertex &m, const Vertex &n) { return p.uu * (m.x * n.x) + p.uv * (m.x * n.y + m.y * n.x) + p.vv * (m.y * n.y); }

        // two B-spline surfaces, the point at (u, v) on each: t along N_a x N_b; on each surface k.n = S''(c', c').n (c' = t in
        // its (u, v)) and t.k = 0; x'''.n = 3 S''(c', c'').n + S'''(c', c', c').n (J c'' = k - S''(c', c')) and t.x''' = -k.k
        template <class A, class B>
        std::optional<CutPoint> SplinePairCutPointAt(const A &a, const B &b, const Vertex &uva, const Vertex &uvb, const Vector3 &direction,
                                                     const std::optional<Vector3> &inside = std::nullopt) {
            static const Timer timing("planex brep cut point derivatives");
            Region timed(timing);
            const SurfacePartials pa = PartialsInside(a, uva, inside), pb = PartialsInside(b, uvb, inside);
            const Vector3 na = Cross(pa.u, pa.v), nb = Cross(pb.u, pb.v), along = Cross(na, nb);
            if (!(Norm(along) > 0.0))
                return std::nullopt;
            const Vector3 t = Normalized(along) * (Dot(along, direction) < 0.0 ? -1.0 : 1.0), ua = Normalized(na), ub = Normalized(nb);
            const Vertex c1a = InUV(pa, t), c1b = InUV(pb, t);
            const Vector3 ba = Twice(pa, c1a, c1a), bb = Twice(pb, c1b, c1b);
            const std::optional<Vector3> k = Solved(ua, ub, t, Dot(ba, ua), Dot(bb, ub), 0.0);
            if (!k)
                return std::nullopt;
            const auto cubic = [](const SurfacePartials &p, const Vertex &c) {
                return p.uuu * (c.x * c.x * c.x) + p.uuv * (3.0 * c.x * c.x * c.y) + p.uvv * (3.0 * c.x * c.y * c.y) + p.vvv * (c.y * c.y * c.y);
            };
            const Vertex c2a = InUV(pa, *k - ba), c2b = InUV(pb, *k - bb);
            const std::optional<Vector3> third = Solved(ua, ub, t, Dot(Twice(pa, c1a, c2a) * 3.0 + cubic(pa, c1a), ua), Dot(Twice(pb, c1b, c2b) * 3.0 + cubic(pb, c1b), ub),
                                                        -Dot(*k, *k));
            if (!third)
                return std::nullopt;
            return CutPoint{a.ToXYZ(uva), t, *k, *third, Norm(along) / (Norm(na) * Norm(nb)), {uva, uvb}};
        }

        // Newton in both surfaces' (u, v) from the guess's feet (start where known) on S_a = S_b and the plane across the cut
        // through the guess, settled as `CutPointNear`'s
        template <class A, class B>
        std::optional<CutPoint> SplinePairCutPointNear(const A &a, const B &b, const Vector3 &guess, const Vector3 &direction,
                                                       const std::array<std::optional<Vertex>, 2> &start, const std::optional<Vector3> &plane = std::nullopt) {
            static const Timer founding("planex brep cut point start"), stepping("planex brep cut point newton"), settling("planex brep cut point settled");
            std::optional<Region> phase(std::in_place, founding);
            Vertex uva = start[0] ? *start[0] : a.ToUV(guess), uvb = start[1] ? *start[1] : b.ToUV(guess);
            phase.emplace(stepping);
            const Vector3 across = plane ? *plane : Cross(a.Normal(uva), b.Normal(uvb));
            double previous = std::numeric_limits<double>::infinity();
            for (int k = 0;; ++k) {
                const Vector3 xa = a.ToXYZ(uva), xb = b.ToXYZ(uvb);
                const SurfacePartials pa = a.Partials(uva), pb = b.Partials(uvb);
                const Vector3 r = xa - xb;
                std::array<std::array<double, 5>, 4> m{{{pa.u.x, pa.v.x, -pb.u.x, -pb.v.x, r.x},
                                                        {pa.u.y, pa.v.y, -pb.u.y, -pb.v.y, r.y},
                                                        {pa.u.z, pa.v.z, -pb.u.z, -pb.v.z, r.z},
                                                        {Dot(across, pa.u), Dot(across, pa.v), 0.0, 0.0, Dot(xa - guess, across)}}};
                for (size_t c = 0; c < 4; ++c) {
                    size_t pivot = c;
                    for (size_t row = c + 1; row < 4; ++row)
                        if (std::abs(m[row][c]) > std::abs(m[pivot][c]))
                            pivot = row;
                    if (!(std::abs(m[pivot][c]) > 0.0) || k == 16)
                        return std::nullopt;
                    std::swap(m[pivot], m[c]);
                    for (size_t row = 0; row < 4; ++row)
                        if (row != c) {
                            const double f = m[row][c] / m[c][c];
                            for (size_t j = c; j < 5; ++j)
                                m[row][j] -= f * m[c][j];
                        }
                }
                const double s0 = m[0][4] / m[0][0], s1 = m[1][4] / m[1][1], s2 = m[2][4] / m[2][2], s3 = m[3][4] / m[3][3];
                uva = uva - Vertex{s0, s1};
                uvb = uvb - Vertex{s2, s3};
                const double length = std::max(Norm(pa.u * s0 + pa.v * s1), Norm(pb.u * s2 + pb.v * s3));
                if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(xa)) || length >= 0.5 * previous)
                    break;
                previous = length;
            }
            phase.emplace(settling);
            const Vector3 x = a.ToXYZ(uva);
            if (!(Norm(x - b.ToXYZ(uvb)) <= 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x))))
                return std::nullopt;
            phase.reset();
            return SplinePairCutPointAt(a, b, uva, uvb, direction);
        }

        // a surface with no equation known by its points and partials: a B-spline surface, one moved along its normal, or
        // a thickened surface's side face
        using Parametric = std::variant<const BSplineMap *, const OffsetMap *, const NormalSweepMap *>;
        std::optional<Parametric> ParametricOf(const SurfaceMap &m) {
            if (const BSplineMap *s = std::get_if<BSplineMap>(&m))
                return s;
            if (const OffsetMap *s = std::get_if<OffsetMap>(&m))
                return s;
            if (const NormalSweepMap *s = std::get_if<NormalSweepMap>(&m))
                return s;
            return std::nullopt;
        }

        // a cut point computed with the B-spline surface b first: its (u, v)s back in a's and b's order
        std::optional<CutPoint> OnB(std::optional<CutPoint> c) {
            if (c)
                std::swap(c->uv[0], c->uv[1]);
            return c;
        }

    }

    // the curvature from the second derivative of each equation along the cut, which vanishes: grad.k = -t.H.t on both,
    // t.k = 0; the third derivative from the third: grad.x''' = -(F'''(t, t, t) + 3 t.H.k) on both, t.x''' = -k.k (t stays
    // a unit)
    std::optional<CutPoint> CutPointAt(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &x, const Vector3 &direction,
                                       const std::array<std::optional<Vertex>, 2> &at, const std::optional<Vector3> &inside) {
        static const Timer founding("planex brep cut point start");
        const auto footOf = [&](const auto &s, const std::optional<Vertex> &known) {
            if (known)
                return *known;
            Region timed(founding);
            return s.ToUV(x);
        };
        if (const std::optional<Parametric> s = ParametricOf(a), o = ParametricOf(b); s && o)
            return std::visit(
                [&](const auto *p, const auto *q) {
                    const Vertex uva = footOf(*p, at[0]), uvb = footOf(*q, at[1]);
                    return SplinePairCutPointAt(*p, *q, uva, uvb, direction, inside);
                },
                *s, *o);
        // an offset face against a face with an equation as a B-spline face is
        if (const OffsetMap *s = std::get_if<OffsetMap>(&a))
            return SplineCutPointAt(*s, b, footOf(*s, at[0]), direction, inside);
        if (const OffsetMap *s = std::get_if<OffsetMap>(&b))
            return OnB(SplineCutPointAt(*s, a, footOf(*s, at[1]), direction, inside));
        if (const NormalSweepMap *s = std::get_if<NormalSweepMap>(&a))
            return SplineCutPointAt(*s, b, footOf(*s, at[0]), direction, inside);
        if (const NormalSweepMap *s = std::get_if<NormalSweepMap>(&b))
            return OnB(SplineCutPointAt(*s, a, footOf(*s, at[1]), direction, inside));
        if (const BSplineMap *s = std::get_if<BSplineMap>(&a))
            return SplineCutPointAt(*s, b, footOf(*s, at[0]), direction, inside);
        if (const BSplineMap *s = std::get_if<BSplineMap>(&b))
            return OnB(SplineCutPointAt(*s, a, footOf(*s, at[1]), direction, inside));
        const Implicit fa = ImplicitOf(a, x), fb = ImplicitOf(b, x);
        const Vector3 along = Cross(fa.gradient, fb.gradient);
        const Vector3 t = Normalized(along) * (Dot(along, direction) < 0.0 ? -1.0 : 1.0);
        const std::optional<Vector3> curvature = Solved(fa.gradient, fb.gradient, t, -Dot(t, fa.hessian.Times(t)), -Dot(t, fb.hessian.Times(t)), 0.0);
        if (!curvature)
            return std::nullopt;
        const Vector3 &k = *curvature;
        const std::optional<Vector3> third = Solved(fa.gradient, fb.gradient, t, -(ThirdAlong(a, x, t) + 3.0 * Dot(t, fa.hessian.Times(k))),
                                                    -(ThirdAlong(b, x, t) + 3.0 * Dot(t, fb.hessian.Times(k))), -Dot(k, k));
        if (!third)
            return std::nullopt;
        return CutPoint{x, t, k, *third, Norm(along) / (Norm(fa.gradient) * Norm(fb.gradient))};
    }

    // at a fork grad b = l grad a: along the cut t.M.t = 0 with M = Hb - l Ha, t in the tangent plane, the roots of a 2x2
    // form (each in the form free of cancellation), two branches; the one nearer toward's side. Its curvature: the part
    // along the normal from a's second derivative, the part across t from the third, 3 t.M.k = -(Fb''' - l Fa''')(t, t, t)
    // (the gradients' terms cancel). The third derivative needs the fourth order: left not a number
    std::optional<CutPoint> ForkBranch(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &x, const Vector3 &toward) {
        // with a face known by its points only: both faces as heights over the common tangent plane, to third order from their partials. d the difference of the
        // heights: along the cut d2(t, t) = 0, and in third order d3(t, t, t) + 3 d2(t, k) = 0, k the curvature's part in the plane
        if (ParametricOf(a) || ParametricOf(b)) {
            const std::array<SurfacePartials, 2> s{Partials(a, ToUV(a, x)), Partials(b, ToUV(b, x))};
            const Vector3 n = Normalized(Cross(s[0].u, s[0].v)), e1 = Normalized(s[0].u), e2 = Cross(n, e1);
            // (u, v) steps that move by d in the plane
            const auto steps = [](const SurfacePartials &p, const Vector3 &d) {
                const double e = Dot(p.u, p.u), f = Dot(p.u, p.v), g = Dot(p.v, p.v), det = e * g - f * f, ru = Dot(p.u, d), rv = Dot(p.v, d);
                return Vertex{(g * ru - f * rv) / det, (e * rv - f * ru) / det};
            };
            const auto second = [](const SurfacePartials &p, const Vertex &c, const Vertex &d) { return p.uu * (c.x * d.x) + p.uv * (c.x * d.y + c.y * d.x) + p.vv * (c.y * d.y); };
            const auto bend = [&](size_t k, const Vector3 &c, const Vector3 &d) { return Dot(n, second(s[k], steps(s[k], c), steps(s[k], d))); };
            const auto third = [&](size_t k, const Vector3 &t) {
                const SurfacePartials &p = s[k];
                const Vertex c = steps(p, t);
                const Vector3 pull = second(p, c, c);
                const Vertex d = steps(p, (pull - n * Dot(n, pull)) * -1.0);
                return Dot(n, p.uuu * (c.x * c.x * c.x) + p.uuv * (3.0 * c.x * c.x * c.y) + p.uvv * (3.0 * c.x * c.y * c.y) + p.vvv * (c.y * c.y * c.y) + second(p, c, d) * 3.0);
            };
            const auto d2 = [&](const Vector3 &c, const Vector3 &d) { return bend(0, c, d) - bend(1, c, d); };
            const double p = d2(e1, e1), q = d2(e1, e2), r = d2(e2, e2), d = q * q - p * r;
            if (!(d > 0.0))
                return std::nullopt;
            const double w = -q - std::copysign(std::sqrt(d), q);
            const Vector3 first = Normalized(e1 * w + e2 * p), other = Normalized(e1 * r + e2 * w), chord = toward - x;
            const Vector3 &c = std::abs(Dot(first, chord)) >= std::abs(Dot(other, chord)) ? first : other;
            const Vector3 t = c * (Dot(c, chord) < 0.0 ? -1.0 : 1.0), across = Cross(n, t);
            const double turn = -(third(0, t) - third(1, t)) / (3.0 * d2(t, across)), none = std::numeric_limits<double>::quiet_NaN();
            return CutPoint{x, t, n * bend(0, t, t) + across * turn, {none, none, none}, 0.0};
        }
        const Implicit fa = ImplicitOf(a, x), fb = ImplicitOf(b, x);
        const double l = Dot(fb.gradient, fa.gradient) / Dot(fa.gradient, fa.gradient);
        const Matrix3 m = fb.hessian.Minus(fa.hessian.Scaled(l));
        const Vector3 n = Normalized(fa.gradient);
        const Vector3 e1 = Normalized(Cross(n, std::abs(n.x) < 0.5 ? Vector3{1.0, 0.0, 0.0} : Vector3{0.0, 1.0, 0.0})), e2 = Cross(n, e1);
        const double p = Dot(e1, m.Times(e1)), q = Dot(e1, m.Times(e2)), r = Dot(e2, m.Times(e2)), d = q * q - p * r;
        if (!(d > 0.0))
            return std::nullopt;
        const double w = -q - std::copysign(std::sqrt(d), q);
        const Vector3 first = Normalized(e1 * w + e2 * p), second = Normalized(e1 * r + e2 * w), chord = toward - x;
        const Vector3 &c = std::abs(Dot(first, chord)) >= std::abs(Dot(second, chord)) ? first : second;
        const Vector3 t = c * (Dot(c, chord) < 0.0 ? -1.0 : 1.0), across = Cross(n, t);
        const double normal = -Dot(t, fa.hessian.Times(t)) / Norm(fa.gradient);
        const double turn = -((ThirdAlong(b, x, t) - l * ThirdAlong(a, x, t)) / 3.0 + normal * Dot(t, m.Times(n))) / Dot(t, m.Times(across));
        const double none = std::numeric_limits<double>::quiet_NaN();
        return CutPoint{x, t, n * normal + across * turn, {none, none, none}, 0.0};
    }

    // a surface with no equation (B-spline, offset, side face) Newton in its own (u, v), the plane through origin across
    // normal (the rolling ball's centre in the guide's normal plane); none for two surfaces with equations
    std::optional<CutPoint> CutPointInPlane(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &origin, const Vector3 &normal, const Vector3 &direction,
                                            const std::array<std::optional<Vertex>, 2> &start) {
        if (const std::optional<Parametric> s = ParametricOf(a), o = ParametricOf(b); s && o)
            return std::visit([&](const auto *p, const auto *q) { return SplinePairCutPointNear(*p, *q, origin, direction, start, normal); }, *s, *o);
        if (const std::optional<Parametric> s = ParametricOf(a))
            return std::visit([&](const auto *p) { return SplineCutPointNear(*p, b, origin, direction, start[0], normal); }, *s);
        if (const std::optional<Parametric> o = ParametricOf(b))
            return OnB(std::visit([&](const auto *q) { return SplineCutPointNear(*q, a, origin, direction, start[1], normal); }, *o));
        return std::nullopt;
    }

    bool IsParametric(const SurfaceMap &map) { return ParametricOf(map).has_value(); }

    // Newton steps on both surfaces' distances (`EquationToSettle`) within the plane across the cut at the guess. Settled where a step is down
    // to rounding of the point's size, or stops shrinking (where the surfaces nearly touch their normals nearly agree, and
    // the steps stall at the equations' rounding magnified, about 1e-14: cone x torus seed 0), then kept only within a
    // thousandfold rounding of the point's size of both surfaces
    std::optional<CutPoint> CutPointNear(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &guess, const Vector3 &direction,
                                         const std::array<std::optional<Vertex>, 2> &start) {
        if (const std::optional<Parametric> s = ParametricOf(a), o = ParametricOf(b); s && o)
            return std::visit([&](const auto *p, const auto *q) { return SplinePairCutPointNear(*p, *q, guess, direction, start); }, *s, *o);
        if (const OffsetMap *s = std::get_if<OffsetMap>(&a))
            return SplineCutPointNear(*s, b, guess, direction, start[0]);
        if (const OffsetMap *s = std::get_if<OffsetMap>(&b))
            return OnB(SplineCutPointNear(*s, a, guess, direction, start[1]));
        if (const NormalSweepMap *s = std::get_if<NormalSweepMap>(&a))
            return SplineCutPointNear(*s, b, guess, direction, start[0]);
        if (const NormalSweepMap *s = std::get_if<NormalSweepMap>(&b))
            return OnB(SplineCutPointNear(*s, a, guess, direction, start[1]));
        if (const BSplineMap *s = std::get_if<BSplineMap>(&a))
            return SplineCutPointNear(*s, b, guess, direction, start[0]);
        if (const BSplineMap *s = std::get_if<BSplineMap>(&b))
            return OnB(SplineCutPointNear(*s, a, guess, direction, start[1]));
        static const Timer stepping("planex brep cut point newton");
        std::optional<Region> phase(std::in_place, stepping);
        const Vector3 across = Cross(EquationToSettle(a, guess).gradient, EquationToSettle(b, guess).gradient);
        Vector3 x = guess;
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0;; ++k) {
            const Implicit fa = EquationToSettle(a, x), fb = EquationToSettle(b, x);
            const std::optional<Vector3> step = Solved(fa.gradient, fb.gradient, across, fa.value, fb.value, 0.0);
            if (!step || k == 16)
                return std::nullopt;
            x = x - *step;
            const double length = Norm(*step);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x)) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        const Implicit fa = EquationToSettle(a, x), fb = EquationToSettle(b, x);
        const double limit = 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x));
        if (!(std::abs(fa.value) <= limit * Norm(fa.gradient) && std::abs(fb.value) <= limit * Norm(fb.gradient)))
            return std::nullopt;
        phase.reset();
        return CutPointAt(a, b, x, direction);
    }

    // settled and kept as CutPointNear's point; a surface known by its points only by its foot and normal there (`EquationNear`)
    std::optional<Vector3> MeetingPointNear(const SurfaceMap &a, const SurfaceMap &b, const SurfaceMap &c, const Vector3 &guess) {
        Vector3 x = guess;
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0;; ++k) {
            const Implicit fa = EquationToSettle(a, x), fb = EquationToSettle(b, x), fc = EquationToSettle(c, x);
            const std::optional<Vector3> step = Solved(fa.gradient, fb.gradient, fc.gradient, fa.value, fb.value, fc.value);
            if (!step || k == 16)
                return std::nullopt;
            x = x - *step;
            const double length = Norm(*step);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x)) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        const double limit = 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x));
        for (const SurfaceMap *m : {&a, &b, &c})
            if (const Implicit f = EquationToSettle(*m, x); !(std::abs(f.value) <= limit * Norm(f.gradient)))
                return std::nullopt;
        return x;
    }

    // lambda = |c1|, lambda' = c1.c2 / lambda, lambda'' = (c2.c2 + c1.c3 - lambda'^2) / lambda: each derivative along the arc
    // length the one before differentiated over lambda
    std::array<Vertex, 3> AlongArcLength(const Vertex &c1, const Vertex &c2, const Vertex &c3) {
        const double l = Norm(c1), l1 = Dot(c1, c2) / l, l2 = (Dot(c2, c2) + Dot(c1, c3) - l1 * l1) / l;
        const double l3 = l * l * l;
        return {c1 * (1.0 / l), c2 * (1.0 / (l * l)) - c1 * (l1 / l3),
                c3 * (1.0 / l3) - c2 * (3.0 * l1 / (l3 * l)) - c1 * (l2 / (l3 * l)) + c1 * (3.0 * l1 * l1 / (l3 * l * l))};
    }

    // the map's partials give J c' = t, J c'' = k - H(c', c') and J c''' = x''' - 3 H(c', c'') - X'''(c', c', c') along the
    // 3D arc length (consistent: the normal parts are the surface's own), solved by the normal equations, then taken to
    // the picture's arc length. Where the (u, v) is singular (a pole read back within rounding, 1e-12 of the partials'
    // size; a cone's tip) the derivatives are not finite: the fit leaves them free there. A sphere's pole is its line
    // v = +-pi R / 2, every u the point: its u the one the cut takes leaving it, either way along the tangent, the one next
    // to near
    PicturePoint PictureOf(const SurfaceMap &map, const CutPoint &p, const Vertex &near, bool isNearSide) {
        return PictureAt(map, p, NearestCopy(map, p.x, near), near, isNearSide);
    }

    PicturePoint PictureAt(const SurfaceMap &map, const CutPoint &p, Vertex uv, const Vertex &near, bool isNearSide) {
        const BSplineMap *spline = std::get_if<BSplineMap>(&map);
        const SurfacePartials s = spline && isNearSide ? spline->PartialsOnSide(uv, near) : Partials(map, uv);
        const double e = Dot(s.u, s.u), f = Dot(s.u, s.v), g = Dot(s.v, s.v), det = e * g - f * f;
        // near a pole a step along the row is worth less and less in space: a point's rounding in (u, v) larger by that much
        const OffsetMap *moved = std::get_if<OffsetMap>(&map);
        const double reach = (spline && spline->HasPoleRow()) || (moved && moved->base.HasPoleRow()) ? std::max(1.0, std::sqrt((e + g) / std::max(det, std::numeric_limits<double>::min()))) : 1.0;
        const double noise = std::numeric_limits<double>::epsilon() * (1.0 + Norm(p.x)) / p.crossing * reach;
        if (!(det > 1e-24 * g * g)) {
            if (std::holds_alternative<SphereMap>(map) || std::holds_alternative<TorusMap>(map)) {
                const double ahead = NearestCopy(map, p.x + p.tangent, near).x, behind = NearestCopy(map, p.x - p.tangent, near).x;
                uv.x = std::abs(ahead - near.x) <= std::abs(behind - near.x) ? ahead : behind;
            }
            const double none = std::numeric_limits<double>::quiet_NaN();
            return {uv, {none, none}, {none, none}, {none, none}, noise};
        }
        const auto solved = [&](const Vector3 &r) {
            const double ru = Dot(s.u, r), rv = Dot(s.v, r);
            return Vertex{(g * ru - f * rv) / det, (e * rv - f * ru) / det};
        };
        const auto twice = [&](const Vertex &a, const Vertex &b) { return s.uu * (a.x * b.x) + s.uv * (a.x * b.y + a.y * b.x) + s.vv * (a.y * b.y); };
        const Vertex c1 = solved(p.tangent);
        const Vertex c2 = solved(p.curvature - twice(c1, c1));
        const Vector3 thrice = s.uuu * (c1.x * c1.x * c1.x) + s.uuv * (3.0 * c1.x * c1.x * c1.y) + s.uvv * (3.0 * c1.x * c1.y * c1.y) + s.vvv * (c1.y * c1.y * c1.y);
        const Vertex c3 = solved(p.third - twice(c1, c2) * 3.0 - thrice);
        const std::array<Vertex, 3> d = AlongArcLength(c1, c2, c3);
        return {uv, d[0], d[1], d[2], noise};
    }

}
