// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/edge3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/face3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/faceintegral.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/config.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    namespace {

        // the rounding in g's values about t, seen: over places 64 roundings of t apart a smooth g is a straight line, what the fourth difference leaves is rounding
        template <class G>
        double RoundingAt(const G &g, double t) {
            constexpr double step = 64.0 * std::numeric_limits<double>::epsilon();
            return 0.125 * std::abs(g(t - 2.0 * step) - 4.0 * g(t - step) + 6.0 * g(t) - 4.0 * g(t + step) + g(t + 2.0 * step));
        }

        // each piece halved until the rules agree to KronrodRule::relative of size (a bound of |g|) per unit of t, or to a hundredth of that of the whole (about a cusp or a
        // slender ellipse's end, where |x'| is a kink down to the slenderness and halving takes only half of what is left per unit), or until what they differ by is the values'
        // rounding (on a slender cone that of places measured from a far tip; a fitted picture's slope over a short span)
        template <class G>
        double Integral(const G &g, double a, double b, double size, int depth = 0) {
            const double c = 0.5 * (a + b), h = 0.5 * (b - a);
            double k = 0.0, gs = 0.0;
            for (size_t i = 0; i < KronrodRule::node.size(); ++i) {
                const double x = g(c - h * KronrodRule::node[i]) + (i == 0 ? 0.0 : g(c + h * KronrodRule::node[i]));
                k += KronrodRule::kronrod[i] * x;
                if (i % 2 == 0)
                    gs += KronrodRule::gauss[i / 2] * x;
            }
            const double off = 0.5 * std::abs(k - gs), target = KronrodRule::relative * size;
            if (!(off > target) || !(off * (b - a) > 0.01 * target) || depth >= KronrodRule::maxDepth)
                return h * k;
            const double at = h * KronrodRule::node[4];
            // eight times the largest of three: a chance small one does not send it on
            if (!(off > 8.0 * std::max({RoundingAt(g, c), RoundingAt(g, c - at), RoundingAt(g, c + at)})))
                return h * k;
            return Integral(g, a, c, size, depth + 1) + Integral(g, c, b, size, depth + 1);
        }

    }

    Edge3d &Edge3d::Translate(const Vector3 &v) {
        std::visit([&](auto &c) {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>) {
                for (Vector3 &p : c.curve.poles)
                    p = p + v;
            } else
                planex2d::Translate(c.map, v);
        }, curve);
        return *this;
    }

    Edge3d &Edge3d::Move(const RigidMotion &g) {
        std::visit([&](auto &x) {
            if constexpr (std::is_same_v<std::decay_t<decltype(x)>, FreeSpline3d>) {
                for (Vector3 &p : x.curve.poles)
                    p = g.Point(p);
            } else
                planex2d::Move(x.map, g);
        }, curve);
        return *this;
    }

    // a line's two ends come from independent reads: its u or v fixed within their rounding
    std::optional<Vector3> Edge3d::Center() const {
        return std::visit([](const auto &c) -> std::optional<Vector3> {
            using C = std::decay_t<decltype(c)>;
            if constexpr (std::is_same_v<C, Arc3d> || std::is_same_v<C, Circle3d>) {
                if (const PlaneMap *m = std::get_if<PlaneMap>(&c.map))
                    return m->ToXYZ(c.curve.Center());
                if (const ConeMap *m = std::get_if<ConeMap>(&c.map); m && c.curve.Center() == Vertex{0.0, 0.0})
                    return m->frame.Origin() + m->frame.Normal() * (c.curve.Radius() * std::cos(m->halfAngle));
            } else if constexpr (std::is_same_v<C, Line3d>) {
                const Vertex a = c.curve.Start(), b = c.curve.End();
                const double tol = Tol(Norm(a) + Norm(b)), u = 0.5 * (a.x + b.x), v = 0.5 * (a.y + b.y);
                const bool isAlongU = std::abs(b.y - a.y) <= tol, isAlongV = std::abs(b.x - a.x) <= tol;
                if (const CylinderMap *m = std::get_if<CylinderMap>(&c.map); m && isAlongU)
                    return m->frame.Origin() + m->frame.Normal() * v;
                if (const SphereMap *m = std::get_if<SphereMap>(&c.map)) {
                    if (isAlongU)
                        return m->frame.Origin() + m->frame.Normal() * (m->radius * std::sin(v / m->radius));
                    if (isAlongV)
                        return m->frame.Origin();
                }
                if (const TorusMap *m = std::get_if<TorusMap>(&c.map)) {
                    if (isAlongU)
                        return m->frame.Origin() + m->frame.Normal() * (m->minorRadius * std::sin(v / m->minorRadius));
                    if (isAlongV)
                        return m->frame.Origin() + m->frame.InPlaneDirection(u / (m->majorRadius + m->minorRadius)) * m->majorRadius;
                }
            }
            return std::nullopt;
        }, curve);
    }

    // as Center reads a line's ends; on a cone's sector a line through the tip
    bool Edge3d::IsLine() const {
        const Line3d *c = std::get_if<Line3d>(&curve);
        if (!c)
            return false;
        const Vertex a = c->curve.Start(), b = c->curve.End();
        const double tol = Tol(Norm(a) + Norm(b));
        if (std::holds_alternative<PlaneMap>(c->map))
            return true;
        if (std::holds_alternative<CylinderMap>(c->map))
            return std::abs(b.x - a.x) <= tol;
        if (std::holds_alternative<ConeMap>(c->map))
            return std::abs(Cross(a, b)) <= tol * std::max(Norm(a), Norm(b));
        return false;
    }

    // the edges Center knows; their courses turn evenly with the fraction
    std::optional<Round3d> Edge3d::Round() const {
        const std::optional<Vector3> c = Center();
        if (!c)
            return std::nullopt;
        const Vector3 a = PointAtFraction(0.0) - *c, q = PointAtFraction(0.25) - *c;
        return Round3d{*c, Normalized(a), Normalized(Cross(a, q)), Norm(a), start == end ? 2.0 * std::numbers::pi : 4.0 * AngleBetween(a, q)};
    }

    Curve<double, Vertex> RationalArc(const Vertex &from, const Vertex &to, const Vertex &center, double radius, bool isCcw, double sweep) {
        const Vertex a = from - center;
        const double turn = isCcw ? Cross(a, to - from) : -Cross(a, to - from), along = Dot(a, to - center);
        const size_t arcs = from == to ? 4 : turn >= 0.0 ? (along >= 0.0 ? 1 : 2) : (along <= 0.0 ? 3 : 4);
        const double step = (isCcw ? sweep : -sweep) / (double)arcs, at = std::atan2(from.y - center.y, from.x - center.x), middle = std::cos(0.5 * step);
        Curve<double, Vertex> c;
        c.degree = 2;
        c.knots = {0.0, 0.0, 0.0};
        for (size_t i = 0; i < 2 * arcs + 1; ++i) {
            const double angle = at + 0.5 * (double)i * step, length = i % 2 == 1 ? radius / middle : radius;
            c.poles.push_back(i == 0 ? from : i == 2 * arcs ? to : center + Vertex{std::cos(angle), std::sin(angle)} * length);
            c.weights.push_back(i % 2 == 1 ? middle : 1.0);
        }
        for (size_t a = 1; a < arcs; ++a)
            c.knots.insert(c.knots.end(), 2, (double)a);
        c.knots.insert(c.knots.end(), 3, (double)arcs);
        return c;
    }

    std::optional<Curve<double, Vector3>> Edge3d::Nurbs(const Vector3 &from, const Vector3 &to) const {
        if (const FreeSpline3d *x = std::get_if<FreeSpline3d>(&curve)) {
            Curve<double, Vector3> c = x->curve;
            c.poles.front() = from;
            c.poles.back() = to;
            return c;
        }
        Curve<double, Vector3> c;
        if (IsLine()) {
            c.degree = 1;
            c.knots = {0.0, 0.0, 1.0, 1.0};
            c.poles = {from, to};
            return c;
        }
        const std::optional<Round3d> r = Round();
        if (!r)
            return std::nullopt;
        const AxisSystem frame(r->center, r->axis, r->u);
        const Vertex first{r->radius, 0.0}, last{r->radius * std::cos(r->sweep), r->radius * std::sin(r->sweep)};
        const Curve<double, Vertex> flat = RationalArc(first, start == end ? first : last, {0.0, 0.0}, r->radius, true, r->sweep);
        c.degree = flat.degree;
        c.knots = flat.knots;
        c.weights = flat.weights;
        for (const Vertex &q : flat.poles)
            c.poles.push_back(frame.ToXYZ(q));
        c.poles.front() = from;
        c.poles.back() = to;
        return c;
    }

    const char *Edge3d::Kind() const {
        if (IsLine())
            return "line";
        if (Round())
            return start == end ? "circle" : "arc";
        return "bspline";
    }

    Vector3 Edge3d::PointAtFraction(double t) const {
        return std::visit([&](const auto &c) -> Vector3 {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
            else
                return c.PointAtFraction(t);
        }, curve);
    }

    Vector3 Edge3d::TangentAtFraction(double t) const {
        return std::visit([&](const auto &c) -> Vector3 {
            using C = std::decay_t<decltype(c)>;
            if constexpr (std::is_same_v<C, FreeSpline3d>) {
                const double span = c.curve.Last() - c.curve.First();
                return c.curve.Derivative(c.curve.First() + t * span) * span;
            } else {
                Vertex uv, d;
                if constexpr (std::is_same_v<C, Spline3d>) {
                    const Curve<double, Vertex> s = c.curve.Segment();
                    const double span = s.Last() - s.First();
                    uv = s.At(s.First() + t * span);
                    d = s.Derivative(s.First() + t * span) * span;
                } else {
                    uv = c.curve.PointAtFraction(t);
                    d = c.curve.TangentAtFraction(t) * c.curve.Length();
                }
                const SurfacePartials p = Partials(c.map, uv);
                return p.u * d.x + p.v * d.y;
            }
        }, curve);
    }

    namespace {

        // the fractions where a spline's pieces meet
        std::vector<double> SpansOf(const Curve3d &curve) {
            std::vector<double> at{0.0};
            const auto add = [&](const auto &s) {
                for (double k : s.knots)
                    if (const double t = (k - s.First()) / (s.Last() - s.First()); t > at.back() && t < 1.0)
                        at.push_back(t);
            };
            if (const FreeSpline3d *f = std::get_if<FreeSpline3d>(&curve))
                add(f->curve);
            else if (const Spline3d *s = std::get_if<Spline3d>(&curve))
                add(s->curve.Segment());
            at.push_back(1.0);
            return at;
        }

        // g(p, speed) over [0, to] of the course, size a bound of |g|
        template <class G>
        double AlongCourse(const Edge3d &e, const G &g, double size, double to = 1.0) {
            double out = 0.0;
            const std::vector<double> at = SpansOf(e.curve);
            for (size_t k = 0; k + 1 < at.size() && at[k] < to; ++k)
                out += Integral([&](double t) { return g(e.PointAtFraction(t), Norm(e.TangentAtFraction(t))); }, at[k], std::min(at[k + 1], to), size);
            return out;
        }

        // the largest speed and distance from the start at 33 points, the bounds a quadrature's sizes come from
        std::pair<double, double> CourseBounds(const Edge3d &e) {
            const Vector3 o = e.PointAtFraction(0.0);
            double speed = 0.0, reach = 0.0;
            for (int k = 0; k <= 32; ++k) {
                speed = std::max(speed, Norm(e.TangentAtFraction(k / 32.0)));
                reach = std::max(reach, Norm(e.PointAtFraction(k / 32.0) - o));
            }
            return {speed, reach};
        }

    }

    double Edge3d::Length() const {
        if (IsLine())
            return Norm(PointAtFraction(1.0) - PointAtFraction(0.0));
        if (const std::optional<Round3d> r = Round())
            return r->radius * r->sweep;
        return AlongCourse(*this, [](const Vector3 &, double speed) { return speed; }, CourseBounds(*this).first);
    }

    // a free course's by halving the fraction until it stays put
    Vector3 Edge3d::Midpoint() const {
        if (IsLine())
            return (PointAtFraction(0.0) + PointAtFraction(1.0)) * 0.5;
        if (const std::optional<Round3d> r = Round()) {
            const double a = 0.5 * r->sweep;
            return r->center + (r->u * std::cos(a) + Cross(r->axis, r->u) * std::sin(a)) * r->radius;
        }
        return PointAtFraction(FractionAtLength(0.5));
    }

    // a free course's by halving the fraction until it stays put
    double Edge3d::FractionAtLength(double share) const {
        if (IsLine() || Round())
            return share;
        const double speed = CourseBounds(*this).first;
        const auto lengthOf = [&](double a, double b) { return Integral([&](double t) { return Norm(TangentAtFraction(t)); }, a, b, speed); };
        const std::vector<double> at = SpansOf(curve);
        std::vector<double> before{0.0};
        for (size_t k = 0; k + 1 < at.size(); ++k)
            before.push_back(before.back() + lengthOf(at[k], at[k + 1]));
        const double wanted = share * before.back();
        size_t span = 0;
        while (span + 2 < at.size() && before[span + 1] < wanted)
            ++span;
        double lo = at[span], hi = at[span + 1], upTo = before[span];
        for (double mid = 0.5 * (lo + hi); mid > lo && mid < hi; mid = 0.5 * (lo + hi))
            if (const double more = lengthOf(lo, mid); upTo + more < wanted) {
                upTo += more;
                lo = mid;
            } else
                hi = mid;
        return 0.5 * (lo + hi);
    }

    // a round's by the angle, where past its sweep the nearer end; any other picture's by its foot
    double Edge3d::NearestFraction(const Vector3 &p) const {
        if (IsLine()) {
            const Vector3 a = PointAtFraction(0.0), d = PointAtFraction(1.0) - a;
            return std::clamp(Dot(p - a, d) / Dot(d, d), 0.0, 1.0);
        }
        if (const std::optional<Round3d> r = Round()) {
            const Vector3 q = p - r->center;
            const double turn = std::fmod(std::atan2(Dot(q, Cross(r->axis, r->u)), Dot(q, r->u)) + 2.0 * std::numbers::pi, 2.0 * std::numbers::pi);
            if (turn <= r->sweep)
                return turn / r->sweep;
            return turn - r->sweep < 2.0 * std::numbers::pi - turn ? 1.0 : 0.0;
        }
        return std::visit([&](const auto &s) {
            if constexpr (std::is_same_v<std::decay_t<decltype(s)>, FreeSpline3d>)
                return (s.NearestParameter(p) - s.curve.First()) / (s.curve.Last() - s.curve.First());
            else
                return CourseFoot(s.map, Edge(s.curve), p);
        }, curve);
    }

    // OCC's curvature below its confusion counts as none
    Vector3 Edge3d::CurvatureAlong(double share) const {
        const double t = FractionAtLength(share);
        Vector3 k{};
        if (const std::optional<Round3d> r = Round())
            k = (r->center - PointAtFraction(t)) * (1.0 / (r->radius * r->radius));
        else if (!IsLine()) {
            const FreeSpline3d &s = std::get<FreeSpline3d>(curve);
            const double u = s.curve.First() + t * (s.curve.Last() - s.curve.First());
            const Vector3 d1 = s.curve.Derivative(u), d2 = s.curve.At(u, 2), along = Normalized(d1);
            k = (d2 - along * Dot(d2, along)) * (1.0 / Dot(d1, d1));
        }
        return Norm(k) <= curveConfusion ? Vector3{} : k;
    }

    // a round's extremes where each axis is its course's tangent
    BBox3 Edge3d::TightBox() const {
        static const Timer timer("planex brep edge tight box");
        Region timed(timer);
        BBox3 box;
        box.Grow(PointAtFraction(0.0));
        box.Grow(PointAtFraction(1.0));
        if (IsLine())
            return box;
        if (const std::optional<Round3d> r = Round()) {
            const Vector3 w = Cross(r->axis, r->u);
            for (const Vector3 &e : {Vector3{1.0, 0.0, 0.0}, Vector3{0.0, 1.0, 0.0}, Vector3{0.0, 0.0, 1.0}})
                for (const double turn : {0.0, std::numbers::pi}) {
                    const double a = std::fmod(std::atan2(Dot(w, e), Dot(r->u, e)) + turn + 2.0 * std::numbers::pi, 2.0 * std::numbers::pi);
                    if (a <= r->sweep)
                        box.Grow(r->center + (r->u * std::cos(a) + w * std::sin(a)) * r->radius);
                }
            return box;
        }
        return std::visit([](const auto &c) -> BBox3 {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                return CourseBox(c);
            else
                return CourseBox(c.map, Edge{c.curve});
        }, curve);
    }

    // a round's from its turn's integrals; a free course's about its start by quadrature, then moved to its center
    Moments3d Edge3d::Moments() const {
        Moments3d m;
        const auto outer = [](const Vector3 &a, const Vector3 &b) {
            const double x[3] = {a.x, a.y, a.z}, y[3] = {b.x, b.y, b.z};
            std::array<std::array<double, 3>, 3> out{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    out[i][j] = x[i] * y[j];
            return out;
        };
        const auto add = [](std::array<std::array<double, 3>, 3> &to, const std::array<std::array<double, 3>, 3> &x, double f) {
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    to[i][j] += f * x[i][j];
        };
        if (IsLine()) {
            const Vector3 a = PointAtFraction(0.0), b = PointAtFraction(1.0);
            m.mass = Norm(b - a);
            m.center = (a + b) * 0.5;
            add(m.second, outer(b - a, b - a), m.mass / 12.0);
            return m;
        }
        if (const std::optional<Round3d> r = Round()) {
            const double q = r->sweep, rho = r->radius;
            const Vector3 w = Cross(r->axis, r->u);
            m.mass = rho * q;
            const Vector3 g = (r->u * std::sin(q) + w * (1.0 - std::cos(q))) * (rho / q);
            m.center = r->center + g;
            const double r3 = rho * rho * rho;
            add(m.second, outer(r->u, r->u), r3 * (0.5 * q + 0.25 * std::sin(2.0 * q)));
            add(m.second, outer(w, w), r3 * (0.5 * q - 0.25 * std::sin(2.0 * q)));
            add(m.second, outer(r->u, w), r3 * 0.5 * std::sin(q) * std::sin(q));
            add(m.second, outer(w, r->u), r3 * 0.5 * std::sin(q) * std::sin(q));
            add(m.second, outer(g, g), -m.mass);
            return m;
        }
        const Vector3 o = PointAtFraction(0.0);
        const auto [speed, reach] = CourseBounds(*this);
        m.mass = AlongCourse(*this, [](const Vector3 &, double s) { return s; }, speed);
        std::array<double, 3> first{};
        for (size_t i = 0; i < 3; ++i)
            first[i] = AlongCourse(*this, [&](const Vector3 &p, double s) {
                const Vector3 r = p - o;
                const double x[3] = {r.x, r.y, r.z};
                return x[i] * s;
            }, speed * reach);
        const Vector3 g = Vector3{first[0], first[1], first[2]} * (1.0 / m.mass);
        m.center = o + g;
        for (size_t i = 0; i < 3; ++i)
            for (size_t j = i; j < 3; ++j)
                m.second[i][j] = m.second[j][i] = AlongCourse(*this, [&](const Vector3 &p, double s) {
                    const Vector3 r = p - o;
                    const double x[3] = {r.x, r.y, r.z};
                    return x[i] * x[j] * s;
                }, speed * reach * reach);
        add(m.second, outer(g, g), -m.mass);
        return m;
    }

    // a course on a face's map mirrors with it (`Mirror(SurfaceMap &, ...)`), its picture in the map's line; its ends stay
    // its start and end
    Edge3d &Edge3d::Mirror(const AxisSystem &plane) {
        std::visit([&](auto &c) {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>) {
                for (Vector3 &p : c.curve.poles)
                    p = plane.Origin() + Mirrored(p - plane.Origin(), plane.Normal());
            } else {
                const std::array<Vertex, 2> line = planex2d::Mirror(c.map, plane);
                c.curve.Mirror(line[0], line[1]);
            }
        }, curve);
        return *this;
    }

    Edge3d &Edge3d::Scale(const Vector3 &p, double s) {
        std::visit([&](auto &c) {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>) {
                for (Vector3 &q : c.curve.poles)
                    q = p + (q - p) * s;
            } else {
                planex2d::Scale(c.map, p, s);
                c.curve.Scale(Vertex{0.0, 0.0}, s);
            }
        }, curve);
        return *this;
    }

}
