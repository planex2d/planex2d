// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/quadric.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <math_Jacobi.hxx>
#include <math_Matrix.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>

namespace planex2d {

    namespace {

        gp_Mat Outer(const gp_XYZ &a) { return gp_Mat(a * a.X(), a * a.Y(), a * a.Z()); }

        gp_Mat Identity() {
            gp_Mat m;
            m.SetIdentity();
            return m;
        }

        // |x - d|^2 - (1 + t^2) ((x - d).a)^2 - 2 r t (x - d).a - r^2: a cylinder of radius r for t = 0, else a cone of half-angle
        // atan(t) whose radius at d is r
        Quadric AboutAxis(const gp_XYZ &d, const gp_XYZ &a, double r, double t) {
            const gp_Mat m = Identity() - Outer(a) * (1.0 + t * t);
            const gp_XYZ md = d.Multiplied(m);
            return {m, (md + a * (r * t)).Reversed(), d.Dot(md) + 2.0 * r * t * a.Dot(d), r};
        }

        Quadric Sized(Quadric s) {
            for (int i = 1; i <= 3; ++i)
                for (int j = 1; j <= 3; ++j)
                    s.qSize = std::max(s.qSize, std::abs(s.q.Value(i, j)));
            s.bSize = s.b.Modulus();
            s.kSize = std::abs(s.k) + s.r * s.r;
            return s;
        }

    }

    // each coefficient's error bounded from its terms; the discriminant's error from theirs, to first order. A term is a
    // product of three numbers summed in two stages (six rounded operations), nine of them at up to three times the
    // largest, each with an entry of the quadric that is a difference of two surfaces' rounded entries: 36 half units of
    // the last place and as many again for the entries, 32 units as the bound. (With 4 the discriminant of two cylinders'
    // cuts where they cross, 0 but for rounding, came out beyond it on either side: fuzz seed 6)
    Quadratic Quadric::Along(const gp_XYZ &p, const gp_XYZ &d) const {
        const gp_XYZ dq = d.Multiplied(q), y = p - c;
        Quadratic out{d.Dot(dq), 2.0 * (y.Dot(dq) + b.Dot(d)), Value(p)};
        const double eps = 32.0 * std::numeric_limits<double>::epsilon(), lp = y.Modulus(), ld = d.Modulus();
        out.errA = eps * qSize * ld * ld;
        out.errB = 2.0 * eps * (qSize * lp * ld + bSize * ld);
        out.errC = eps * (qSize * lp * lp + 2.0 * bSize * lp + kSize);
        out.rounding = 2.0 * std::abs(out.b) * out.errB + 4.0 * (std::abs(out.a) * out.errC + std::abs(out.c) * out.errA) +
                       eps * (out.b * out.b + 4.0 * std::abs(out.a * out.c));
        return out;
    }

    // the same surface about another point: x - c = (x - to) + (to - c); its sizes grown by the shift's terms
    Quadric Quadric::About(const gp_XYZ &to) const {
        const gp_XYZ shift = to - c;
        if (shift.SquareModulus() == 0.0)
            return *this;
        const gp_XYZ qs = shift.Multiplied(q);
        const double l = shift.Modulus();
        return {q, b + qs, k + shift.Dot(qs) + 2.0 * b.Dot(shift), r, qSize, bSize + 3.0 * qSize * l, kSize + 3.0 * qSize * l * l + 2.0 * bSize * l, to};
    }

    Quadric PlaneQuadric(const gp_XYZ &n, double w) { return Sized(Quadric{gp_Mat(), n * 0.5, w, 0.0}); }

    // the form in (x / scale, 1), its entries of one order; rank 2 within its rounding (32 units per entry, four entries:
    // 128); the planes (n, w), n.x + w = 0, are sqrt(mu+) e+ -+ sqrt(-mu-) e-. Their normals' cross product is known to
    // twice the rounding: within it the planes are parallel, or one is the plane at infinity (a moved copy's difference is
    // one plane)
    std::optional<std::array<Quadric, 2>> Quadric::CrossingPlanes() const {
        const double scale = FormScale();
        math_Matrix m(1, 4, 1, 4);
        for (int i = 1; i <= 3; ++i) {
            for (int j = 1; j <= 3; ++j)
                m(i, j) = q.Value(i, j);
            m(i, 4) = m(4, i) = b.Coord(i) / scale;
        }
        m(4, 4) = (k - r * r) / (scale * scale);
        const math_Jacobi eigen(m);
        if (!eigen.IsDone())
            return std::nullopt;
        std::array<int, 4> order{1, 2, 3, 4};
        std::sort(order.begin(), order.end(), [&](int x, int y) { return std::abs(eigen.Value(x)) < std::abs(eigen.Value(y)); });
        const double rounding = FormRounding();
        const double lo = eigen.Value(order[2]), hi = eigen.Value(order[3]);
        if (std::abs(eigen.Value(order[1])) > rounding || std::abs(lo) <= rounding || (lo > 0.0) == (hi > 0.0))
            return std::nullopt;
        const int plus = lo > 0.0 ? order[2] : order[3], minus = lo > 0.0 ? order[3] : order[2];
        const double sp = std::sqrt(eigen.Value(plus)), sm = std::sqrt(-eigen.Value(minus));
        std::array<gp_XYZ, 2> normal;
        std::array<double, 2> w;
        for (int s = 0; s < 2; ++s) {
            for (int i = 1; i <= 3; ++i)
                normal[s].SetCoord(i, sp * eigen.Vectors()(i, plus) + (s == 0 ? -sm : sm) * eigen.Vectors()(i, minus));
            w[s] = sp * eigen.Vectors()(4, plus) + (s == 0 ? -sm : sm) * eigen.Vectors()(4, minus);
        }
        if (normal[0].Crossed(normal[1]).Modulus() <= 2.0 * rounding)
            return std::nullopt;
        // about c; written about the origin
        const gp_XYZ n0 = normal[0] / scale, n1 = normal[1] / scale;
        return std::array<Quadric, 2>{PlaneQuadric(n0, w[0] - n0.Dot(c)), PlaneQuadric(n1, w[1] - n1.Dot(c))};
    }

    // about its apex: no other terms, its rounding falls with the distance to the apex (about the origin it stayed the
    // scene's while its slope went to 0 near the apex, where no cut could be placed: fuzz seed 4038, a cone lying on a
    // plane). Against another kind only: two nearly equal cones keep their radii apart about the origin (`Minus`)
    Quadric ConeAboutApex(const gp_Cone &c, const gp_XYZ &origin) {
        Quadric out = Sized(AboutAxis(gp_XYZ(), c.Axis().Direction().XYZ(), 0.0, std::tan(c.SemiAngle())));
        out.c = c.Apex().XYZ() - origin;
        return out;
    }

    std::optional<Quadric> QuadricOf(const BRepAdaptor_Surface &s, const gp_XYZ &origin) {
        switch (s.GetType()) {
            case GeomAbs_Plane: {
                const gp_Pln p = s.Plane();
                const gp_XYZ n = p.Axis().Direction().XYZ();
                return Sized(Quadric{gp_Mat(), n * 0.5, -n.Dot(p.Location().XYZ() - origin), 0.0});
            }
            case GeomAbs_Sphere: {
                const gp_XYZ c = s.Sphere().Location().XYZ() - origin;
                return Sized(Quadric{Identity(), c.Reversed(), c.Dot(c), s.Sphere().Radius()});
            }
            case GeomAbs_Cylinder: {
                const gp_Cylinder c = s.Cylinder();
                return Sized(AboutAxis(c.Location().XYZ() - origin, c.Axis().Direction().XYZ(), c.Radius(), 0.0));
            }
            case GeomAbs_Cone: {
                const gp_Cone c = s.Cone();
                return Sized(AboutAxis(c.Location().XYZ() - origin, c.Axis().Direction().XYZ(), c.RefRadius(), std::tan(c.SemiAngle())));
            }
            default:
                return std::nullopt;
        }
    }

}
