// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>

#include <BRepAdaptor_Surface.hxx>
#include <gp_Cone.hxx>
#include <gp_Mat.hxx>
#include <gp_XYZ.hxx>

namespace planex2d {

    // a v^2 + b v + c
    struct Quadratic {
        double a = 0.0;
        double b = 0.0;
        double c = 0.0;
        // the coefficients' errors from the rounding of their own terms, and the discriminant's from theirs
        double errA = 0.0, errB = 0.0, errC = 0.0;
        double rounding = 0.0;

        double At(double v) const { return (a * v + b) * v + c; }
        double AtRounding(double v) const {
            return errA * v * v + errB * std::abs(v) + errC + 4.0 * std::numeric_limits<double>::epsilon() * (std::abs(a) * v * v + std::abs(b * v) + std::abs(c));
        }
        double Discriminant() const { return b * b - 4.0 * a * c; }
        // the roots lie sqrt(|discriminant|) / |a| apart (or off the real line): below this within tol of each other, or not
        // told apart through rounding (two cylinders' crossing ellipses meet where b and c cancel to rounding)
        double Within(double tol) const { return std::max(tol * tol * a * a, rounding); }
        // the pair without cancellation; a near 0 leaves one root finite. A negative discriminant counts as 0
        std::array<double, 2> Roots() const {
            const double q = -0.5 * (b + std::copysign(std::sqrt(std::max(Discriminant(), 0.0)), b));
            return {q / a, c / q};
        }
    };

    // y.q.y + 2 b.y + k - r * r for y = x - c, x about a chosen origin (c a cone's apex: `ConeAboutApex`, else 0); the
    // radius kept apart from k, so that the difference of two nearly equal surfaces subtracts no two large numbers
    struct Quadric {
        gp_Mat q;
        gp_XYZ b;
        double k = 0.0;
        double r = 0.0;
        // the largest coefficients it was computed from (a difference keeps the larger of the two): the scale of its rounding
        double qSize = 0.0, bSize = 0.0, kSize = 0.0;
        gp_XYZ c;

        double Value(const gp_XYZ &x) const {
            const gp_XYZ y = x - c;
            return y.Dot(y.Multiplied(q)) + 2.0 * b.Dot(y) + k - r * r;
        }
        gp_XYZ Gradient(const gp_XYZ &x) const { return ((x - c).Multiplied(q) + b) * 2.0; }
        Quadric About(const gp_XYZ &to) const;
        Quadric Minus(const Quadric &o) const {
            const Quadric s = o.About(c);
            return {q - s.q, b - s.b, (k - s.k) - (r - s.r) * (r + s.r), 0.0, std::max(qSize, s.qSize), std::max(bSize, s.bSize), std::max(kSize, s.kSize), c};
        }
        Quadratic Along(const gp_XYZ &p, const gp_XYZ &d) const;
        bool IsPlane() const {
            for (int i = 1; i <= 3; ++i)
                for (int j = 1; j <= 3; ++j)
                    if (q.Value(i, j) != 0.0)
                        return false;
            return true;
        }
        // the form in (x / scale, 1): its entries of one order, each to 32 units of their rounding, four of them in a row
        double FormScale() const { return std::max(1.0, std::sqrt(kSize)); }
        double FormRounding() const {
            const double scale = FormScale();
            return 128.0 * std::numeric_limits<double>::epsilon() * std::max({qSize, bSize / scale, kSize / (scale * scale)});
        }
        std::optional<std::array<Quadric, 2>> CrossingPlanes() const;
    };

    std::optional<Quadric> QuadricOf(const BRepAdaptor_Surface &s, const gp_XYZ &origin);
    Quadric ConeAboutApex(const gp_Cone &c, const gp_XYZ &origin);
    // n.x + w about the quadrics' origin
    Quadric PlaneQuadric(const gp_XYZ &n, double w);

}
