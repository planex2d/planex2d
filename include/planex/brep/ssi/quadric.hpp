// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>

#include "planex/brep/conemap.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    // m[i][j]: row i
    struct Matrix3 {
        std::array<std::array<double, 3>, 3> m{};

        static Matrix3 Identity() { return {{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}}}; }
        static Matrix3 Outer(const Vector3 &a) { return {{{{a.x * a.x, a.x * a.y, a.x * a.z}, {a.y * a.x, a.y * a.y, a.y * a.z}, {a.z * a.x, a.z * a.y, a.z * a.z}}}}; }
        Vector3 Times(const Vector3 &v) const {
            return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z, m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z, m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
        }
        Matrix3 Minus(const Matrix3 &o) const {
            Matrix3 out;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    out.m[i][j] = m[i][j] - o.m[i][j];
            return out;
        }
        Matrix3 Scaled(double s) const {
            Matrix3 out;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    out.m[i][j] = m[i][j] * s;
            return out;
        }
    };

    // a v^2 + b v + c
    struct Quadratic {
        double a = 0.0;
        double b = 0.0;
        double c = 0.0;
        // the coefficients' errors from the rounding of their own terms, and the discriminant's from theirs
        double errA = 0.0, errB = 0.0, errC = 0.0;
        double rounding = 0.0;
        // b * b - 4 a c from the base point where its rounding is least: the line's own, or the one where its slope is 0
        // (from a base point far along the line b * b and 4 a c are large and cancel)
        double discriminant = 0.0;

        double At(double v) const { return (a * v + b) * v + c; }
        double AtRounding(double v) const {
            return errA * v * v + errB * std::abs(v) + errC + 4.0 * std::numeric_limits<double>::epsilon() * (std::abs(a) * v * v + std::abs(b * v) + std::abs(c));
        }
        double Discriminant() const { return discriminant; }
        // the pair without cancellation; a near 0 leaves one root finite. A negative discriminant counts as 0
        std::array<double, 2> Roots() const {
            const double q = -0.5 * (b + std::copysign(std::sqrt(std::max(Discriminant(), 0.0)), b));
            return {q / a, c / q};
        }
    };

    // y.q.y + 2 b.y + k - r * r for y = x - c, x about a chosen origin (c a cone's apex: `ConeAboutApex`, else 0); the radius
    // kept apart from k, so that the difference of two nearly equal surfaces subtracts no two large numbers
    struct Quadric {
        Matrix3 q;
        Vector3 b;
        double k = 0.0;
        double r = 0.0;
        // the largest coefficients it was computed from (a difference keeps the larger of the two): the scale of its rounding
        double qSize = 0.0, bSize = 0.0, kSize = 0.0;
        Vector3 c;
        // a cone written about its tip c: its axis and the tangent of its half angle; 0 for any other form (a difference, one about another point)
        Vector3 axis;
        double slope = 0.0;

        double Value(const Vector3 &x) const {
            const Vector3 y = x - c;
            return Dot(y, q.Times(y)) + 2.0 * Dot(b, y) + k - r * r;
        }
        Vector3 Gradient(const Vector3 &x) const { return (q.Times(x - c) + b) * 2.0; }
        Quadric About(const Vector3 &to) const;
        Quadric Minus(const Quadric &o) const {
            const Quadric s = o.About(c);
            return {q.Minus(s.q), b - s.b, (k - s.k) - (r - s.r) * (r + s.r), 0.0, std::max(qSize, s.qSize), std::max(bSize, s.bSize), std::max(kSize, s.kSize), c};
        }
        Quadratic Along(const Vector3 &p, const Vector3 &d) const;
        bool IsPlane() const {
            for (const std::array<double, 3> &row : q.m)
                for (double x : row)
                    if (x != 0.0)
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

    // a torus has none
    std::optional<Quadric> QuadricOf(const SurfaceMap &map, const Vector3 &origin);
    Quadric ConeAboutApex(const ConeMap &c, const Vector3 &origin);
    // n.x + w about the quadrics' origin
    Quadric PlaneQuadric(const Vector3 &n, double w);

}
