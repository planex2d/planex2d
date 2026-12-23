// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/sweptmap.hpp"

#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace planex2d {

    namespace {

        // a basis curve's exact NURBS form: a line's from f to l; a circle's or an ellipse's whole turn by quarter arcs (The
        // NURBS Book A7.1, weights 1, cos 45, 1), the poles at the axes' ends and corners, its parameter the angle at the
        // knots (isTurned); a B-spline in its own parameter. Closed: periodic, or its ends one pole
        struct Basis {
            Curve<double, Vector3> curve;
            bool isTurned = false;
            bool isClosed = false;
        };

        Basis BasisOf(const ReadCurve &c, double f, double l, const char *surface) {
            Basis b;
            if (c.kind == ReadCurve::Kind::Line) {
                b.curve.degree = 1;
                b.curve.knots = {f, f, l, l};
                b.curve.poles = {c.frame.origin + c.frame.x * f, c.frame.origin + c.frame.x * l};
                return b;
            }
            if (c.kind == ReadCurve::Kind::Circle || c.kind == ReadCurve::Kind::Ellipse) {
                const Vector3 o = c.frame.origin, x = c.frame.x * c.radius, y = c.frame.y * (c.kind == ReadCurve::Kind::Circle ? c.radius : c.minorRadius);
                static constexpr double corners[9][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}, {1, 0}};
                const double quarter = 0.5 * std::numbers::pi;
                b.curve.degree = 2;
                b.curve.knots = {0.0, 0.0, 0.0, quarter, quarter, 2.0 * quarter, 2.0 * quarter, 3.0 * quarter, 3.0 * quarter, 4.0 * quarter,
                                 4.0 * quarter, 4.0 * quarter};
                for (size_t i = 0; i < 9; ++i) {
                    b.curve.poles.push_back(o + x * corners[i][0] + y * corners[i][1]);
                    b.curve.weights.push_back(i % 2 == 1 ? std::sqrt(0.5) : 1.0);
                }
                b.isTurned = b.isClosed = true;
                return b;
            }
            if (c.kind == ReadCurve::Kind::Parabola || c.kind == ReadCurve::Kind::Hyperbola)
                throw std::invalid_argument(std::string("a surface of ") + surface + " of a " + c.name + " is not read yet");
            if (c.kind != ReadCurve::Kind::BSpline)
                throw std::invalid_argument(std::string("a surface of ") + surface + " of a " + c.name + " has no exact B-spline form");
            b.curve = c.spline;
            b.isClosed = c.spline.closed || (c.spline.poles.front() == c.spline.poles.back() && (c.spline.weights.empty() || c.spline.weights.front() == c.spline.weights.back()));
            return b;
        }

    }

    double QuarterArcsAt(double angle) {
        const double quarter = 0.5 * std::numbers::pi, k = std::floor(angle / quarter), phi = angle - quarter * (k + 0.5);
        return quarter * (k + 0.5 + 0.5 * std::tan(0.5 * phi) / std::tan(0.125 * std::numbers::pi));
    }

    // An extrusion: U the basis curve, V the length along the direction from v0 to v1 (degree 1), its pole rows
    // the curve's poles moved by v0 and by v1. A revolution: U the whole turn about the axis by quarter arcs (as BasisOf's
    // circle), V the basis curve: row 0 the curve's poles, the last row row 0 again, the middle rows' poles pushed out by
    // 1 / cos 45 (unit (b)'s construction, rows by knowing)
    SweptMap SweptMapOf(const ReadSurface &swept, double u0, double u1, double v0, double v1) {
        SweptMap out;
        if (swept.kind == ReadSurface::Kind::Extrusion) {
            const Basis b = BasisOf(swept.curve, u0, u1, "extrusion");
            const Vector3 d = swept.frame.normal;
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < b.curve.poles.size(); ++i)
                for (const double v : {v0, v1}) {
                    poles.push_back(b.curve.poles[i] + d * v);
                    if (!b.curve.weights.empty())
                        weights.push_back(b.curve.weights[i]);
                }
            out.map = BSplineMap(b.curve.degree, 1, b.curve.knots, {v0, v0, v1, v1}, std::move(poles), std::move(weights), b.isClosed, false);
            out.isTurned = {b.isTurned, false};
            return out;
        }
        const Basis b = BasisOf(swept.curve, v0, v1, "revolution");
        const Vector3 o = swept.frame.origin, a = swept.frame.normal;
        static constexpr double corners[8][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}};
        const double quarter = 0.5 * std::numbers::pi;
        const size_t n = b.curve.poles.size();
        std::vector<Vector3> poles(9 * n);
        std::vector<double> weights(9 * n);
        for (size_t j = 0; j < n; ++j) {
            const Vector3 &p = b.curve.poles[j];
            const double z = Dot(p - o, a), w = b.curve.weights.empty() ? 1.0 : b.curve.weights[j];
            const Vector3 out0 = p - o - a * z, across = Cross(a, out0);
            for (size_t i = 0; i < 9; ++i) {
                poles[i * n + j] = i == 0 || i == 8 ? p : o + a * z + out0 * corners[i][0] + across * corners[i][1];
                weights[i * n + j] = i % 2 == 1 ? std::sqrt(0.5) * w : w;
            }
        }
        out.map = BSplineMap(2, b.curve.degree, {0.0, 0.0, 0.0, quarter, quarter, 2.0 * quarter, 2.0 * quarter, 3.0 * quarter, 3.0 * quarter,
                                                 4.0 * quarter, 4.0 * quarter, 4.0 * quarter},
                             b.curve.knots, std::move(poles), std::move(weights), true, b.isClosed);
        out.isTurned = {true, b.isTurned};
        return out;
    }

}
