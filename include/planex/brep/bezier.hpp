// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    // a point of a rational curve in homogeneous coordinates: the point times its weight, and the weight
    struct Homogeneous {
        Vector3 p;
        double w = 0.0;

        Homogeneous operator+(const Homogeneous &o) const { return {p + o.p, w + o.w}; }
        Homogeneous operator-(const Homogeneous &o) const { return {p - o.p, w - o.w}; }
        Homogeneous operator*(double s) const { return {p * s, w * s}; }
    };

    // one polynomial piece in Bernstein form on [0, 1]
    template <class P>
    struct Bezier {
        std::vector<P> poles;

        size_t Degree() const { return poles.size() - 1; }

        P At(double s) const {
            std::vector<P> q = poles;
            for (size_t r = 1; r < q.size(); ++r)
                for (size_t i = 0; i + r < q.size(); ++i)
                    q[i] = q[i] * (1.0 - s) + q[i + 1] * s;
            return q[0];
        }

        // the piece on [a, b] of [0, 1], again on [0, 1]
        Bezier Part(double a, double b) const {
            std::vector<P> q = poles;
            if (b < 1.0)
                for (size_t r = 1; r < q.size(); ++r)
                    for (size_t i = q.size() - 1; i >= r; --i)
                        q[i] = q[i - 1] * (1.0 - b) + q[i] * b;
            if (a > 0.0) {
                const double s = a / b;
                for (size_t r = 1; r < q.size(); ++r)
                    for (size_t i = 0; i + r < q.size(); ++i)
                        q[i] = q[i] * (1.0 - s) + q[i + 1] * s;
            }
            return {q};
        }

        Bezier Elevated(size_t degree) const {
            std::vector<P> q = poles;
            for (size_t n = q.size() - 1; n < degree; ++n) {
                std::vector<P> e{q[0]};
                for (size_t i = 1; i <= n; ++i) {
                    const double a = (double)i / (double)(n + 1);
                    e.push_back(q[i - 1] * a + q[i] * (1.0 - a));
                }
                e.push_back(q[n]);
                q = std::move(e);
            }
            return {q};
        }

        // of the higher degree
        Bezier Plus(const Bezier &o) const {
            const size_t degree = std::max(Degree(), o.Degree());
            Bezier a = Elevated(degree), b = o.Elevated(degree);
            for (size_t i = 0; i < a.poles.size(); ++i)
                a.poles[i] = a.poles[i] + b.poles[i];
            return a;
        }

        // op bilinear in its two poles: (sum a_i B_i^m)(sum b_j B_j^n) = sum_k (sum_(i + j = k) C(m, i) C(n, j) / C(m + n, k)
        // op(a_i, b_j)) B_k^(m + n)
        template <class Q, class Op>
        auto Times(const Bezier<Q> &o, Op op) const -> Bezier<decltype(op(poles[0], o.poles[0]))> {
            using R = decltype(op(poles[0], o.poles[0]));
            const size_t m = Degree(), n = o.Degree();
            const auto binomial = [](size_t a, size_t k) {
                double b = 1.0;
                for (size_t i = 1; i <= k; ++i)
                    b = b * (double)(a + 1 - i) / (double)i;
                return b;
            };
            std::vector<R> c(m + n + 1);
            std::vector<bool> isSet(m + n + 1, false);
            for (size_t i = 0; i <= m; ++i)
                for (size_t j = 0; j <= n; ++j) {
                    const R term = op(poles[i], o.poles[j]) * (binomial(m, i) * binomial(n, j) / binomial(m + n, i + j));
                    c[i + j] = isSet[i + j] ? c[i + j] + term : term;
                    isSet[i + j] = true;
                }
            return {c};
        }
    };

    // the curve's pieces between neighbouring breaks in homogeneous coordinates (the knots inserted to full multiplicity);
    // breaks: the curve's distinct knot values from its first to its last, and any more inside
    std::vector<Bezier<Homogeneous>> BezierPieces(const Curve<double, Vector3> &curve, const std::vector<double> &breaks);

}
