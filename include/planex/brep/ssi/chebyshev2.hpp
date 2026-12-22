// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <vector>

#include "planex/brep/ssi/chebyshev.hpp"

namespace planex2d::ssi {

    // c(i, j) the coefficient of T_i(s) T_j(x), s and x on [-1, 1]
    struct Chebyshev2 {
        size_t rows = 0, cols = 0;
        std::vector<double> c;

        Chebyshev2(size_t rows, size_t cols, double fill = 0.0) : rows(rows), cols(cols), c(rows * cols, fill) {}
        double &At(size_t i, size_t j) { return c[i * cols + j]; }
        double At(size_t i, size_t j) const { return c[i * cols + j]; }
        std::vector<double> Row(size_t i) const { return {c.begin() + (std::ptrdiff_t)(i * cols), c.begin() + (std::ptrdiff_t)((i + 1) * cols)}; }
        std::vector<double> Column(size_t j) const {
            std::vector<double> out(rows);
            for (size_t i = 0; i < rows; ++i)
                out[i] = At(i, j);
            return out;
        }
        Chebyshev2 AlongS() const;
        Chebyshev2 AlongX() const;
        double Mass() const {
            double sum = 0.0;
            for (double x : c)
                sum += std::abs(x);
            return sum;
        }
        double MassAlongS() const {
            double sum = 0.0;
            for (size_t k = cols; k < c.size(); ++k)
                sum += std::abs(c[k]);
            return sum;
        }
        double MassAlongX() const {
            double sum = 0.0;
            for (size_t k = 0; k < c.size(); ++k)
                sum += k % cols == 0 ? 0.0 : std::abs(c[k]);
            return sum;
        }
        std::vector<double> AtS(double s) const {
            std::vector<double> out(cols);
            for (size_t j = 0; j < cols; ++j)
                out[j] = ChebyshevAt(Column(j), s);
            return out;
        }
        std::vector<double> AtX(double x) const {
            std::vector<double> out(rows);
            for (size_t i = 0; i < rows; ++i)
                out[i] = ChebyshevAt(Row(i), x);
            return out;
        }
        double At(double s, double x) const { return ChebyshevAt(AtX(x), s); }
        // T_i T_k = (T_(i + k) + T_|i - k|) / 2 along each variable
        Chebyshev2 Times(const Chebyshev2 &o) const;
        Chebyshev2 Abs() const {
            Chebyshev2 out = *this;
            for (double &x : out.c)
                x = std::abs(x);
            return out;
        }
        // this + scale o, of the larger shape
        Chebyshev2 Plus(const Chebyshev2 &o, double scale) const;
    };

    // `ChebyshevOf`'s weights: c_k the sum of w(k, j) times the value at x_j
    const Chebyshev2 &ChebyshevWeights(size_t d);
    // ws, wx: the weights along s and along x
    Chebyshev2 Chebyshev2Of(const Chebyshev2 &values, const Chebyshev2 &ws, const Chebyshev2 &wx);

    struct Range {
        double lo, hi;

        bool IsOfOneSign() const { return lo > 0.0 || hi < 0.0; }
    };

    // a form and the bound of each of its coefficients' rounding, carried through the derivatives (the bound's terms all add)
    struct Bounded {
        Chebyshev2 f, r;

        // the form read from its values at the tensor of Chebyshev points (`Chebyshev2Of`, exact for its degrees) and the
        // values' own roundings carried through the weights; the transform's rounding as the box search's
        static Bounded FromValues(const Chebyshev2 &values, const Chebyshev2 &roundings, const Chebyshev2 &ws, const Chebyshev2 &wx);
        Bounded AlongS() const { return {f.AlongS(), r.AlongS()}; }
        Bounded AlongX() const { return {f.AlongX(), r.AlongX()}; }
        // the constant term less and plus every other term's bound (|T_i| <= 1) and the rounding's
        Range Values() const {
            const double b = f.Mass() - std::abs(f.c[0]) + r.Mass();
            return {f.c[0] - b, f.c[0] + b};
        }
        bool IsZero() const { return f.Mass() <= r.Mass(); }
        // the product's rounding: each factor's through the other's size, and its own sums' (as many as both forms' terms)
        Bounded Times(const Bounded &o) const {
            const Chebyshev2 product = f.Times(o.f);
            Chebyshev2 rounding(product.rows, product.cols);
            rounding.c[0] = f.Mass() * o.r.Mass() + r.Mass() * o.f.Mass() + r.Mass() * o.r.Mass() +
                            std::numeric_limits<double>::epsilon() * (double)(f.c.size() * o.f.c.size()) * f.Mass() * o.f.Mass();
            return {product, rounding};
        }
        // the product with each coefficient's own rounding (sound under derivatives: their weights are positive): each
        // factor's through the other's sizes, and its own sums' (4 per pair of rows and columns met)
        Bounded Product(const Bounded &o) const;
        // this + scale o, scale known within within; each coefficient's rounding (of the larger shape)
        Bounded Plus(const Bounded &o, double scale, double within = 0.0) const;
        // of one shape
        Bounded Minus(const Bounded &o) const {
            Bounded out = *this;
            for (size_t k = 0; k < out.f.c.size(); ++k) {
                out.f.c[k] -= o.f.c[k];
                out.r.c[k] += o.r.c[k];
            }
            return out;
        }
    };

    inline Range Times(Range a, Range b) {
        const double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
        return {std::min({p[0], p[1], p[2], p[3]}), std::max({p[0], p[1], p[2], p[3]})};
    }

    // a d - b c
    inline Range Determinant(Range a, Range b, Range c, Range d) {
        const Range p = Times(a, d), q = Times(b, c);
        return {p.lo - q.hi, p.hi - q.lo};
    }

    inline double Node(double a, double b, size_t j, size_t n) { return 0.5 * (a + b) + 0.5 * (b - a) * std::cos(std::numbers::pi * (double)j / (double)n); }

}
