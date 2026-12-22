// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/chebyshev2.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numbers>
#include <utility>
#include <vector>

namespace planex2d::ssi {

    Chebyshev2 Chebyshev2::AlongS() const {
        Chebyshev2 out(rows - 1, cols);
        for (size_t j = 0; j < cols; ++j) {
            const std::vector<double> d = ChebyshevDerivative(Column(j));
            for (size_t i = 0; i + 1 < rows; ++i)
                out.At(i, j) = d[i];
        }
        return out;
    }

    Chebyshev2 Chebyshev2::AlongX() const {
        Chebyshev2 out(rows, cols - 1);
        for (size_t i = 0; i < rows; ++i) {
            const std::vector<double> d = ChebyshevDerivative(Row(i));
            for (size_t j = 0; j + 1 < cols; ++j)
                out.At(i, j) = d[j];
        }
        return out;
    }

    Chebyshev2 Chebyshev2::Times(const Chebyshev2 &o) const {
        Chebyshev2 out(rows + o.rows - 1, cols + o.cols - 1);
        for (size_t i = 0; i < rows; ++i)
            for (size_t j = 0; j < cols; ++j)
                for (size_t k = 0; k < o.rows; ++k)
                    for (size_t l = 0; l < o.cols; ++l) {
                        const double w = 0.25 * At(i, j) * o.At(k, l);
                        const size_t is = i + k, id = i > k ? i - k : k - i, js = j + l, jd = j > l ? j - l : l - j;
                        out.At(is, js) += w;
                        out.At(id, js) += w;
                        out.At(is, jd) += w;
                        out.At(id, jd) += w;
                    }
        return out;
    }

    Chebyshev2 Chebyshev2::Plus(const Chebyshev2 &o, double scale) const {
        Chebyshev2 out(std::max(rows, o.rows), std::max(cols, o.cols));
        for (size_t i = 0; i < rows; ++i)
            for (size_t j = 0; j < cols; ++j)
                out.At(i, j) = At(i, j);
        for (size_t i = 0; i < o.rows; ++i)
            for (size_t j = 0; j < o.cols; ++j)
                out.At(i, j) += scale * o.At(i, j);
        return out;
    }

    Bounded Bounded::Product(const Bounded &o) const {
        const Chebyshev2 a = f.Abs(), b = o.f.Abs();
        const double sums = 4.0 * (double)(std::min(f.rows, o.f.rows) * std::min(f.cols, o.f.cols)) + 2.0;
        return {f.Times(o.f), a.Times(o.r).Plus(r.Times(b), 1.0).Plus(r.Times(o.r), 1.0).Plus(a.Times(b), sums * std::numeric_limits<double>::epsilon())};
    }

    Bounded Bounded::Plus(const Bounded &o, double scale, double within) const {
        const Chebyshev2 sum = f.Plus(o.f, scale);
        const Chebyshev2 sizes = f.Abs().Plus(o.f.Abs(), std::abs(scale));
        return {sum, r.Plus(o.r, std::abs(scale) + within).Plus(o.f.Abs(), within).Plus(sizes, 2.0 * std::numeric_limits<double>::epsilon())};
    }

    // each degree's once per thread: their cosines were most of a tangent proof's piece
    const Chebyshev2 &ChebyshevWeights(size_t d) {
        thread_local std::vector<std::unique_ptr<const Chebyshev2>> known;
        if (known.size() <= d)
            known.resize(d + 1);
        if (!known[d]) {
            Chebyshev2 w(d + 1, d + 1);
            for (size_t k = 0; k <= d; ++k)
                for (size_t j = 0; j <= d; ++j)
                    w.At(k, j) = (j == 0 || j == d ? 0.5 : 1.0) * std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d) * (k == 0 || k == d ? 1.0 : 2.0) /
                                 (double)d;
            known[d] = std::make_unique<const Chebyshev2>(std::move(w));
        }
        return *known[d];
    }

    Chebyshev2 Chebyshev2Of(const Chebyshev2 &values, const Chebyshev2 &ws, const Chebyshev2 &wx) {
        Chebyshev2 rowwise(values.rows, values.cols), out(values.rows, values.cols);
        for (size_t i = 0; i < values.rows; ++i)
            for (size_t k = 0; k < values.cols; ++k)
                for (size_t j = 0; j < values.cols; ++j)
                    rowwise.At(i, k) += wx.At(k, j) * values.At(i, j);
        for (size_t j = 0; j < values.cols; ++j)
            for (size_t k = 0; k < values.rows; ++k)
                for (size_t i = 0; i < values.rows; ++i)
                    out.At(k, j) += ws.At(k, i) * rowwise.At(i, j);
        return out;
    }

    // coefficient (k, l) moves by at most the sum over (i, j) of |ws(k, i) wx(l, j)| times rounding (i, j): all
    // coefficients together by each rounding times its weights' column sums (at most 2 along each variable)
    Bounded Bounded::FromValues(const Chebyshev2 &values, const Chebyshev2 &roundings, const Chebyshev2 &ws, const Chebyshev2 &wx) {
        const Chebyshev2 c = Chebyshev2Of(values, ws, wx);
        double carried = 0.0;
        for (size_t i = 0; i < values.rows; ++i) {
            double alongS = 0.0;
            for (size_t k = 0; k < values.rows; ++k)
                alongS += std::abs(ws.At(k, i));
            for (size_t j = 0; j < values.cols; ++j) {
                double alongX = 0.0;
                for (size_t l = 0; l < values.cols; ++l)
                    alongX += std::abs(wx.At(l, j));
                carried += roundings.At(i, j) * alongS * alongX;
            }
        }
        return {c, Chebyshev2(1, 1, 4.0 * 16.0 * std::numeric_limits<double>::epsilon() * c.Mass() + carried)};
    }

}
