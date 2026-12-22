// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/core/lanes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace planex2d::ssi {

    void ChebyshevTransform(double *c, const size_t *size, const size_t *stride, size_t n) {
        thread_local std::vector<std::vector<double>> tables;
        thread_local std::vector<double> out;
        size_t total = 1;
        for (size_t u = 0; u < n; ++u)
            total *= size[u];
        for (size_t u = 0; u < n; ++u) {
            const size_t count = size[u], step = stride[u], d = count - 1;
            if (count == 1)
                continue;
            const size_t width = (count + lanes - 1) / lanes * lanes;
            if (tables.size() <= d)
                tables.resize(d + 1);
            std::vector<double> &table = tables[d];
            if (table.empty()) {
                table.assign((count + 1) * width, 0.0);
                for (size_t j = 0; j <= d; ++j)
                    for (size_t k = 0; k <= d; ++k)
                        table[j * width + k] = std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d);
                for (size_t k = 0; k <= d; ++k)
                    table[count * width + k] = (k == 0 || k == d ? 1.0 : 2.0) / (double)d;
            }
            out.resize(width);
            for (size_t outer = 0; outer < total; outer += step * count)
                for (size_t k = outer; k < outer + step; ++k) {
                    for (size_t m = 0; m < width; m += lanes) {
                        Lanes sum(0.0);
                        for (size_t j = 0; j <= d; ++j)
                            sum = FMA(Lanes((j == 0 || j == d ? 0.5 : 1.0) * c[k + j * step]), Lanes(table.data() + j * width + m), sum);
                        (sum * Lanes(table.data() + count * width + m)).Store(out.data() + m);
                    }
                    for (size_t i = 0; i < count; ++i)
                        c[k + i * step] = out[i];
                }
        }
    }

    double MagnitudeSum(const double *c, size_t count) {
        Lanes sum(0.0);
        size_t i = 0;
        for (; i + lanes <= count; i += lanes) {
            Lanes x(c + i);
            sum = sum + Lanes(planex2d_simd::fabs(x.Lo()), planex2d_simd::fabs(x.Hi()));
        }
        double all = HSum(sum);
        for (; i < count; ++i)
            all += std::abs(c[i]);
        return all;
    }

    void ChebyshevDerivativeLines(const double *c, double *d, size_t size, size_t stride, size_t total, double width) {
        thread_local std::vector<double> rows;
        thread_local std::vector<Lanes> slope;
        const size_t n = size - 1, count = total / size;
        rows.resize(size * lanes);
        slope.resize(size, Lanes(0.0));
        for (size_t first = 0; first < count; first += lanes) {
            std::array<size_t, lanes> at{};
            for (size_t l = 0; l < lanes; ++l) {
                const size_t line = std::min(first + l, count - 1);
                at[l] = line / stride * stride * size + line % stride;
                for (size_t i = 0; i < size; ++i)
                    rows[i * lanes + l] = c[at[l] + i * stride];
            }
            slope[n] = Lanes(0.0);
            for (size_t k = n; k > 0; --k)
                slope[k - 1] = FMA(Lanes(2.0 * (double)k), Lanes(rows.data() + k * lanes), k + 1 <= n ? slope[k + 1] : Lanes(0.0));
            slope[0] = slope[0] * Lanes(0.5);
            for (size_t i = 0; i < n; ++i)
                (slope[i] * Lanes(2.0) / Lanes(width)).Store(rows.data() + i * lanes);
            for (size_t l = 0; l < lanes && first + l < count; ++l) {
                for (size_t i = 0; i < n; ++i)
                    d[at[l] + i * stride] = rows[i * lanes + l];
                d[at[l] + n * stride] = 0.0;
            }
        }
    }

}
