// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cmath>
#include <numbers>
#include <vector>

namespace planex2d {

    // the coefficients of the polynomial through values at x_j = cos(pi j / d), j = 0 to d
    inline std::vector<double> ChebyshevOf(const std::vector<double> &values) {
        const size_t d = values.size() - 1;
        std::vector<double> c(d + 1, 0.0);
        for (size_t k = 0; k <= d; ++k) {
            for (size_t j = 0; j <= d; ++j)
                c[k] += (j == 0 || j == d ? 0.5 : 1.0) * values[j] * std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d);
            c[k] *= (k == 0 || k == d ? 1.0 : 2.0) / (double)d;
        }
        return c;
    }

    inline double ChebyshevAt(const std::vector<double> &c, double x) {
        double b1 = 0.0, b2 = 0.0;
        for (size_t k = c.size() - 1; k > 0; --k) {
            const double b = 2.0 * x * b1 - b2 + c[k];
            b2 = b1;
            b1 = b;
        }
        return x * b1 - b2 + c[0];
    }

    inline std::vector<double> ChebyshevDerivative(const std::vector<double> &c) {
        const size_t n = c.size() - 1;
        std::vector<double> d(n + 1, 0.0);
        for (size_t k = n; k > 0; --k)
            d[k - 1] = (k + 1 <= n ? d[k + 1] : 0.0) + 2.0 * (double)k * c[k];
        d[0] *= 0.5;
        d.pop_back();
        return d;
    }

}
