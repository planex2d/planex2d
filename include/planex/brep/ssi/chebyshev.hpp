// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace planex2d::ssi {

    // halvings of a bracket: below a double's resolution of it
    inline constexpr int halvings = 60;

    // in place: c the values of a form at the tensor of the points x_j = cos(pi j / d) per unknown (unknown u of size[u]
    // = d + 1 points, at stride[u] in c), made its Chebyshev coefficients, unknown by unknown
    void ChebyshevTransform(double *c, const size_t *size, const size_t *stride, size_t n);
    // into d (as c, total coefficients): the derivative along the unknown of size points at stride in c, times 2 / width,
    // each line by ChebyshevDerivativeInto's steps, lanes lines side by side; a line's last coefficient 0
    void ChebyshevDerivativeLines(const double *c, double *d, size_t size, size_t stride, size_t total, double width);
    // the sum of |c[i]|
    double MagnitudeSum(const double *c, size_t count);

    // the coefficients of the polynomial through values at x_j = cos(pi j / d), j = 0 to d
    inline std::vector<double> ChebyshevOf(const std::vector<double> &values) {
        std::vector<double> c = values;
        const size_t size = c.size(), stride = 1;
        ChebyshevTransform(c.data(), &size, &stride, 1);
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

    // d[0..n - 1]: the derivative's coefficients of c[0..n]; d[n] used as scratch
    inline void ChebyshevDerivativeInto(const double *c, size_t n, double *d) {
        d[n] = 0.0;
        for (size_t k = n; k > 0; --k)
            d[k - 1] = (k + 1 <= n ? d[k + 1] : 0.0) + 2.0 * (double)k * c[k];
        d[0] *= 0.5;
    }

    inline std::vector<double> ChebyshevDerivative(const std::vector<double> &c) {
        const size_t n = c.size() - 1;
        std::vector<double> d(n + 1);
        ChebyshevDerivativeInto(c.data(), n, d.data());
        d.pop_back();
        return d;
    }

    struct Bracket {
        double lo, hi;
    };

    std::vector<double> MonotoneBreaks(const std::vector<double> &derivative);
    std::vector<double> ValuesAt(const std::vector<double> &c, const std::vector<double> &at);
    // one bracket of no width where a break's value is 0
    std::vector<Bracket> SignChanges(const std::vector<double> &at, const std::vector<double> &y);
    // c monotone on the bracket
    double MonotoneRoot(const std::vector<double> &c, const std::vector<double> &derivative, Bracket b);
    std::vector<double> ChebyshevRoots(const std::vector<double> &c);

}
