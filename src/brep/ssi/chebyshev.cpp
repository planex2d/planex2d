// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/chebyshev.hpp"

#include <vector>

namespace planex2d::ssi {

    std::vector<double> MonotoneBreaks(const std::vector<double> &derivative) {
        std::vector<double> at{-1.0};
        for (double x : ChebyshevRoots(derivative))
            if (x > -1.0 && x < 1.0)
                at.push_back(x);
        at.push_back(1.0);
        return at;
    }

    std::vector<double> ValuesAt(const std::vector<double> &c, const std::vector<double> &at) {
        std::vector<double> y;
        for (double x : at)
            y.push_back(ChebyshevAt(c, x));
        return y;
    }

    std::vector<Bracket> SignChanges(const std::vector<double> &at, const std::vector<double> &y) {
        std::vector<Bracket> out;
        for (size_t k = 0; k + 1 < at.size(); ++k) {
            if (y[k] == 0.0) {
                if (out.empty() || out.back().hi != at[k])
                    out.push_back({at[k], at[k]});
            } else if ((y[k] > 0.0) != (y[k + 1] > 0.0))
                out.push_back({at[k], at[k + 1]});
        }
        if (y.back() == 0.0 && (out.empty() || out.back().hi != at.back()))
            out.push_back({at.back(), at.back()});
        return out;
    }

    // Newton's steps on its derivative, a halving where a step would leave the bracket, until a step no longer moves or the
    // bracket is a double's resolution of it (where halvings alone end)
    double MonotoneRoot(const std::vector<double> &c, const std::vector<double> &derivative, Bracket b) {
        if (b.lo == b.hi)
            return b.lo;
        const bool isLoAbove = ChebyshevAt(c, b.lo) >= 0.0;
        double x = 0.5 * (b.lo + b.hi);
        for (int k = 0; k < halvings; ++k) {
            const double y = ChebyshevAt(c, x);
            ((y >= 0.0) == isLoAbove ? b.lo : b.hi) = x;
            const double mid = 0.5 * (b.lo + b.hi), step = x - y / ChebyshevAt(derivative, x);
            if (!(mid > b.lo && mid < b.hi))
                return mid;
            if (step == x)
                return x;
            x = step > b.lo && step < b.hi ? step : mid;
        }
        return x;
    }

    std::vector<double> ChebyshevRoots(const std::vector<double> &c) {
        if (c.size() <= 1)
            return {};
        const std::vector<double> derivative = ChebyshevDerivative(c), at = MonotoneBreaks(derivative);
        std::vector<double> out;
        for (const Bracket &b : SignChanges(at, ValuesAt(c, at)))
            out.push_back(MonotoneRoot(c, derivative, b));
        return out;
    }

}
