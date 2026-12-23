// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/wrappedknots.hpp"

#include <algorithm>

namespace planex2d {

    WrappedKnots::WrappedKnots(const std::vector<double> &stored, size_t degree, size_t poles, bool isPeriodic, size_t periods) {
        if (!isPeriodic) {
            knots = stored;
            for (size_t i = 0; i < poles; ++i)
                rows.push_back(i);
            return;
        }
        const double period = stored.back() - stored.front();
        const long n = (long)poles, p = (long)degree, end = n * (long)periods, shift = p + 1 - (long)std::count(stored.begin(), stored.end(), stored.front());
        const auto wrap = [&](long j) { return ((j % n) + n) % n; };
        for (long j = -p; j <= end + p; ++j)
            knots.push_back(stored[(size_t)wrap(j)] + (double)((j - wrap(j)) / n) * period);
        for (long j = -p; j < end; ++j)
            rows.push_back((size_t)wrap(j + shift));
    }

}
