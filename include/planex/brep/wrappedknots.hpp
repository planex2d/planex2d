// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <vector>

namespace planex2d {

    // a direction of a stored B-spline in ours: its knots, each as often as its multiplicity, and per pole of ours the stored one
    // (from 0). A periodic one wrapped as `BSplineCurve` wraps a curve: its knots run on past the period, its poles from
    // the stored pole (degree + 1 - the first knot's multiplicity) on; periods: how often it runs round
    struct WrappedKnots {
        std::vector<double> knots;
        std::vector<size_t> rows;

        WrappedKnots(const std::vector<double> &stored, size_t degree, size_t poles, bool isPeriodic, size_t periods = 1);
    };

}
