// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "planex/curves/curve.hpp"

namespace planex2d {

    // quintic pieces in Bezier form (knots of multiplicity 5) through the points with their first and second derivatives along the parameter
    template <class P>
    Curve<double, P> QuinticHermite(const std::vector<double> &params, const std::vector<std::array<P, 3>> &at) {
        Curve<double, P> f;
        f.degree = 5;
        f.params = params;
        f.knots.assign(6, params.front());
        f.poles.push_back(at.front()[0]);
        for (size_t i = 0; i + 1 < params.size(); ++i) {
            const double h = params[i + 1] - params[i], h2 = h * h;
            const std::array<P, 3> &p = at[i], &q = at[i + 1];
            f.poles.insert(f.poles.end(), {p[0] + p[1] * (h / 5.0), p[0] + p[1] * (2.0 * h / 5.0) + p[2] * (h2 / 20.0),
                                           q[0] - q[1] * (2.0 * h / 5.0) + q[2] * (h2 / 20.0), q[0] - q[1] * (h / 5.0), q[0]});
            f.knots.insert(f.knots.end(), i + 2 < params.size() ? 5 : 6, params[i + 1]);
        }
        return f;
    }

}
