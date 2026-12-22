// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/bezier.hpp"

#include <algorithm>
#include <utility>
#include <vector>

namespace planex2d {

    std::vector<Bezier<Homogeneous>> BezierPieces(const Curve<double, Vector3> &curve, const std::vector<double> &breaks) {
        const size_t p = curve.degree;
        std::vector<double> t = curve.knots, w = curve.weights;
        std::vector<Vector3> q = curve.poles;
        if (w.empty())
            w.assign(q.size(), 1.0);
        for (size_t i = 0; i < q.size(); ++i)
            q[i] = q[i] * w[i];
        for (size_t k = 1; k + 1 < breaks.size(); ++k)
            while ((size_t)std::count(t.begin(), t.end(), breaks[k]) < p) {
                std::vector<double> tw = t;
                InsertKnot(tw, w, p, breaks[k]);
                InsertKnot(t, q, p, breaks[k]);
            }
        std::vector<Bezier<Homogeneous>> out;
        for (size_t k = 0; k + 1 < breaks.size(); ++k) {
            Bezier<Homogeneous> b;
            for (size_t i = k * p; i <= k * p + p; ++i)
                b.poles.push_back({q[i], w[i]});
            out.push_back(std::move(b));
        }
        return out;
    }

}
