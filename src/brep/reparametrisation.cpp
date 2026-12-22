// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/reparametrisation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace planex2d {

    // r' > 0 proven where each piece's Bezier poles rise strictly (r' then has positive Bernstein coefficients: m_k,
    // 3 d - m_k - m_(k+1) >= d, m_(k+1)); r(v) within 8 eps of its value (de Casteljau on [0, 1], three levels) plus the
    // local parameter's rounding through the slope. The composition: de Casteljau on the curve's piece with the
    // polynomial lambda(v) = (r(v) - xi_a) / (xi_b - xi_a) as its parameter, each level raising the degree by 3; the poles
    // at the crossings the crossing points by knowing
    Reparametrisation::Reparametrisation(const Curve<double, Vector3> &curve, const std::vector<double> &v, const std::vector<double> &t,
                                         const std::vector<Vector3> &at, const std::string &named, const std::string &call) {
        const double eps = std::numeric_limits<double>::epsilon();
        const size_t p = curve.degree;
        std::vector<double> breaks;
        for (size_t i = p; i + p < curve.knots.size(); ++i)
            if (breaks.empty() || curve.knots[i] != breaks.back())
                breaks.push_back(curve.knots[i]);
        std::vector<double> values;
        std::vector<std::optional<Vector3>> known;
        for (size_t k = 0; k < v.size(); ++k) {
            nodes.push_back(v[k]);
            values.push_back(t[k]);
            known.push_back(at[k]);
            if (k + 1 == v.size())
                break;
            for (const double xi : breaks)
                if (xi > t[k] && xi < t[k + 1]) {
                    nodes.push_back(v[k] + (xi - t[k]) / (t[k + 1] - t[k]) * (v[k + 1] - v[k]));
                    values.push_back(xi);
                    known.push_back(std::nullopt);
                }
        }
        const size_t n = nodes.size();
        std::vector<double> d(n - 1), m(n);
        for (size_t i = 0; i + 1 < n; ++i)
            d[i] = (values[i + 1] - values[i]) / (nodes[i + 1] - nodes[i]);
        m[0] = d[0];
        m[n - 1] = d[n - 2];
        for (size_t i = 1; i + 1 < n; ++i)
            m[i] = std::min(d[i - 1], d[i]);
        double slope = 0.0;
        for (size_t i = 0; i + 1 < n; ++i) {
            const double h = nodes[i + 1] - nodes[i];
            const Bezier<double> r{{values[i], values[i] + h * m[i] / 3.0, values[i + 1] - h * m[i + 1] / 3.0, values[i + 1]}};
            if (!(nodes[i + 1] > nodes[i] && r.poles[0] < r.poles[1] && r.poles[1] < r.poles[2] && r.poles[2] < r.poles[3]))
                throw std::invalid_argument(call + "(guides): " + named + "'s crossings cannot be moved onto the common parameters by a monotone reparametrisation");
            for (size_t k = 0; k < 3; ++k)
                slope = std::max(slope, 3.0 * (r.poles[k + 1] - r.poles[k]) / h);
            pieces.push_back(r);
        }
        rounding = 8.0 * eps + 4.0 * eps * slope;
        const std::vector<Bezier<Homogeneous>> spans = BezierPieces(curve, breaks);
        const auto scaled = [](double a, const Homogeneous &b) { return b * a; };
        std::vector<Bezier<Homogeneous>> out;
        for (size_t i = 0; i + 1 < n; ++i) {
            size_t a = 0;
            while (a + 2 < breaks.size() && breaks[a + 1] <= values[i])
                ++a;
            Bezier<double> lambda = pieces[i], rest = pieces[i];
            for (size_t k = 0; k < 4; ++k) {
                lambda.poles[k] = (pieces[i].poles[k] - breaks[a]) / (breaks[a + 1] - breaks[a]);
                rest.poles[k] = 1.0 - lambda.poles[k];
            }
            std::vector<Bezier<Homogeneous>> level;
            for (const Homogeneous &h : spans[a].poles)
                level.push_back({{h}});
            for (size_t r = 1; r <= p; ++r)
                for (size_t j = 0; j + r <= p; ++j)
                    level[j] = rest.Times(level[j], scaled).Plus(lambda.Times(level[j + 1], scaled));
            out.push_back(level[0]);
        }
        const size_t degree = 3 * p;
        const bool isRational = !curve.weights.empty();
        composed.degree = degree;
        composed.knots.assign(degree + 1, nodes[0]);
        for (size_t i = 1; i + 1 < n; ++i)
            composed.knots.insert(composed.knots.end(), degree, nodes[i]);
        composed.knots.insert(composed.knots.end(), degree + 1, nodes[n - 1]);
        for (size_t i = 0; i + 1 < n; ++i)
            for (size_t k = i == 0 ? 0 : 1; k <= degree; ++k) {
                const Homogeneous &h = out[i].poles[k];
                const std::optional<Vector3> &x = k == 0 ? known[i] : k == degree ? known[i + 1] : std::nullopt;
                composed.poles.push_back(x ? *x : isRational ? h.p * (1.0 / h.w) : h.p);
                if (isRational)
                    composed.weights.push_back(h.w);
            }
    }

    double Reparametrisation::At(double v) const {
        size_t i = 0;
        while (i + 2 < nodes.size() && nodes[i + 1] <= v)
            ++i;
        return pieces[i].At((v - nodes[i]) / (nodes[i + 1] - nodes[i]));
    }

}
