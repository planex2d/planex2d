// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/skin.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/curves/interpolate.hpp"

namespace planex2d {

    namespace {

        std::string SectionsAbout(const std::vector<double> &at, double v) {
            size_t k = 0;
            while (k + 2 < at.size() && at[k + 1] <= v)
                ++k;
            return "sections " + std::to_string(k + 1) + " and " + std::to_string(k + 2);
        }

    }

    // per pole row the square roots of its steps from section to section over their sum; a row of no length (a point
    // section's, or the sections meeting there) counts for nothing
    Skin::Skin(const std::vector<std::vector<Curve<double, Vector3>>> &segments, size_t startOrder, size_t endOrder, const std::string &call,
                 size_t across)
        : call(call), orders{startOrder, endOrder}, most(across) {
        const size_t n = segments[0].size();
        std::vector<double> sum(n, 0.0);
        size_t rows = 0;
        double chords = 0.0;
        for (const std::vector<Curve<double, Vector3>> &segment : segments)
            for (size_t k = 0; k < segment[0].poles.size(); ++k) {
                std::vector<double> step(n - 1);
                double total = 0.0, chord = 0.0;
                for (size_t i = 0; i + 1 < n; ++i) {
                    const double d = Norm(segment[i + 1].poles[k] - segment[i].poles[k]);
                    step[i] = std::sqrt(d);
                    total += step[i];
                    chord += d;
                }
                if (!(total > 0.0))
                    continue;
                ++rows;
                chords += chord;
                for (size_t i = 0; i + 1 < n; ++i)
                    sum[i + 1] += step[i] / total;
            }
        if (rows == 0)
            throw std::invalid_argument(call + ": the sections all lie on one another");
        at.assign(n, 0.0);
        for (size_t i = 1; i < n; ++i)
            at[i] = at[i - 1] + sum[i] / (double)rows;
        at[n - 1] = 1.0;
        for (size_t i = 0; i + 1 < n; ++i)
            if (!(at[i + 1] > at[i]))
                throw std::invalid_argument(call + ": sections " + std::to_string(i + 1) + " and " + std::to_string(i + 2) + " lie on one another");
        length = chords / (double)rows;
        Knots();
    }

    Skin::Skin(std::vector<double> at, const std::string &call, size_t startOrder, size_t endOrder) : call(call), at(std::move(at)), orders{startOrder, endOrder} { Knots(); }

    // knots by averaging the sections' V, each end's conditions adding its V once more
    void Skin::Knots() {
        std::vector<double> t(1 + orders[0], 0.0);
        t.insert(t.end(), at.begin() + 1, at.end() - 1);
        t.insert(t.end(), 1 + orders[1], 1.0);
        const size_t m = t.size();
        degree = std::min<size_t>(most, m - 1);
        knots.assign(degree + 1, 0.0);
        for (size_t j = 1; j + degree < m; ++j) {
            double s = 0.0;
            for (size_t i = j; i < j + degree; ++i)
                s += t[i];
            knots.push_back(s / (double)degree);
        }
        knots.insert(knots.end(), degree + 1, 1.0);
    }

    // the end rows the first and the last section's poles; the rows an end's conditions fix take that end's weights, so
    // w_v (and w_vv) vanish there and S_v = (q / t1) (Q1 - Q0), S_vv = q (q - 1) / t1 ((Q2 - Q1) / t2 - (Q1 - Q0) / t1)
    // (The NURBS Book eq. 3.9 on the derivative curve); the other rows solved through the inner sections, a column whose
    // sections share one weight keeping it (partition of unity)
    BSplineMap Skin::Net(const std::vector<Curve<double, Vector3>> &rows, const std::array<End, 2> &ends, bool isClosed) const {
        const size_t n = rows.size(), m = knots.size() - degree - 1, count = rows[0].poles.size();
        const bool isRational = !rows[0].weights.empty();
        const auto weightOf = [&](size_t i, size_t k) { return isRational ? rows[i].weights[k] : 1.0; };
        const size_t first = 1 + orders[0], last = m - 1 - orders[1];
        std::vector<std::vector<double>> basis(n, std::vector<double>(m, 0.0));
        for (size_t i = 1; i + 1 < n; ++i) {
            const size_t span = FindSpan(knots, degree, m, at[i]);
            const std::vector<std::vector<double>> b = BasisDerivatives(knots, degree, span, at[i], 0);
            for (size_t a = 0; a <= degree; ++a)
                basis[i][span - degree + a] = b[0][a];
        }
        const double t1 = knots[degree + 1], t2 = knots[degree + 2], s1 = 1.0 - knots[m - 1], s2 = 1.0 - knots[m - 2];
        const double q = (double)degree, bend = q * (q - 1.0);
        std::vector<Vector3> poles(count * m);
        std::vector<double> weights(isRational ? count * m : 0);
        for (size_t k = 0; k < count; ++k) {
            std::vector<Vector3> p(m);
            std::vector<double> w(m);
            p[0] = rows[0].poles[k];
            w[0] = weightOf(0, k);
            p[m - 1] = rows[n - 1].poles[k];
            w[m - 1] = weightOf(n - 1, k);
            if (orders[0] > 0) {
                p[1] = p[0] + ends[0].d1[k] * (t1 / q);
                w[1] = w[0];
            }
            if (orders[0] > 1) {
                p[2] = p[1] + ((p[1] - p[0]) * (1.0 / t1) + ends[0].d2[k] * (t1 / bend)) * t2;
                w[2] = w[0];
            }
            if (orders[1] > 0) {
                p[m - 2] = p[m - 1] + ends[1].d1[k] * (s1 / q);
                w[m - 2] = w[m - 1];
            }
            if (orders[1] > 1) {
                p[m - 3] = p[m - 2] + ((p[m - 2] - p[m - 1]) * (1.0 / s1) + ends[1].d2[k] * (s1 / bend)) * s2;
                w[m - 3] = w[m - 1];
            }
            if (n > 2) {
                bool isOneWeight = true;
                for (size_t i = 0; i < n; ++i)
                    isOneWeight = isOneWeight && weightOf(i, k) == w[0];
                std::vector<std::vector<double>> a(n - 2, std::vector<double>(n - 2, 0.0));
                std::vector<Vector3> b(n - 2), c(n - 2);
                for (size_t i = 1; i + 1 < n; ++i) {
                    Vector3 rhs = rows[i].poles[k] * weightOf(i, k);
                    double rw = weightOf(i, k);
                    for (size_t r = 0; r < m; ++r) {
                        if (r >= first && r < last) {
                            a[i - 1][r - first] = basis[i][r];
                            continue;
                        }
                        rhs = rhs - p[r] * (w[r] * basis[i][r]);
                        rw -= w[r] * basis[i][r];
                    }
                    b[i - 1] = rhs;
                    c[i - 1] = Vector3{rw, 0.0, 0.0};
                }
                if (!SolveDense(a, b) || (!isOneWeight && !SolveDense(a, c)))
                    throw std::invalid_argument(call + ": the sections give no surface through them all");
                for (size_t r = first; r < last; ++r) {
                    w[r] = isOneWeight ? w[0] : c[r - first].x;
                    p[r] = b[r - first] * (1.0 / w[r]);
                }
            }
            for (size_t r = 0; r < m; ++r) {
                if (!(w[r] > 0.0)) {
                    double greville = 0.0;
                    for (size_t i = r + 1; i <= r + degree; ++i)
                        greville += knots[i];
                    throw std::invalid_argument(call + ": the surface through the sections' weights turns zero or negative between " +
                                                SectionsAbout(at, greville / q) + "; give sections whose weights change less");
                }
                poles[k * m + r] = p[r];
                if (isRational)
                    weights[k * m + r] = w[r];
            }
        }
        BSplineMap net;
        net.uDegree = rows[0].degree;
        net.vDegree = degree;
        net.uKnots = rows[0].knots;
        net.vKnots = knots;
        net.poles = std::move(poles);
        net.weights = std::move(weights);
        net.isUClosed = isClosed;
        return net;
    }

    BSplineMap Skin::Map(const std::vector<Curve<double, Vector3>> &rows, const std::array<End, 2> &ends, bool isClosed) const {
        BSplineMap net = Net(rows, ends, isClosed);
        return BSplineMap(net.uDegree, net.vDegree, std::move(net.uKnots), std::move(net.vKnots), std::move(net.poles), std::move(net.weights), isClosed, false);
    }

    // per box the normal's form N = w^4 S_U x S_V (a polynomial of degree 4 p - 1, 4 q - 1; 2 p - 1, 2 q - 1 where w is 1)
    // dotted with its direction at the box's middle, in Chebyshev form from its values at the Chebyshev points (as
    // `CuspFormOn`); a border row of one point's factor (V - V0) divided out, at that row's nodes its limit w^4 S_UV x S_V.
    // Each value within (6 r + 16 eps) of w^4 |S_a| |S_V| / factor (`RoundingOn`: six factors known within r of their
    // sizes; the powers, the cross and dot products and the division round at most 16 times). Proven where the form's
    // values lie above zero, else the box halved along the direction its form varies most, up to a budget
    void Skin::CheckUnfolded(const BSplineMap &map, const std::vector<double> &at, const std::array<bool, 2> &isPointRow, const std::string &call) {
        constexpr size_t budget = 4096;
        const bool isRational = !map.weights.empty();
        const size_t du = (isRational ? 4 : 2) * map.uDegree - 1, dv = (isRational ? 4 : 2) * map.vDegree - 1;
        const double lowV = map.vKnots.front(), highV = map.vKnots.back(), eps = std::numeric_limits<double>::epsilon();
        struct Normal {
            Vector3 n;
            double rounding;
        };
        const ssi::Chebyshev2 wu = ssi::ChebyshevWeights(du), wv = ssi::ChebyshevWeights(dv);
        const auto normalAt = [&](const BSplineMap::Patch &b, double U, double V, bool isAtV0, bool isAtV1) {
            const bool isLow = isPointRow[0] && b.V0 == lowV, isHigh = isPointRow[1] && b.V1 == highV;
            const bool isLowLimit = isLow && isAtV0, isHighLimit = isHigh && isAtV1;
            const size_t order = isLowLimit || isHighLimit ? 2 : 1;
            const auto [s, w] = map.DerivativesOn(b, U, V, order);
            const BSplineMap::Rounding r = map.RoundingOn(b, U, V, order);
            const double w4 = (w * w) * (w * w);
            const double factor = (isLow && !isLowLimit ? V - lowV : 1.0) * (isHigh && !isHighLimit ? highV - V : 1.0);
            const double size = w4 * r.size[1][order - 1] * r.size[0][1] / std::abs(factor);
            const double rounding = size * (6.0 * r.relative + 16.0 * eps);
            if (isLowLimit || isHighLimit)
                return Normal{Cross(s[1][1], s[0][1]) * ((isHighLimit ? -w4 : w4) / factor), rounding};
            return Normal{Cross(s[1][0], s[0][1]) * (w4 / factor), rounding};
        };
        std::vector<BSplineMap::Patch> boxes = map.Patches();
        for (size_t k = 0; k < boxes.size(); ++k) {
            const BSplineMap::Patch b = boxes[k];
            const double U = 0.5 * (b.U0 + b.U1), V = 0.5 * (b.V0 + b.V1);
            if (k == budget)
                throw std::invalid_argument(call + ": the surface folds through itself or turns back between " + SectionsAbout(at, V) +
                                            " (its normal could not be proven nonzero there); give sections that do not turn back");
            const Vector3 middle = normalAt(b, U, V, false, false).n;
            bool isAlongU = true;
            if (Norm(middle) > 0.0) {
                const Vector3 n0 = middle * (1.0 / Norm(middle));
                ssi::Chebyshev2 values(du + 1, dv + 1), roundings(du + 1, dv + 1);
                for (size_t i = 0; i <= du; ++i)
                    for (size_t j = 0; j <= dv; ++j) {
                        const Normal x = normalAt(b, ssi::Node(b.U0, b.U1, i, du), ssi::Node(b.V0, b.V1, j, dv), j == dv, j == 0);
                        values.At(i, j) = Dot(x.n, n0);
                        roundings.At(i, j) = x.rounding;
                    }
                const ssi::Bounded f = ssi::Bounded::FromValues(values, roundings, wu, wv);
                if (f.Values().lo > 0.0)
                    continue;
                isAlongU = f.f.MassAlongS() >= f.f.MassAlongX();
            }
            BSplineMap::Patch first = b, second = b;
            if (isAlongU)
                first.U1 = second.U0 = U;
            else
                first.V1 = second.V0 = V;
            boxes.push_back(first);
            boxes.push_back(second);
        }
    }
    std::vector<double> Skin::PlaneCrossings(const Curve<double, Vector3> &curve, const Vector3 &point, const Vector3 &normal) {
        const size_t p = curve.degree, count = curve.poles.size();
        std::vector<double> out;
        const auto along = [&](double t) { return Dot(curve.At(t) - point, normal); };
        for (size_t i = p; i < count; ++i) {
            const double a = curve.knots[i], b = curve.knots[i + 1];
            if (!(b > a))
                continue;
            std::vector<double> values(p + 1);
            for (size_t j = 0; j <= p; ++j) {
                const double t = j == 0 ? b : j == p ? a : ssi::Node(a, b, j, p);
                const std::vector<std::vector<double>> basis = BasisDerivatives(curve.knots, p, i, t, 0);
                Vector3 sum{};
                double w = 0.0;
                for (size_t k = 0; k <= p; ++k) {
                    const double wk = curve.weights.empty() ? 1.0 : curve.weights[i - p + k];
                    sum = sum + curve.poles[i - p + k] * (wk * basis[0][k]);
                    w += wk * basis[0][k];
                }
                values[j] = Dot(sum - point * w, normal);
            }
            std::vector<double> xs = ssi::ChebyshevRoots(ssi::ChebyshevOf(values));
            if (values[p] == 0.0)
                xs.insert(xs.begin(), -1.0);
            if (values[0] == 0.0)
                xs.push_back(1.0);
            for (const double x : xs) {
                double t = x == 1.0 ? b : x == -1.0 ? a : 0.5 * (a + b) + 0.5 * (b - a) * x;
                for (size_t step = 0; step < 2; ++step) {
                    const double slope = Dot(curve.At(t, 1), normal), next = slope != 0.0 ? t - along(t) / slope : t;
                    if (next >= a && next <= b)
                        t = next;
                }
                if (std::find(out.begin(), out.end(), t) == out.end())
                    out.push_back(t);
            }
        }
        return out;
    }

    // per patch the miss's numerator e = w_C N_S - w_S N_C = w_S w_C (S - C), a polynomial of the line's degree plus the
    // curve's (their larger without weights), in Chebyshev form from its values (`Bounded::FromValues`): each value within
    // its factors' roundings (`RoundingOn`; the curve's sums within (p + 1 + 4 p) eps of their sizes, r's rounding through
    // the curve's slope) and four roundings of its products; the miss at most the bound over the smallest weights within
    // 5e-8
    void Skin::CheckMeets(const BSplineMap &map, bool isAlongU, double at, const Curve<double, Vector3> &curve, const Reparametrisation *r,
                          const std::string &named, const std::string &call) {
        constexpr double fitted = 5e-8;
        const double eps = std::numeric_limits<double>::epsilon();
        const size_t p = curve.degree, count = curve.poles.size();
        const bool isRational = !map.weights.empty() || !curve.weights.empty();
        const size_t dS = isAlongU ? map.uDegree : map.vDegree, dT = r ? 3 * p : p, d = isRational ? dS + dT : std::max(dS, dT);
        const ssi::Chebyshev2 ws = ssi::ChebyshevWeights(d), one(1, 1, 1.0);
        double wS = 1.0, wC = 1.0;
        if (!map.weights.empty())
            wS = *std::min_element(map.weights.begin(), map.weights.end());
        if (!curve.weights.empty())
            wC = *std::min_element(curve.weights.begin(), curve.weights.end());
        const double g = (double)(p + 1 + 4 * p) * eps;
        const double first = isAlongU ? map.vKnots.front() : map.uKnots.front();
        for (const BSplineMap::Patch &b : map.Patches()) {
            const double lo = isAlongU ? b.V0 : b.U0, hi = isAlongU ? b.V1 : b.U1;
            if (!(lo <= at && at <= hi) || (at == lo && lo != first))
                continue;
            const double x0 = isAlongU ? b.U0 : b.V0, x1 = isAlongU ? b.U1 : b.V1;
            std::array<ssi::Chebyshev2, 3> values{ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1), ssi::Chebyshev2(d + 1, 1)};
            ssi::Chebyshev2 roundings(d + 1, 1);
            for (size_t j = 0; j <= d; ++j) {
                const double x = ssi::Node(x0, x1, j, d), U = isAlongU ? x : at, V = isAlongU ? at : x;
                const auto [s, w] = map.DerivativesOn(b, U, V, 0);
                const BSplineMap::Rounding rs = map.RoundingOn(b, U, V, 0);
                const Vector3 nS = s[0][0] * w;
                const double dNS = w * rs.size[0][0] * (2.0 * rs.relative + eps), dWS = map.weights.empty() ? 0.0 : rs.relative * w;
                const double t = r ? r->At(x) : x, dt = r ? r->Rounding() : 0.0;
                const size_t span = FindSpan(curve.knots, p, count, t);
                const std::vector<std::vector<double>> basis = BasisDerivatives(curve.knots, p, span, t, 0);
                Vector3 nC{};
                double wt = 0.0, sizeN = 0.0, sizeW = 0.0, slopeN = 0.0, slopeW = 0.0;
                for (size_t k = 0; k <= p; ++k) {
                    const size_t i = span - p + k;
                    const double wk = curve.weights.empty() ? 1.0 : curve.weights[i];
                    nC = nC + curve.poles[i] * (wk * basis[0][k]);
                    wt += wk * basis[0][k];
                    sizeN += std::abs(basis[0][k]) * Norm(curve.poles[i]) * wk;
                    sizeW += std::abs(basis[0][k]) * wk;
                    if (k > 0) {
                        const double wl = curve.weights.empty() ? 1.0 : curve.weights[i - 1], step = (double)p / (curve.knots[i + p] - curve.knots[i]);
                        slopeN = std::max(slopeN, step * Norm(curve.poles[i] * wk - curve.poles[i - 1] * wl));
                        slopeW = std::max(slopeW, step * std::abs(wk - wl));
                    }
                }
                const double dNC = g * sizeN + slopeN * dt, dWC = (curve.weights.empty() ? 0.0 : g * sizeW) + slopeW * dt;
                const Vector3 e = nS * wt - nC * w;
                values[0].At(j, 0) = e.x;
                values[1].At(j, 0) = e.y;
                values[2].At(j, 0) = e.z;
                roundings.At(j, 0) = std::abs(wt) * dNS + Norm(nS) * dWC + std::abs(w) * dNC + Norm(nC) * dWS + 4.0 * eps * (std::abs(wt) * Norm(nS) + std::abs(w) * Norm(nC));
            }
            double bound = 0.0;
            for (const ssi::Chebyshev2 &c : values) {
                const ssi::Bounded f = ssi::Bounded::FromValues(c, roundings, ws, one);
                const double m = f.f.Mass() + f.r.Mass();
                bound += m * m;
            }
            if (!(std::sqrt(bound) <= fitted * wS * wC))
                throw std::invalid_argument(call + ": the surface misses " + named + " by up to " + NumberText(std::sqrt(bound) / (wS * wC), 3) + ", more than 5e-8");
        }
    }
}

