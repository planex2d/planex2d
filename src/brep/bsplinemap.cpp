// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/bsplinemap.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "planex/brep/bezier.hpp"
#include "planex/core/lanes.hpp"
#include "planex/core/timer.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    namespace {

        struct LaneVector {
            Lanes x{0.0}, y{0.0}, z{0.0};
        };

        // BasisRows (The NURBS Book, A2.3) at the lanes' parameters of one span: d[k * (p + 1) + j], BasisRows' operations
        // in its order
        void LaneBasis(const std::vector<double> &t, size_t p, size_t span, Lanes u, size_t kmax, std::vector<Lanes> &d) {
            thread_local std::vector<Lanes> ndu, a, left, right;
            const size_t w = p + 1;
            ndu.assign(w * w, Lanes(0.0));
            a.assign(2 * w, Lanes(0.0));
            left.assign(w, Lanes(0.0));
            right.assign(w, Lanes(0.0));
            d.assign((kmax + 1) * w, Lanes(0.0));
            ndu[0] = Lanes(1.0);
            for (size_t j = 1; j <= p; ++j) {
                left[j] = u - t[span + 1 - j];
                right[j] = t[span + j] - u;
                Lanes saved(0.0);
                for (size_t r = 0; r < j; ++r) {
                    ndu[j * w + r] = right[r + 1] + left[j - r];
                    const Lanes tmp = ndu[r * w + j - 1] / ndu[j * w + r];
                    ndu[r * w + j] = FMA(right[r + 1], tmp, saved);
                    saved = left[j - r] * tmp;
                }
                ndu[j * w + j] = saved;
            }
            for (size_t j = 0; j <= p; ++j)
                d[j] = ndu[j * w + p];
            for (size_t r = 0; r <= p; ++r) {
                size_t s1 = 0, s2 = 1;
                a[0] = Lanes(1.0);
                for (size_t k = 1; k <= std::min(kmax, p); ++k) {
                    Lanes sum(0.0);
                    const long rk = (long)r - (long)k, pk = (long)p - (long)k;
                    if ((long)r >= (long)k) {
                        a[s2 * w] = a[s1 * w] / ndu[(size_t)(pk + 1) * w + (size_t)rk];
                        sum = a[s2 * w] * ndu[(size_t)rk * w + (size_t)pk];
                    }
                    const long j1 = rk >= -1 ? 1 : -rk, j2 = (long)r - 1 <= pk ? (long)k - 1 : (long)p - (long)r;
                    for (long j = j1; j <= j2; ++j) {
                        a[s2 * w + (size_t)j] = (a[s1 * w + (size_t)j] - a[s1 * w + (size_t)j - 1]) / ndu[(size_t)(pk + 1) * w + (size_t)(rk + j)];
                        sum = FMA(a[s2 * w + (size_t)j], ndu[(size_t)(rk + j) * w + (size_t)pk], sum);
                    }
                    if ((long)r <= pk) {
                        a[s2 * w + k] = -a[s1 * w + k - 1] / ndu[(size_t)(pk + 1) * w + r];
                        sum = FMA(a[s2 * w + k], ndu[r * w + (size_t)pk], sum);
                    }
                    d[k * w + r] = sum;
                    std::swap(s1, s2);
                }
            }
            double f = (double)p;
            for (size_t k = 1; k <= std::min(kmax, p); ++k) {
                for (size_t j = 0; j <= p; ++j)
                    d[k * w + j] = d[k * w + j] * Lanes(f);
                f *= (double)(p - k);
            }
        }

    }

    // the picture never stretches: |S_U| <= M_U and |S_V| <= M_V everywhere (SpeedBound), so with uScale = sqrt(2) M_U and
    // vScale = sqrt(2) M_V the Jacobian in (u, v) has a Frobenius norm, and so a largest singular value, of at most 1
    BSplineMap::BSplineMap(size_t uDegree, size_t vDegree, std::vector<double> uKnots, std::vector<double> vKnots, std::vector<Vector3> poles,
                           std::vector<double> weights, bool isUClosed, bool isVClosed)
        : uDegree(uDegree), vDegree(vDegree), uKnots(std::move(uKnots)), vKnots(std::move(vKnots)), poles(std::move(poles)), weights(std::move(weights)),
          isUClosed(isUClosed), isVClosed(isVClosed) {
        const double uBound = SpeedBound(this->uKnots, uDegree, UCount(), VCount(), vDegree, VCount(), 1);
        const double vBound = SpeedBound(this->vKnots, vDegree, VCount(), 1, uDegree, UCount(), VCount());
        if (uBound == 0.0 || vBound == 0.0)
            throw std::invalid_argument("a B-spline surface whose poles do not move along one of its directions has no (u, v) picture");
        uScale = std::numbers::sqrt2 * uBound;
        vScale = std::numbers::sqrt2 * vBound;
        spans = Spans();
        poleRows = PoleRows();
        poleGrid = Homogeneous();
        firstGrids = FirstGrids();
    }

    // a bound of |dS/dt| along one direction (knots t, degree p, n poles along it, m across of degree q; pole (i, j) at
    // i * along + j * across). With c_i = w_i (P_i - S): dS/dt = p sum_i N_{i+1,p-1} (c_{i+1} - c_i) / ((t_{i+p+1} - t_{i+1}) w)
    // and c_{i+1} - c_i = w_{i+1} (P_{i+1} - P_i) + (w_{i+1} - w_i) (P_i - S) (Piegl and Tiller eq. 3.8 and 4.7, the
    // rational sum before dividing by w); where N_{i+1,p-1} N_j > 0 only the poles (i + 1 - p .. i + p, j - q .. j + q)
    // are active, so S lies in their hull and w is at least their least weight
    double BSplineMap::SpeedBound(const std::vector<double> &t, size_t p, size_t n, size_t along, size_t q, size_t m, size_t across) const {
        double bound = 0.0;
        for (size_t i = 0; i + 1 < n; ++i) {
            const double span = t[i + p + 1] - t[i + 1];
            if (span == 0.0)
                continue;
            for (size_t j = 0; j < m; ++j) {
                const size_t at = i * along + j * across, next = at + along;
                const double step = Norm(poles[next] - poles[at]);
                if (weights.empty()) {
                    bound = std::max(bound, (double)p * step / span);
                    continue;
                }
                double least = std::numeric_limits<double>::infinity(), reach = 0.0;
                for (size_t a = i + 1 >= p ? i + 1 - p : 0; a <= std::min(i + p, n - 1); ++a)
                    for (size_t b = j >= q ? j - q : 0; b <= std::min(j + q, m - 1); ++b) {
                        const size_t k = a * along + b * across;
                        least = std::min(least, weights[k]);
                        reach = std::max(reach, Norm(poles[k] - poles[at]));
                    }
                bound = std::max(bound, (double)p * (weights[next] * step + std::abs(weights[next] - weights[at]) * reach) / (span * least));
            }
        }
        return bound;
    }

    // FindSpan's span, stepped off an empty one: a wrapped periodic direction's range starts on a repeated knot
    static size_t SpanOf(const std::vector<double> &t, size_t p, size_t n, double x) {
        size_t span = FindSpan(t, p, n, x);
        while (t[span] == t[span + 1])
            span = x <= t[span] ? span + 1 : span - 1;
        return span;
    }

    // the tensor product of the basis derivatives (The NURBS Book, A3.6) on the patch's spans; rational: of the weighted
    // poles and the weight, then the quotient rule (A4.4)
    std::pair<BSplineMap::Derivatives, double> BSplineMap::DerivativesOn(const Patch &patch, double U, double V, size_t order) const {
        const auto [a, w] = WeightedOn(patch, U, V, order, nullptr);
        if (weights.empty())
            return {a, 1.0};
        return {Quotient(a, w, order), w[0][0]};
    }

    namespace {

        // [l][i]: the l-th derivative at x of basis function i's Taylor series at `at` without its constant term, over x - at
        std::vector<std::vector<double>> DividedRows(const std::vector<double> &knots, size_t p, size_t span, double at, double x, size_t order) {
            const std::vector<std::vector<double>> &rows = BasisRows(knots, p, span, at, p);
            std::vector<std::vector<double>> out(order + 1, std::vector<double>(p + 1, 0.0));
            double factorial = 1.0;
            for (size_t n = 1; n <= p; ++n) {
                factorial *= (double)n;
                for (size_t l = std::min(order, n - 1) + 1; l-- > 0;) {
                    // (n - 1)! / (n - 1 - l)! (x - at)^(n - 1 - l)
                    double falling = 1.0;
                    for (size_t k = 0; k < l; ++k)
                        falling *= (double)(n - 1 - k);
                    const double power = std::pow(x - at, (double)(n - 1 - l));
                    for (size_t i = 0; i <= p; ++i)
                        out[l][i] += rows[n][i] / factorial * falling * power;
                }
            }
            return out;
        }

    }

    std::pair<BSplineMap::Derivatives, BSplineMap::Weights> BSplineMap::WeightedOn(const Patch &patch, double U, double V, size_t order, const PatchRow *row) const {
        const size_t m = VCount(), uSpan = patch.uSpan, vSpan = patch.vSpan, uw = uDegree + 1;
        const std::vector<std::vector<double>> divided = !row               ? std::vector<std::vector<double>>{}
                                                         : row->row.isAlongU ? DividedRows(vKnots, vDegree, vSpan, row->at, V, order)
                                                                             : DividedRows(uKnots, uDegree, uSpan, row->at, U, order);
        const std::vector<double> &nu = URows(uSpan, U, order);
        const std::vector<std::vector<double>> &nv = BasisRows(vKnots, vDegree, vSpan, V, order);
        const bool isAcrossV = row && row->row.isAlongU, isAcrossU = row && !row->row.isAlongU;
        const Vector3 about = row ? row->row.point : Vector3{};
        Derivatives a{};
        Weights w{};
        for (size_t i = 0; i <= uDegree; ++i) {
            std::array<Vector3, 5> rowA{};
            std::array<double, 5> rowW{};
            for (size_t j = 0; j <= vDegree; ++j) {
                const size_t at = (uSpan - uDegree + i) * m + vSpan - vDegree + j;
                const double weight = weights.empty() ? 1.0 : weights[at];
                for (size_t l = 0; l <= order; ++l) {
                    rowA[l] = rowA[l] + (poles[at] - about) * (weight * (isAcrossV ? divided[l][j] : nv[l][j]));
                    rowW[l] += weight * nv[l][j];
                }
            }
            for (size_t k = 0; k <= order; ++k)
                for (size_t l = 0; k + l <= order; ++l) {
                    a[k][l] = a[k][l] + rowA[l] * (isAcrossU ? divided[k][i] : nu[k * uw + i]);
                    w[k][l] += rowW[l] * nu[k * uw + i];
                }
        }
        return {a, w};
    }

    std::vector<BSplineMap::PatchRow> BSplineMap::RowsOf(const Patch &patch) const {
        std::vector<PatchRow> out;
        for (const PoleRow &r : poleRows) {
            const std::vector<double> &knots = r.isAlongU ? vKnots : uKnots;
            const size_t span = r.isAlongU ? patch.vSpan : patch.uSpan;
            const double scale = r.isAlongU ? vScale : uScale;
            if (r.at == scale * knots[span])
                out.push_back({r, knots[span], 1.0});
            else if (r.at == scale * knots[span + 1])
                out.push_back({r, knots[span + 1], -1.0});
        }
        return out;
    }

    // w^2 S_U = w P_U - w_U P (S_V alike) with P over the distance from the nearest of its pole rows, S_U = (S - P0)_U; a row at
    // the patch's other end, at least half the patch away, divided out as it is
    std::array<Vector3, 3> BSplineMap::NormalOn(const Patch &patch, double U, double V, size_t order) const {
        const std::vector<PatchRow> all = RowsOf(patch);
        const auto tangent = [&](bool isAlongU) {
            std::vector<PatchRow> rows;
            for (const PatchRow &r : all)
                if (r.row.isAlongU == isAlongU)
                    rows.push_back(r);
            const double x = isAlongU ? V : U;
            if (rows.size() == 2 && std::abs(x - rows[1].at) < std::abs(x - rows[0].at))
                std::swap(rows[0], rows[1]);
            const auto [a, w] = WeightedOn(patch, U, V, order + 1, rows.empty() ? nullptr : &rows[0]);
            const size_t i = isAlongU ? 1 : 0, j = 1 - i;
            std::array<Vector3, 3> g{a[i][j] * w[0][0] - a[0][0] * w[i][j]};
            for (size_t c = 0; order > 0 && c < 2; ++c) {
                const size_t k = c == 0 ? 1 : 0, l = 1 - k;
                g[1 + c] = a[i + k][j + l] * w[0][0] + a[i][j] * w[k][l] - a[k][l] * w[i][j] - a[0][0] * w[i + k][j + l];
            }
            if (!rows.empty())
                for (Vector3 &v : g)
                    v = v * rows[0].side;
            if (rows.size() == 2) {
                const double f = (x - rows[1].at) * rows[1].side;
                const size_t across = isAlongU ? 2 : 1;
                g[across] = g[across] - g[0] * (rows[1].side / f);
                for (Vector3 &v : g)
                    v = v / f;
            }
            return g;
        };
        const std::array<Vector3, 3> u = tangent(true), v = tangent(false);
        std::array<Vector3, 3> out{Cross(u[0], v[0])};
        for (size_t c = 1; order > 0 && c <= 2; ++c)
            out[c] = Cross(u[c], v[0]) + Cross(u[0], v[c]);
        return out;
    }

    std::pair<BSplineMap::Derivatives, BSplineMap::Derivatives> BSplineMap::TangentsOn(const Patch &patch, double U, double V, size_t order) const {
        const std::vector<PatchRow> rows = RowsOf(patch);
        const auto tangent = [&](bool isAlongU) {
            const PatchRow *nearest = nullptr;
            const double x = isAlongU ? V : U;
            for (const PatchRow &r : rows)
                if (r.row.isAlongU == isAlongU && (!nearest || std::abs(x - r.at) < std::abs(x - nearest->at)))
                    nearest = &r;
            const auto [a, w] = WeightedOn(patch, U, V, order + 1, nearest);
            const Derivatives s = weights.empty() ? a : Quotient(a, w, order + 1);
            Derivatives out{};
            for (size_t k = 0; k <= order; ++k)
                for (size_t l = 0; k + l <= order; ++l)
                    out[k][l] = (isAlongU ? s[k + 1][l] : s[k][l + 1]) * (nearest ? nearest->side : 1.0);
            return out;
        };
        return {tangent(true), tangent(false)};
    }

    const std::vector<double> &BSplineMap::URows(size_t uSpan, double U, size_t order) const {
        thread_local std::vector<double> rows;
        const std::vector<std::vector<double>> &d = BasisRows(uKnots, uDegree, uSpan, U, order);
        rows.resize((order + 1) * (uDegree + 1));
        for (size_t k = 0; k <= order; ++k)
            std::copy(d[k].begin(), d[k].begin() + (std::ptrdiff_t)uDegree + 1, rows.begin() + (std::ptrdiff_t)(k * (uDegree + 1)));
        return rows;
    }

    BSplineMap::PoleGrid BSplineMap::Homogeneous() const {
        const size_t n = UCount(), m = VCount();
        PoleGrid g;
        g.stride = m + lanes;
        for (auto *to : {&g.wx, &g.wy, &g.wz, &g.w})
            to->assign(n * g.stride, 0.0);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < m; ++j) {
                const size_t from = i * m + j, at = i * g.stride + j;
                const double weight = weights.empty() ? 1.0 : weights[from];
                g.wx[at] = weight * poles[from].x;
                g.wy[at] = weight * poles[from].y;
                g.wz[at] = weight * poles[from].z;
                g.w[at] = weight;
            }
        return g;
    }

    const BSplineMap::PoleGrid &BSplineMap::HomogeneousPoles() const {
        thread_local PoleGrid made;
        if (poleGrid.stride != 0)
            return poleGrid;
        made = Homogeneous();
        return made;
    }

    BSplineMap::Derivatives BSplineMap::Quotient(const Derivatives &a, const std::array<std::array<double, 5>, 5> &w, size_t order) {
        static constexpr double binomial[5][5] = {{1.0, 0.0, 0.0, 0.0, 0.0}, {1.0, 1.0, 0.0, 0.0, 0.0}, {1.0, 2.0, 1.0, 0.0, 0.0}, {1.0, 3.0, 3.0, 1.0, 0.0},
                                                  {1.0, 4.0, 6.0, 4.0, 1.0}};
        Derivatives s{};
        for (size_t k = 0; k <= order; ++k)
            for (size_t l = 0; k + l <= order; ++l) {
                Vector3 v = a[k][l];
                for (size_t j = 1; j <= l; ++j)
                    v = v - s[k][l - j] * (binomial[l][j] * w[0][j]);
                for (size_t i = 1; i <= k; ++i) {
                    v = v - s[k - i][l] * (binomial[k][i] * w[i][0]);
                    for (size_t j = 1; j <= l; ++j)
                        v = v - s[k - i][l - j] * (binomial[k][i] * binomial[l][j] * w[i][j]);
                }
                s[k][l] = v / w[0][0];
            }
        return s;
    }

    // DerivativesOn's sums on the lanes (U, V) from the homogeneous poles; each lane's quotient rule as DerivativesOn's
    std::array<std::pair<BSplineMap::Derivatives, double>, BSplineMap::lanes> BSplineMap::DerivativesOnLanes(const Patch &patch, const LaneValues &U,
                                                                                                           const LaneValues &V, size_t order) const {
        static_assert(Lanes::Size() == lanes && planex2d::lanes == lanes);
        thread_local std::vector<Lanes> nu, nv;
        const PoleGrid &g = HomogeneousPoles();
        const size_t uSpan = patch.uSpan, vSpan = patch.vSpan, uw = uDegree + 1, vw = vDegree + 1;
        LaneBasis(uKnots, uDegree, uSpan, Lanes(U), order, nu);
        LaneBasis(vKnots, vDegree, vSpan, Lanes(V), order, nv);
        std::array<std::array<LaneVector, 5>, 5> a{};
        std::array<std::array<Lanes, 5>, 5> w;
        for (auto &row : w)
            row.fill(Lanes(0.0));
        for (size_t i = 0; i <= uDegree; ++i) {
            std::array<LaneVector, 5> rowA{};
            std::array<Lanes, 5> rowW;
            rowW.fill(Lanes(0.0));
            for (size_t j = 0; j <= vDegree; ++j) {
                const size_t at = (uSpan - uDegree + i) * g.stride + vSpan - vDegree + j;
                for (size_t l = 0; l <= order; ++l) {
                    const Lanes b = nv[l * vw + j];
                    rowA[l].x = FMA(Lanes(g.wx[at]), b, rowA[l].x);
                    rowA[l].y = FMA(Lanes(g.wy[at]), b, rowA[l].y);
                    rowA[l].z = FMA(Lanes(g.wz[at]), b, rowA[l].z);
                    rowW[l] = FMA(Lanes(g.w[at]), b, rowW[l]);
                }
            }
            for (size_t k = 0; k <= order; ++k)
                for (size_t l = 0; k + l <= order; ++l) {
                    const Lanes b = nu[k * uw + i];
                    a[k][l].x = FMA(rowA[l].x, b, a[k][l].x);
                    a[k][l].y = FMA(rowA[l].y, b, a[k][l].y);
                    a[k][l].z = FMA(rowA[l].z, b, a[k][l].z);
                    w[k][l] = FMA(rowW[l], b, w[k][l]);
                }
        }
        std::array<std::array<std::array<double, lanes>, 4>, 25> stored{};
        for (size_t k = 0; k <= order; ++k)
            for (size_t l = 0; k + l <= order; ++l) {
                std::array<std::array<double, lanes>, 4> &to = stored[k * 5 + l];
                a[k][l].x.Store(to[0].data());
                a[k][l].y.Store(to[1].data());
                a[k][l].z.Store(to[2].data());
                w[k][l].Store(to[3].data());
            }
        std::array<std::pair<Derivatives, double>, lanes> out{};
        for (size_t c = 0; c < lanes; ++c) {
            Derivatives d{};
            std::array<std::array<double, 5>, 5> wc{};
            for (size_t k = 0; k <= order; ++k)
                for (size_t l = 0; k + l <= order; ++l) {
                    const std::array<std::array<double, lanes>, 4> &from = stored[k * 5 + l];
                    d[k][l] = {from[0][c], from[1][c], from[2][c]};
                    wc[k][l] = from[3][c];
                }
            out[c] = weights.empty() ? std::pair{d, 1.0} : std::pair{Quotient(d, wc, order), wc[0][0]};
        }
        return out;
    }

    // a short last chunk's free lanes repeat its last point
    std::vector<std::pair<BSplineMap::Derivatives, double>> BSplineMap::DerivativesOn(const Patch &patch, const std::vector<Vertex> &at, size_t order) const {
        std::vector<std::pair<Derivatives, double>> out;
        out.reserve(at.size());
        for (size_t c = 0; c < at.size(); c += lanes) {
            LaneValues U, V;
            for (size_t k = 0; k < lanes; ++k) {
                const Vertex &p = at[std::min(c + k, at.size() - 1)];
                U[k] = p.x;
                V[k] = p.y;
            }
            const std::array<std::pair<Derivatives, double>, lanes> d = DerivativesOnLanes(patch, U, V, order);
            for (size_t k = 0; k < lanes && c + k < at.size(); ++k)
                out.push_back(d[k]);
        }
        return out;
    }

    // a sum of the n = (p + 1)(q + 1) basis products is within g = (n + 4 (p + q)) eps of the sum of their magnitudes
    // (n roundings of the sum, the basis values' own: A2.3 takes at most 2 operations per degree in each direction); the
    // quotient rule's terms carry their factors' bounds, each step's (k + 1)(l + 1) subtractions and division one eps each
    BSplineMap::Rounding BSplineMap::RoundingOn(const Patch &patch, double U, double V, size_t order) const {
        static constexpr double binomial[5][5] = {{1.0, 0.0, 0.0, 0.0, 0.0}, {1.0, 1.0, 0.0, 0.0, 0.0}, {1.0, 2.0, 1.0, 0.0, 0.0}, {1.0, 3.0, 3.0, 1.0, 0.0},
                                                  {1.0, 4.0, 6.0, 4.0, 1.0}};
        const double eps = std::numeric_limits<double>::epsilon();
        const size_t m = VCount(), uSpan = patch.uSpan, vSpan = patch.vSpan, uw = uDegree + 1;
        const std::vector<double> &nu = URows(uSpan, U, order);
        const std::vector<std::vector<double>> &nv = BasisRows(vKnots, vDegree, vSpan, V, order);
        const double g = (double)((uDegree + 1) * (vDegree + 1) + 4 * (uDegree + vDegree)) * eps;
        std::array<std::array<double, 5>, 5> a{}, w{};
        double weight = 0.0;
        for (size_t i = 0; i <= uDegree; ++i)
            for (size_t j = 0; j <= vDegree; ++j) {
                const size_t at = (uSpan - uDegree + i) * m + vSpan - vDegree + j;
                const double wt = weights.empty() ? 1.0 : weights[at], size = Norm(poles[at]) * wt;
                weight += wt * nu[i] * nv[0][j];
                for (size_t k = 0; k <= order; ++k)
                    for (size_t l = 0; k + l <= order; ++l) {
                        const double b = std::abs(nu[k * uw + i] * nv[l][j]);
                        a[k][l] += b * size;
                        w[k][l] += b * wt;
                    }
            }
        Rounding out;
        out.relative = g;
        if (weights.empty()) {
            out.size = a;
            return out;
        }
        out.weight = weight;
        std::array<std::array<double, 5>, 5> error{};
        for (size_t k = 0; k <= order; ++k)
            for (size_t l = 0; k + l <= order; ++l) {
                const double step = g + (double)((k + 1) * (l + 1) + 1) * eps;
                double size = a[k][l], e = step * a[k][l];
                for (size_t i = 0; i <= k; ++i)
                    for (size_t j = 0; j <= l; ++j)
                        if (i + j > 0) {
                            const double c = binomial[k][i] * binomial[l][j] * w[i][j];
                            size += c * out.size[k - i][l - j];
                            e += c * (step * out.size[k - i][l - j] + error[k - i][l - j]);
                        }
                out.size[k][l] = size / weight;
                error[k][l] = e / weight + g * out.size[k][l];
                if (out.size[k][l] > 0.0)
                    out.relative = std::max(out.relative, error[k][l] / out.size[k][l]);
            }
        return out;
    }

    // on the spans that hold (inU, inV) (a point on a knot line lies on two). A closed direction's value past its range a
    // turn back into it (a face's picture moved a turn across its seam), (U, V) turned with (inU, inV)
    BSplineMap::Derivatives BSplineMap::DerivativesAt(double U, double V, size_t order, double inU, double inV) const {
        const auto [patch, at] = PatchAt(U, V, inU, inV);
        return DerivativesOn(patch, at.x, at.y, order).first;
    }

    std::pair<BSplineMap::Patch, Vertex> BSplineMap::PatchAt(double U, double V, double inU, double inV) const {
        const auto turn = [](double x, bool isClosed, double first, double last) {
            return isClosed && (x < first || x > last) ? -(last - first) * std::floor((x - first) / (last - first)) : 0.0;
        };
        const double uTurn = turn(inU, isUClosed, uKnots[uDegree], uKnots[UCount()]), vTurn = turn(inV, isVClosed, vKnots[vDegree], vKnots[VCount()]);
        Patch patch;
        patch.uSpan = SpanOf(uKnots, uDegree, UCount(), inU + uTurn);
        patch.vSpan = SpanOf(vKnots, vDegree, VCount(), inV + vTurn);
        return {patch, Vertex{U + uTurn, V + vTurn}};
    }

    Vector3 BSplineMap::ToXYZ(const Vertex &uv) const { return DerivativesAt(uv.x / uScale, uv.y / vScale, 0, uv.x / uScale, uv.y / vScale)[0][0]; }

    // along S_u x S_v, as every map's
    Vector3 BSplineMap::Normal(const Vertex &uv) const {
        // on a pole row S_U is 0 (S_V on a row along V): the limit from inside, its derivative across the row in its place
        // (a point on it to the last digits of its place: beside it by less S_U is the poles' rounding alone)
        for (const PoleRow &r : poleRows) {
            const double low = r.isAlongU ? vScale * vKnots[vDegree] : uScale * uKnots[uDegree], high = r.isAlongU ? vScale * vKnots[VCount()] : uScale * uKnots[UCount()];
            if (std::abs((r.isAlongU ? uv.y : uv.x) - r.at) <= 4.0 * std::numeric_limits<double>::epsilon() * (std::abs(low) + std::abs(high))) {
                const Derivatives d = r.isAlongU ? DerivativesAt(uv.x / uScale, r.at / vScale, 2) : DerivativesAt(r.at / uScale, uv.y / vScale, 2);
                const bool isLow = r.at == low;
                return Normalized(r.isAlongU ? Cross(d[1][1], d[0][1]) : Cross(d[1][0], d[1][1])) * (isLow ? 1.0 : -1.0);
            }
        }
        const Derivatives d = DerivativesAt(uv.x / uScale, uv.y / vScale, 1, uv.x / uScale, uv.y / vScale);
        return Normalized(Cross(d[1][0], d[0][1]));
    }

    SurfacePartials BSplineMap::Partials(const Vertex &uv) const { return Partials(uv, uv); }

    SurfacePartials BSplineMap::Partials(const Vertex &uv, const Vertex &inside) const {
        return PartialsAt(uv.x / uScale, uv.y / vScale, inside.x / uScale, inside.y / vScale);
    }

    // per direction the span holding toward where uv lies on it within its rounding (uv a rounding past a knot toward is
    // short of), else the span a last bit from uv towards toward (toward spans away)
    SurfacePartials BSplineMap::PartialsOnSide(const Vertex &uv, const Vertex &toward) const {
        const double U = uv.x / uScale, V = uv.y / vScale, inU = toward.x / uScale, inV = toward.y / vScale;
        const auto [patch, at] = PatchAt(U, V, inU, inV);
        const auto isOn = [](double x, double lo, double hi) {
            const double r = 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + std::max(std::abs(lo), std::abs(hi)));
            return x >= lo - r && x <= hi + r;
        };
        const bool isOnU = isOn(at.x, uKnots[patch.uSpan], uKnots[patch.uSpan + 1]), isOnV = isOn(at.y, vKnots[patch.vSpan], vKnots[patch.vSpan + 1]);
        return PartialsAt(U, V, isOnU ? inU : std::nextafter(U, inU), isOnV ? inV : std::nextafter(V, inV));
    }

    SurfacePartials BSplineMap::PartialsAt(double U, double V, double insideU, double insideV) const {
        const Derivatives d = DerivativesAt(U, V, 3, insideU, insideV);
        const double iu = 1.0 / uScale, iv = 1.0 / vScale;
        return {d[1][0] * iu,
                d[0][1] * iv,
                d[2][0] * (iu * iu),
                d[1][1] * (iu * iv),
                d[0][2] * (iv * iv),
                d[3][0] * (iu * iu * iu),
                d[2][1] * (iu * iu * iv),
                d[1][2] * (iu * iv * iv),
                d[0][3] * (iv * iv * iv)};
    }

    double BSplineMap::AreaElement(const Vertex &uv) const {
        const Derivatives d = DerivativesAt(uv.x / uScale, uv.y / vScale, 1, uv.x / uScale, uv.y / vScale);
        return Norm(Cross(d[1][0], d[0][1])) / (uScale * vScale);
    }

    std::tuple<Vector3, Vector3, double> BSplineMap::PointNormalArea(const Vertex &uv) const {
        const Derivatives d = DerivativesAt(uv.x / uScale, uv.y / vScale, 1, uv.x / uScale, uv.y / vScale);
        const Vector3 n = Cross(d[1][0], d[0][1]);
        return {d[0][0], Normalized(n), Norm(n) / (uScale * vScale)};
    }

    // a chunk's lanes all on one patch: its spans, else each point its own DerivativesAt
    std::vector<std::tuple<Vector3, Vector3, double>> BSplineMap::PointNormalArea(const std::vector<Vertex> &uv) const {
        std::vector<std::tuple<Vector3, Vector3, double>> out;
        for (size_t c = 0; c < uv.size(); c += lanes) {
            std::array<Patch, lanes> patch;
            LaneValues U, V;
            bool isOnePatch = true;
            for (size_t k = 0; k < lanes; ++k) {
                const Vertex &p = uv[std::min(c + k, uv.size() - 1)];
                const auto [onto, at] = PatchAt(p.x / uScale, p.y / vScale, p.x / uScale, p.y / vScale);
                patch[k] = onto;
                U[k] = at.x;
                V[k] = at.y;
                isOnePatch = isOnePatch && onto.uSpan == patch[0].uSpan && onto.vSpan == patch[0].vSpan;
            }
            std::array<Derivatives, lanes> d;
            if (isOnePatch)
                for (size_t k = 0; const std::pair<Derivatives, double> &x : DerivativesOnLanes(patch[0], U, V, 1))
                    d[k++] = x.first;
            else
                for (size_t k = 0; k < lanes; ++k)
                    d[k] = DerivativesOn(patch[k], U[k], V[k], 1).first;
            for (size_t k = 0; k < lanes && c + k < uv.size(); ++k) {
                const Vector3 n = Cross(d[k][1][0], d[k][0][1]);
                const double area = Norm(n);
                // on a pole row no normal and no area
                out.push_back({d[k][0][0], area > 0.0 ? Normalized(n) : Vector3{}, area / (uScale * vScale)});
            }
        }
        return out;
    }

    // each knot span's Bezier poles: every knot value of the range brought to multiplicity p by `InsertKnot`, on the
    // homogeneous poles (w P, w) along U on each column, then along V on each row. An inserted pole is a q_i + (1 - a) q_i-1,
    // a from three roundings: within 10 eps of the largest |q| (a, 1 - a, the two products and the sum), the convex
    // combinations carrying earlier errors unchanged. After L insertions (and the products w P) the homogeneous poles are
    // within e = (L + 1) 10 eps of the largest coordinate or weight, a point x = P / w within (e_P + |x| e_w) / (w - e_w) +
    // eps |x|. A weight not above its error: the local poles' box, no fat plane. The fat plane along the Bezier net's corner
    // diagonals' cross product, each projection to 3 eps |n|_1 |x|
    BSplineMap::Refined BSplineMap::RefinedPoles() const {
        const double eps = std::numeric_limits<double>::epsilon();
        const size_t n = UCount(), m = VCount();
        std::vector<Vector3> h(poles.size());
        std::vector<double> w = weights.empty() ? std::vector<double>(poles.size(), 1.0) : weights;
        double size = 0.0, heaviest = 0.0;
        for (size_t k = 0; k < poles.size(); ++k) {
            h[k] = poles[k] * w[k];
            size = std::max({size, std::abs(h[k].x), std::abs(h[k].y), std::abs(h[k].z)});
            heaviest = std::max(heaviest, std::abs(w[k]));
        }
        size_t insertions = 0;
        const auto refine = [&](std::vector<double> t, size_t p, std::vector<Vector3> &q, std::vector<double> &qw) {
            std::vector<double> values(t.begin() + (std::ptrdiff_t)p, t.begin() + (std::ptrdiff_t)q.size() + 1);
            values.erase(std::unique(values.begin(), values.end()), values.end());
            size_t inserted = 0;
            for (const double x : values)
                while ((size_t)std::count(t.begin(), t.end(), x) < p) {
                    std::vector<double> tw = t;
                    InsertKnot(tw, qw, p, x);
                    InsertKnot(t, q, p, x);
                    ++inserted;
                }
            return std::pair{std::move(t), inserted};
        };
        Refined out;
        std::vector<std::vector<Vector3>> columns(m);
        std::vector<std::vector<double>> columnWeights(m);
        for (size_t j = 0; j < m; ++j) {
            for (size_t i = 0; i < n; ++i) {
                columns[j].push_back(h[i * m + j]);
                columnWeights[j].push_back(w[i * m + j]);
            }
            std::tie(out.tU, insertions) = refine(uKnots, uDegree, columns[j], columnWeights[j]);
        }
        const size_t n2 = columns[0].size();
        out.rows.resize(n2);
        out.rowWeights.resize(n2);
        size_t alongV = 0;
        for (size_t i = 0; i < n2; ++i) {
            for (size_t j = 0; j < m; ++j) {
                out.rows[i].push_back(columns[j][i]);
                out.rowWeights[i].push_back(columnWeights[j][i]);
            }
            std::tie(out.tV, alongV) = refine(vKnots, vDegree, out.rows[i], out.rowWeights[i]);
        }
        const double e = (double)(insertions + alongV + 1) * 10.0 * eps;
        out.error = e * size;
        out.weightError = e * heaviest;
        return out;
    }

    std::vector<BSplineMap::BezierNet> BSplineMap::BezierNets() const {
        const Refined refined = RefinedPoles();
        std::vector<BezierNet> out;
        for (const Patch &patch : Patches()) {
            const size_t r = (size_t)(std::upper_bound(refined.tU.begin(), refined.tU.end(), patch.U0) - refined.tU.begin()) - 1 - uDegree;
            const size_t c = (size_t)(std::upper_bound(refined.tV.begin(), refined.tV.end(), patch.V0) - refined.tV.begin()) - 1 - vDegree;
            BezierNet net{{}, {}, refined.error, refined.weightError};
            for (size_t a = 0; a <= uDegree; ++a)
                for (size_t b = 0; b <= vDegree; ++b) {
                    net.p.push_back(refined.rows[r + a][c + b]);
                    net.w.push_back(refined.rowWeights[r + a][c + b]);
                }
            out.push_back(std::move(net));
        }
        return out;
    }

    std::vector<BSplineMap::Patch> BSplineMap::Spans() const {
        const double eps = std::numeric_limits<double>::epsilon();
        const size_t n = UCount(), m = VCount();
        const Refined refined = RefinedPoles();
        const std::vector<double> &tU = refined.tU, &tV = refined.tV;
        const std::vector<std::vector<Vector3>> &rows = refined.rows;
        const std::vector<std::vector<double>> &rowWeights = refined.rowWeights;
        const double ep = refined.error, ew = refined.weightError;
        std::vector<Patch> out;
        for (size_t i = uDegree; i < n; ++i)
            for (size_t j = vDegree; j < m && uKnots[i] < uKnots[i + 1]; ++j) {
                if (vKnots[j] == vKnots[j + 1])
                    continue;
                Patch patch{i, j, uKnots[i], uKnots[i + 1], vKnots[j], vKnots[j + 1], {}, {}, {}, {}, 0.0, 0.0, {}};
                for (size_t k = 0; k < 4; ++k) {
                    const Lifted l = LiftedAt(patch, k < 2 ? patch.U0 : patch.U1, k % 2 == 0 ? patch.V0 : patch.V1, 0);
                    patch.corners[k] = l.p[0] / l.w[0];
                }
                for (size_t a = i - uDegree; a <= i; ++a)
                    for (size_t b = j - vDegree; b <= j; ++b)
                        patch.box.Grow(poles[a * m + b]);
                patch.hull = patch.box;
                patch.borders.fill(patch.box);
                const size_t r = (size_t)(std::upper_bound(tU.begin(), tU.end(), patch.U0) - tU.begin()) - 1 - uDegree;
                const size_t c = (size_t)(std::upper_bound(tV.begin(), tV.end(), patch.V0) - tV.begin()) - 1 - vDegree;
                double lightest = std::numeric_limits<double>::infinity(), largest = 0.0;
                for (size_t a = 0; a <= uDegree; ++a)
                    for (size_t b = 0; b <= vDegree; ++b) {
                        lightest = std::min(lightest, rowWeights[r + a][c + b]);
                        const Vector3 x = rows[r + a][c + b] / rowWeights[r + a][c + b];
                        largest = std::max({largest, std::abs(x.x), std::abs(x.y), std::abs(x.z)});
                    }
                if (lightest - ew <= 0.0) {
                    out.push_back(patch);
                    continue;
                }
                const double grow = (ep + largest * ew) / (lightest - ew) + eps * largest;
                const Vector3 g{grow, grow, grow};
                const auto at = [&](size_t a, size_t b) { return rows[r + a][c + b] / rowWeights[r + a][c + b]; };
                const auto clipped = [&](BBox3 b) {
                    b.lo = Vector3{std::max(b.lo.x - g.x, patch.box.lo.x), std::max(b.lo.y - g.y, patch.box.lo.y), std::max(b.lo.z - g.z, patch.box.lo.z)};
                    b.hi = Vector3{std::min(b.hi.x + g.x, patch.box.hi.x), std::min(b.hi.y + g.y, patch.box.hi.y), std::min(b.hi.z + g.z, patch.box.hi.z)};
                    return b;
                };
                BBox3 hull;
                std::array<BBox3, 4> borders;
                for (size_t a = 0; a <= uDegree; ++a)
                    for (size_t b = 0; b <= vDegree; ++b) {
                        const Vector3 x = at(a, b);
                        hull.Grow(x);
                        if (b == 0 || b == vDegree)
                            borders[b == 0 ? 0 : 1].Grow(x);
                        if (a == 0 || a == uDegree)
                            borders[a == 0 ? 2 : 3].Grow(x);
                    }
                patch.hull = clipped(hull);
                for (size_t k = 0; k < 4; ++k)
                    patch.borders[k] = clipped(borders[k]);
                const Vector3 normal = Cross(at(uDegree, vDegree) - at(0, 0), at(0, vDegree) - at(uDegree, 0));
                if (Norm(normal) > 0.0) {
                    patch.normal = Normalized(normal);
                    patch.low = std::numeric_limits<double>::infinity();
                    patch.high = -patch.low;
                    for (size_t a = 0; a <= uDegree; ++a)
                        for (size_t b = 0; b <= vDegree; ++b) {
                            const double d = Dot(patch.normal, at(a, b));
                            patch.low = std::min(patch.low, d);
                            patch.high = std::max(patch.high, d);
                        }
                    const double slack = (std::abs(patch.normal.x) + std::abs(patch.normal.y) + std::abs(patch.normal.z)) * (grow + 3.0 * eps * largest);
                    patch.low -= slack;
                    patch.high += slack;
                }
                out.push_back(patch);
            }
        return out;
    }

    // each node the expression `BoxSearch` samples a box with, on the patch grown by an eighth each way as its first step
    // grows the whole box: the same doubles, so a curve search on the patch reads its first grid from here
    std::vector<BSplineMap::LiftedGrid> BSplineMap::FirstGrids() const {
        std::vector<LiftedGrid> out;
        const auto nodes = [](double lo0, double hi0, size_t d) {
            const double grown = 0.125 * (hi0 - lo0), lo = lo0 - grown, hi = hi0 + grown;
            std::vector<double> x;
            for (size_t i = 0; i <= d; ++i)
                x.push_back(0.5 * (lo + hi) + (d == 0 ? 0.0 : 0.5 * (hi - lo) * std::cos(std::numbers::pi * (double)i / (double)d)));
            return x;
        };
        for (const Patch &patch : spans) {
            LiftedGrid g{nodes(patch.U0, patch.U1, uDegree), nodes(patch.V0, patch.V1, vDegree), {}};
            std::vector<Vertex> points;
            for (const double y : g.v)
                for (const double x : g.u)
                    points.push_back({x, y});
            g.lifted = LiftedAt(patch, points, 0);
            out.push_back(std::move(g));
        }
        return out;
    }

    // b's corners projected: each coordinate's smaller and larger product summed, to 3 eps |n|_1 of b's largest coordinate
    bool BSplineMap::Patch::IsClearOf(const BBox3 &b, double margin) const {
        const double l1 = std::abs(normal.x) + std::abs(normal.y) + std::abs(normal.z);
        if (l1 == 0.0)
            return false;
        const double lo = std::min(normal.x * b.lo.x, normal.x * b.hi.x) + std::min(normal.y * b.lo.y, normal.y * b.hi.y) + std::min(normal.z * b.lo.z, normal.z * b.hi.z);
        const double hi = std::max(normal.x * b.lo.x, normal.x * b.hi.x) + std::max(normal.y * b.lo.y, normal.y * b.hi.y) + std::max(normal.z * b.lo.z, normal.z * b.hi.z);
        const double largest = std::max({std::abs(b.lo.x), std::abs(b.lo.y), std::abs(b.lo.z), std::abs(b.hi.x), std::abs(b.hi.y), std::abs(b.hi.z)});
        const double slack = l1 * (margin + 3.0 * std::numeric_limits<double>::epsilon() * largest);
        return hi + slack < low || lo - slack > high;
    }

    // equal by knowing: the rows' poles compared exactly
    std::vector<BSplineMap::PoleRow> BSplineMap::PoleRows() const {
        const size_t n = UCount(), m = VCount();
        std::vector<PoleRow> out;
        for (const size_t i : {size_t{0}, n - 1}) {
            bool isOne = true;
            for (size_t j = 1; j < m && isOne; ++j)
                isOne = poles[i * m + j] == poles[i * m];
            if (isOne)
                out.push_back({poles[i * m], false, uScale * uKnots[i == 0 ? uDegree : n]});
        }
        for (const size_t j : {size_t{0}, m - 1}) {
            bool isOne = true;
            for (size_t i = 1; i < n && isOne; ++i)
                isOne = poles[i * m + j] == poles[j];
            if (isOne)
                out.push_back({poles[j], true, vScale * vKnots[j == 0 ? vDegree : m]});
        }
        return out;
    }

    BSplineMap::Lifted BSplineMap::LiftedAt(const Patch &patch, double U, double V, size_t order) const {
        static const Timer sampling("planex brep B-spline samples", false);
        Region timed(sampling);
        const size_t m = VCount(), uw = uDegree + 1;
        const std::vector<double> &nu = URows(patch.uSpan, U, order);
        const std::vector<std::vector<double>> &nv = BasisRows(vKnots, vDegree, patch.vSpan, V, order);
        Lifted out;
        for (size_t i = 0; i <= uDegree; ++i)
            for (size_t j = 0; j <= vDegree; ++j) {
                const size_t at = (patch.uSpan - uDegree + i) * m + patch.vSpan - vDegree + j;
                const double weight = weights.empty() ? 1.0 : weights[at];
                const double b[3] = {nu[i] * nv[0][j], order > 0 ? nu[uw + i] * nv[0][j] : 0.0, order > 0 ? nu[i] * nv[1][j] : 0.0};
                for (size_t k = 0; k <= 2 * order; ++k) {
                    out.p[k] = out.p[k] + poles[at] * (weight * b[k]);
                    out.w[k] += weight * b[k];
                }
            }
        if (order > 0 && !poleRows.empty() && !RowsOf(patch).empty()) {
            out.atPole = this;
            out.patch = &patch;
            out.uv = {U, V};
        }
        return out;
    }

    namespace {

        // [k][i]: basis function i's coefficient of Newton's form at the nodes `at`, from its Taylor series at the first: with t_n its n-th
        // coefficient there and g(y) = sum t_n y^(n - 1), g(b - a) and the divided difference of g between x - a and b - a
        std::array<std::vector<double>, 3> NewtonRows(const std::vector<double> &knots, size_t p, size_t span, const std::vector<double> &at, double x) {
            std::array<std::vector<double>, 3> out;
            const std::vector<std::vector<double>> &rows = BasisRows(knots, p, span, at.empty() ? x : at.front(), at.empty() ? 0 : p);
            out[0].assign(rows[0].begin(), rows[0].begin() + (std::ptrdiff_t)p + 1);
            if (at.empty())
                return out;
            const double s = x - at[0], h = at.size() > 1 ? at[1] - at[0] : s;
            for (size_t k = 1; k <= at.size(); ++k)
                out[k].assign(p + 1, 0.0);
            // hPower: h^(n - 1); between: the sum of s^i h^j over i + j = n - 2
            double factorial = 1.0, hPower = 1.0, sPower = 1.0, between = 0.0;
            for (size_t n = 1; n <= p; ++n) {
                factorial *= (double)n;
                for (size_t i = 0; i <= p; ++i) {
                    out[1][i] += rows[n][i] / factorial * hPower;
                    if (at.size() > 1)
                        out[2][i] += rows[n][i] / factorial * between;
                }
                between = between * h + sPower;
                hPower *= h;
                sPower *= s;
            }
            return out;
        }

    }

    BSplineMap::NewtonPoint BSplineMap::NewtonAt(const Patch &patch, const std::vector<double> &atU, const std::vector<double> &atV, double U, double V) const {
        const std::array<std::vector<double>, 3> nu = NewtonRows(uKnots, uDegree, patch.uSpan, atU, U), nv = NewtonRows(vKnots, vDegree, patch.vSpan, atV, V);
        const size_t m = VCount();
        NewtonPoint out;
        for (size_t i = 0; i <= uDegree; ++i)
            for (size_t j = 0; j <= vDegree; ++j) {
                const size_t at = (patch.uSpan - uDegree + i) * m + patch.vSpan - vDegree + j;
                const double weight = weights.empty() ? 1.0 : weights[at];
                for (size_t k = 0; k <= atU.size(); ++k)
                    for (size_t l = 0; l <= atV.size(); ++l) {
                        const double b = weight * nu[k][i] * nv[l][j];
                        out.p[k][l] = out.p[k][l] + poles[at] * b;
                        out.w[k][l] += b;
                    }
            }
        return out;
    }

    // LiftedAt's sums on the lanes (U, V) from the homogeneous poles
    std::array<BSplineMap::Lifted, BSplineMap::lanes> BSplineMap::LiftedOnLanes(const Patch &patch, const LaneValues &U, const LaneValues &V,
                                                                              size_t order) const {
        static const Timer sampling("planex brep B-spline sample lanes", false);
        Region timed(sampling);
        thread_local std::vector<Lanes> nu, nv;
        const PoleGrid &g = HomogeneousPoles();
        const size_t uw = uDegree + 1, vw = vDegree + 1;
        LaneBasis(uKnots, uDegree, patch.uSpan, Lanes(U), order, nu);
        LaneBasis(vKnots, vDegree, patch.vSpan, Lanes(V), order, nv);
        std::array<LaneVector, 3> p{};
        std::array<Lanes, 3> w{Lanes(0.0), Lanes(0.0), Lanes(0.0)};
        for (size_t i = 0; i <= uDegree; ++i)
            for (size_t j = 0; j <= vDegree; ++j) {
                const size_t at = (patch.uSpan - uDegree + i) * g.stride + patch.vSpan - vDegree + j;
                const Lanes b[3] = {nu[i] * nv[j], order > 0 ? nu[uw + i] * nv[j] : Lanes(0.0), order > 0 ? nu[i] * nv[vw + j] : Lanes(0.0)};
                for (size_t k = 0; k <= 2 * order; ++k) {
                    p[k].x = FMA(Lanes(g.wx[at]), b[k], p[k].x);
                    p[k].y = FMA(Lanes(g.wy[at]), b[k], p[k].y);
                    p[k].z = FMA(Lanes(g.wz[at]), b[k], p[k].z);
                    w[k] = FMA(Lanes(g.w[at]), b[k], w[k]);
                }
            }
        std::array<std::array<double, lanes>, 12> stored{};
        for (size_t k = 0; k <= 2 * order; ++k) {
            p[k].x.Store(stored[4 * k].data());
            p[k].y.Store(stored[4 * k + 1].data());
            p[k].z.Store(stored[4 * k + 2].data());
            w[k].Store(stored[4 * k + 3].data());
        }
        std::array<Lifted, lanes> out{};
        for (size_t c = 0; c < lanes; ++c)
            for (size_t k = 0; k <= 2 * order; ++k) {
                out[c].p[k] = {stored[4 * k][c], stored[4 * k + 1][c], stored[4 * k + 2][c]};
                out[c].w[k] = stored[4 * k + 3][c];
            }
        if (order > 0 && !poleRows.empty() && !RowsOf(patch).empty())
            for (size_t c = 0; c < lanes; ++c) {
                out[c].atPole = this;
                out[c].patch = &patch;
                out[c].uv = {U[c], V[c]};
            }
        return out;
    }

    std::vector<BSplineMap::Lifted> BSplineMap::LiftedAt(const Patch &patch, const std::vector<Vertex> &at, size_t order) const {
        std::vector<Lifted> out;
        out.reserve(at.size());
        for (size_t c = 0; c < at.size(); c += lanes) {
            LaneValues U, V;
            for (size_t k = 0; k < lanes; ++k) {
                U[k] = at[std::min(c + k, at.size() - 1)].x;
                V[k] = at[std::min(c + k, at.size() - 1)].y;
            }
            const std::array<Lifted, lanes> l = LiftedOnLanes(patch, U, V, order);
            out.insert(out.end(), l.begin(), l.begin() + (std::ptrdiff_t)std::min(lanes, at.size() - c));
        }
        return out;
    }

    bool BSplineMap::IsSame(const BSplineMap &o) const {
        return uDegree == o.uDegree && vDegree == o.vDegree && uKnots == o.uKnots && vKnots == o.vKnots && poles == o.poles && weights == o.weights &&
               isUClosed == o.isUClosed && isVClosed == o.isVClosed;
    }

    bool BSplineMap::Meet(size_t j, const Crossing &a, const Crossing &b) const {
        if (a.lo[j] <= b.hi[j] && b.lo[j] <= a.hi[j])
            return true;
        if (j == 0 || !(j == 1 ? isUClosed : isVClosed))
            return false;
        const std::vector<double> &t = j == 1 ? uKnots : vKnots;
        const double start = t[j == 1 ? uDegree : vDegree], end = t[j == 1 ? UCount() : VCount()];
        return (a.Holds(j, start) && b.Holds(j, end)) || (a.Holds(j, end) && b.Holds(j, start));
    }

    bool BSplineMap::IsOneCrossing(const Crossing &a, const Crossing &b) const {
        for (size_t j = 1; j <= 2; ++j) {
            const std::vector<double> &t = j == 1 ? uKnots : vKnots;
            const size_t p = j == 1 ? uDegree : vDegree, n = j == 1 ? UCount() : VCount();
            bool isOnOne = !(a.lo[j] <= b.hi[j] && b.lo[j] <= a.hi[j]) && Meet(j, a, b);
            for (size_t k = p; k <= n && !isOnOne; ++k)
                isOnOne = a.Holds(j, t[k]) && b.Holds(j, t[k]);
            if (isOnOne && Meet(0, a, b) && Meet(3 - j, a, b))
                return true;
        }
        return false;
    }

    size_t BSplineMap::FootSystem::Degree(size_t e, size_t j) const {
        const bool isRational = !map.weights.empty();
        const size_t own = j == 0 ? map.uDegree : map.vDegree;
        if (e == j)
            return isRational ? 3 * own - 1 : 2 * own - 1;
        return isRational ? 3 * own : 2 * own;
    }

    double BSplineMap::FootSystem::Value(size_t e, const std::vector<double> &x) const {
        const Lifted l = map.LiftedAt(patch, x[0], x[1], 1);
        return Dot(l.p[0] - p * l.w[0], l.p[e + 1] * l.w[0] - l.p[0] * l.w[e + 1]);
    }

    std::vector<std::vector<double>> BSplineMap::FootSystem::Grid(const std::vector<std::vector<double>> &nodes) const {
        const size_t nu = nodes[0].size(), nv = nodes[1].size();
        std::vector<Vertex> points;
        for (size_t b = 0; b < nv; ++b)
            for (size_t a = 0; a < nu; ++a)
                points.push_back({nodes[0][a], nodes[1][b]});
        const std::vector<Lifted> lifted = map.LiftedAt(patch, points, 1);
        std::vector<std::vector<double>> out(2, std::vector<double>(nu * nv));
        for (size_t b = 0; b < nv; ++b)
            for (size_t a = 0; a < nu; ++a) {
                const Lifted &l = lifted[a + nu * b];
                const Vector3 d = l.p[0] - p * l.w[0];
                for (size_t e = 0; e < 2; ++e)
                    out[e][a + nu * b] = Dot(d, l.p[e + 1] * l.w[0] - l.p[0] * l.w[e + 1]);
            }
        return out;
    }

    // the foot of p: the patches' corners first (a point on one, as on a pole row all of whose poles are one, taken there),
    // then on each patch, nearest first while its poles' hull lies no farther than the best so far, every point where
    // (S - p).S_U = (S - p).S_V = 0 by the box search, then (p not yet on the surface) on each of its borders not on a pole
    // row (one point: its corners) every point where the slope along the border is across S - p (one unknown), the nearest
    // kept. Where the search cannot end (p equally far from a whole curve of the surface: a sphere's centre) any of its
    // nearest points is the foot: the boxes it left the best of them. A point found by Newton on the nearest patches first
    // bounds how far to ask, no more
    Vertex BSplineMap::ToUV(const Vector3 &p) const { return *FootWithin(p, std::numeric_limits<double>::infinity()); }

    std::optional<Vertex> BSplineMap::FootWithin(const Vector3 &p, double reach) const {
        static const Timer timing("planex brep ToUV", false), cornering("planex brep ToUV corners", false), ordering("planex brep ToUV order", false);
        Region timed(timing);
        std::optional<Region> phase(std::in_place, cornering);
        constexpr size_t budget = 4096;
        const std::vector<Patch> computed = spans.empty() ? Spans() : std::vector<Patch>{};
        const std::vector<Patch> &patches = spans.empty() ? computed : spans;
        double U = 0.0, V = 0.0, nearest = std::numeric_limits<double>::infinity();
        // the patch of the nearest the searches found: polished after (`FootPolished`) where it lies off p beyond rounding
        // (the search's own polish on its forms stalls on a high degree: 1e-9 off along V of a degree 15 patch, 2.8e-6 in
        // space, a point of the surface then read as off it)
        const Patch *at = nullptr;
        const auto keep = [&](const Vector3 &x, double a, double b) {
            if (const double d = Norm(x - p); d < nearest) {
                nearest = d;
                U = a;
                V = b;
                at = nullptr;
                return true;
            }
            return false;
        };
        const auto take = [&](const Patch &patch, double a, double b) {
            const Lifted l = LiftedAt(patch, a, b, 0);
            if (keep(l.p[0] / l.w[0], a, b))
                at = &patch;
        };
        for (const Patch &patch : patches)
            for (size_t k = 0; k < 4; ++k)
                keep(patch.corners[k], k < 2 ? patch.U0 : patch.U1, k % 2 == 0 ? patch.V0 : patch.V1);
        const auto boxDistance = [&](const BBox3 &box) {
            const Vector3 d{std::max({box.lo.x - p.x, 0.0, p.x - box.hi.x}), std::max({box.lo.y - p.y, 0.0, p.y - box.hi.y}),
                            std::max({box.lo.z - p.z, 0.0, p.z - box.hi.z})};
            return Norm(d);
        };
        phase.emplace(ordering);
        std::vector<size_t> order(patches.size());
        std::iota(order.begin(), order.end(), size_t{0});
        std::vector<double> away;
        for (const Patch &patch : patches)
            away.push_back(boxDistance(patch.hull));
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return away[a] < away[b]; });
        const double rounding = 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(p));
        // a point of the surface by Newton on the nearest patches: the foot lies no farther, so only the patches as near are searched. It is no
        // answer itself: the search's own digits stay
        double bound = std::min(nearest, reach);
        for (size_t i = 0; i < std::min(order.size(), size_t{4}) && bound > rounding && away[order[i]] <= bound; ++i) {
            const Patch &patch = patches[order[i]];
            const auto share = [&](const Vector3 &to) {
                const Vector3 d = to - patch.corners[0];
                const double length = Dot(d, d);
                return length > 0.0 ? std::clamp(Dot(p - patch.corners[0], d) / length, 0.0, 1.0) : 0.5;
            };
            const Vertex foot = FootPolished(patch, p, {std::lerp(patch.U0, patch.U1, share(patch.corners[2])), std::lerp(patch.V0, patch.V1, share(patch.corners[1]))});
            const Lifted l = LiftedAt(patch, foot.x, foot.y, 0);
            bound = std::min(bound, Norm(l.p[0] / l.w[0] - p));
        }
        bound = bound * (1.0 + 1e-9) + rounding;
        BBox3 point;
        point.Grow(p);
        phase.reset();
        const std::vector<PoleRow> computedRows = spans.empty() ? PoleRows() : std::vector<PoleRow>{};
        const std::vector<PoleRow> &rows = spans.empty() ? computedRows : poleRows;
        for (const size_t k : order) {
            const Patch &patch = patches[k];
            if (nearest <= rounding || away[k] > std::min(nearest, bound))
                break;
            if (patch.IsClearOf(point, bound))
                continue;
            const FootSystem system{*this, patch, p};
            const ssi::BoxSearch<FootSystem>::Found found = ssi::BoxSearch<FootSystem>(system, {patch.U0, patch.V0}, {patch.U1, patch.V1}).Solutions(budget);
            for (const std::vector<std::vector<double>> *xs : {&found.solutions, &found.unsettled})
                for (const std::vector<double> &x : *xs)
                    take(patch, std::clamp(x[0], patch.U0, patch.U1), std::clamp(x[1], patch.V0, patch.V1));
            if (nearest <= rounding)
                break;
            for (const size_t along : {size_t{0}, size_t{1}})
                for (const size_t side : {size_t{0}, size_t{1}}) {
                    const double fixed = along == 0 ? (side == 0 ? patch.V0 : patch.V1) : (side == 0 ? patch.U0 : patch.U1);
                    if (boxDistance(patch.borders[2 * along + side]) > std::min(nearest, bound))
                        continue;
                    if (std::any_of(rows.begin(), rows.end(), [&](const PoleRow &r) { return r.isAlongU == (along == 0) && r.at == (along == 0 ? vScale : uScale) * fixed; }))
                        continue;
                    const double lo = along == 0 ? patch.U0 : patch.V0, hi = along == 0 ? patch.U1 : patch.V1;
                    const BorderFootSystem border{system, along, fixed};
                    const ssi::BoxSearch<BorderFootSystem>::Found onBorder = ssi::BoxSearch<BorderFootSystem>(border, {lo}, {hi}).Solutions(budget);
                    for (const std::vector<std::vector<double>> *xs : {&onBorder.solutions, &onBorder.unsettled})
                        for (const std::vector<double> &x : *xs) {
                            const double t = std::clamp(x[0], lo, hi);
                            take(patch, along == 0 ? t : fixed, along == 0 ? fixed : t);
                        }
                }
        }
        if (at && nearest > rounding) {
            const Vertex polished = FootPolished(*at, p, {U, V});
            const Lifted l = LiftedAt(*at, polished.x, polished.y, 0);
            if (const double d = Norm(l.p[0] / l.w[0] - p); d < nearest)
                return d <= reach ? std::optional(Vertex{polished.x * uScale, polished.y * vScale}) : std::nullopt;
        }
        return nearest <= reach || std::isinf(reach) ? std::optional(Vertex{U * uScale, V * vScale}) : std::nullopt;
    }

    // Newton on the foot's equations (S - p).S_U = (S - p).S_V = 0 from near, within the patch, on its own polynomial (its
    // partials to second order); settled where a step is down to rounding of the patch's size or stops shrinking
    Vertex BSplineMap::FootPolished(const Patch &patch, const Vector3 &p, Vertex near) const {
        const double inU = 0.5 * (patch.U0 + patch.U1), inV = 0.5 * (patch.V0 + patch.V1);
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0; k < 16; ++k) {
            const Derivatives d = DerivativesAt(near.x, near.y, 2, inU, inV);
            const Vector3 r = d[0][0] - p;
            const double a = Dot(d[1][0], d[1][0]) + Dot(r, d[2][0]), b = Dot(d[1][0], d[0][1]) + Dot(r, d[1][1]), c = Dot(d[0][1], d[0][1]) + Dot(r, d[0][2]);
            const double f = Dot(r, d[1][0]), g = Dot(r, d[0][1]), det = a * c - b * b;
            if (!(det > 0.0))
                break;
            const Vertex step{(c * f - b * g) / det, (a * g - b * f) / det};
            near = {std::clamp(near.x - step.x, patch.U0, patch.U1), std::clamp(near.y - step.y, patch.V0, patch.V1)};
            const double length = Norm(d[1][0] * step.x + d[0][1] * step.y);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(p)) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        return near;
    }

    // a closed direction: one turn of its knot range
    std::vector<Affine2> BSplineMap::Seams() const {
        std::vector<Affine2> seams;
        if (isUClosed)
            seams.push_back(Affine2::Translation({uScale * (uKnots[UCount()] - uKnots[uDegree]), 0.0}));
        if (isVClosed)
            seams.push_back(Affine2::Translation({0.0, vScale * (vKnots[VCount()] - vKnots[vDegree])}));
        return seams;
    }

    // the surface lies in its poles' hull (the weights are positive)
    BBox3 BSplineMap::Box() const {
        BBox3 box;
        for (const Vector3 &q : poles)
            box.Grow(q);
        return box;
    }

    BSplineMap &BSplineMap::Translate(const Vector3 &v) {
        for (Vector3 &q : poles)
            q = q + v;
        spans = Spans();
        poleRows = PoleRows();
        poleGrid = Homogeneous();
        firstGrids = FirstGrids();
        return *this;
    }

    // a turn keeps the speeds, so the picture's scales stay
    BSplineMap &BSplineMap::Move(const RigidMotion &g) {
        for (Vector3 &q : poles)
            q = g.Point(q);
        spans = Spans();
        poleRows = PoleRows();
        poleGrid = Homogeneous();
        firstGrids = FirstGrids();
        return *this;
    }

    // U turns (U0 + U1 - U, the pole rows and knots reversed) so the partials' product stays along the mirrored normal; the
    // pictures mirror in u = uScale (U0 + U1) / 2
    std::array<Vertex, 2> BSplineMap::Mirror(const AxisSystem &plane) {
        const double turn = uKnots[uDegree] + uKnots[UCount()];
        for (Vector3 &q : poles)
            q = plane.Origin() + Mirrored(q - plane.Origin(), plane.Normal());
        std::vector<double> knots;
        for (auto k = uKnots.rbegin(); k != uKnots.rend(); ++k)
            knots.push_back(turn - *k);
        uKnots = std::move(knots);
        const size_t n = UCount(), m = VCount();
        for (size_t i = 0; i < n / 2; ++i)
            for (size_t j = 0; j < m; ++j) {
                std::swap(poles[i * m + j], poles[(n - 1 - i) * m + j]);
                if (!weights.empty())
                    std::swap(weights[i * m + j], weights[(n - 1 - i) * m + j]);
            }
        spans = Spans();
        poleRows = PoleRows();
        poleGrid = Homogeneous();
        firstGrids = FirstGrids();
        return {Vertex{0.5 * uScale * turn, 0.0}, Vertex{0.0, 1.0}};
    }

    std::vector<std::vector<Vector3>> BSplineMap::BezierGrid() const {
        const size_t n = UCount(), k = VCount();
        const auto refined = [](std::vector<double> t, size_t d, std::vector<Vector3> &c) {
            std::vector<double> inner(t.begin() + (std::ptrdiff_t)d + 1, t.end() - (std::ptrdiff_t)d - 1);
            inner.erase(std::unique(inner.begin(), inner.end()), inner.end());
            for (const double x : inner)
                while ((size_t)std::count(t.begin(), t.end(), x) < d)
                    InsertKnot(t, c, d, x);
        };
        std::vector<std::vector<Vector3>> columns(k);
        for (size_t j = 0; j < k; ++j) {
            for (size_t i = 0; i < n; ++i)
                columns[j].push_back(poles[i * k + j]);
            refined(uKnots, uDegree, columns[j]);
        }
        std::vector<std::vector<Vector3>> grid(columns[0].size());
        for (size_t i = 0; i < grid.size(); ++i) {
            for (size_t j = 0; j < k; ++j)
                grid[i].push_back(columns[j][i]);
            refined(vKnots, vDegree, grid[i]);
        }
        return grid;
    }

    BSplineMap BSplineMap::Extended(size_t side, double by) const {
        const bool isAlongV = side < 2, isHigh = side % 2 == 1;
        if (isAlongV ? isVClosed : isUClosed)
            throw std::invalid_argument("a B-spline surface closed in a direction has no border there to go past");
        const size_t n = UCount(), m = VCount(), count = isAlongV ? m : n, across = isAlongV ? n : m, p = isAlongV ? vDegree : uDegree;
        BSplineMap out = *this;
        std::vector<double> &knots = isAlongV ? out.vKnots : out.uKnots;
        const std::vector<double> t = knots;
        const double to = isHigh ? t[count] + by / (isAlongV ? vScale : uScale) : t[p] - by / (isAlongV ? vScale : uScale);
        for (size_t k = 0; k <= p; ++k)
            knots[isHigh ? count + k : k] = to;
        // the border span's knots t[span] to t[span + 1], its poles span - p to span
        const size_t span = isHigh ? count - 1 : p;
        for (size_t row = 0; row < across; ++row) {
            const auto at = [&](size_t i) { return isAlongV ? row * m + i : i * m + row; };
            std::vector<planex2d::Homogeneous> q;
            for (size_t i = span - p; i <= span; ++i) {
                const double w = weights.empty() ? 1.0 : weights[at(i)];
                q.push_back({poles[at(i)] * w, w});
            }
            for (size_t i = span - p; i <= span; ++i) {
                if (isHigh ? i == span - p : i == span)
                    continue;
                std::vector<planex2d::Homogeneous> b = q;
                for (size_t r = 1; r <= p; ++r)
                    for (size_t j = 0; j + r <= p; ++j) {
                        const double a = t[span - p + r + j], e = t[span + 1 + j], share = (knots[i + r] - a) / (e - a);
                        b[j] = b[j] * (1.0 - share) + b[j + 1] * share;
                    }
                if (!(b[0].w > 0.0))
                    throw std::invalid_argument("the B-spline surface made longer by " + NumberText(by) + " gets weights not above 0; make it longer by less");
                out.poles[at(i)] = b[0].p * (1.0 / b[0].w);
                if (!weights.empty())
                    out.weights[at(i)] = b[0].w;
            }
        }
        out.spans = out.Spans();
        out.poleRows = out.PoleRows();
        out.poleGrid = out.Homogeneous();
        out.firstGrids = out.FirstGrids();
        return out;
    }

    // the picture's scales with the speeds
    BSplineMap &BSplineMap::Scale(const Vector3 &p, double s) {
        for (Vector3 &q : poles)
            q = p + (q - p) * s;
        uScale *= s;
        vScale *= s;
        spans = Spans();
        poleRows = PoleRows();
        poleGrid = Homogeneous();
        firstGrids = FirstGrids();
        return *this;
    }

    // Newton in the own (U, V) on (S - p).S_U = (S - p).S_V = 0, its Jacobian the second partials', stopped as
    // `SplineCutPointNear` (the step in 3D at rounding, or no longer halving; 16 steps at most)
    std::optional<Vertex> BSplineMap::FootNear(const Vector3 &p, const Vertex &start, double reach) const {
        const double u0 = uKnots[uDegree], u1 = uKnots[UCount()], v0 = vKnots[vDegree], v1 = vKnots[VCount()];
        const auto into = [](double x, bool isClosed, double first, double last) {
            return isClosed ? x - (last - first) * std::floor((x - first) / (last - first)) : std::clamp(x, first, last);
        };
        double U = into(start.x / uScale, isUClosed, u0, u1), V = into(start.y / vScale, isVClosed, v0, v1);
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0;; ++k) {
            const Derivatives d = DerivativesAt(U, V, 2);
            const Vector3 r = d[0][0] - p;
            const double a = Dot(d[1][0], d[1][0]) + Dot(r, d[2][0]), b = Dot(d[1][0], d[0][1]) + Dot(r, d[1][1]), c = Dot(d[0][1], d[0][1]) + Dot(r, d[0][2]);
            const double det = a * c - b * b, f = Dot(r, d[1][0]), g = Dot(r, d[0][1]);
            if (!(det != 0.0) || k == 16)
                return std::nullopt;
            const double dU = (c * f - b * g) / det, dV = (a * g - b * f) / det;
            // kept in the range (a closed direction wrapped): a foot on the border (a section that is the face's own border
            // row) otherwise ends a rounding beyond it and is refused; the reach below still checks the foot
            U = into(U - dU, isUClosed, u0, u1);
            V = into(V - dV, isVClosed, v0, v1);
            const double length = Norm(d[1][0] * dU + d[0][1] * dV);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(d[0][0])) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        if (!(u0 <= U && U <= u1 && v0 <= V && V <= v1) || !(Norm(DerivativesAt(U, V, 0)[0][0] - p) <= reach))
            return std::nullopt;
        return Vertex{U * uScale, V * vScale};
    }

}
