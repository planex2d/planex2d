// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/normalslab.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numbers>
#include <type_traits>
#include <vector>

#include "planex/brep/offsetmap.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/bbox3.hpp"

namespace planex2d::ssi {

    namespace {

        // a cell's middle: its point, normal and unit directions along U and V; nU, nV: bounds of |n_U| and |n_V| over the cell,
        // turn one of |n - n(middle)| (2 where those give nothing); radius: the poles' largest distance from the point
        struct Middle {
            Vector3 point, normal, u, v;
            double nU = std::numeric_limits<double>::infinity(), nV = nU, turn = 2.0, radius = 0.0;
            // half the cell's sides at its largest speeds
            double halfU = 0.0, halfV = 0.0;
        };

        // a rational cell: its homogeneous poles (w P) and its weights, both halved alike; its box the projected poles' (the
        // weights positive, the surface lies in their hull)
        struct Cell {
            double U0 = 0.0, U1 = 0.0, V0 = 0.0, V1 = 0.0;
            size_t p = 0, q = 0;
            std::vector<Vector3> poles;
            std::vector<double> weights;
            double weightError = 0.0;
            Middle middle;

            const Vector3 &At(size_t i, size_t j) const { return poles[i * (q + 1) + j]; }
            BBox3 Box() const {
                BBox3 b;
                for (size_t k = 0; k < poles.size(); ++k)
                    b.Grow(weights.empty() ? poles[k] : poles[k] * (1.0 / weights[k]));
                return b;
            }
            // de Casteljau at the middle
            std::array<Cell, 2> Halved(bool isAlongU) const {
                const double Um = 0.5 * (U0 + U1), Vm = 0.5 * (V0 + V1);
                std::array<Cell, 2> out{Cell{U0, isAlongU ? Um : U1, V0, isAlongU ? V1 : Vm, p, q, poles, weights, weightError},
                                        Cell{isAlongU ? Um : U0, U1, isAlongU ? V0 : Vm, V1, p, q, poles, weights, weightError}};
                const size_t lines = isAlongU ? q + 1 : p + 1, degree = isAlongU ? p : q;
                const auto index = [&](size_t line, size_t k) { return isAlongU ? k * (q + 1) + line : line * (q + 1) + k; };
                for (size_t line = 0; line < lines; ++line) {
                    std::vector<Vector3> c(degree + 1);
                    for (size_t k = 0; k <= degree; ++k)
                        c[k] = poles[index(line, k)];
                    for (size_t r = 0; r <= degree; ++r) {
                        out[0].poles[index(line, r)] = c[0];
                        out[1].poles[index(line, degree - r)] = c[degree - r];
                        for (size_t k = 0; k + r < degree; ++k)
                            c[k] = (c[k] + c[k + 1]) * 0.5;
                    }
                    if (weights.empty())
                        continue;
                    std::vector<double> w(degree + 1);
                    for (size_t k = 0; k <= degree; ++k)
                        w[k] = weights[index(line, k)];
                    for (size_t r = 0; r <= degree; ++r) {
                        out[0].weights[index(line, r)] = w[0];
                        out[1].weights[index(line, degree - r)] = w[degree - r];
                        for (size_t k = 0; k + r < degree; ++k)
                            w[k] = 0.5 * (w[k] + w[k + 1]);
                    }
                }
                return out;
            }
        };

        // a closed direction's cells taken a period on (a block across the seam stays one rectangle): the derivatives read
        // back inside the knot range
        struct Wrapped {
            const BSplineMap &m;
            double uEnd = 0.0, vEnd = 0.0, uPeriod = 0.0, vPeriod = 0.0;

            BSplineMap::Derivatives At(double U, double V) const {
                return m.DerivativesAt(uPeriod > 0.0 && U >= uEnd ? U - uPeriod : U, vPeriod > 0.0 && V >= vEnd ? V - vPeriod : V, 1);
            }
        };

        // over a rectangle of cells, from their derivative nets (each derivative's values lie in its poles' hull): du, dv
        // the largest |S_U - S_U0|, |S_V - S_V0|; su, sv the largest |S_U|, |S_V|; suu, suv, svv the second derivatives', huu,
        // huv, hvv those of their parts along normal
        struct Bounds {
            Vector3 normal;
            double du = 0.0, dv = 0.0, su = 0.0, sv = 0.0, suu = 0.0, suv = 0.0, svv = 0.0, huu = 0.0, huv = 0.0, hvv = 0.0;

            // a rational cell against its tangent plane at its middle, L(U, V) = S(c) + S_U(c) (U - Uc) + S_V(c) (V - Vc): D = S - L
            // has the homogeneous net R = w (S - L), one degree up each way (w's net times L's corner values), small of second
            // order, so the quotient rule subtracts no two large terms. With the least weight w0 (the weights' hull holds w):
            // |D| <= |R| / w0 = r, |D_U| <= (|R_U| + r |w_U|) / w0, |D_UU| <= (|R_UU| + 2 |D_U| |w_U| + r |w_UU|) / w0, |D_UV| <=
            // (|R_UV| + |D_U| |w_V| + |D_V| |w_U| + r |w_UV|) / w0, and S_U = S_U(c) + D_U, S_UU = D_UU. False where a weight is
            // not above 0
            bool GrowRational(const Cell &c, const Wrapped &map, const Vector3 &su0, const Vector3 &sv0) {
                const double a = c.U1 - c.U0, b = c.V1 - c.V0, w0 = *std::min_element(c.weights.begin(), c.weights.end()) - c.weightError;
                if (!(w0 > 0.0))
                    return false;
                const BSplineMap::Derivatives d = map.At(0.5 * (c.U0 + c.U1), 0.5 * (c.V0 + c.V1));
                const size_t p = c.p + 1, q = c.q + 1;
                std::vector<Vector3> net((p + 1) * (q + 1));
                std::vector<double> w(net.size(), 0.0);
                for (size_t i = 0; i < p; ++i)
                    for (size_t j = 0; j < q; ++j)
                        for (size_t x = 0; x < 2; ++x)
                            for (size_t y = 0; y < 2; ++y) {
                                const double share = (double)(x ? i + 1 : p - i) / (double)p * ((double)(y ? j + 1 : q - j) / (double)q);
                                const double own = c.weights[i * q + j];
                                const Vector3 plane = d[0][0] + d[1][0] * ((x ? 0.5 : -0.5) * a) + d[0][1] * ((y ? 0.5 : -0.5) * b);
                                const size_t at = (i + x) * (q + 1) + j + y;
                                net[at] = net[at] + (c.At(i, j) - plane * own) * share;
                                w[at] += own * share;
                            }
                // the largest of a net's differences of order (m, n), times their factor
                const auto largest = [&](const auto &values, size_t m, size_t n) {
                    const auto size = [](const auto &x) {
                        if constexpr (std::is_same_v<std::decay_t<decltype(x)>, double>)
                            return std::abs(x);
                        else
                            return Norm(x);
                    };
                    std::decay_t<decltype(values)> e = values;
                    double factor = 1.0, most = 0.0;
                    for (size_t k = 0; k < m; ++k) {
                        factor *= (double)(p - k) / a;
                        for (size_t i = 0; i + k < p; ++i)
                            for (size_t j = 0; j <= q; ++j)
                                e[i * (q + 1) + j] = e[(i + 1) * (q + 1) + j] - e[i * (q + 1) + j];
                    }
                    for (size_t k = 0; k < n; ++k) {
                        factor *= (double)(q - k) / b;
                        for (size_t i = 0; i <= p; ++i)
                            for (size_t j = 0; j + k < q; ++j)
                                e[i * (q + 1) + j] = e[i * (q + 1) + j + 1] - e[i * (q + 1) + j];
                    }
                    for (size_t i = 0; i + m <= p; ++i)
                        for (size_t j = 0; j + n <= q; ++j)
                            most = std::max(most, size(e[i * (q + 1) + j]));
                    return factor * most;
                };
                const double wu = largest(w, 1, 0), wv = largest(w, 0, 1);
                // |D_U|, |D_V|, |D_UU|, |D_UV|, |D_VV|
                const auto partials = [&](const auto &values) {
                    const double r = largest(values, 0, 0) / w0, eu = (largest(values, 1, 0) + r * wu) / w0, ev = (largest(values, 0, 1) + r * wv) / w0;
                    return std::array<double, 5>{eu, ev, (largest(values, 2, 0) + 2.0 * eu * wu + r * largest(w, 2, 0)) / w0,
                                                 (largest(values, 1, 1) + eu * wv + ev * wu + r * largest(w, 1, 1)) / w0,
                                                 (largest(values, 0, 2) + 2.0 * ev * wv + r * largest(w, 0, 2)) / w0};
                };
                std::vector<double> heights;
                for (const Vector3 &x : net)
                    heights.push_back(Dot(x, normal));
                const std::array<double, 5> e = partials(net), h = partials(heights);
                su = std::max(su, Norm(d[1][0]) + e[0]);
                sv = std::max(sv, Norm(d[0][1]) + e[1]);
                du = std::max(du, Norm(d[1][0] - su0) + e[0]);
                dv = std::max(dv, Norm(d[0][1] - sv0) + e[1]);
                suu = std::max(suu, e[2]);
                suv = std::max(suv, e[3]);
                svv = std::max(svv, e[4]);
                huu = std::max(huu, h[2]);
                huv = std::max(huv, h[3]);
                hvv = std::max(hvv, h[4]);
                return true;
            }

            void Grow(const Cell &c, const Vector3 &su0, const Vector3 &sv0) {
                const double a = c.U1 - c.U0, b = c.V1 - c.V0, p = (double)c.p, q = (double)c.q;
                for (size_t i = 0; i <= c.p; ++i)
                    for (size_t j = 0; j <= c.q; ++j) {
                        if (i < c.p) {
                            const Vector3 d = (c.At(i + 1, j) - c.At(i, j)) * (p / a);
                            du = std::max(du, Norm(d - su0));
                            su = std::max(su, Norm(d));
                        }
                        if (j < c.q) {
                            const Vector3 d = (c.At(i, j + 1) - c.At(i, j)) * (q / b);
                            dv = std::max(dv, Norm(d - sv0));
                            sv = std::max(sv, Norm(d));
                        }
                        if (i + 1 < c.p) {
                            const Vector3 d = (c.At(i + 2, j) - c.At(i + 1, j) * 2.0 + c.At(i, j)) * (p * (p - 1.0) / (a * a));
                            suu = std::max(suu, Norm(d));
                            huu = std::max(huu, std::abs(Dot(d, normal)));
                        }
                        if (j + 1 < c.q) {
                            const Vector3 d = (c.At(i, j + 2) - c.At(i, j + 1) * 2.0 + c.At(i, j)) * (q * (q - 1.0) / (b * b));
                            svv = std::max(svv, Norm(d));
                            hvv = std::max(hvv, std::abs(Dot(d, normal)));
                        }
                        if (i < c.p && j < c.q) {
                            const Vector3 d = (c.At(i + 1, j + 1) - c.At(i + 1, j) - c.At(i, j + 1) + c.At(i, j)) * (p * q / (a * b));
                            suv = std::max(suv, Norm(d));
                            huv = std::max(huv, std::abs(Dot(d, normal)));
                        }
                    }
            }
        };

        // |n_U| <= |N_U| / |N|, N = S_U x S_V, N_U = S_UU x S_V + S_U x S_UV, |N| >= |N(middle)| - |S_U - S_U(middle)| |S_V| -
        // |S_U(middle)| |S_V - S_V(middle)|, n_V likewise, which bounds |n - n(middle)| <= turn. Then sharper: n_U . S_U = -n . S_UU
        // and n_U . S_V = -n . S_UV, |n . S_UU| <= |n(middle) . S_UU| + turn |S_UU|, and a tangent x has |x|^2 (1 - |cos|) <=
        // (x . e1)^2 + (x . e2)^2 with e1, e2 the unit S_U, S_V. Widened by 1e-9 against the poles' differences' rounding
        Middle MiddleOf(const Cell &c, const Wrapped &m) {
            const BSplineMap::Derivatives d = m.At(0.5 * (c.U0 + c.U1), 0.5 * (c.V0 + c.V1));
            const Vector3 su = d[1][0], sv = d[0][1], n = Cross(su, sv);
            Middle out;
            out.point = d[0][0];
            for (size_t k = 0; k < c.poles.size(); ++k)
                out.radius = std::max(out.radius, Norm((c.weights.empty() ? c.poles[k] : c.poles[k] * (1.0 / c.weights[k])) - out.point));
            Bounds bound;
            if (Norm(n) > 0.0) {
                out.normal = bound.normal = Normalized(n);
                out.u = Normalized(su);
                out.v = Normalized(sv);
            }
            if (c.weights.empty())
                bound.Grow(c, su, sv);
            else if (!bound.GrowRational(c, m, su, sv))
                return out;
            out.halfU = 0.5 * (c.U1 - c.U0) * bound.su * (1.0 + 1e-9);
            out.halfV = 0.5 * (c.V1 - c.V0) * bound.sv * (1.0 + 1e-9);
            const double low = Norm(n) - bound.du * bound.sv - Norm(su) * bound.dv;
            if (low > 0.0) {
                const auto turn = [&]() { return std::min(2.0, 0.5 * (c.U1 - c.U0) * out.nU + 0.5 * (c.V1 - c.V0) * out.nV); };
                out.nU = (bound.suu * bound.sv + bound.su * bound.suv) / low * (1.0 + 1e-9);
                out.nV = (bound.suv * bound.sv + bound.su * bound.svv) / low * (1.0 + 1e-9);
                out.turn = turn();
                const double u0 = Norm(su) - bound.du, v0 = Norm(sv) - bound.dv;
                const double part = 1.0 - (std::abs(Dot(su, sv)) + bound.du * bound.sv + Norm(su) * bound.dv) / (u0 * v0);
                if (u0 > 0.0 && v0 > 0.0 && part > 0.0) {
                    const double uv = bound.huv + out.turn * bound.suv, scale = (1.0 + 1e-9) / std::sqrt(part);
                    out.nU = std::min(out.nU, std::hypot((bound.huu + out.turn * bound.suu) / u0, uv / v0) * scale);
                    out.nV = std::min(out.nV, std::hypot(uv / u0, (bound.hvv + out.turn * bound.svv) / v0) * scale);
                    out.turn = turn();
                }
            }
            return out;
        }

        // F one to one on the cells' rectangle R times |w| <= reach (convex) where |DF(z) - DF0| < sigma_min(DF0) on it, as
        // F(z2) - F(z1) = DF0 (z2 - z1) + int (DF - DF0)(z2 - z1). DF = [S_U + w n_U, S_V + w n_V, sigma n], DF0 = [S_U0, S_V0,
        // sigma n0] at R's middle, sigma = sigma_min([S_U0 S_V0]) (n0 is a unit vector across both, so sigma_min(DF0) =
        // sigma). The columns' differences: |S_U - S_U0| + reach |n_U| (the cells' `MiddleOf`), |N - N0| <= du sv + |S_U0|
        // dv = x |N0| with N = S_U x S_V: n and n0 an angle of sine at most x apart, |n - n0| <= x sqrt(2 / (1 + sqrt(1 - x^2))),
        // or by the cells' own turns.
        // The bound is widened by 1e-9 against the roundings of the poles' differences and of the derivatives at the middle
        bool IsOneToOne(const Wrapped &m, const std::vector<const Cell *> &cells, double reach) {
            double U0 = cells[0]->U0, U1 = cells[0]->U1, V0 = cells[0]->V0, V1 = cells[0]->V1;
            for (const Cell *c : cells) {
                U0 = std::min(U0, c->U0);
                U1 = std::max(U1, c->U1);
                V0 = std::min(V0, c->V0);
                V1 = std::max(V1, c->V1);
            }
            const BSplineMap::Derivatives d = m.At(0.5 * (U0 + U1), 0.5 * (V0 + V1));
            const Vector3 su0 = d[1][0], sv0 = d[0][1];
            const double n0 = Norm(Cross(su0, sv0)), a = Dot(su0, su0), b = Dot(su0, sv0), c = Dot(sv0, sv0);
            const double half = 0.5 * (a - c), sigma2 = 0.5 * (a + c) - std::sqrt(half * half + b * b);
            if (!(n0 > 0.0 && sigma2 > 0.0))
                return false;
            Bounds bound;
            for (const Cell *cell : cells)
                if (cell->weights.empty())
                    bound.Grow(*cell, su0, sv0);
                else if (!bound.GrowRational(*cell, m, su0, sv0))
                    return false;
            const Vector3 normal = Normalized(Cross(su0, sv0));
            double nu = 0.0, nv = 0.0, turn = 0.0;
            for (const Cell *cell : cells) {
                nu = std::max(nu, cell->middle.nU);
                nv = std::max(nv, cell->middle.nV);
                turn = std::max(turn, Norm(cell->middle.normal - normal) + cell->middle.turn);
            }
            if (const double x = (bound.du * bound.sv + Norm(su0) * bound.dv) / n0; x < 1.0)
                turn = std::min(turn, x * std::sqrt(2.0 / (1.0 + std::sqrt(1.0 - x * x))));
            const double c1 = bound.du + reach * nu, c2 = bound.dv + reach * nv, c3 = std::sqrt(sigma2) * turn;
            if ((c1 * c1 + c2 * c2 + c3 * c3) * (1.0 + 1e-9) < sigma2 * (1.0 - 1e-9))
                return true;
            // the same in (U |S_U0|, V |S_V0|): both columns unit at the middle, sigma^2 = 1 - |cos| of their angle
            const double unit2 = 1.0 - std::abs(b) / std::sqrt(a * c), x1 = c1 / std::sqrt(a), x2 = c2 / std::sqrt(c);
            return (x1 * x1 + x2 * x2 + unit2 * turn * turn) * (1.0 + 1e-9) < unit2 * (1.0 - 1e-9);
        }

        // the two cells moved by up to reach either way along their normals on two sides of a plane across a: every S . a lies
        // between the poles' (projected, their hull holds the cell), and reach moves it by at most reach |n . a|
        bool IsParted(const Cell &x, const Cell &y, double reach) {
            const Middle &mx = x.middle, &my = y.middle;
            const Vector3 chord = my.point - mx.point, alongU = mx.u + my.u, alongV = mx.v + my.v;
            const auto across = [&](const Vector3 &d) { return Dot(d, d) > 0.0 ? chord - d * (Dot(chord, d) / Dot(d, d)) : chord; };
            for (const Vector3 &a : {chord, across(alongV), across(alongU)}) {
                const double length = Norm(a);
                if (!(length > 0.0))
                    continue;
                const Vector3 unit = a * (1.0 / length);
                const auto lean = [&](const Middle &m) { return std::min(1.0, std::abs(Dot(m.normal, unit)) + m.turn); };
                const double moved = reach * (lean(mx) + lean(my)) + 4.0 * PointRounding(std::max(Norm(mx.point) + mx.radius, Norm(my.point) + my.radius));
                const double apart = Dot(chord, unit);
                if (apart <= moved)
                    continue;
                if (apart > moved + mx.radius + my.radius)
                    return true;
                double high = -std::numeric_limits<double>::infinity(), low = -high;
                for (size_t k = 0; k < x.poles.size(); ++k)
                    high = std::max(high, Dot(x.weights.empty() ? x.poles[k] : x.poles[k] * (1.0 / x.weights[k]), unit));
                for (size_t k = 0; k < y.poles.size(); ++k)
                    low = std::min(low, Dot(y.weights.empty() ? y.poles[k] : y.poles[k] * (1.0 / y.weights[k]), unit));
                if (high + moved < low)
                    return true;
            }
            return false;
        }

        // about a smooth pole of a direction closed around it the columns of DF vanish: there the surface is a graph over the tangent
        // plane instead. In the region of the first cells across the row, k a bound of its curvatures and L of its lines' lengths out
        // of the pole, every normal leans at most a = k L from the pole's; so the region projects one to one onto the disc about
        // the pole its border stays out of, and two of its points over that disc have a path of at most |D| / cos a between them (D
        // their chord), so |n1 - n2| <= K |D|, K = k / cos a. If S1 + w1 n1 = S2 + w2 n2, D lies in the plane of n1 - n2 and n1 + n2
        // (square to one another), its part along the first at most reach K |D|, along the second at most sin(2 a) |D|: none where
        // (reach K)^2 + sin(2 a)^2 < 1. held: the cells over the disc
        struct Cap {
            bool isAlongU = false, isLow = true;
            size_t held = 0;

            bool Holds(size_t i, size_t j, size_t nu, size_t nv) const {
                const size_t k = isAlongU ? j : i, n = isAlongU ? nv : nu;
                return (isLow ? k : n - 1 - k) < held;
            }
        };

        // the pole's cap on this level's cells; curvatures[m]: over the first span up to 2^-m of it (`PoleCurvatures`), of 2^level cells.
        // The widest region that proves one is taken. The cells' bounds of n_U, n_V and the normal's turn by the curvature (|n_U| <=
        // k |S_U|) where it is the sharper: beside the pole their own ones divide by a small S_U
        Cap CapOf(const BSplineMap &m, const BSplineMap::PoleRow &row, const std::vector<double> &curvatures, std::vector<std::vector<Cell>> &cells, size_t level, double reach) {
            const size_t nu = cells.size(), nv = cells[0].size(), around = row.isAlongU ? nu : nv, across = row.isAlongU ? nv : nu;
            Cap cap{row.isAlongU, row.at == (row.isAlongU ? m.vScale * m.vKnots[m.vDegree] : m.uScale * m.uKnots[m.uDegree]), 0};
            const auto cellAt = [&](size_t i, size_t k) -> Cell & {
                const size_t j = cap.isLow ? k : across - 1 - k;
                return row.isAlongU ? cells[i][j] : cells[j][i];
            };
            const Vector3 normal = m.Normal(row.isAlongU ? Vertex{m.uScale * m.uKnots[m.uDegree], row.at} : Vertex{row.at, m.vScale * m.vKnots[m.vDegree]});
            const auto flat = [&](const Vector3 &p) { return (p - row.point) - normal * Dot(p - row.point, normal); };
            for (size_t j = 0; j < (size_t)1 << level; ++j) {
                size_t part = 0;
                while (part < level && part + 1 < curvatures.size() && j < (size_t)1 << (level - part - 1))
                    ++part;
                const double k = curvatures[part] * (1.0 + 1e-9);
                for (size_t i = 0; k < std::numeric_limits<double>::infinity() && i < around; ++i) {
                    Cell &c = cellAt(i, j);
                    Middle &own = c.middle;
                    own.nU = std::min(own.nU, 2.0 * k * own.halfU / (c.U1 - c.U0));
                    own.nV = std::min(own.nV, 2.0 * k * own.halfV / (c.V1 - c.V0));
                    own.turn = std::min(own.turn, k * (own.halfU + own.halfV));
                }
            }
            for (size_t part = 0; part <= level && part < curvatures.size(); ++part) {
                const size_t rows = (size_t)1 << (level - part);
                const double k = curvatures[part];
                double length = 0.0, inner = std::numeric_limits<double>::infinity();
                for (size_t i = 0; i < around; ++i) {
                    double along = 0.0;
                    for (size_t j = 0; j < rows; ++j) {
                        const Middle &c = cellAt(i, j).middle;
                        along += 2.0 * (row.isAlongU ? c.halfV : c.halfU);
                    }
                    length = std::max(length, along);
                    // the border from its point beside the last cell's middle, at most half that cell's side from it along the row
                    const Cell &last = cellAt(i, rows - 1);
                    const double U = row.isAlongU ? 0.5 * (last.U0 + last.U1) : cap.isLow ? last.U1 : last.U0, V = row.isAlongU ? (cap.isLow ? last.V1 : last.V0) : 0.5 * (last.V0 + last.V1);
                    inner = std::min(inner, Norm(flat(m.ToXYZ({U * m.uScale, V * m.vScale}))) - (row.isAlongU ? last.middle.halfU : last.middle.halfV));
                }
                const double lean = k * length * (1.0 + 1e-9);
                if (!(4.0 * lean < std::numbers::pi))
                    continue;
                const double turned = reach * k / std::cos(lean), tilt = std::sin(2.0 * lean);
                if (!(turned * turned + tilt * tilt < 1.0 - 1e-9))
                    continue;
                for (size_t j = 0; j < rows; ++j) {
                    double outer = 0.0;
                    for (size_t i = 0; i < around; ++i) {
                        const Cell &c = cellAt(i, j);
                        for (size_t x = 0; x < c.poles.size(); ++x)
                            outer = std::max(outer, Norm(flat(c.weights.empty() ? c.poles[x] : c.poles[x] * (1.0 / c.weights[x]))));
                    }
                    if (outer * (1.0 + 1e-9) < inner && cap.held == j)
                        cap.held = j + 1;
                }
                return cap;
            }
            return cap;
        }

        // every block of up to 2 x 2 neighbouring cells one to one; every two cells in no common block apart (their poles'
        // boxes grown by reach), or parted by a plane (`IsParted`: a tube's wall from the one opposite), or the rectangle of cells
        // from one to the other one to one (a narrow span between them). In a
        // closed direction the cells wrap: the last and the first neighbours, a run the shorter way round, the cells past the
        // seam taken a period on. Cells of one pole's cap are apart by it
        bool IsProven(const Wrapped &m, const std::vector<std::vector<Cell>> &cells, const std::vector<Cap> &caps, double reach) {
            const size_t nu = cells.size(), nv = cells[0].size();
            const bool isUWrapped = m.uPeriod > 0.0 && nu > 2, isVWrapped = m.vPeriod > 0.0 && nv > 2;
            std::vector<std::unique_ptr<Cell>> shifted;
            const auto cellAt = [&](size_t i, size_t j) -> const Cell * {
                const size_t a = i % nu, b = j % nv;
                if (a == i && b == j)
                    return &cells[a][b];
                shifted.push_back(std::make_unique<Cell>(cells[a][b]));
                Cell &c = *shifted.back();
                if (a != i) {
                    c.U0 += m.uPeriod;
                    c.U1 += m.uPeriod;
                }
                if (b != j) {
                    c.V0 += m.vPeriod;
                    c.V1 += m.vPeriod;
                }
                return &c;
            };
            const auto isInCap = [&](size_t i, size_t j, size_t k, size_t l) {
                return std::any_of(caps.begin(), caps.end(), [&](const Cap &c) { return c.Holds(i % nu, j % nv, nu, nv) && c.Holds(k % nu, l % nv, nu, nv); });
            };
            for (size_t i = 0; i < nu; ++i)
                for (size_t j = 0; j < nv; ++j) {
                    std::vector<const Cell *> block;
                    const size_t lastU = isUWrapped ? i + 1 : std::min(i + 1, nu - 1), lastV = isVWrapped ? j + 1 : std::min(j + 1, nv - 1);
                    if (isInCap(i, j, lastU, lastV))
                        continue;
                    for (size_t a = i; a <= lastU; ++a)
                        for (size_t b = j; b <= lastV; ++b)
                            block.push_back(cellAt(a, b));
                    if (!IsOneToOne(m, block, reach))
                        return false;
                }
            std::vector<BBox3> boxes;
            for (const std::vector<Cell> &row : cells)
                for (const Cell &c : row) {
                    BBox3 b = c.Box();
                    const double grow = reach + PointRounding(std::max(Norm(b.lo), Norm(b.hi)));
                    b.lo = b.lo - Vector3{grow, grow, grow};
                    b.hi = b.hi + Vector3{grow, grow, grow};
                    boxes.push_back(b);
                }
            // the run from x to y: its first index and its count of steps, the shorter way round where the direction wraps
            const auto run = [](size_t x, size_t y, size_t n, bool isWrapped) {
                const size_t lo = std::min(x, y), hi = std::max(x, y);
                if (isWrapped && n - (hi - lo) < hi - lo)
                    return std::pair{hi, n - (hi - lo)};
                return std::pair{lo, hi - lo};
            };
            for (size_t x = 0; x < boxes.size(); ++x)
                for (size_t y = x + 1; y < boxes.size(); ++y) {
                    const size_t ix = x / nv, jx = x % nv, iy = y / nv, jy = y % nv;
                    const auto [u0, du] = run(ix, iy, nu, isUWrapped);
                    const auto [v0, dv] = run(jx, jy, nv, isVWrapped);
                    if ((du <= 1 && dv <= 1) || isInCap(ix, jx, iy, jy))
                        continue;
                    if (!boxes[x].Overlaps(boxes[y], 0.0) || IsParted(cells[ix][jx], cells[iy][jy], reach))
                        continue;
                    std::vector<const Cell *> between;
                    for (size_t a = u0; a <= u0 + du; ++a)
                        for (size_t b = v0; b <= v0 + dv; ++b)
                            between.push_back(cellAt(a, b));
                    if (!IsOneToOne(m, between, reach))
                        return false;
                }
            return true;
        }

    }

    // the Bezier patches halved along both directions level by level until a level is proven (`IsProven`)
    bool IsSlabEmbedded(const BSplineMap &m, double reach) {
        constexpr size_t budget = 4096;
        const auto isClamped = [](const std::vector<double> &t, size_t p) { return t[0] == t[p] && t[t.size() - 1] == t[t.size() - 1 - p]; };
        if (!isClamped(m.uKnots, m.uDegree) || !isClamped(m.vKnots, m.vDegree))
            return false;
        // a closed direction's seam tangent along its whole length (its first two and last two pole rows along one
        // direction each, the same way: the poles' net decides it; a pole row is one point): a crease there parts the moved face's two sides.
        // 1e-6: the offsets' bound on smooth edges (`SharpEdges`, the fillet's on touching surfaces)
        const size_t nu = m.UCount(), nv = m.VCount();
        const auto pole = [&](size_t i, size_t j) { return m.poles[i * nv + j]; };
        const auto isSmooth = [](const Vector3 &a, const Vector3 &b) {
            return (Norm(a) == 0.0 && Norm(b) == 0.0) || (Norm(Cross(a, b)) <= 1e-6 * Norm(a) * Norm(b) && Dot(a, b) > 0.0);
        };
        if (m.isUClosed)
            for (size_t j = 0; j < nv; ++j)
                if (!isSmooth(pole(1, j) - pole(0, j), pole(nu - 1, j) - pole(nu - 2, j)))
                    return false;
        if (m.isVClosed)
            for (size_t i = 0; i < nu; ++i)
                if (!isSmooth(pole(i, 1) - pole(i, 0), pole(i, nv - 1) - pole(i, nv - 2)))
                    return false;
        const bool isRational = std::any_of(m.weights.begin(), m.weights.end(), [&](double w) { return w != m.weights.front(); });
        const auto breaks = [](std::vector<double> t, size_t d) {
            t = std::vector<double>(t.begin() + (std::ptrdiff_t)d, t.end() - (std::ptrdiff_t)d);
            t.erase(std::unique(t.begin(), t.end()), t.end());
            return t;
        };
        const std::vector<double> us = breaks(m.uKnots, m.uDegree), vs = breaks(m.vKnots, m.vDegree);
        const std::vector<std::vector<Vector3>> grid = m.BezierGrid();
        const size_t p = m.uDegree, q = m.vDegree;
        std::vector<std::vector<Cell>> cells(us.size() - 1, std::vector<Cell>(vs.size() - 1));
        if (isRational) {
            // a rational surface's cells from its spans' homogeneous nets, each at its span's place in the grid
            const std::vector<BSplineMap::Patch> patches = m.Patches();
            const std::vector<BSplineMap::BezierNet> nets = m.BezierNets();
            for (size_t k = 0; k < patches.size(); ++k) {
                const size_t s = (size_t)(std::find(us.begin(), us.end(), patches[k].U0) - us.begin()), r = (size_t)(std::find(vs.begin(), vs.end(), patches[k].V0) - vs.begin());
                if (s + 1 >= us.size() || r + 1 >= vs.size())
                    return false;
                cells[s][r] = Cell{us[s], us[s + 1], vs[r], vs[r + 1], p, q, nets[k].p, nets[k].w, nets[k].weightError};
            }
        } else
            for (size_t s = 0; s + 1 < us.size(); ++s)
                for (size_t r = 0; r + 1 < vs.size(); ++r) {
                    Cell &c = cells[s][r];
                    c = Cell{us[s], us[s + 1], vs[r], vs[r + 1], p, q, {}};
                    for (size_t i = 0; i <= p; ++i)
                        for (size_t j = 0; j <= q; ++j)
                            c.poles.push_back(grid[s * p + i][r * q + j]);
                }
        // a pole of a direction not closed around it is not covered
        constexpr size_t levels = 5;
        const std::vector<BSplineMap::PoleRow> rows = m.PoleRows();
        std::vector<std::vector<double>> curvatures;
        for (const BSplineMap::PoleRow &row : rows) {
            if (!(row.isAlongU ? m.isUClosed : m.isVClosed))
                return false;
            curvatures.push_back(PoleCurvatures(m, row, levels));
        }
        for (size_t level = 0; cells.size() * cells[0].size() <= budget; ++level) {
            const Wrapped wrapped{m, us.back(), vs.back(), m.isUClosed ? us.back() - us.front() : 0.0, m.isVClosed ? vs.back() - vs.front() : 0.0};
            for (std::vector<Cell> &row : cells)
                for (Cell &c : row)
                    c.middle = MiddleOf(c, wrapped);
            std::vector<Cap> caps;
            for (size_t k = 0; k < rows.size(); ++k)
                caps.push_back(CapOf(m, rows[k], curvatures[k], cells, level, reach));
            if (IsProven(wrapped, cells, caps, reach))
                return true;
            std::vector<std::vector<Cell>> finer(2 * cells.size(), std::vector<Cell>(2 * cells[0].size()));
            for (size_t i = 0; i < cells.size(); ++i)
                for (size_t j = 0; j < cells[0].size(); ++j) {
                    const std::array<Cell, 2> alongU = cells[i][j].Halved(true);
                    for (size_t a = 0; a < 2; ++a) {
                        const std::array<Cell, 2> alongV = alongU[a].Halved(false);
                        finer[2 * i + a][2 * j] = alongV[0];
                        finer[2 * i + a][2 * j + 1] = alongV[1];
                    }
                }
            cells = std::move(finer);
        }
        return false;
    }

}
