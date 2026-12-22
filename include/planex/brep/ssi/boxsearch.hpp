// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/core/timer.hpp"

namespace planex2d::ssi {

    // one set of timers for every system's search: 0 the search, 1 the equations' forms, 2 their derivatives', 3 the test;
    // inside a form 4 its values on the grid, 5 their Chebyshev transform; 6 a form's range; 7 and 8 counts of the boxes
    // halved along unknown 0 and along another
    inline const Timer &BoxSearchTimer(size_t phase) {
        static const Timer timers[] = {Timer("planex brep box search"), Timer("planex brep box search forms", false),
                                       Timer("planex brep box search slopes", false), Timer("planex brep box search test", false),
                                       Timer("planex brep box search forms values", false), Timer("planex brep box search forms transform", false),
                                       Timer("planex brep box search range", false), Timer("planex brep box search halved along unknown 0", false),
                                       Timer("planex brep box search halved along another unknown", false)};
        return timers[phase];
    }

    // every solution of a square system of polynomial equations in a box of its unknowns. System: Unknowns(), Degree(e, j)
    // (equation e's degree in unknown j, known), Value(e, x). An equation's Chebyshev form on a box is read from its values
    // at the tensor of Chebyshev points, exact for its degrees; its range is the first coefficient give or take the sum of
    // the others. A box where one range leaves 0 out holds no solution. A box holds exactly one where Krawczyk's test
    // passes (Newton's step from the middle, with the Jacobian's ranges over the box, lands the whole box strictly
    // inside itself), and none where that image misses the box; else it is halved along the unknown whose width adds most
    // to the equations' spread. The tests
    // run on the box grown by an eighth each way: a solution on a box's own border (where a halving put it) lies inside
    // the grown one; it is then found from both neighbours and kept once. Nothing is sampled: a box is only ever dropped
    // by a bound
    // A system may give Grid(nodes): every equation's values at the tensor of the nodes per unknown (unknown 0 the fastest),
    // each point of its surfaces and curves evaluated once (the values Value gives, bit for bit); then equations of one
    // set of degrees are read from one grid, and a point's values from a grid of one node per unknown. A system may give
    // Filters(): that many equations more (after the square ones, by Degree, Value and Grid) a solution must also meet,
    // used only to drop a box where one's range leaves 0 out
    template <class System>
    class BoxSearch {
        public:
            struct Found {
                std::vector<std::vector<double>> solutions;
                // per solution the (grown) box Krawczyk's test proved it the only one in: lo, then hi
                std::vector<std::array<std::vector<double>, 2>> bounds;
                // boxes down at rounding that neither test settles: solutions that touch (a singular Jacobian)
                std::vector<std::vector<double>> unsettled;
                size_t boxes = 0;
                bool isComplete = true;
                // boxes dropped by each equation's range, by a filter's, by Krawczyk's test, and halved
                std::vector<size_t> emptyBy;
                size_t filtered = 0, excluded = 0, halved = 0;
            };

        private:
            struct Form {
                std::vector<size_t> size, stride;
                std::vector<double> c;
            };
            struct Range {
                double mid = 0.0, rad = 0.0;
            };
            struct Box {
                std::vector<double> lo, hi;
            };

            const System &system;
            size_t n, filters = 0;
            std::vector<double> scale;
            std::vector<Box> excluded;

            // values: per equation its values on this box, filled from the system's grid where it has one
            Form FormOn(size_t e, const Box &b, std::vector<std::vector<double>> &values) const {
                Form f;
                size_t total = 1;
                for (size_t j = 0; j < n; ++j) {
                    f.size.push_back(system.Degree(e, j) + 1);
                    f.stride.push_back(total);
                    total *= f.size.back();
                }
                std::optional<Region> phase(std::in_place, BoxSearchTimer(4));
                if constexpr (requires { system.Grid(std::vector<std::vector<double>>{}); }) {
                    if (values[e].empty()) {
                        std::vector<std::vector<double>> nodes(n);
                        for (size_t j = 0; j < n; ++j)
                            for (size_t i = 0, d = f.size[j] - 1; i <= d; ++i)
                                nodes[j].push_back(0.5 * (b.lo[j] + b.hi[j]) +
                                                   (d == 0 ? 0.0 : 0.5 * (b.hi[j] - b.lo[j]) * std::cos(std::numbers::pi * (double)i / (double)d)));
                        std::vector<std::vector<double>> grid = system.Grid(nodes);
                        for (size_t o = e; o < n + filters; ++o) {
                            bool isSame = values[o].empty();
                            for (size_t j = 0; j < n && isSame; ++j)
                                isSame = system.Degree(o, j) == system.Degree(e, j);
                            if (isSame)
                                values[o] = std::move(grid[o]);
                        }
                    }
                    f.c = values[e];
                } else {
                    f.c.resize(total);
                    std::vector<double> x(n);
                    for (size_t k = 0; k < total; ++k) {
                        for (size_t j = 0; j < n; ++j) {
                            const size_t i = k / f.stride[j] % f.size[j], d = f.size[j] - 1;
                            x[j] = 0.5 * (b.lo[j] + b.hi[j]) + (d == 0 ? 0.0 : 0.5 * (b.hi[j] - b.lo[j]) * std::cos(std::numbers::pi * (double)i / (double)d));
                        }
                        f.c[k] = system.Value(e, x);
                    }
                }
                phase.emplace(BoxSearchTimer(5));
                ChebyshevTransform(f.c.data(), f.size.data(), f.stride.data(), n);
                return f;
            }
            // the form's derivative along unknown j, over the box
            Form Derived(const Form &f, size_t j, const Box &b) const {
                Form d{f.size, f.stride, std::vector<double>(f.c.size(), 0.0)};
                if (f.size[j] > 1)
                    ChebyshevDerivativeLines(f.c.data(), d.c.data(), f.size[j], f.stride[j], f.c.size(), b.hi[j] - b.lo[j]);
                return d;
            }
            // the transform sums values with weights of 2 at most along each unknown: a coefficient carries its values'
            // rounding 2^n times over at most
            Range RangeOf(const Form &f) const {
                Region timed(BoxSearchTimer(6));
                const double all = MagnitudeSum(f.c.data(), f.c.size());
                return {f.c[0], all - std::abs(f.c[0]) + (double)(size_t{1} << n) * 16.0 * std::numeric_limits<double>::epsilon() * all};
            }
            // at t in [-1, 1] an unknown: the unknowns taken out from the last one down
            static double At(Form f, const std::vector<double> &t) {
                for (size_t j = f.size.size(); j-- > 0;) {
                    if (f.size[j] == 1)
                        continue;
                    std::vector<double> line(f.size[j]);
                    for (size_t k = 0; k < f.stride[j]; ++k) {
                        for (size_t i = 0; i < f.size[j]; ++i)
                            line[i] = f.c[k + i * f.stride[j]];
                        f.c[k] = ChebyshevAt(line, t[j]);
                    }
                }
                return f.c[0];
            }
            // a's inverse by elimination with pivoting; none where a pivot vanishes
            static std::optional<std::vector<std::vector<double>>> Inverse(std::vector<std::vector<double>> a) {
                const size_t m = a.size();
                std::vector<std::vector<double>> inverse(m, std::vector<double>(m, 0.0));
                for (size_t i = 0; i < m; ++i)
                    inverse[i][i] = 1.0;
                for (size_t col = 0; col < m; ++col) {
                    size_t pivot = col;
                    for (size_t row = col + 1; row < m; ++row)
                        if (std::abs(a[row][col]) > std::abs(a[pivot][col]))
                            pivot = row;
                    if (!(std::abs(a[pivot][col]) > 0.0))
                        return std::nullopt;
                    std::swap(a[pivot], a[col]);
                    std::swap(inverse[pivot], inverse[col]);
                    const double by = 1.0 / a[col][col];
                    for (size_t k = 0; k < m; ++k) {
                        a[col][k] *= by;
                        inverse[col][k] *= by;
                    }
                    for (size_t row = 0; row < m; ++row) {
                        if (row == col)
                            continue;
                        const double factor = a[row][col];
                        for (size_t k = 0; k < m; ++k) {
                            a[row][k] -= factor * a[col][k];
                            inverse[row][k] -= factor * inverse[col][k];
                        }
                    }
                }
                return inverse;
            }
            // every equation's value at x
            std::vector<double> ValuesAt(const std::vector<double> &x) const {
                if constexpr (requires { system.Grid(std::vector<std::vector<double>>{}); }) {
                    std::vector<std::vector<double>> nodes(n);
                    for (size_t j = 0; j < n; ++j)
                        nodes[j] = {x[j]};
                    const std::vector<std::vector<double>> grid = system.Grid(nodes);
                    std::vector<double> out;
                    for (size_t e = 0; e < n; ++e)
                        out.push_back(grid[e][0]);
                    return out;
                } else {
                    std::vector<double> out(n);
                    for (size_t e = 0; e < n; ++e)
                        out[e] = system.Value(e, x);
                    return out;
                }
            }
            // Newton from x on the forms of its box, until a step is down at rounding or stops shrinking (near a double root
            // its steps first shrink slowly; a box proven by its spread, not its widest unknown, may be wide)
            std::vector<double> Polished(std::vector<double> x, const Box &b, const std::vector<std::vector<Form>> &slopes) const {
                double previous = std::numeric_limits<double>::infinity();
                for (int round = 0; round < 64; ++round) {
                    std::vector<double> t(n);
                    for (size_t j = 0; j < n; ++j)
                        t[j] = (2.0 * x[j] - b.lo[j] - b.hi[j]) / (b.hi[j] - b.lo[j]);
                    const std::vector<double> value = ValuesAt(x);
                    std::vector<std::vector<double>> jacobian(n, std::vector<double>(n));
                    for (size_t e = 0; e < n; ++e) {
                        for (size_t j = 0; j < n; ++j)
                            jacobian[e][j] = At(slopes[e][j], t);
                    }
                    const std::optional<std::vector<std::vector<double>>> inverse = Inverse(jacobian);
                    if (!inverse)
                        break;
                    double length = 0.0;
                    for (size_t i = 0; i < n; ++i) {
                        double step = 0.0;
                        for (size_t e = 0; e < n; ++e)
                            step += (*inverse)[i][e] * value[e];
                        x[i] -= step;
                        length = std::max(length, std::abs(step) / scale[i]);
                    }
                    if (length <= 4.0 * std::numeric_limits<double>::epsilon() || length >= previous)
                        break;
                    previous = length;
                }
                return x;
            }

            // every equation's derivative forms along each unknown over the box, their ranges' middle (the Jacobian) and radius
            void Slopes(const std::vector<Form> &forms, const Box &b, std::vector<std::vector<Form>> &slopes, std::vector<std::vector<double>> &jacobian,
                        std::vector<std::vector<double>> &spread) const {
                for (size_t e = 0; e < n; ++e) {
                    for (size_t j = 0; j < n; ++j) {
                        slopes[e].push_back(Derived(forms[e], j, b));
                        const Range r = RangeOf(slopes[e].back());
                        jacobian[e][j] = r.mid;
                        spread[e][j] = r.rad;
                    }
                }
            }
            // the cross product of two rows (or columns) of a 3 x 3 matrix, the longest of the three pairs, as a unit vector; none where all vanish
            static std::optional<std::array<double, 3>> NullVector(const std::vector<std::vector<double>> &g, bool isOfRows) {
                const auto line = [&](size_t i) { return std::array<double, 3>{isOfRows ? g[i][0] : g[0][i], isOfRows ? g[i][1] : g[1][i], isOfRows ? g[i][2] : g[2][i]}; };
                std::array<double, 3> best{};
                double longest = 0.0;
                for (size_t i = 0; i < 3; ++i) {
                    const std::array<double, 3> a = line(i), b = line((i + 1) % 3);
                    const std::array<double, 3> c{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
                    const double length = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
                    if (length > longest) {
                        longest = length;
                        best = {c[0] / length, c[1] / length, c[2] / length};
                    }
                }
                if (!(longest > 0.0))
                    return std::nullopt;
                return best;
            }
            // the box e (a corner c of the search's domain at its middle's side: side +1 where c is at a lower bound of unknown j, -1 at an upper one,
            // 0 inside) holds no solution beyond a ball about c of radius X (returned: every |x_j - c_j| <= X_j, X_j at most twice its floor, the ball the rounding of F(c) and of the ranges leaves).
            // F(c + x) = F(c) + J x with J_ij in the ranges of the derivative forms over e (mean value form), the Jacobian G at the middle of
            // them singular (rank 2): G x = -F(c) - (J - G) x. With the unit null vectors n (left) and k (right) and R the inverse of G + n k^T,
            // x = a m + p, a = k.x, m = R n, p = -R (F(c) + (J - G) x) + (I - R (G + n k^T)) x. The p's components bounded by the ranges, the
            // signs of the constrained coordinates, side_j x_j >= 0, bound a: with q_j = side_j m_j of both signs, a q_j + side_j p_j >= 0
            // gives |a| <= p's bound over |q_j| (a > 0 by the j with q_j < 0, a < 0 by q_j > 0). The bounds on x feed the bounds on p again
            std::optional<std::vector<double>> OnlyAbout(const Box &e, const std::vector<double> &c, const std::vector<int> &side) const {
                if (n != 3)
                    return std::nullopt;
                std::vector<Form> forms;
                std::vector<std::vector<double>> values(n + filters), jacobian(n, std::vector<double>(n)), spread(n, std::vector<double>(n));
                std::vector<std::vector<Form>> slopes(n);
                std::vector<double> noise;
                for (size_t q = 0; q < n; ++q) {
                    forms.push_back(FormOn(q, e, values));
                    noise.push_back((double)(size_t{1} << n) * 16.0 * std::numeric_limits<double>::epsilon() * MagnitudeSum(forms.back().c.data(), forms.back().c.size()));
                }
                Slopes(forms, e, slopes, jacobian, spread);
                const std::vector<double> f = ValuesAt(c);
                const std::optional<std::array<double, 3>> left = NullVector(jacobian, false), right = NullVector(jacobian, true);
                if (!left || !right)
                    return std::nullopt;
                std::vector<std::vector<double>> regular = jacobian;
                for (size_t i = 0; i < n; ++i)
                    for (size_t j = 0; j < n; ++j)
                        regular[i][j] += (*left)[i] * (*right)[j];
                const std::optional<std::vector<std::vector<double>>> inverse = Inverse(regular);
                if (!inverse)
                    return std::nullopt;
                std::vector<double> m(n, 0.0), half(n);
                std::vector<std::vector<double>> remainder(n, std::vector<double>(n));
                for (size_t i = 0; i < n; ++i) {
                    half[i] = std::max(std::abs(e.lo[i] - c[i]), std::abs(e.hi[i] - c[i]));
                    for (size_t j = 0; j < n; ++j) {
                        m[i] += (*inverse)[i][j] * (*left)[j];
                        remainder[i][j] = i == j ? 1.0 : 0.0;
                        for (size_t q = 0; q < n; ++q)
                            remainder[i][j] -= (*inverse)[i][q] * regular[q][j];
                    }
                }
                const auto ball = [&](double isSpread) -> std::optional<std::vector<double>> {
                    std::vector<double> x = half;
                    for (int round = 0; round < 30; ++round) {
                        std::vector<double> bound(n, 0.0);
                        for (size_t i = 0; i < n; ++i) {
                            for (size_t q = 0; q < n; ++q) {
                                double residual = noise[q] + std::abs(f[q]);
                                for (size_t j = 0; j < n; ++j)
                                    residual += isSpread * spread[q][j] * x[j];
                                bound[i] += std::abs((*inverse)[i][q]) * residual + std::abs(remainder[i][q]) * x[q];
                            }
                        }
                        double up = std::numeric_limits<double>::infinity(), down = up;
                        for (size_t i = 0; i < n; ++i) {
                            const double q = (double)side[i] * m[i];
                            if (side[i] != 0 && q < 0.0)
                                up = std::min(up, bound[i] / -q);
                            if (side[i] != 0 && q > 0.0)
                                down = std::min(down, bound[i] / q);
                        }
                        if (std::isinf(up) || std::isinf(down))
                            return std::nullopt;
                        for (size_t i = 0; i < n; ++i)
                            x[i] = std::min(x[i], std::max(up, down) * std::abs(m[i]) + bound[i]);
                    }
                    return x;
                };
                const std::optional<std::vector<double>> x = ball(1.0), floor = ball(0.0);
                if (!x || !floor)
                    return std::nullopt;
                for (size_t i = 0; i < n; ++i)
                    if (!((*x)[i] <= 2.0 * (*floor)[i]))
                        return std::nullopt;
                return x;
            }
            // the largest box about the corner c, in tenths of the domain's size from a hundredth down, in which `OnlyAbout` holds
            std::optional<Box> CornerBox(const std::vector<double> &c, const std::vector<int> &side) const {
                for (double r = 1.0; r >= 1e-12; r *= 0.1) {
                    Box e = whole;
                    for (size_t j = 0; j < n; ++j) {
                        e.lo[j] = side[j] > 0 ? c[j] : std::max(whole.lo[j], c[j] - r * scale[j]);
                        e.hi[j] = side[j] < 0 ? c[j] : std::min(whole.hi[j], c[j] + r * scale[j]);
                    }
                    if (OnlyAbout(e, c, side))
                        return e;
                }
                return std::nullopt;
            }
            // one box's outcome: emptied by equation `by`'s range, by a filter's, excluded by Krawczyk's test, a solution (x
            // with its proven box) inside the whole box or outside it, unsettled at rounding (x its middle), else halved
            // across unknown `by` at x[0]
            struct Step {
                enum class Kind { empty, filtered, excluded, solution, outside, unsettled, halved } kind = Kind::halved;
                size_t by = 0;
                std::vector<double> x;
                std::array<std::vector<double>, 2> bounds;
            };
            // a box overlapping an excluded one is halved at its bound inside it; one inside it is excluded
            std::optional<Step> ExcludedStep(const Box &own) const {
                for (const Box &x : excluded) {
                    bool isOverlapping = true;
                    for (size_t j = 0; j < n; ++j)
                        isOverlapping = isOverlapping && own.lo[j] < x.hi[j] && x.lo[j] < own.hi[j];
                    if (!isOverlapping)
                        continue;
                    for (size_t j = 0; j < n; ++j)
                        for (const double bound : {x.lo[j], x.hi[j]})
                            if (own.lo[j] < bound && bound < own.hi[j])
                                return Step{Step::Kind::halved, j, {bound}};
                    return Step{Step::Kind::excluded};
                }
                return std::nullopt;
            }
            Step StepOn(const Box &own) const {
                if (const std::optional<Step> inside = ExcludedStep(own))
                    return *inside;
                Box b = own;
                for (size_t j = 0; j < n; ++j) {
                    const double grown = 0.125 * (own.hi[j] - own.lo[j]);
                    b.lo[j] -= grown;
                    b.hi[j] += grown;
                }
                std::optional<Region> phase(std::in_place, BoxSearchTimer(1));
                std::vector<Form> forms;
                std::vector<std::vector<double>> values(n + filters);
                bool isEmpty = false;
                for (size_t e = 0; e < n && !isEmpty; ++e) {
                    forms.push_back(FormOn(e, b, values));
                    const Range r = RangeOf(forms.back());
                    isEmpty = std::abs(r.mid) > r.rad;
                }
                if (isEmpty)
                    return {Step::Kind::empty, forms.size() - 1};
                for (size_t e = n; e < n + filters && !isEmpty; ++e) {
                    const Range r = RangeOf(FormOn(e, b, values));
                    isEmpty = std::abs(r.mid) > r.rad;
                }
                if (isEmpty)
                    return {Step::Kind::filtered};
                phase.emplace(BoxSearchTimer(2));
                std::vector<double> middle(n), half(n);
                size_t widest = 0;
                for (size_t j = 0; j < n; ++j) {
                    middle[j] = 0.5 * (b.lo[j] + b.hi[j]);
                    half[j] = 0.5 * (b.hi[j] - b.lo[j]);
                    if (half[j] / scale[j] > half[widest] / scale[widest])
                        widest = j;
                }
                std::vector<std::vector<Form>> slopes(n);
                std::vector<std::vector<double>> jacobian(n, std::vector<double>(n)), spread(n, std::vector<double>(n));
                const std::vector<double> value = ValuesAt(middle);
                Slopes(forms, b, slopes, jacobian, spread);
                phase.emplace(BoxSearchTimer(3));
                bool isOne = false, isNone = false;
                if (const std::optional<std::vector<std::vector<double>>> inverse = Inverse(jacobian)) {
                    isOne = true;
                    for (size_t i = 0; i < n; ++i) {
                        double shift = 0.0, reach = 0.0;
                        for (size_t e = 0; e < n; ++e)
                            shift -= (*inverse)[i][e] * value[e];
                        for (size_t j = 0; j < n; ++j) {
                            double product = i == j ? 1.0 : 0.0, loose = 0.0;
                            for (size_t e = 0; e < n; ++e) {
                                product -= (*inverse)[i][e] * jacobian[e][j];
                                loose += std::abs((*inverse)[i][e]) * spread[e][j];
                            }
                            reach += (std::abs(product) + loose) * half[j];
                        }
                        isOne = isOne && std::abs(shift) + reach < half[i];
                        isNone = isNone || std::abs(shift) - reach > half[i];
                    }
                }
                if (isNone)
                    return {Step::Kind::excluded};
                if (isOne) {
                    Step out{Step::Kind::solution, 0, Polished(middle, b, slopes), {b.lo, b.hi}};
                    for (size_t j = 0; j < n; ++j)
                        if (!(out.x[j] >= whole.lo[j] - 1e3 * std::numeric_limits<double>::epsilon() * scale[j] &&
                              out.x[j] <= whole.hi[j] + 1e3 * std::numeric_limits<double>::epsilon() * scale[j]))
                            out.kind = Step::Kind::outside;
                    return out;
                }
                if (half[widest] / scale[widest] <= 64.0 * std::numeric_limits<double>::epsilon())
                    return {Step::Kind::unsettled, 0, middle};
                size_t by = MostSpreading(jacobian, spread, half);
                if (half[by] / scale[by] <= 64.0 * std::numeric_limits<double>::epsilon())
                    by = widest;
                return {Step::Kind::halved, by, {middle[by]}};
            }
            // the unknown j whose width adds most to the equations' spread: each equation's |J_ej| (its slope's middle and
            // radius over the box) times half_j as a share of that equation's sum, the shares summed over the equations;
            // unknown 0 where no equation varies
            size_t MostSpreading(const std::vector<std::vector<double>> &jacobian, const std::vector<std::vector<double>> &spread, const std::vector<double> &half) const {
                std::vector<double> share(n, 0.0), part(n);
                for (size_t e = 0; e < n; ++e) {
                    double sum = 0.0;
                    for (size_t j = 0; j < n; ++j)
                        sum += part[j] = (std::abs(jacobian[e][j]) + spread[e][j]) * half[j];
                    if (sum > 0.0)
                        for (size_t j = 0; j < n; ++j)
                            share[j] += part[j] / sum;
                }
                return (size_t)(std::max_element(share.begin(), share.end()) - share.begin());
            }
            // a halved box's two halves, the left first (pushed first, so taken last)
            static std::array<Box, 2> Halves(const Box &own, const Step &step) {
                std::array<Box, 2> out{own, own};
                out[0].hi[step.by] = out[1].lo[step.by] = step.x[0];
                return out;
            }
            // a step taken into found: a solution once (one within a thousandfold rounding of a kept one is it); a halving
            // counted by the unknown it halves
            void Take(Step &step, Found &found) const {
                if (step.kind == Step::Kind::empty)
                    ++found.emptyBy[step.by];
                else if (step.kind == Step::Kind::filtered)
                    ++found.filtered;
                else if (step.kind == Step::Kind::excluded)
                    ++found.excluded;
                else if (step.kind == Step::Kind::unsettled)
                    found.unsettled.push_back(std::move(step.x));
                else if (step.kind == Step::Kind::halved) {
                    ++found.halved;
                    const Clock::time_point now = Clock::now();
                    Profiler::Get().Record(BoxSearchTimer(step.by == 0 ? 7 : 8), now, now);
                }
                else if (step.kind == Step::Kind::solution && std::none_of(found.solutions.begin(), found.solutions.end(), [&](const std::vector<double> &y) {
                             for (size_t j = 0; j < n; ++j)
                                 if (std::abs(step.x[j] - y[j]) > 1e3 * std::numeric_limits<double>::epsilon() * scale[j])
                                     return false;
                             return true;
                         })) {
                    found.solutions.push_back(std::move(step.x));
                    found.bounds.push_back(std::move(step.bounds));
                }
            }

        public:
            BoxSearch(const System &system, std::vector<double> lo, std::vector<double> hi) : system(system), n(system.Unknowns()) {
                if constexpr (requires { system.Filters(); })
                    filters = system.Filters();
                for (size_t j = 0; j < n; ++j)
                    scale.push_back(std::max({std::abs(lo[j]), std::abs(hi[j]), hi[j] - lo[j]}));
                whole = {std::move(lo), std::move(hi)};
            }

            // a known solution at c, at a corner of the domain (a coordinate within a thousandfold rounding of a bound is on it, in two
            // unknowns at least): the box about it in which `OnlyAbout` holds is excluded from later searches, the ball about c its place.
            // True where one was
            bool ExcludeCorner(std::vector<double> c) {
                const double eps = std::numeric_limits<double>::epsilon();
                std::vector<int> side(n, 0);
                for (size_t i = 0; i < n; ++i) {
                    if (std::abs(c[i] - whole.lo[i]) <= 1e3 * eps * scale[i])
                        c[i] = whole.lo[i], side[i] = 1;
                    else if (std::abs(c[i] - whole.hi[i]) <= 1e3 * eps * scale[i])
                        c[i] = whole.hi[i], side[i] = -1;
                }
                if (std::count(side.begin(), side.end(), 0) > 1)
                    return false;
                const std::optional<Box> e = CornerBox(c, side);
                if (e)
                    excluded.push_back(*e);
                return e.has_value();
            }

            // the boxes one after another, the last pushed first; "box search boxes" counts them
            Found Solutions(size_t budget) const {
                Region timed(BoxSearchTimer(0));
                Found found;
                found.emptyBy.assign(n, 0);
                std::vector<Box> open{whole};
                while (!open.empty()) {
                    if (found.boxes == budget) {
                        found.isComplete = false;
                        break;
                    }
                    ++found.boxes;
                    const Box own = std::move(open.back());
                    open.pop_back();
                    Step step = StepOn(own);
                    if (step.kind == Step::Kind::halved)
                        for (Box &half : Halves(own, step))
                            open.push_back(std::move(half));
                    Take(step, found);
                }
                static const Timer boxing("planex brep box search boxes", false);
                const Clock::time_point now = Clock::now();
                for (size_t k = 0; k < found.boxes; ++k)
                    Profiler::Get().Record(boxing, now, now);
                return found;
            }

        private:
            Box whole;
    };

}
