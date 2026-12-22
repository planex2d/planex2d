// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/ssi/prismmesh.hpp"
#include "planex/core/timer.hpp"

namespace planex2d::ssi {

    // across a face's lines u = middle + 4 atan(s) where u is an angle (an equation of trigonometric degree k in u, times
    // (1 + s^2)^(2 k), a polynomial of degree 4 k in s), else u = s; degree: the equation's in s
    struct Across {
        size_t degree;
        bool isAngle;
        double middle = 0.0;

        double U(double s) const { return isAngle ? middle + 4.0 * std::atan(s) : s; }
        double S(double u) const { return isAngle ? std::tan(0.25 * (u - middle)) : u; }
        double Lift(double s) const {
            double w = 1.0;
            for (size_t k = 0; isAngle && k < degree / 2; ++k)
                w *= 1.0 + s * s;
            return w;
        }
    };

    // an equation of known degree in two variables u, v over a box of them (each through its `Across`: the equation
    // times both lifts a polynomial in (s, x)), searched for the points where a pair of its forms is 0
    template <class Value, class Rounding, class Tolerance>
    class PolynomialBox {
        public:
            // det: the pair's Jacobian determinant there; uLo to uHi, vLo to vHi: the box or cell it was proven in
            struct Solution {
                double u, v, det;
                double uLo = 0.0, uHi = 0.0, vLo = 0.0, vHi = 0.0;
            };

        private:
            // open: each of the two pairs still searched on it
            struct Box {
                double s0, s1, x0, x1;
                std::array<bool, 2> open{true, true};

                Point2 At(double s, double x) const { return {0.5 * (s0 + s1) + 0.5 * (s1 - s0) * s, 0.5 * (x0 + x1) + 0.5 * (x1 - x0) * x}; }
            };
            const Value &value;
            const Rounding &rounding;
            const Tolerance &tolerance;
            Across first, second;
            Box whole;

            // the equation on the box in Chebyshev form (s and x each mapped to [-1, 1]) and each coefficient's rounding
            // (the transform sums values with weights of 2 at most along each variable)
            Bounded FormOn(const Box &b, const Chebyshev2 &ws, const Chebyshev2 &wx) const {
                Chebyshev2 values(first.degree + 1, second.degree + 1);
                double rounded = 0.0;
                for (size_t i = 0; i <= first.degree; ++i) {
                    const double s = Node(b.s0, b.s1, i, first.degree), u = first.U(s);
                    for (size_t j = 0; j <= second.degree; ++j) {
                        const double x = Node(b.x0, b.x1, j, second.degree), v = second.U(x), lift = first.Lift(s) * second.Lift(x);
                        values.At(i, j) = value(u, v) * lift;
                        rounded = std::max(rounded, rounding(u, v) * lift);
                    }
                }
                return {Chebyshev2Of(values, ws, wx), Chebyshev2(first.degree + 1, second.degree + 1, 4.0 * rounded)};
            }
            // Newton on the pair from the box's middle, in its own [-1, 1] coordinates, until its step no longer shrinks (the
            // rounding reached) or is below a double's resolution: the point where it settles inside the box with both
            // forms within their rounding there, and the Jacobian's determinant there
            static std::optional<std::array<double, 3>> ZeroIn(const Bounded &g, const Bounded &h) {
                const Chebyshev2 gs = g.f.AlongS(), gx = g.f.AlongX(), hs = h.f.AlongS(), hx = h.f.AlongX();
                double s = 0.0, x = 0.0, last = std::numeric_limits<double>::infinity(), det = 0.0;
                for (int k = 0; k < halvings; ++k) {
                    const double a = gs.At(s, x), b = gx.At(s, x), c = hs.At(s, x), d = hx.At(s, x), vg = g.f.At(s, x), vh = h.f.At(s, x);
                    det = a * d - b * c;
                    const double ds = (d * vg - b * vh) / det, dx = (a * vh - c * vg) / det, step = std::abs(ds) + std::abs(dx);
                    if (!std::isfinite(step))
                        return std::nullopt;
                    if (step >= last)
                        break;
                    s -= ds;
                    x -= dx;
                    last = step;
                    if (std::abs(s) > 2.0 || std::abs(x) > 2.0)
                        return std::nullopt;
                    if (step <= 8.0 * std::numeric_limits<double>::epsilon())
                        break;
                }
                const bool isZero = std::abs(g.f.At(s, x)) <= g.r.Mass() && std::abs(h.f.At(s, x)) <= h.r.Mass();
                return isZero && s >= -1.0 && s < 1.0 && x >= -1.0 && x < 1.0 ? std::optional(std::array{s, x, det}) : std::nullopt;
            }

            // no fold and no point where the normals are parallel on the cut, along a valley. Where the equation's second
            // slope along the lines keeps one sign on the box, each line has one extremum at most on it, and where that
            // lies inside the box the extrema form the valley, whose stretches end where the slope along the lines is 0 on
            // the box's x sides (there the valley point is that side's, by knowing); along a stretch the equation h has
            // h'' = (F_ss F_xx - F_sx^2) / F_xx, bounded on the box (the determinant as one form: bounded factor by factor
            // its cancellation was lost, the plane on a torus moved by 1e-8 never cleared), so between two of its points h
            // lies within bend d^2 / 8 of the line through them.
            // Clear where on every stretch h keeps one sign beyond that (no two roots meet on a line: a gap, or a band of
            // two cuts), or stays within what a point the touch band (1e-7) off the other surface takes (`tolerance`): the
            // faces lie within the band of each other along it, a touch, left out. The rest is searched as any box (h sampled at a few points
            // alone missed the narrow dip of a near fork: fuzz seeds 3154, 3004), and so is a box whose slope along the
            // lines comes within its rounding of 0 at an end or turn of an x side's: the valley runs along that side or
            // touches it, its stretches' ends unknown (a torus with a box face tangent to it twice: its mirror plane the
            // window's middle, its near fork's folds on the box edge there, fuzz seed 3014). Patch: a box or a prism cell.
            // A stretch is also clear where isKnown(u, v) holds at every sample's valley point: in the prism mesh's
            // innermost layer, on the traced contact (each within 1e-7 of the other surface in 3D, the option 1
            // there only: the rounding's stray along a cell's degree stays above the touch band)
            template <class Patch, class Known>
            bool IsClearAlongValley(const Patch &b, const Bounded &f, const Known &isKnown) const {
                const Bounded slope = f.AlongX(), across = f.AlongS(), secondSlope = slope.AlongX();
                const Range fxx = secondSlope.Values();
                if (!fxx.IsOfOneSign())
                    return false;
                const std::vector<double> lo = slope.f.AtX(-1.0), hi = slope.f.AtX(1.0);
                std::vector<std::pair<double, std::optional<double>>> ends{{-1.0, std::nullopt}, {1.0, std::nullopt}};
                for (const auto &[side, x] : {std::pair{&lo, -1.0}, std::pair{&hi, 1.0}}) {
                    for (const double y : ValuesAt(*side, MonotoneBreaks(ChebyshevDerivative(*side))))
                        if (std::abs(y) <= slope.r.Mass())
                            return false;
                    for (const double e : ChebyshevRoots(*side))
                        ends.push_back({e, x});
                }
                std::sort(ends.begin(), ends.end());
                const size_t m = f.f.rows - 1;
                // the determinant's form only on a box with a stretch (its product the dearest step)
                std::optional<double> bend;
                for (size_t k = 0; k + 1 < ends.size(); ++k) {
                    const double mid = 0.5 * (ends[k].first + ends[k + 1].first), half = 0.5 * (ends[k + 1].first - ends[k].first);
                    if (!(half > 0.0) || (ChebyshevAt(lo, mid) > 0.0) == (ChebyshevAt(hi, mid) > 0.0))
                        continue;
                    if (!bend) {
                        const Range det = across.AlongS().Times(secondSlope).Minus(across.AlongX().Times(across.AlongX())).Values();
                        bend = std::max(std::abs(det.lo), std::abs(det.hi)) / std::min(std::abs(fxx.lo), std::abs(fxx.hi));
                    }
                    const auto isClear = [&](size_t n) {
                        std::vector<double> s(n + 1), h(n + 1), within(n + 1);
                        bool isOnContact = true;
                        for (size_t j = 0; j <= n; ++j) {
                            const std::pair<double, std::optional<double>> *end = j == 0 ? &ends[k + 1] : j == n ? &ends[k] : nullptr;
                            s[j] = end ? end->first : mid + half * std::cos(std::numbers::pi * (double)j / (double)n);
                            const std::vector<double> q = slope.f.AtS(s[j]);
                            const double x = end && end->second ? *end->second : MonotoneRoot(q, ChebyshevDerivative(q), {-1.0, 1.0});
                            h[j] = f.f.At(s[j], x);
                            const auto [sg, xg] = b.At(s[j], x);
                            within[j] = tolerance(first.U(sg), second.U(xg)) * first.Lift(sg) * second.Lift(xg);
                            isOnContact = isOnContact && isKnown(first.U(sg), second.U(xg));
                        }
                        if (isOnContact)
                            return true;
                        bool isTouching = true, isApart = true;
                        for (size_t j = 0; j < n; ++j) {
                            const double stray = 0.125 * *bend * (s[j] - s[j + 1]) * (s[j] - s[j + 1]);
                            isTouching = isTouching && std::max(std::abs(h[j]), std::abs(h[j + 1])) + stray <= std::min(within[j], within[j + 1]);
                            isApart = isApart && (h[j] > 0.0) == (h[0] > 0.0) && (h[j + 1] > 0.0) == (h[0] > 0.0) && std::abs(h[j]) > stray &&
                                      std::abs(h[j + 1]) > stray;
                        }
                        return isTouching || isApart;
                    };
                    // the stray falls with the points' spacing squared, 4 times per doubling (the box's own degree left it 1
                    // to 30 times too large along a plane on a torus moved by 1e-8); past 64 points the box is searched
                    // as any other
                    for (size_t n = m; !isClear(n); n *= 2)
                        if (2 * n > 64)
                            return false;
                }
                return true;
            }

            // far more boxes than isolated points need (a few dozen each), and the cut's length at a box's width of 1/64 of
            // the face (proving no fold along it); a prism mesh's cells and its boxes together
            static constexpr size_t budget = 4096;
            // a prism piece's degree (a performance knob, not a tolerance: pieces are halved where it does not fit)
            static constexpr size_t prismDegree = 6;

            // the equation on a prism cell in Chebyshev form (a along t, b across): the window's form composed with the
            // cell's map (T_i of each coordinate by the recurrence), each coefficient's rounding carried, sound under the
            // valley test's derivatives (a form sampled on the cell carried its rounding into them growing as its degree
            // in a to the fourth); degree (deg_s + deg_x) k in a, deg_s + deg_x in b
            Bounded FormOn(const PrismCell &c, const Bounded &window) const {
                const Bounded zero{Chebyshev2(1, 1), Chebyshev2(1, 1)}, one{Chebyshev2(1, 1, 1.0), Chebyshev2(1, 1)};
                const std::array<std::array<double, 2>, 2> range{{{whole.s0, whole.s1}, {whole.x0, whole.x1}}};
                std::array<std::vector<Bounded>, 2> t;
                for (size_t i = 0; i < 2; ++i) {
                    const double middle = 0.5 * (range[i][0] + range[i][1]), half = 0.5 * (range[i][1] - range[i][0]);
                    const Bounded along = zero.Plus(MapOf(c, i), 1.0 / half).Plus(one, -middle / half);
                    t[i] = {one, along};
                    while (t[i].size() <= (i == 0 ? first.degree : second.degree))
                        t[i].push_back(zero.Plus(along.Product(t[i].back()), 2.0).Plus(t[i][t[i].size() - 2], -1.0));
                }
                Bounded out = zero;
                for (size_t i = 0; i <= first.degree; ++i) {
                    Bounded q = zero;
                    for (size_t j = 0; j <= second.degree; ++j)
                        q = q.Plus(t[1][j], window.f.At(i, j), window.r.At(i, j));
                    out = out.Plus(t[0][i].Product(q), 1.0);
                }
                return out;
            }
            // the cell's Jacobian determinant, degree 2k in a and 1 in b, each sample's rounding 4 eps of its terms
            static Bounded JacobianOf(const PrismCell &c) {
                const size_t da = 2 * prismDegree;
                Chebyshev2 values(da + 1, 2);
                double rounded = 0.0;
                for (size_t i = 0; i <= da; ++i)
                    for (size_t j = 0; j < 2; ++j) {
                        const auto [along, across] = c.Slopes(Node(-1.0, 1.0, i, da), Node(-1.0, 1.0, j, 1));
                        const double p = along[0] * across[1], q = along[1] * across[0];
                        values.At(i, j) = p - q;
                        rounded = std::max({rounded, std::abs(p), std::abs(q)});
                    }
                return {Chebyshev2Of(values, ChebyshevWeights(da), ChebyshevWeights(1)),
                        Chebyshev2(da + 1, 2, 4.0 * std::numeric_limits<double>::epsilon() * rounded)};
            }
            // the cell's map's coordinate (0: s, 1: x), degree k in a and 1 in b
            static Bounded MapOf(const PrismCell &c, size_t coordinate) {
                Chebyshev2 values(prismDegree + 1, 2);
                double largest = 0.0;
                for (size_t i = 0; i <= prismDegree; ++i)
                    for (size_t j = 0; j < 2; ++j) {
                        values.At(i, j) = c.At(Node(-1.0, 1.0, i, prismDegree), Node(-1.0, 1.0, j, 1))[coordinate];
                        largest = std::max(largest, std::abs(values.At(i, j)));
                    }
                return {Chebyshev2Of(values, ChebyshevWeights(prismDegree), ChebyshevWeights(1)),
                        Chebyshev2(prismDegree + 1, 2, 4.0 * std::numeric_limits<double>::epsilon() * largest)};
            }
            // a cell outside the innermost layer: one to one, and its equation G of one sign, else each pair closed as on a
            // box: pair A (G, H), H = s_a G_b - s_b G_a (F_x times the Jacobian), pair B (G_a, G_b); the points found in
            // the window
            std::optional<std::array<std::vector<Solution>, 2>> ProvenOn(const PrismCell &c, const Bounded &g) const {
                std::array<std::vector<Solution>, 2> out;
                if (!JacobianOf(c).Values().IsOfOneSign())
                    return std::nullopt;
                if (g.Values().IsOfOneSign())
                    return out;
                const Bounded ga = g.AlongS(), gb = g.AlongX(), s = MapOf(c, 0);
                const std::array<std::array<Bounded, 2>, 2> pairs{std::array{g, s.AlongS().Times(gb).Minus(s.AlongX().Times(ga))}, std::array{ga, gb}};
                for (size_t m = 0; m < 2; ++m) {
                    const std::array<Bounded, 2> &gh = pairs[m];
                    if (gh[0].Values().IsOfOneSign() || gh[1].Values().IsOfOneSign())
                        continue;
                    const Bounded gs = gh[0].AlongS(), gx = gh[0].AlongX(), hs = gh[1].AlongS(), hx = gh[1].AlongX();
                    if (!Determinant(gs.Values(), gx.Values(), hs.Values(), hx.Values()).IsOfOneSign())
                        return std::nullopt;
                    const std::optional<std::array<double, 3>> p = ZeroIn(gh[0], gh[1]);
                    if (!p)
                        return std::nullopt;
                    const auto [s0, x0] = c.At((*p)[0], (*p)[1]);
                    const auto rs = s.Values(), rx = MapOf(c, 1).Values();
                    if (s0 >= whole.s0 && s0 <= whole.s1 && x0 >= whole.x0 && x0 <= whole.x1)
                        out[m].push_back({first.U(s0), second.U(x0), (*p)[2], first.U(rs.lo), first.U(rs.hi), second.U(rx.lo), second.U(rx.hi)});
                }
                return out;
            }

            // the proven cells (their borders) and centre boxes; free: the border curves of the cells' union (the outermost
            // offset curves, the innermost inward and a fan's inner curve, an open chain's end cross lines, the left-out
            // cells' borders)
            struct Mesh {
                std::vector<std::array<BorderCurve, 4>> cells;
                std::vector<BorderCurve> free;
                std::vector<Box> centres;

                bool IsInCell(const Point2 &p) const {
                    for (const std::array<BorderCurve, 4> &borders : cells) {
                        size_t count = 0;
                        for (const BorderCurve &border : borders)
                            count += border.CrossingsAbove(p);
                        if (count % 2 == 1)
                            return true;
                    }
                    return false;
                }
                // no free border meets the box and a corner lies in a proven cell (the box connected, then wholly in the
                // union), or the box lies in a centre box
                bool Contains(const Box &b) const {
                    for (const Box &c : centres)
                        if (b.s0 >= c.s0 && b.s1 <= c.s1 && b.x0 >= c.x0 && b.x1 <= c.x1)
                            return true;
                    for (const BorderCurve &border : free)
                        if (border.Meets(b.s0, b.s1, b.x0, b.x1))
                            return false;
                    return IsInCell({b.s0, b.x0});
                }
                bool Holds(const Point2 &p) const {
                    for (const Box &c : centres)
                        if (p[0] >= c.s0 && p[0] <= c.s1 && p[1] >= c.x0 && p[1] <= c.x1)
                            return true;
                    return IsInCell(p);
                }
            };
            struct Uncovered {
                bool Contains(const Box &) const { return false; }
                bool Holds(const Point2 &) const { return false; }
            };

            // the box search from the whole window, boxes counted on from used: a box the covers contain closed; a box
            // clear along a valley closed for both pairs; else closed for a pair where either form keeps one sign or its
            // isClear rules it out, or where the pair's Jacobian keeps one sign and Newton finds its one point (dropped
            // where the covers hold it); else halved across the variable the equation varies most along (a feature along
            // one variable costs boxes only across it). False past the budget
            template <class PairA, class ClearA, class PairB, class ClearB, class Covers>
            bool SearchBoxes(size_t used, const PairA &pairA, const ClearA &isClearA, const PairB &pairB, const ClearB &isClearB, const Covers &covers,
                             std::array<std::vector<Solution>, 2> &out) const {
                const Chebyshev2 ws = ChebyshevWeights(first.degree), wx = ChebyshevWeights(second.degree);
                const auto isUnknown = [](double, double) { return false; };
                std::vector<Box> open{whole};
                for (size_t boxes = used; !open.empty(); ++boxes) {
                    if (boxes == budget)
                        return false;
                    Box b = open.back();
                    open.pop_back();
                    if (covers.Contains(b))
                        continue;
                    const Bounded f = FormOn(b, ws, wx);
                    const std::array<std::array<Bounded, 2>, 2> pairs{pairA(f), pairB(f)};
                    const std::array<bool, 2> clear{isClearA(f), isClearB(f)};
                    if (IsClearAlongValley(b, f, isUnknown))
                        continue;
                    for (size_t k = 0; k < 2; ++k) {
                        if (!b.open[k])
                            continue;
                        const std::array<Bounded, 2> &gh = pairs[k];
                        if (clear[k] || gh[0].Values().IsOfOneSign() || gh[1].Values().IsOfOneSign()) {
                            b.open[k] = false;
                            continue;
                        }
                        const Bounded gs = gh[0].AlongS(), gx = gh[0].AlongX(), hs = gh[1].AlongS(), hx = gh[1].AlongX();
                        if (!Determinant(gs.Values(), gx.Values(), hs.Values(), hx.Values()).IsOfOneSign())
                            continue;
                        if (const std::optional<std::array<double, 3>> p = ZeroIn(gh[0], gh[1])) {
                            const double s = 0.5 * (b.s0 + b.s1) + 0.5 * (b.s1 - b.s0) * (*p)[0], x = 0.5 * (b.x0 + b.x1) + 0.5 * (b.x1 - b.x0) * (*p)[1];
                            if (!covers.Holds({s, x}))
                                out[k].push_back({first.U(s), second.U(x), (*p)[2], first.U(b.s0), first.U(b.s1), second.U(b.x0), second.U(b.x1)});
                            b.open[k] = false;
                        }
                    }
                    if (!b.open[0] && !b.open[1])
                        continue;
                    const double sm = 0.5 * (b.s0 + b.s1), xm = 0.5 * (b.x0 + b.x1);
                    const bool isAcross = f.f.MassAlongS() >= f.f.MassAlongX();
                    open.push_back(isAcross ? Box{b.s0, sm, b.x0, b.x1, b.open} : Box{b.s0, b.s1, b.x0, xm, b.open});
                    open.push_back(isAcross ? Box{sm, b.s1, b.x0, b.x1, b.open} : Box{b.s0, b.s1, xm, b.x1, b.open});
                }
                return true;
            }

        public:
            PolynomialBox(const Value &value, const Rounding &rounding, const Tolerance &tolerance, Across first, Across second, double u0, double u1, double v0,
                          double v1)
                : value(value), rounding(rounding), tolerance(tolerance), first(first), second(second), whole{first.S(u0), first.S(u1), second.S(v0), second.S(v1)} {}

            // a line tangent to a contact (F and both its slopes 0 along it) meets it in a fourfold root, where every slope
            // along the line is 0; across the lines the pair (F_s, F_sx) is regular there, its Jacobian F_ss F_sxx
            std::optional<Solution> ContactFold() const {
                const Bounded across = FormOn(whole, ChebyshevWeights(first.degree), ChebyshevWeights(second.degree)).AlongS();
                const std::optional<std::array<double, 3>> p = ZeroIn(across, across.AlongX());
                if (!p)
                    return std::nullopt;
                const double s = 0.5 * (whole.s0 + whole.s1) + 0.5 * (whole.s1 - whole.s0) * (*p)[0];
                const double x = 0.5 * (whole.x0 + whole.x1) + 0.5 * (whole.x1 - whole.x0) * (*p)[1];
                return Solution{first.U(s), second.U(x), (*p)[2], first.U(whole.s0), first.U(whole.s1), second.U(whole.x0), second.U(whole.x1)};
            }

            // the points where both forms of each of two pairs of the equation's forms are 0 (pair: the two from a box's
            // form; the first the folds' (F, F_x), the second the slopes' (F_s, F_x), as `IsClearAlongValley` reads them),
            // in one pass, each box's form computed once (`SearchBoxes`). None at all past the budget: the points not isolated
            template <class PairA, class ClearA, class PairB, class ClearB>
            std::optional<std::array<std::vector<Solution>, 2>> SolvedTogether(const PairA &pairA, const ClearA &isClearA, const PairB &pairB,
                                                                               const ClearB &isClearB) const {
                static Timer searching("planex Shearing box search");
                Region reg(searching);
                std::array<std::vector<Solution>, 2> out;
                if (!SearchBoxes(0, pairA, isClearA, pairB, isClearB, Uncovered{}, out))
                    return std::nullopt;
                return out;
            }

            // `SolvedTogether` where the box search ran out of its budget along contacts (chains of (u, v), u across the
            // lines, v along them; isOnContact(u, v): a point on them): about each a prism-layer mesh. The innermost layer
            // [-w, w] proven by the valley test (its cells counted by a timer), w the narrowest of each whole piece's widest
            // passing width (its first length halved 1 to 6 times, its curve within w / 4 of the chain); a piece where none
            // passes halved, 6 times at most and while each half keeps 2 (k + 1) chain points (the trace is sparse where the
            // contact runs along the lines), then closed by the valley on the contact instead (counted); layers doubling in width
            // outward to the window's diagonal,
            // inward (a closed chain's side its curve turns to, an open chain's both sides: past its curve's centres the
            // layers folded back over the contact, the wheel) until a whole piece's cell is not one to one; the hole
            // left in the middle covered by one axis box of the equation of one sign, else fan cells over l in [0.5, 1]
            // and such a box over the rest. The rest searched by boxes, a box inside the proven cells' union closed;
            // cells and boxes in the one budget. None past it: the points not isolated
            template <class OnContact, class PairA, class ClearA, class PairB, class ClearB>
            std::optional<std::array<std::vector<Solution>, 2>> SolvedAroundContacts(const std::vector<PrismChain> &chains, const OnContact &isOnContact,
                                                                                     const PairA &pairA, const ClearA &isClearA, const PairB &pairB,
                                                                                     const ClearB &isClearB) const {
                static Timer searching("planex Shearing prism mesh");
                Region reg(searching);
                static Timer provenInnermost("planex Shearing prism innermost proven"), recognisedInnermost("planex Shearing prism innermost recognised");
                const auto isUnknown = [](double, double) { return false; };
                const size_t k = prismDegree;
                const Chebyshev2 ws = ChebyshevWeights(first.degree), wx = ChebyshevWeights(second.degree);
                const Bounded window = FormOn(whole, ws, wx);
                const double diagonal = std::sqrt((whole.s1 - whole.s0) * (whole.s1 - whole.s0) + (whole.x1 - whole.x0) * (whole.x1 - whole.x0));
                std::array<std::vector<Solution>, 2> out;
                Mesh mesh;
                size_t used = 0;
                // a cell wholly outside the window skipped; else proven, or halved along the variable its equation varies
                // most along, left out after 6 halvings (its borders free)
                const auto cover = [&](const PrismCell &cell) {
                    std::vector<PrismCell> open{cell};
                    while (!open.empty()) {
                        const PrismCell c = open.back();
                        open.pop_back();
                        const std::array<BorderCurve, 4> borders = c.Borders(k);
                        const std::array<Bracket, 2> lo = borders[0].Bounds(), hi = borders[2].Bounds();
                        if (std::max(lo[0].hi, hi[0].hi) < whole.s0 || std::min(lo[0].lo, hi[0].lo) > whole.s1 || std::max(lo[1].hi, hi[1].hi) < whole.x0 ||
                            std::min(lo[1].lo, hi[1].lo) > whole.x1)
                            continue;
                        if (used == budget)
                            return false;
                        ++used;
                        const Bounded g = FormOn(c, window);
                        if (const std::optional<std::array<std::vector<Solution>, 2>> found = ProvenOn(c, g)) {
                            mesh.cells.push_back(borders);
                            for (size_t m = 0; m < 2; ++m)
                                out[m].insert(out[m].end(), (*found)[m].begin(), (*found)[m].end());
                            continue;
                        }
                        if (c.halvings == 6) {
                            mesh.free.insert(mesh.free.end(), borders.begin(), borders.end());
                            continue;
                        }
                        const bool isAlongT = g.f.MassAlongS() >= g.f.MassAlongX();
                        open.push_back(c.Half(isAlongT, false));
                        open.push_back(c.Half(isAlongT, true));
                    }
                    return true;
                };
                const auto centreBox = [&](const std::vector<BorderCurve> &around) -> std::optional<std::optional<Box>> {
                    Box b{std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
                          -std::numeric_limits<double>::infinity()};
                    for (const BorderCurve &curve : around) {
                        const std::array<Bracket, 2> r = curve.Bounds();
                        b = {std::min(b.s0, r[0].lo), std::max(b.s1, r[0].hi), std::min(b.x0, r[1].lo), std::max(b.x1, r[1].hi)};
                    }
                    if (used == budget)
                        return std::nullopt;
                    ++used;
                    return FormOn(b, ws, wx).Values().IsOfOneSign() ? std::optional(b) : std::nullopt;
                };
                for (const PrismChain &traced : chains) {
                    PrismChain chain{{}, traced.isClosed};
                    for (const Point2 &p : traced.points)
                        chain.points.push_back({first.S(p[0]), second.S(p[1])});
                    const std::vector<double> initial = chain.isClosed ? std::vector{0.0, 0.25, 0.5, 0.75, 1.0} : std::vector{0.0, 1.0};
                    const double length = chain.ArcLengths().back() / (double)(initial.size() - 1);
                    std::vector<double> breaks = initial;
                    std::vector<std::pair<double, double>> recognised;
                    std::vector<PrismPiece> pieces;
                    std::vector<int> how;
                    double w = 0.0;
                    // 1: the innermost cell proven; 2: recognised on the contact (a piece past its halvings); 0: neither
                    const auto clear = [&](const PrismCell &cell, bool isRecognised) {
                        if (!JacobianOf(cell).Values().IsOfOneSign())
                            return 0;
                        const Bounded g = FormOn(cell, window);
                        return IsClearAlongValley(cell, g, isUnknown) ? 1 : isRecognised && IsClearAlongValley(cell, g, isOnContact) ? 2 : 0;
                    };
                    for (bool isChosen = false; !isChosen;) {
                        pieces = chain.Pieces(breaks, k);
                        std::vector<int> widest(pieces.size(), 0);
                        how.assign(pieces.size(), 0);
                        std::vector<bool> isRecognised(pieces.size());
                        for (size_t p = 0; p < pieces.size(); ++p) {
                            isRecognised[p] = std::find(recognised.begin(), recognised.end(), std::pair{breaks[p], breaks[p + 1]}) != recognised.end();
                            const double miss = chain.Miss(breaks[p], breaks[p + 1], pieces[p]);
                            for (int j = 1; j <= 6 && widest[p] == 0; ++j) {
                                const double width = std::ldexp(length, -j);
                                if (!(miss <= 0.25 * width))
                                    continue;
                                if (used == budget)
                                    return std::nullopt;
                                ++used;
                                how[p] = clear(PrismCell{pieces[p], -1.0, 1.0, -width, width}, isRecognised[p]);
                                widest[p] = how[p] == 0 ? 0 : j;
                            }
                        }
                        const int j = *std::max_element(widest.begin(), widest.end());
                        w = std::ldexp(length, -j);
                        isChosen = std::find(widest.begin(), widest.end(), 0) == widest.end();
                        for (size_t p = 0; isChosen && p < pieces.size(); ++p) {
                            if (widest[p] == j)
                                continue;
                            if (used == budget)
                                return std::nullopt;
                            ++used;
                            how[p] = clear(PrismCell{pieces[p], -1.0, 1.0, -w, w}, isRecognised[p]);
                            widest[p] = how[p] == 0 ? 0 : widest[p];
                        }
                        isChosen = std::find(widest.begin(), widest.end(), 0) == widest.end();
                        std::vector<double> next{breaks[0]};
                        for (size_t p = 0; p < pieces.size(); ++p) {
                            if (widest[p] == 0 && (64.0 * (breaks[p + 1] - breaks[p]) <= initial[1] || chain.Spacings(breaks[p], breaks[p + 1]) < 4 * (k + 1))) {
                                if (isRecognised[p])
                                    return std::nullopt;
                                recognised.push_back({breaks[p], breaks[p + 1]});
                            } else if (widest[p] == 0)
                                next.push_back(0.5 * (breaks[p] + breaks[p + 1]));
                            next.push_back(breaks[p + 1]);
                        }
                        breaks = next;
                    }
                    for (const int h : how)
                        Region counted(h == 1 ? provenInnermost : recognisedInnermost);
                    for (const PrismPiece &piece : pieces)
                        mesh.cells.push_back(PrismCell{piece, -1.0, 1.0, -w, w}.Borders(k));
                    const double inward = chain.isClosed ? (chain.SignedArea() > 0.0 ? 1.0 : -1.0) : 0.0;
                    std::array<double, 2> reached{w, w};
                    for (size_t which = 0; which < 2; ++which) {
                        const double side = which == 0 ? 1.0 : -1.0;
                        double &n = reached[which];
                        for (int j = 1; n <= diagonal; ++j) {
                            const double next = n + std::ldexp(w, j), n0 = side > 0.0 ? n : -next, n1 = side > 0.0 ? next : -n;
                            bool isOneToOne = true;
                            for (size_t p = 0; (side == inward || !chain.isClosed) && isOneToOne && p < pieces.size(); ++p)
                                isOneToOne = JacobianOf(PrismCell{pieces[p], -1.0, 1.0, n0, n1}).Values().IsOfOneSign();
                            if (!isOneToOne)
                                break;
                            for (const PrismPiece &piece : pieces)
                                if (!cover(PrismCell{piece, -1.0, 1.0, n0, n1}))
                                    return std::nullopt;
                            n = next;
                        }
                        std::vector<BorderCurve> edge;
                        for (const PrismPiece &piece : pieces)
                            edge.push_back(PrismCell{piece, -1.0, 1.0, side * n, side * n}.Borders(k)[0]);
                        mesh.free.insert(mesh.free.end(), edge.begin(), edge.end());
                        if (side != inward)
                            continue;
                        const std::optional<std::optional<Box>> box = centreBox(edge);
                        if (!box)
                            return std::nullopt;
                        if (*box) {
                            mesh.centres.push_back(**box);
                            continue;
                        }
                        Point2 middle{0.0, 0.0};
                        for (const Point2 &p : chain.points)
                            middle = {middle[0] + p[0] / (double)chain.points.size(), middle[1] + p[1] / (double)chain.points.size()};
                        std::vector<BorderCurve> fanEdge;
                        for (const PrismPiece &piece : pieces) {
                            const PrismCell fan{piece, -1.0, 1.0, 0.5, 1.0, true, side * n, middle};
                            if (!cover(fan))
                                return std::nullopt;
                            fanEdge.push_back(fan.Borders(k)[0]);
                        }
                        mesh.free.insert(mesh.free.end(), fanEdge.begin(), fanEdge.end());
                        const std::optional<std::optional<Box>> rest = centreBox(fanEdge);
                        if (!rest)
                            return std::nullopt;
                        if (*rest)
                            mesh.centres.push_back(**rest);
                    }
                    if (!chain.isClosed)
                        for (const auto &[piece, t] : {std::pair{&pieces.front(), -1.0}, std::pair{&pieces.back(), 1.0}})
                            mesh.free.push_back(PrismCell{*piece, t, t, -reached[1], reached[0]}.Borders(k)[1]);
                }
                if (!SearchBoxes(used, pairA, isClearA, pairB, isClearB, mesh, out))
                    return std::nullopt;
                return out;
            }
    };

}
