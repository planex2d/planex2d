// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/prismmesh.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace planex2d::ssi {

    std::array<Bracket, 2> BorderCurve::Bounds() const {
        std::array<Bracket, 2> out;
        for (size_t i = 0; i < 2; ++i) {
            double spread = 0.0;
            for (size_t k = 1; k < c[i].size(); ++k)
                spread += std::abs(c[i][k]);
            out[i] = {c[i][0] - spread, c[i][0] + spread};
        }
        return out;
    }

    bool BorderCurve::Meets(double s0, double s1, double x0, double x1) const {
        const std::array<Bracket, 2> bounds = Bounds();
        if (bounds[0].hi < s0 || bounds[0].lo > s1 || bounds[1].hi < x0 || bounds[1].lo > x1)
            return false;
        std::vector<double> at{-1.0, 1.0};
        for (size_t i = 0; i < 2; ++i)
            for (const double level : i == 0 ? std::array{s0, s1} : std::array{x0, x1}) {
                std::vector<double> shifted = c[i];
                shifted[0] -= level;
                for (const double t : ChebyshevRoots(shifted))
                    at.push_back(t);
            }
        std::sort(at.begin(), at.end());
        const auto isInside = [&](double t) {
            const Point2 p = At(t);
            return p[0] >= s0 && p[0] <= s1 && p[1] >= x0 && p[1] <= x1;
        };
        for (size_t k = 0; k < at.size(); ++k)
            if (isInside(at[k]) || (k + 1 < at.size() && isInside(0.5 * (at[k] + at[k + 1]))))
                return true;
        return false;
    }

    size_t BorderCurve::CrossingsAbove(const Point2 &p) const {
        const std::array<Bracket, 2> bounds = Bounds();
        if (bounds[0].hi < p[0] || bounds[0].lo > p[0] || bounds[1].hi <= p[1])
            return 0;
        std::vector<double> shifted = c[0];
        shifted[0] -= p[0];
        size_t count = 0;
        for (const double t : ChebyshevRoots(shifted))
            if (t < 1.0 && ChebyshevAt(c[1], t) > p[1])
                ++count;
        return count;
    }

    Point2 PrismCell::At(double a, double b) const {
        const double t = 0.5 * (1.0 - a) * t0 + 0.5 * (1.0 + a) * t1, n = 0.5 * (1.0 - b) * n0 + 0.5 * (1.0 + b) * n1;
        const Point2 c = piece.C(t), d = piece.D(t);
        if (!isFan)
            return {c[0] + n * d[0], c[1] + n * d[1]};
        return {(c[0] + inner * d[0]) * n + centre[0] * (1.0 - n), (c[1] + inner * d[1]) * n + centre[1] * (1.0 - n)};
    }

    std::array<Point2, 2> PrismCell::Slopes(double a, double b) const {
        const double t = 0.5 * (1.0 - a) * t0 + 0.5 * (1.0 + a) * t1, n = 0.5 * (1.0 - b) * n0 + 0.5 * (1.0 + b) * n1;
        const double ta = 0.5 * (t1 - t0), nb = 0.5 * (n1 - n0);
        const Point2 c = piece.C(t), d = piece.D(t), cs = piece.CSlope(t), ds = piece.DSlope(t);
        if (!isFan)
            return {Point2{(cs[0] + n * ds[0]) * ta, (cs[1] + n * ds[1]) * ta}, Point2{d[0] * nb, d[1] * nb}};
        return {Point2{(cs[0] + inner * ds[0]) * n * ta, (cs[1] + inner * ds[1]) * n * ta},
                Point2{(c[0] + inner * d[0] - centre[0]) * nb, (c[1] + inner * d[1] - centre[1]) * nb}};
    }

    // the sides a = +-1 straight (the map is linear in b)
    std::array<BorderCurve, 4> PrismCell::Borders(size_t degree) const {
        std::array<BorderCurve, 4> out;
        for (size_t side = 0; side < 4; ++side) {
            const size_t d = side % 2 == 0 ? degree : 1;
            std::array<std::vector<double>, 2> values{std::vector<double>(d + 1), std::vector<double>(d + 1)};
            for (size_t j = 0; j <= d; ++j) {
                const double u = std::cos(std::numbers::pi * (double)j / (double)d);
                const Point2 p = side == 0 ? At(u, -1.0) : side == 1 ? At(1.0, u) : side == 2 ? At(-u, 1.0) : At(-1.0, -u);
                values[0][j] = p[0];
                values[1][j] = p[1];
            }
            out[side].c = {ChebyshevOf(values[0]), ChebyshevOf(values[1])};
        }
        return out;
    }

    PrismCell PrismCell::Half(bool isAlongT, bool isSecond) const {
        PrismCell out = *this;
        ++out.halvings;
        const double tm = 0.5 * (t0 + t1), nm = 0.5 * (n0 + n1);
        if (isAlongT)
            (isSecond ? out.t0 : out.t1) = tm;
        else
            (isSecond ? out.n0 : out.n1) = nm;
        return out;
    }

    std::vector<double> PrismChain::ArcLengths() const {
        std::vector<double> out{0.0};
        const size_t n = points.size() + (isClosed ? 1 : 0);
        for (size_t i = 1; i < n; ++i) {
            const Point2 &p = points[i - 1], &q = points[i % points.size()];
            out.push_back(out.back() + std::sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1])));
        }
        return out;
    }

    double PrismChain::SignedArea() const {
        double sum = 0.0;
        for (size_t i = 0; i < points.size(); ++i) {
            const Point2 &p = points[i], &q = points[(i + 1) % points.size()];
            sum += p[0] * q[1] - q[0] * p[1];
        }
        return 0.5 * sum;
    }

    // the chain point nearest an arc length
    static size_t NearestAt(const std::vector<double> &arc, double at) {
        const size_t i = (size_t)(std::lower_bound(arc.begin(), arc.end(), at) - arc.begin());
        return i == 0 ? 0 : i == arc.size() ? arc.size() - 1 : at - arc[i - 1] <= arc[i] - at ? i - 1 : i;
    }

    // a piece from the chain point nearest its start to the one nearest its end; each node a distinct point in the chain's
    // order, the one nearest its Lobatto node after the node before it's, leaving one for each node after it (two nodes
    // on one point made the system singular, the piece NaN: a spacing at a fold wider than the nodes' there), interpolated
    // at its own arc-length parameter (taken at the node, its offset of up to half a spacing along the chain wrinkled c
    // across it: the valley test's bend 14 against 3e-7 on the plate)
    std::vector<PrismPiece> PrismChain::Pieces(const std::vector<double> &breaks, size_t degree) const {
        const std::vector<double> arc = ArcLengths();
        const double total = arc.back();
        const size_t count = breaks.size() - 1;
        std::vector<PrismPiece> out(count);
        std::vector<std::array<Point2, 2>> raw(count);
        for (size_t p = 0; p < count; ++p) {
            PrismPiece &piece = out[p];
            const size_t i0 = NearestAt(arc, total * breaks[p]), i1 = NearestAt(arc, total * breaks[p + 1]);
            const double from = arc[i0], to = arc[i1];
            std::vector<std::vector<double>> system(degree + 1, std::vector<double>(degree + 3));
            size_t taken = i0;
            for (size_t j = degree + 1; j-- > 0;) {
                const size_t nearest = NearestAt(arc, from + 0.5 * (std::cos(std::numbers::pi * (double)j / (double)degree) + 1.0) * (to - from));
                const size_t i = j == 0 ? i1 : j == degree ? i0 : std::min(i1, std::clamp(nearest, taken + 1, std::max(taken + 1, i1 - std::min(i1, j))));
                taken = i;
                const double t = 2.0 * (arc[i] - from) / (to - from) - 1.0;
                for (size_t k = 0; k <= degree; ++k)
                    system[j][k] = std::cos((double)k * std::acos(std::clamp(t, -1.0, 1.0)));
                system[j][degree + 1] = points[i % points.size()][0];
                system[j][degree + 2] = points[i % points.size()][1];
            }
            for (size_t k = 0; k <= degree; ++k) {
                size_t pivot = k;
                for (size_t r = k + 1; r <= degree; ++r)
                    if (std::abs(system[r][k]) > std::abs(system[pivot][k]))
                        pivot = r;
                std::swap(system[k], system[pivot]);
                for (size_t r = 0; r <= degree; ++r) {
                    if (r == k)
                        continue;
                    const double factor = system[r][k] / system[k][k];
                    for (size_t m = k; m < degree + 3; ++m)
                        system[r][m] -= factor * system[k][m];
                }
            }
            piece.c = {std::vector<double>(degree + 1), std::vector<double>(degree + 1)};
            for (size_t k = 0; k <= degree; ++k)
                for (size_t i = 0; i < 2; ++i)
                    piece.c[i][k] = system[k][degree + 1 + i] / system[k][k];
            piece.cSlope = {ChebyshevDerivative(piece.c[0]), ChebyshevDerivative(piece.c[1])};
            piece.ends = {points[i0 % points.size()], points[i1 % points.size()]};
            const double half = 0.5 * (to - from);
            piece.d = {piece.cSlope[1], piece.cSlope[0]};
            for (double &x : piece.d[0])
                x = -x / half;
            for (double &x : piece.d[1])
                x /= half;
            raw[p] = {Point2{ChebyshevAt(piece.d[0], -1.0), ChebyshevAt(piece.d[1], -1.0)}, Point2{ChebyshevAt(piece.d[0], 1.0), ChebyshevAt(piece.d[1], 1.0)}};
        }
        std::vector<Point2> joins(count + 1);
        for (size_t p = 0; p <= count; ++p) {
            const bool hasBefore = p > 0 || isClosed, hasAfter = p < count || isClosed;
            const Point2 before = raw[(p + count - 1) % count][1], after = raw[p % count][0];
            joins[p] = hasBefore && hasAfter ? Point2{0.5 * (before[0] + after[0]), 0.5 * (before[1] + after[1])} : hasBefore ? before : after;
        }
        if (isClosed)
            joins[count] = joins[0];
        for (size_t p = 0; p < count; ++p) {
            PrismPiece &piece = out[p];
            for (size_t i = 0; i < 2; ++i) {
                const double d0 = joins[p][i] - raw[p][0][i], d1 = joins[p + 1][i] - raw[p][1][i];
                piece.d[i][0] += 0.5 * (d0 + d1);
                piece.d[i][1] += 0.5 * (d1 - d0);
            }
            piece.endDirections = {joins[p], joins[p + 1]};
            piece.dSlope = {ChebyshevDerivative(piece.d[0]), ChebyshevDerivative(piece.d[1])};
        }
        return out;
    }

    size_t PrismChain::Spacings(double from, double to) const {
        const std::vector<double> arc = ArcLengths();
        return NearestAt(arc, arc.back() * to) - NearestAt(arc, arc.back() * from);
    }

    double PrismChain::Miss(double from, double to, const PrismPiece &piece) const {
        const std::vector<double> arc = ArcLengths();
        const double total = arc.back(), a = arc[NearestAt(arc, total * from)], b = arc[NearestAt(arc, total * to)];
        double worst = 0.0;
        for (size_t i = 0; i < arc.size(); ++i) {
            if (arc[i] < a || arc[i] > b)
                continue;
            const Point2 c = piece.C(2.0 * (arc[i] - a) / (b - a) - 1.0), &p = points[i % points.size()];
            const double squared = (c[0] - p[0]) * (c[0] - p[0]) + (c[1] - p[1]) * (c[1] - p[1]);
            worst = squared > worst || std::isnan(squared) ? squared : worst;
        }
        return std::sqrt(worst);
    }

}
