// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/sharedborder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

#include "planex/brep/ssi/lines.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d::ssi {

    namespace {

        // a surface's poles on a shared border, the direction it leaves the border in, which border (V0, V1, U0, U1) and
        // whether its poles run from end to start
        struct Border {
            std::vector<size_t> poles;
            Vector3 into;
            size_t side = 0;
            bool isReversed = false;
        };

        // a Bezier patch seen from a border: pole (i along it, k across from it, k = 0 on it) at i * (across + 1) + k
        struct Net {
            size_t along = 0, across = 0;
            std::vector<Vector3> poles;

            const Vector3 &At(size_t i, size_t k) const { return poles[i * (across + 1) + k]; }
            BBox3 Box() const {
                BBox3 b;
                for (const Vector3 &p : poles)
                    b.Grow(p);
                return b;
            }
            Vector3 Centroid() const {
                Vector3 c;
                for (const Vector3 &p : poles)
                    c = c + p;
                return c / (double)poles.size();
            }
            // de Casteljau at the middle, along the border or across it
            std::array<Net, 2> Halved(bool isAlong) const {
                std::array<Net, 2> out{Net{along, across, poles}, Net{along, across, poles}};
                const size_t lines = isAlong ? across + 1 : along + 1, degree = isAlong ? along : across;
                const auto index = [&](size_t line, size_t q) { return isAlong ? q * (across + 1) + line : line * (across + 1) + q; };
                for (size_t line = 0; line < lines; ++line) {
                    std::vector<Vector3> c(degree + 1);
                    for (size_t q = 0; q <= degree; ++q)
                        c[q] = poles[index(line, q)];
                    for (size_t r = 0; r <= degree; ++r) {
                        out[0].poles[index(line, r)] = c[0];
                        out[1].poles[index(line, degree - r)] = c[degree - r];
                        for (size_t q = 0; q + r < degree; ++q)
                            c[q] = (c[q] + c[q + 1]) * 0.5;
                    }
                }
                return out;
            }
            double Reach(bool isAlong) const { return isAlong ? Norm(At(along, 0) - At(0, 0)) : Norm(At(0, across) - At(0, 0)); }
        };

        bool IsClampedOpen(const BSplineMap &m) {
            const auto isClamped = [](const std::vector<double> &t, size_t p) { return t[0] == t[p] && t[t.size() - 1] == t[t.size() - 1 - p]; };
            return !m.isUClosed && !m.isVClosed && isClamped(m.uKnots, m.uDegree) && isClamped(m.vKnots, m.vDegree) &&
                   std::ranges::all_of(m.weights, [](double w) { return w > 0.0; });
        }

        bool IsPolynomial(const BSplineMap &m) {
            return std::ranges::all_of(m.weights, [&](double w) { return w == m.weights[0]; });
        }

        // the corner pole at start (isCorner), else the border row whose end poles are start and end
        std::optional<Border> BorderOf(const BSplineMap &m, const Vector3 &start, const Vector3 &end, bool isCorner) {
            const size_t n = m.UCount(), k = m.VCount();
            const auto at = [&](size_t i, size_t j) { return i * k + j; };
            const auto isAt = [&](size_t p, const Vector3 &x) { return Norm(m.poles[p] - x) <= fitTolerance; };
            const auto leaving = [&](size_t from, size_t to) { return Normalized(m.poles[to] - m.poles[from]); };
            if (isCorner) {
                for (const auto [i, j] : std::array<std::array<size_t, 2>, 4>{{{0, 0}, {n - 1, 0}, {0, k - 1}, {n - 1, k - 1}}})
                    if (isAt(at(i, j), start))
                        return Border{{at(i, j)}, leaving(at(i, j), at(i == 0 ? 1 : n - 2, j)) + leaving(at(i, j), at(i, j == 0 ? 1 : k - 2))};
                return std::nullopt;
            }
            const std::array<std::array<size_t, 2>, 4> rows{{{0, 1}, {k - 1, k - 2}, {0, 1}, {n - 1, n - 2}}};
            for (size_t r = 0; r < 4; ++r) {
                const bool isAlongU = r < 2;
                Border b{{}, {}, r, false};
                for (size_t q = 0; q < (isAlongU ? n : k); ++q) {
                    const size_t on = isAlongU ? at(q, rows[r][0]) : at(rows[r][0], q), next = isAlongU ? at(q, rows[r][1]) : at(rows[r][1], q);
                    b.poles.push_back(on);
                    b.into = b.into + leaving(on, next);
                }
                b.isReversed = isAt(b.poles.front(), end) && isAt(b.poles.back(), start);
                if (b.isReversed || (isAt(b.poles.front(), start) && isAt(b.poles.back(), end)))
                    return b;
            }
            return std::nullopt;
        }

        // every pole of m on the border within the tolerance of the plane, every other one beyond margin on side's sign
        bool IsOnSide(const BSplineMap &m, const Border &border, const Vector3 &origin, const Vector3 &normal, double side, double margin) {
            std::vector<bool> isOnBorder(m.poles.size(), false);
            for (const size_t p : border.poles)
                isOnBorder[p] = true;
            for (size_t p = 0; p < m.poles.size(); ++p) {
                const double d = Dot(normal, m.poles[p] - origin) * side;
                if (isOnBorder[p] ? std::abs(d) > fitTolerance + margin : d <= margin)
                    return false;
            }
            return true;
        }

        double Size(const BSplineMap &m) {
            double size = 0.0;
            for (const Vector3 &p : m.poles)
                size = std::max({size, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
            return size;
        }

        // a plane holding both borders' poles, the others strictly on the two sides: the border's own plane (a curved
        // planar border), else the one through it halfway between the directions the surfaces leave it in
        bool IsBorderPlaneApart(const BSplineMap &a, const BSplineMap &b, const Border &ba, const Border &bb, const Vector3 &start, const Vector3 &end, bool isCorner) {
            const double margin = 64.0 * std::numeric_limits<double>::epsilon() * std::max(Size(a), Size(b));
            const Vector3 away = Normalized(bb.into) - Normalized(ba.into), chord = isCorner ? Vector3{} : Normalized(end - start);
            std::vector<Vector3> planes{Normalized(away - chord * Dot(away, chord))};
            if (!isCorner) {
                Vector3 newell;
                for (size_t q = 0; q < ba.poles.size(); ++q)
                    newell = newell + Cross(a.poles[ba.poles[q]], a.poles[ba.poles[(q + 1) % ba.poles.size()]]);
                if (Norm(newell) > 0.0)
                    planes.insert(planes.begin(), Normalized(newell));
            }
            for (Vector3 normal : planes) {
                if (Dot(normal, ba.into) > 0.0)
                    normal = normal * -1.0;
                if (std::isfinite(Norm(normal)) && IsOnSide(a, ba, start, normal, -1.0, margin) && IsOnSide(b, bb, start, normal, 1.0, margin))
                    return true;
            }
            return false;
        }

        // the surface's Bezier patches (every inner knot brought to full multiplicity), seen from the border: [along][across]
        // from start towards end and from the border inwards
        std::vector<std::vector<Net>> PatchesFrom(const BSplineMap &m, const Border &border) {
            const size_t p = m.uDegree, q = m.vDegree;
            const std::vector<std::vector<Vector3>> grid = m.BezierGrid();
            const size_t spansU = (grid.size() - 1) / p, spansV = (grid[0].size() - 1) / q;
            const bool isAlongU = border.side < 2, isFar = border.side % 2 == 1;
            const size_t alongSpans = isAlongU ? spansU : spansV, acrossSpans = isAlongU ? spansV : spansU;
            const size_t along = isAlongU ? p : q, across = isAlongU ? q : p;
            std::vector<std::vector<Net>> out(alongSpans, std::vector<Net>(acrossSpans, Net{along, across, std::vector<Vector3>((along + 1) * (across + 1))}));
            for (size_t s = 0; s < alongSpans; ++s)
                for (size_t r = 0; r < acrossSpans; ++r)
                    for (size_t i = 0; i <= along; ++i)
                        for (size_t c = 0; c <= across; ++c) {
                            const size_t sa = border.isReversed ? alongSpans - 1 - s : s, ia = border.isReversed ? along - i : i;
                            const size_t ra = isFar ? acrossSpans - 1 - r : r, ca = isFar ? across - c : c;
                            const size_t u = isAlongU ? sa * p + ia : ra * p + ca, v = isAlongU ? ra * q + ca : sa * q + ia;
                            out[s][r].poles[i * (across + 1) + c] = grid[u][v];
                        }
            return out;
        }

        // the tube along the border: with t the piece's chord and m across towards b, at a common point of the strips
        // A(s, rho) = A(s, 0) + rho Ahat and B(u, mu) = B(u, 0) + mu Bhat (Ahat's poles (p / k)(P_ik - P_i0)),
        //   m.E >= rho alpha + mu beta, |t.E| <= rho cA + mu cB, E = A(s, 0) - B(u, 0),
        // and on one border curve m.E <= K (|t.E| + tol) + tol, K the largest |m.e'| / t.e' of the borders' derivative
        // poles: where alpha > K cA and beta > K cB the common points lie within (K + 1) tol / min(...) of the border
        bool IsTubeHolding(const Net &a, const std::vector<const Net *> &group) {
            const Vector3 t = Normalized(a.At(a.along, 0) - a.At(0, 0));
            Vector3 side;
            for (const Net *b : group)
                for (size_t i = 0; i <= b->along; ++i)
                    side = side + (b->At(i, 1) - b->At(i, 0));
            const Vector3 m = Normalized(side - t * Dot(side, t));
            if (!std::isfinite(Norm(t)) || !std::isfinite(Norm(m)))
                return false;
            double alpha = std::numeric_limits<double>::infinity(), beta = alpha, cA = 0.0, cB = 0.0, slope = 0.0, speed = alpha;
            const auto leave = [&](const Net &net, double sign, double &least, double &along) {
                for (size_t i = 0; i <= net.along; ++i) {
                    for (size_t k = 1; k <= net.across; ++k) {
                        const Vector3 d = (net.At(i, k) - net.At(i, 0)) * ((double)net.across / (double)k);
                        least = std::min(least, sign * Dot(m, d));
                        along = std::max(along, std::abs(Dot(t, d)));
                    }
                    if (i < net.along) {
                        const Vector3 e = net.At(i + 1, 0) - net.At(i, 0);
                        slope = std::max(slope, std::abs(Dot(m, e)));
                        speed = std::min(speed, Dot(t, e));
                    }
                }
            };
            leave(a, -1.0, alpha, cA);
            for (const Net *b : group)
                leave(*b, 1.0, beta, cB);
            if (!(speed > 0.0))
                return false;
            const double k = slope / speed;
            return alpha - k * cA > 1e-9 * (alpha + k * cA) && beta - k * cB > 1e-9 * (beta + k * cB);
        }

        // a's piece of the strip against every piece of b's strip its box meets: the tube holds, else halved along
        bool IsTubeProven(const Net &a, const std::vector<Net> &strip, int depth) {
            std::vector<const Net *> group;
            const BBox3 box = a.Box();
            for (const Net &b : strip)
                if (box.Overlaps(b.Box(), fitTolerance))
                    group.push_back(&b);
            if (group.empty() || IsTubeHolding(a, group))
                return true;
            if (depth == 0)
                return false;
            const std::array<Net, 2> halves = a.Halved(true);
            return IsTubeProven(halves[0], strip, depth - 1) && IsTubeProven(halves[1], strip, depth - 1);
        }

        // two patches apart: their boxes, else a plane across the line between their poles' centroids, else the larger
        // halved along its longer direction
        bool AreApart(const Net &a, const Net &b, int depth) {
            const BBox3 ba = a.Box(), bb = b.Box();
            if (!ba.Overlaps(bb, fitTolerance))
                return true;
            const Vector3 n = Normalized(b.Centroid() - a.Centroid());
            if (std::isfinite(Norm(n))) {
                double highest = -std::numeric_limits<double>::infinity(), lowest = std::numeric_limits<double>::infinity();
                for (const Vector3 &p : a.poles)
                    highest = std::max(highest, Dot(n, p));
                for (const Vector3 &p : b.poles)
                    lowest = std::min(lowest, Dot(n, p));
                if (highest + fitTolerance < lowest)
                    return true;
            }
            if (depth == 0)
                return false;
            const bool isA = Norm(ba.hi - ba.lo) >= Norm(bb.hi - bb.lo);
            const Net &larger = isA ? a : b;
            const std::array<Net, 2> halves = larger.Halved(larger.Reach(true) >= larger.Reach(false));
            return isA ? AreApart(halves[0], b, depth - 1) && AreApart(halves[1], b, depth - 1)
                       : AreApart(a, halves[0], depth - 1) && AreApart(a, halves[1], depth - 1);
        }

        // the strips' pieces by the tube, every other pair of patches apart
        bool IsTubeApart(const BSplineMap &a, const BSplineMap &b, const Border &ba, const Border &bb) {
            const std::vector<std::vector<Net>> pa = PatchesFrom(a, ba), pb = PatchesFrom(b, bb);
            std::vector<Net> strip;
            for (const std::vector<Net> &line : pb)
                strip.push_back(line[0]);
            for (const std::vector<Net> &line : pa)
                if (!IsTubeProven(line[0], strip, 6))
                    return false;
            for (const std::vector<Net> &la : pa)
                for (size_t r = 0; r < la.size(); ++r)
                    for (const std::vector<Net> &lb : pb)
                        for (size_t q = 0; q < lb.size(); ++q)
                            if ((r > 0 || q > 0) && !AreApart(la[r], lb[q], 4))
                                return false;
            return true;
        }

    }

    std::optional<bool> AreApartButBorder(const BSplineMap &a, const BSplineMap &b, const Vector3 &start, const Vector3 &end) {
        if (!IsClampedOpen(a) || !IsClampedOpen(b))
            return std::nullopt;
        const bool isCorner = Norm(end - start) <= fitTolerance;
        const std::optional<Border> ba = BorderOf(a, start, end, isCorner), bb = BorderOf(b, start, end, isCorner);
        if (!ba || !bb)
            return std::nullopt;
        if (IsBorderPlaneApart(a, b, *ba, *bb, start, end, isCorner))
            return true;
        if (isCorner)
            return false;
        if (!IsPolynomial(a) || !IsPolynomial(b))
            return std::nullopt;
        return IsTubeApart(a, b, *ba, *bb);
    }

}
