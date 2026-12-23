// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/core/triangulation.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <utility>

namespace planex2d {

    namespace {

        // the sum of up to twelve numbers kept exactly, as parts that do not overlap, smallest first (Shewchuk 1997): each part is what
        // rounding left of the one after it, so the last that is not 0 has the sum's sign
        class ExactSum {
            private:
                std::array<double, 13> parts{};
                size_t size = 0;

            public:
                void Add(double x) {
                    size_t kept = 0;
                    for (size_t i = 0; i < size; ++i) {
                        const double sum = x + parts[i], b = sum - x, left = (x - (sum - b)) + (parts[i] - b);
                        if (left != 0.0)
                            parts[kept++] = left;
                        x = sum;
                    }
                    if (x != 0.0)
                        parts[kept++] = x;
                    size = kept;
                }
                void AddProduct(double x, double y) {
                    const double p = x * y;
                    Add(std::fma(x, y, -p));
                    Add(p);
                }
                int Sign() const { return size == 0 ? 0 : parts[size - 1] > 0.0 ? 1 : -1; }
        };

    }

    int SideOfLine(const Vertex &a, const Vertex &b, const Vertex &c) {
        const double left = (a.x - c.x) * (b.y - c.y), right = (a.y - c.y) * (b.x - c.x), area = left - right;
        // Shewchuk's bound on the rounding of the four differences, the two products and their difference
        constexpr double half = 0.5 * std::numeric_limits<double>::epsilon(), bound = (3.0 + 16.0 * half) * half;
        if (std::abs(area) > bound * (std::abs(left) + std::abs(right)))
            return area > 0.0 ? 1 : -1;
        ExactSum sum;
        sum.AddProduct(a.x, b.y);
        sum.AddProduct(-a.y, b.x);
        sum.AddProduct(b.x, c.y);
        sum.AddProduct(-b.y, c.x);
        sum.AddProduct(c.x, a.y);
        sum.AddProduct(-c.y, a.x);
        return sum.Sign();
    }

    Triangulation::Triangulation(const BBox &within) {
        const Vertex m = within.Center();
        const double r = 16.0 * std::max({within.x1 - within.x0, within.y1 - within.y0, std::numeric_limits<double>::min()});
        points = {m + Vertex{-2.0 * r, -r}, m + Vertex{2.0 * r, -r}, m + Vertex{0.0, 2.0 * r}};
        triangles.push_back({{0, 1, 2}, {none, none, none}});
        at = {0, 0, 0};
    }

    void Triangulation::Link(uint32_t triangle, int side, uint32_t neighbour, uint16_t forced, bool isForced) {
        triangles[triangle].across[side] = neighbour;
        triangles[triangle].forced[side] = forced;
        triangles[triangle].isForced[side] = isForced;
    }

    // from the last triangle over the sides the point lies beyond; with exact sides, starting each triangle at the next side in turn, the
    // walk through a Delaunay triangulation ends, and one turned less than fully is walked in another order at each step
    Triangulation::Place Triangulation::Locate(const Vertex &p) const {
        uint32_t t = last;
        for (size_t step = 0;; ++step) {
            const Triangle &x = triangles[t];
            std::array<int, 3> side{};
            int beyond = 3;
            for (int i = 0; i < 3 && beyond == 3; ++i) {
                const int k = (int)((step * 7 + step / 3 + (size_t)i) % 3);
                side[k] = SideOfLine(points[x.corners[(k + 1) % 3]], points[x.corners[(k + 2) % 3]], p);
                if (side[k] < 0)
                    beyond = k;
            }
            if (beyond != 3) {
                t = x.across[beyond];
                continue;
            }
            for (int k = 0; k < 3; ++k)
                if (side[(k + 1) % 3] == 0 && side[(k + 2) % 3] == 0)
                    return {t, 3, k};
            for (int k = 0; k < 3; ++k)
                if (side[k] == 0)
                    return {t, k, 3};
            return {t, 3, 3};
        }
    }

    void Triangulation::SplitTriangle(uint32_t t, uint32_t p) {
        const Triangle old = triangles[t];
        const uint32_t n = (uint32_t)triangles.size();
        const std::array<uint32_t, 3> made{t, n, n + 1};
        triangles.resize(triangles.size() + 2);
        if (!isInside.empty())
            isInside.resize(triangles.size(), isInside[t]);
        for (int k = 0; k < 3; ++k) {
            const uint32_t a = old.corners[(k + 1) % 3], b = old.corners[(k + 2) % 3];
            triangles[made[k]] = {{p, a, b}, {old.across[k], made[(k + 1) % 3], made[(k + 2) % 3]}, {old.forced[k], 0, 0}, {old.isForced[k], false, false}};
            if (old.across[k] != none)
                triangles[old.across[k]].across[SideTo(triangles[old.across[k]], t)] = made[k];
            at[a] = made[k];
            pending.push_back(made[k]);
        }
        at[p] = t;
    }

    void Triangulation::SplitSide(uint32_t t, int side, uint32_t p) {
        const uint32_t u = triangles[t].across[side];
        const Triangle x = triangles[t], y = triangles[u];
        const int other = SideTo(y, t);
        const uint32_t n = (uint32_t)triangles.size(), m = n + 1;
        triangles.resize(triangles.size() + 2);
        if (!isInside.empty()) {
            isInside.push_back(isInside[t]);
            isInside.push_back(isInside[u]);
        }
        const uint32_t c = x.corners[side], a = x.corners[(side + 1) % 3], b = x.corners[(side + 2) % 3], d = y.corners[other];
        const uint16_t f = x.forced[side];
        const bool isF = x.isForced[side];
        // t: p c a, n: p b c, u: p a d, m: p d b
        const int ca = (side + 2) % 3, bc = (side + 1) % 3, ad = (other + 1) % 3, db = (other + 2) % 3;
        triangles[t] = {{p, c, a}, {x.across[ca], u, n}, {x.forced[ca], f, 0}, {x.isForced[ca], isF, false}};
        triangles[n] = {{p, b, c}, {x.across[bc], t, m}, {x.forced[bc], 0, f}, {x.isForced[bc], false, isF}};
        triangles[u] = {{p, a, d}, {y.across[ad], m, t}, {y.forced[ad], 0, f}, {y.isForced[ad], false, isF}};
        triangles[m] = {{p, d, b}, {y.across[db], n, u}, {y.forced[db], f, 0}, {y.isForced[db], isF, false}};
        if (x.across[bc] != none)
            triangles[x.across[bc]].across[SideTo(triangles[x.across[bc]], t)] = n;
        if (y.across[db] != none)
            triangles[y.across[db]].across[SideTo(triangles[y.across[db]], u)] = m;
        at[p] = at[c] = at[a] = t;
        at[b] = n;
        at[d] = u;
        pending.insert(pending.end(), {t, n, u, m});
    }

    // the four corners around the side strictly convex
    bool Triangulation::IsTurnable(uint32_t t, int side) const {
        const Triangle &x = triangles[t], &y = triangles[x.across[side]];
        const Vertex &c = points[x.corners[side]], &a = points[x.corners[(side + 1) % 3]], &b = points[x.corners[(side + 2) % 3]];
        const Vertex &d = points[y.corners[SideTo(y, t)]];
        return SideOfLine(c, a, d) > 0 && SideOfLine(d, b, c) > 0;
    }

    // the opposite corner inside the triangle's circle by more than the test's rounding (Shewchuk's bound)
    bool Triangulation::IsBetterTurned(uint32_t t, int side) const {
        const Triangle &x = triangles[t], &y = triangles[x.across[side]];
        const Vertex &d = points[y.corners[SideTo(y, t)]];
        const Vertex a = points[x.corners[0]] - d, b = points[x.corners[1]] - d, c = points[x.corners[2]] - d;
        const double aa = Dot(a, a), bb = Dot(b, b), cc = Dot(c, c);
        const double inside = aa * (b.x * c.y - c.x * b.y) + bb * (c.x * a.y - a.x * c.y) + cc * (a.x * b.y - b.x * a.y);
        const double size = aa * (std::abs(b.x * c.y) + std::abs(c.x * b.y)) + bb * (std::abs(c.x * a.y) + std::abs(a.x * c.y)) + cc * (std::abs(a.x * b.y) + std::abs(b.x * a.y));
        constexpr double half = 0.5 * std::numeric_limits<double>::epsilon(), bound = (10.0 + 96.0 * half) * half;
        return inside > bound * size;
    }

    // corner 0 of both triangles after it: the two corners the side now joins
    void Triangulation::Turn(uint32_t t, int side) {
        const uint32_t u = triangles[t].across[side];
        const Triangle x = triangles[t], y = triangles[u];
        const int other = SideTo(y, t);
        const uint32_t c = x.corners[side], a = x.corners[(side + 1) % 3], b = x.corners[(side + 2) % 3], d = y.corners[other];
        const int ca = (side + 2) % 3, bc = (side + 1) % 3, ad = (other + 1) % 3, db = (other + 2) % 3;
        triangles[t] = {{c, a, d}, {y.across[ad], u, x.across[ca]}, {y.forced[ad], 0, x.forced[ca]}, {y.isForced[ad], false, x.isForced[ca]}};
        triangles[u] = {{d, b, c}, {x.across[bc], t, y.across[db]}, {x.forced[bc], 0, y.forced[db]}, {x.isForced[bc], false, y.isForced[db]}};
        if (y.across[ad] != none)
            triangles[y.across[ad]].across[SideTo(triangles[y.across[ad]], u)] = t;
        if (x.across[bc] != none)
            triangles[x.across[bc]].across[SideTo(triangles[x.across[bc]], t)] = u;
        at[c] = at[a] = t;
        at[b] = at[d] = u;
    }

    void Triangulation::Improve(std::vector<uint32_t> *changed) {
        while (!pending.empty()) {
            const uint32_t t = pending.back();
            pending.pop_back();
            if (changed)
                changed->push_back(t);
            for (int k = 0; k < 3; ++k) {
                const uint32_t u = triangles[t].across[k];
                if (u == none || triangles[t].isForced[k] || !IsTurnable(t, k) || !IsBetterTurned(t, k))
                    continue;
                Turn(t, k);
                pending.push_back(t);
                pending.push_back(u);
                break;
            }
        }
    }

    uint32_t Triangulation::Insert(const Vertex &p) {
        const Place place = Locate(p);
        last = place.triangle;
        if (place.corner != 3)
            return triangles[place.triangle].corners[place.corner];
        const uint32_t made = (uint32_t)points.size();
        points.push_back(p);
        at.push_back(none);
        if (place.side == 3)
            SplitTriangle(place.triangle, made);
        else
            SplitSide(place.triangle, place.side, made);
        Improve(nullptr);
        last = at[made];
        return made;
    }

    // round the first point's triangles, counterclockwise
    std::optional<std::pair<uint32_t, int>> Triangulation::SideBetween(uint32_t a, uint32_t b) const {
        uint32_t t = at[a];
        do {
            const int k = CornerOf(triangles[t], a);
            if (triangles[t].corners[(k + 1) % 3] == b)
                return std::pair{t, (k + 2) % 3};
            t = triangles[t].across[(k + 1) % 3];
        } while (t != at[a] && t != none);
        return std::nullopt;
    }

    void Triangulation::Mark(uint32_t a, uint32_t b, bool isOutline) {
        const auto [t, side] = *SideBetween(a, b);
        const uint32_t u = triangles[t].across[side];
        const int other = SideTo(triangles[u], t);
        const uint16_t forced = (uint16_t)(triangles[t].forced[side] + (isOutline ? 1 : 0));
        Link(t, side, u, forced, true);
        Link(u, other, t, forced, true);
    }

    // the sides across the segment turned until none is left (Sloan 1993), then the shapes improved again
    bool Triangulation::Force(uint32_t a, uint32_t b, bool isOutline) {
        if (!SideBetween(a, b)) {
            const Vertex &pa = points[a], &pb = points[b];
            std::deque<std::pair<uint32_t, uint32_t>> crossing;
            uint32_t t = at[a];
            for (;;) {
                const Triangle &x = triangles[t];
                const int k = CornerOf(x, a);
                const uint32_t r = x.corners[(k + 1) % 3], l = x.corners[(k + 2) % 3];
                const int sideR = SideOfLine(pa, pb, points[r]), sideL = SideOfLine(pa, pb, points[l]);
                const auto isAhead = [&](uint32_t p) { return Dot(points[p] - pa, pb - pa) > 0.0; };
                if ((sideR == 0 && isAhead(r)) || (sideL == 0 && isAhead(l)))
                    return false;
                if (sideR < 0 && sideL > 0)
                    break;
                t = x.across[(k + 1) % 3];
            }
            int side = CornerOf(triangles[t], a);
            while (true) {
                if (triangles[t].isForced[side])
                    return false;
                crossing.emplace_back(triangles[t].corners[(side + 1) % 3], triangles[t].corners[(side + 2) % 3]);
                const uint32_t u = triangles[t].across[side];
                const int from = SideTo(triangles[u], t);
                const uint32_t p = triangles[u].corners[from];
                if (p == b)
                    break;
                const int s = SideOfLine(pa, pb, points[p]);
                if (s == 0)
                    return false;
                // the side the segment leaves by: opposite the corner on p's own side
                side = s > 0 ? (from + 2) % 3 : (from + 1) % 3;
                side = SideOfLine(pa, pb, points[triangles[u].corners[(side + 1) % 3]]) * SideOfLine(pa, pb, points[triangles[u].corners[(side + 2) % 3]]) < 0 ? side : 3 - from - side;
                t = u;
            }
            std::vector<uint32_t> touched;
            while (!crossing.empty()) {
                const auto [p, q] = crossing.front();
                crossing.pop_front();
                const auto [u, k] = *SideBetween(p, q);
                if (!IsTurnable(u, k)) {
                    crossing.emplace_back(p, q);
                    continue;
                }
                const uint32_t v = triangles[u].across[k];
                Turn(u, k);
                touched.insert(touched.end(), {u, v});
                const uint32_t c = triangles[u].corners[0], d = triangles[u].corners[2];
                if (c != a && c != b && d != a && d != b && SideOfLine(pa, pb, points[c]) * SideOfLine(pa, pb, points[d]) < 0)
                    crossing.emplace_back(c, d);
            }
            Mark(a, b, isOutline);
            pending = std::move(touched);
            Improve(nullptr);
            return true;
        }
        Mark(a, b, isOutline);
        return true;
    }

    void Triangulation::KeepInside() {
        isInside.assign(triangles.size(), false);
        std::vector<bool> isSeen(triangles.size(), false);
        std::vector<uint32_t> next{at[0]};
        isSeen[at[0]] = true;
        while (!next.empty()) {
            const uint32_t t = next.back();
            next.pop_back();
            for (int k = 0; k < 3; ++k)
                if (const uint32_t u = triangles[t].across[k]; u != none && !isSeen[u]) {
                    isSeen[u] = true;
                    isInside[u] = isInside[t] != (triangles[t].forced[k] % 2 == 1);
                    next.push_back(u);
                }
        }
    }

    std::vector<uint32_t> Triangulation::SplitMiddle(uint32_t t, int side) {
        const Triangle &x = triangles[t];
        const Vertex &c = points[x.corners[side]], &a = points[x.corners[(side + 1) % 3]], &b = points[x.corners[(side + 2) % 3]];
        const Triangle &y = triangles[x.across[side]];
        const Vertex &d = points[y.corners[SideTo(y, t)]];
        const Vertex p = (a + b) * 0.5;
        std::vector<uint32_t> changed;
        // the rounded middle lies off the side by rounding: it still has to see all four corners around it
        if (SideOfLine(p, c, a) <= 0 || SideOfLine(p, b, c) <= 0 || SideOfLine(p, a, d) <= 0 || SideOfLine(p, d, b) <= 0)
            return changed;
        const uint32_t made = (uint32_t)points.size();
        points.push_back(p);
        at.push_back(none);
        SplitSide(t, side, made);
        Improve(&changed);
        return changed;
    }

}
