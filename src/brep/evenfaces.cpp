// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/evenfaces.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <utility>

#include "planex/core/config.hpp"
#include "planex/core/disjointsets.hpp"

namespace planex2d {

    bool EvenFaces::Solve() {
        PassOn();
        if (openEdges.empty())
            Eliminate();
        return openEdges.empty();
    }

    void EvenFaces::PassOn() {
        std::vector<std::vector<uint32_t>> edgesOf(taken.size());
        std::vector<uint32_t> todo(edges.size());
        std::iota(todo.begin(), todo.end(), 0u);
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            for (const uint32_t f : edges[e])
                edgesOf[f].push_back(e);
        for (size_t n = 0; n < todo.size(); ++n) {
            const std::vector<uint32_t> &uses = edges[todo[n]];
            std::vector<uint32_t> open;
            bool isOdd = false;
            for (const uint32_t f : uses) {
                if (taken[f])
                    isOdd = isOdd != *taken[f];
                else if (const auto it = std::find(open.begin(), open.end(), f); it != open.end())
                    open.erase(it);
                else
                    open.push_back(f);
            }
            if (open.size() == 1) {
                taken[open[0]] = isOdd;
                todo.insert(todo.end(), edgesOf[open[0]].begin(), edgesOf[open[0]].end());
            } else if (open.empty() && isOdd && std::find(openEdges.begin(), openEdges.end(), todo[n]) == openEdges.end())
                openEdges.push_back(todo[n]);
        }
    }

    // Gauss-Jordan; from: the edges a row was added up from, which are open where it reads 0 = 1
    void EvenFaces::Eliminate() {
        std::vector<uint32_t> faces;
        std::vector<size_t> columnOf(taken.size());
        for (uint32_t f = 0; f < (uint32_t)taken.size(); ++f)
            if (!taken[f]) {
                columnOf[f] = faces.size();
                faces.push_back(f);
            }
        struct Equation {
            std::vector<bool> faces, from;
            bool isOdd = false;
        };
        std::vector<Equation> equations;
        for (size_t e = 0; e < edges.size(); ++e) {
            Equation q{std::vector<bool>(faces.size(), false), std::vector<bool>(edges.size(), false), false};
            for (const uint32_t f : edges[e])
                if (taken[f])
                    q.isOdd = q.isOdd != *taken[f];
                else
                    q.faces[columnOf[f]] = !q.faces[columnOf[f]];
            q.from[e] = true;
            if (std::find(q.faces.begin(), q.faces.end(), true) != q.faces.end())
                equations.push_back(std::move(q));
        }
        const auto add = [](std::vector<bool> &a, const std::vector<bool> &b) {
            for (size_t k = 0; k < a.size(); ++k)
                a[k] = a[k] != b[k];
        };
        std::vector<size_t> pivots;
        std::vector<bool> isPivot(faces.size(), false);
        for (size_t c = 0; c < faces.size(); ++c) {
            const size_t r = pivots.size();
            const auto it = std::find_if(equations.begin() + (std::ptrdiff_t)r, equations.end(), [&](const Equation &q) { return q.faces[c]; });
            if (it == equations.end())
                continue;
            std::swap(equations[r], *it);
            for (size_t k = 0; k < equations.size(); ++k)
                if (k != r && equations[k].faces[c]) {
                    add(equations[k].faces, equations[r].faces);
                    add(equations[k].from, equations[r].from);
                    equations[k].isOdd = equations[k].isOdd != equations[r].isOdd;
                }
            pivots.push_back(c);
            isPivot[c] = true;
        }
        for (size_t k = pivots.size(); k < equations.size(); ++k)
            for (uint32_t e = 0; equations[k].isOdd && e < (uint32_t)edges.size(); ++e)
                if (equations[k].from[e] && std::find(openEdges.begin(), openEdges.end(), e) == openEdges.end())
                    openEdges.push_back(e);
        for (size_t c = 0; c < faces.size(); ++c)
            if (!isPivot[c])
                free.push_back(faces[c]);
        for (size_t r = 0; r < pivots.size(); ++r) {
            Row row{{}, faces[pivots[r]], equations[r].isOdd};
            for (size_t c = 0; c < faces.size(); ++c)
                if (equations[r].faces[c] && c != pivots[r])
                    row.free.push_back(faces[c]);
            if (row.free.empty())
                taken[row.face] = row.isOdd;
            else
                rows.push_back(std::move(row));
        }
    }

    std::optional<EvenFaces::Undecided> EvenFaces::Choose(const std::vector<double> &lost, const std::vector<double> &gained) {
        DisjointSets bound(taken.size());
        for (const Row &row : rows)
            for (const uint32_t f : row.free)
                bound.Join(f, row.free.front());
        std::vector<std::vector<uint32_t>> sets(taken.size());
        for (const uint32_t f : free)
            sets[bound.Find(f)].push_back(f);
        for (const std::vector<uint32_t> &set : sets)
            if (!set.empty())
                if (std::optional<Undecided> open = ChooseAmong(set, lost, gained))
                    return open;
        return std::nullopt;
    }

    std::optional<EvenFaces::Undecided> EvenFaces::ChooseAmong(const std::vector<uint32_t> &bound, const std::vector<double> &lost, const std::vector<double> &gained) {
        static constexpr size_t most = 20;
        struct Given {
            uint32_t face, by;
            bool isOdd;
        };
        std::vector<Given> given;
        const auto placeOf = [&](uint32_t f) { return (size_t)(std::find(bound.begin(), bound.end(), f) - bound.begin()); };
        if (bound.size() > most)
            return Undecided{bound, true};
        for (size_t k = 0; k < bound.size(); ++k)
            given.push_back({bound[k], 1u << k, false});
        for (const Row &row : rows)
            if (placeOf(row.free.front()) < bound.size()) {
                Given g{row.face, 0, row.isOdd};
                for (const uint32_t f : row.free)
                    g.by |= 1u << placeOf(f);
                given.push_back(g);
            }
        const auto isIn = [](const Given &g, uint32_t choice) { return (std::popcount(g.by & choice) % 2 == 1) != g.isOdd; };
        double size = 0.0;
        for (const Given &g : given)
            size += lost[g.face] + gained[g.face];
        const double rounding = Tol(size);
        uint32_t best = 0, alike = 0;
        double bestLoss = 0.0, bestGain = 0.0;
        for (uint32_t choice = 0; choice < 1u << bound.size(); ++choice) {
            double loss = 0.0, gain = 0.0;
            for (const Given &g : given)
                (isIn(g, choice) ? gain : loss) += isIn(g, choice) ? gained[g.face] : lost[g.face];
            const double less = std::abs(loss - bestLoss) > rounding ? loss - bestLoss : gain - bestGain;
            if (choice == 0 || less < -rounding) {
                best = alike = choice;
                bestLoss = loss;
                bestGain = gain;
            } else if (less <= rounding)
                alike = choice;
        }
        if (alike != best) {
            Undecided out;
            for (const Given &g : given)
                if (isIn(g, best) != isIn(g, alike))
                    out.faces.push_back(g.face);
            return out;
        }
        for (const Given &g : given)
            taken[g.face] = isIn(g, best);
        return std::nullopt;
    }

}
