// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace planex2d {

    // which of the faces to take so that every edge is used an even number of times: a linear system over 0 and 1, one
    // unknown per face, one equation per edge
    class EvenFaces {
        public:
            // the faces of choices bound together that cannot be told apart, or are too many to go through
            struct Undecided {
                std::vector<uint32_t> faces;
                bool isTooMany = false;
            };

        private:
            struct Row {
                std::vector<uint32_t> free;
                uint32_t face = 0;
                bool isOdd = false;
            };

            std::vector<std::optional<bool>> taken;
            std::vector<std::vector<uint32_t>> edges;
            std::vector<uint32_t> openEdges;
            // the faces the equations leave free, and those they give by them
            std::vector<uint32_t> free;
            std::vector<Row> rows;

            void PassOn();
            void Eliminate();
            std::optional<Undecided> ChooseAmong(const std::vector<uint32_t> &bound, const std::vector<double> &lost, const std::vector<double> &gained);

        public:
            explicit EvenFaces(size_t faces) : taken(faces) {}
            void Fix(uint32_t face, bool isTaken) { taken[face] = isTaken; }
            // a face once per use
            void AddEdge(std::vector<uint32_t> uses) { edges.push_back(std::move(uses)); }
            // false: no choice closes the edges OpenEdges, by the order they were added in
            bool Solve();
            const std::vector<uint32_t> &OpenEdges() const { return openEdges; }
            bool IsOpen(uint32_t face) const { return !taken[face]; }
            // lost: what a face not taken loses, gained: what a taken one adds; the least loss first, then the least gain
            std::optional<Undecided> Choose(const std::vector<double> &lost, const std::vector<double> &gained);
            bool IsTaken(uint32_t face) const { return *taken[face]; }
    };

}
