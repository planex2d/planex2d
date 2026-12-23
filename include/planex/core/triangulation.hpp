// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

#include "planex/core/bbox.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // the sign of the area of a, b, c: 1 where c lies left of the line from a to b, -1 right of it, 0 on it, exact
    int SideOfLine(const Vertex &a, const Vertex &b, const Vertex &c);

    // a constrained Delaunay triangulation. The side tests are exact, so the triangles never overlap; the circle test only improves their
    // shapes and turns an edge only where it is certain beyond rounding
    class Triangulation {
        public:
            static constexpr uint32_t none = (uint32_t)-1;

            // corners counterclockwise; across[k]: the triangle on the other side of the side opposite corner k
            struct Triangle {
                std::array<uint32_t, 3> corners;
                std::array<uint32_t, 3> across;
                // the side opposite corner k is forced; how many outlines run along it
                std::array<uint16_t, 3> forced{};
                std::array<bool, 3> isForced{};
            };

        private:
            std::vector<Vertex> points;
            std::vector<Triangle> triangles;
            // per point a triangle at it
            std::vector<uint32_t> at;
            std::vector<bool> isInside;
            std::vector<uint32_t> pending;
            uint32_t last = 0;

            struct Place {
                uint32_t triangle = none;
                // the side the point lies on, 3 inside, and the corner it is, 3 none
                int side = 3, corner = 3;
            };

            static int CornerOf(const Triangle &t, uint32_t p) { return t.corners[0] == p ? 0 : t.corners[1] == p ? 1 : t.corners[2] == p ? 2 : 3; }
            static int SideTo(const Triangle &t, uint32_t neighbour) { return t.across[0] == neighbour ? 0 : t.across[1] == neighbour ? 1 : 2; }
            void Link(uint32_t triangle, int side, uint32_t neighbour, uint16_t forced, bool isForced);
            Place Locate(const Vertex &p) const;
            void SplitTriangle(uint32_t t, uint32_t p);
            void SplitSide(uint32_t t, int side, uint32_t p);
            bool IsTurnable(uint32_t t, int side) const;
            bool IsBetterTurned(uint32_t t, int side) const;
            void Turn(uint32_t t, int side);
            // the point's new triangles' outer sides, and on from each side turned; changed: the triangles touched
            void Improve(std::vector<uint32_t> *changed);
            std::optional<std::pair<uint32_t, int>> SideBetween(uint32_t a, uint32_t b) const;
            void Mark(uint32_t a, uint32_t b, bool isOutline);

        public:
            // within: holds every point to come
            explicit Triangulation(const BBox &within);

            // the point's index; that of the point already there where one is
            uint32_t Insert(const Vertex &p);
            // the segment between two points as a side; false where it runs through a third point or crosses a side forced before
            // isOutline: it bounds the region, else it only has to be there
            bool Force(uint32_t a, uint32_t b, bool isOutline);
            // the triangles an odd number of outlines away from the outside stay
            void KeepInside();
            // a new point halfway along the side, both its triangles split; the triangles made or turned
            std::vector<uint32_t> SplitMiddle(uint32_t t, int side);

            const std::vector<Vertex> &Points() const { return points; }
            const std::vector<Triangle> &Triangles() const { return triangles; }
            bool IsInside(uint32_t t) const { return isInside[t]; }
            // the first points are the corners of the triangle around all
            static constexpr uint32_t first = 3;
    };

}
