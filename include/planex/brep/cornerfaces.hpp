// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <set>
#include <vector>

#include "planex/brep/cornerdome.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // the corners of one call put into the shape: their borders drawn on its faces, found again after the imprint, and the new faces
    class CornerFaces {
        public:
            // a fillet beside a corner: middle a (u, v) near its face's middle, face its number in the new shape
            struct Beside {
                const SurfaceMap &map;
                Vertex middle;
                uint32_t face = 0;
                bool isReversed = false, isChamfer = false;
                std::vector<Shape3dBuilder::Picture> &pictures;
            };
            // side: a fillet it touches
            struct New {
                BSplineMap map;
                std::vector<Shape3dBuilder::Picture> pictures;
                bool isReversed = false;
                size_t side = 0;
            };

        private:
            std::vector<std::shared_ptr<const CornerDome>> corners;
            // the borders drawn on faces of the shape (corner, border), each number the one its pictures carry; the edges they became
            std::vector<std::array<size_t, 2>> drawnBorders;
            std::vector<std::vector<uint32_t>> pieces;
            std::set<uint32_t> isPiece, isCovered;

        public:
            explicit CornerFaces(std::vector<std::shared_ptr<const CornerDome>> corners) : corners(std::move(corners)) {}
            bool IsEmpty() const { return corners.empty(); }
            size_t Size() const { return corners.size(); }
            const CornerDome &operator[](size_t i) const { return *corners[i]; }
            void Draw(const Shape3d &s, std::vector<FaceCurve> &drawn);
            // cut: the shape with the curves drawn; made: the edges they became
            void Find(Shape3d &cut, const std::vector<uint32_t> &made);
            bool IsBorder(uint32_t edge) const { return isPiece.count(edge) > 0; }
            // an edge of a rounding that a corner's laid border takes the place of
            bool Covers(uint32_t edge) const { return isCovered.count(edge) > 0; }
            // first: the number of the first new face; beside: the fillets at the corner's two sides, they gain their borders' pictures; index: per face of cut its number
            // in the new shape
            std::vector<New> Build(size_t corner, const Shape3d &cut, Shape3dBuilder &builder, const std::array<Beside, 2> &beside, uint32_t first, const std::vector<bool> &isDropped,
                                   const std::vector<uint32_t> &index) const;
    };

}
