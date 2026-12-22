// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "planex/brep/shape3d.hpp"

namespace planex2d {

    Shape3d Unite(const Shape3d &a, const Shape3d &b);
    // two sheets (no solid) in one shape, each edge of both the same definition one edge of both's faces; two sheets
    // crossing each other are refused
    Shape3d Sewn(const Shape3d &a, const Shape3d &b);
    Shape3d FacesMerged(const Shape3d &s);
    // groups: per group the indices of the faces that become one face
    Shape3d FacesMerged(const Shape3d &s, const std::vector<std::vector<uint32_t>> &groups);
    Shape3d Intersect(const Shape3d &a, const Shape3d &b);
    Shape3d Subtract(const Shape3d &a, const Shape3d &b);
    // two solids, a - b and b, sharing the part of b's boundary inside a
    Shape3d Glue(const Shape3d &a, const Shape3d &b);

    // body: a's solid it comes from (a's shell where a has no solid); side: 1 where the cutter's outward normal points, -1
    // the other, 0 both or neither; faces: a's faces it holds a piece of
    struct SplitPiece {
        Shape3d shape;
        uint32_t body = 0;
        int side = 0;
        std::vector<uint32_t> faces;
    };
    // a cut by the cutter's faces, each solid of a (each connected open shell where it has none) on its own: a solid's
    // piece closed by the pieces of the cutter inside it bordered by cuts only (one with a free edge inside it is a slit
    // and goes); faces on one surface merged again
    std::vector<SplitPiece> CutPieces(const Shape3d &a, const Shape3d &cutter, const std::string &call);

}
