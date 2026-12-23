// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/curves/edge.hpp"
#include "planex/shape/identification.hpp"
#include "planex/brep/ssi/intersection.hpp"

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

    // an edge moved by a rigid motion: mirrored first where it turns the plane over, then turned and shifted
    Edge Moved(Edge e, const Affine2 &g);
    // both shapes imprinted with their cut, and faces on one surface each with the other's outline (carried by the
    // motion between their pictures): the cut edges each received; sourcesA: per face of sa, handed on to its pieces; pierces:
    // the edges through the inside of a face, for the result's own check
    std::array<std::vector<uint32_t>, 2> Imprinted(Shape3d &sa, Shape3d &sb, const std::string &call, ssi::Contacts contacts = ssi::Contacts::leftOut,
                                                   FaceSources *sourcesA = nullptr, std::vector<ssi::Pierce> *pierces = nullptr);

    // solids that meet only along an edge or at a point are two solids sharing nothing: at an edge of more than two uses
    // the uses paired by their material; a pair of two faces keeps a copy of the edge, and so does a seam (one face's two
    // sides a period apart); one face's two sides lying on each other are a slit that separates nothing and goes; a vertex
    // the parts share is copied for each
    Shape3d Separated(const Shape3d &s, const std::string &call);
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
