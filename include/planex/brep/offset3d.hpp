// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/offset/offsetform.hpp"

namespace planex2d {

    // d along each face's outward normal: out of its solid, an open shell's face by its orientation in the shell. At an
    // edge between faces at an angle where the moved faces overlap they are trimmed to meet; where they part, Sharp
    // carries them on until they meet, Round joins them by the tube of radius |d| about the edge (and the ball's piece
    // at a vertex). So far no face vanishes and round and sharp edges do not meet at a vertex
    Shape3d Offset(const Shape3d &s, double d, OffsetCorner corners = OffsetCorner::Sharp);
    // a copy of the faces alone, d along each one's outward normal as Offset
    Shape3d OffsetFaces(const Shape3d &s, const std::vector<uint32_t> &faces, double d, OffsetCorner corners = OffsetCorner::Sharp);
    // each open shell made a solid: its faces moved by t along their normals and by -t2, joined along its border by the
    // surfaces the border's points sweep; at its edges between faces at an angle the skins meet sharp. t, t2 not negative,
    // not both 0
    Shape3d ThickSurface(const Shape3d &s, double t, double t2, OffsetCorner corners = OffsetCorner::Sharp);
    // each solid made hollow: its faces moved in by t (the inner skin) and out by outside (the outer skin); an opened face
    // stays where it is, both skins meet it sharp and what lies on it between their rims closes the wall; with no face of
    // a solid opened its inner skin bounds a void. t, outside not negative, not both 0; others: (face, its wall's own
    // thickness inward, above 0); walls: the result's inner walls, in the order of the faces they belong to
    Shape3d Shell(const Shape3d &s, double t, double outside, const std::vector<uint32_t> &opened, OffsetCorner corners = OffsetCorner::Sharp,
                  const std::vector<std::pair<uint32_t, double>> &others = {}, std::vector<uint32_t> *walls = nullptr);
    // the faces moved by t along their outward normals (t below 0: into the solid), the faces around them kept on their
    // surfaces and met sharp
    Shape3d Thickness(const Shape3d &s, const std::vector<uint32_t> &moved, double t, OffsetCorner corners = OffsetCorner::Sharp);

}
