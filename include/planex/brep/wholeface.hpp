// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>

#include "planex/brep/face3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/bbox3.hpp"

namespace planex2d {

    // the face's whole surface as a sheet of one face: a plane as far as the box reaches, a cylinder or cone at least as far, others
    // to their own ends; a closed surface's seam opposite the face's middle. None for a fillet's, an offset's and a side face's surface
    std::optional<Shape3d> WholeFace(const Face3d &face, bool isReversed, const BBox3 &box);

}
