// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>

#include "planex/brep/bsplinemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    // two surfaces sharing the border from start to end (start == end: a shared corner) and meeting nowhere else (none:
    // not decided here, an unclamped or closed surface, a weight not positive, no whole border there, a rational one
    // along a curved border). Each weight positive, a surface lies in its poles' hull. First a plane: it holds both
    // surfaces' poles of that border, every other pole of a strictly on one side and of b on the other: a surface then
    // touches the plane only on that border. The plane: the border's own (a curved planar border), else the one through
    // it halfway between the directions the surfaces leave it in. Else, along a border, the tube: each surface's first
    // Bezier span across the border leaves it on its own side faster than the border turns, and every other pair of
    // Bezier patches is apart
    std::optional<bool> AreApartButBorder(const BSplineMap &a, const BSplineMap &b, const Vector3 &start, const Vector3 &end);

}
