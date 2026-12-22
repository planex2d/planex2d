// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "planex/brep/part3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // a face a ball rolling along two others leaves: sides the two, contacts its edge with each, ends the edges across it (none
    // where it closes on itself)
    struct Rounding3d {
        uint32_t face = 0;
        std::array<uint32_t, 2> sides{}, contacts{};
        std::vector<uint32_t> ends;
        double radius = 0.0;
    };

    // found from the shape as it is, whatever made it; none: why says what it lacks
    std::optional<Rounding3d> RoundingOf(const Part3d &part, uint32_t face, std::string &why);

    // of a rounding's surface, the ball's centre nearest p
    Vector3 BallCentreNear(const SurfaceMap &map, const Vector3 &p);

    // edges: per rounding the edge its sides meet in; faces: per face of the shape before its number now, none for a rounding
    struct Unrounded3d {
        Shape3d shape;
        std::vector<uint32_t> edges;
        std::vector<std::optional<uint32_t>> faces;
    };

    // the shape without the roundings: the sides of each run on to where their surfaces meet
    Unrounded3d Unrounded(const Shape3d &s, const std::vector<Rounding3d> &roundings, const std::string &call);

}
