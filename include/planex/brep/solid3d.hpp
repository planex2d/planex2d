// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "planex/core/bbox3.hpp"
#include "planex/core/properties.hpp"

namespace planex2d {

    // isReversed: the face's outward normal is minus its map's normal
    struct OrientedFace {
        uint32_t face = 0;
        bool isReversed = false;
    };

    class Shape3d;

    // a closed shell faces out of what it encloses
    struct Shell3d {
        std::vector<OrientedFace> faces;

        bool IsClosed(const Shape3d &shape) const;
        BBox3 Box(const Shape3d &shape) const;
        // by the flags
        double SignedVolume(const Shape3d &shape) const;
        // the sign of SignedVolume: from rough integrals, the full ones only where their errors leave it open
        bool IsFacingOut(const Shape3d &shape) const;
        std::optional<double> Volume(const Shape3d &shape) const;
    };

    // shell: an index into the shape's
    // isReversed: the solid lies outside the shell (a void)
    struct OrientedShell {
        uint32_t shell = 0;
        bool isReversed = false;
    };

    // the outer shell first; a shell may be linked by two solids, from its two sides
    struct Solid3d {
        std::vector<OrientedShell> shells;
        Properties props;

        // volumes: each shell's signed one, in their order
        std::optional<uint32_t> Outer(const Shape3d &shape, std::vector<double> volumes) const;
        // each shell facing out of the material
        std::vector<Shell3d> Boundary(const Shape3d &shape) const;
        std::optional<double> Volume(const Shape3d &shape) const;
    };

}
