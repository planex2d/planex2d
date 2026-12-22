// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <optional>

#include "planex/brep/shape3d.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // how two faces meet along the edge they share: the gap, the angle (radians) between their tangent planes, going on
    // straight 0, folded back pi, and the jump of the normal curvature across the edge (1 / length)
    struct EdgeContinuity {
        // most: the largest of the stations looked at, at the point where; bound: proven for the whole edge, none where it is not
        struct Miss {
            double most = 0.0;
            Vector3 where;
            std::optional<double> bound;
        };
        Miss gap, angle;
        // none across a crease (an angle above 1e-4), where it has no meaning
        std::optional<Miss> curvature;

        static EdgeContinuity Along(const Shape3d &s, uint32_t edge);
    };

}
