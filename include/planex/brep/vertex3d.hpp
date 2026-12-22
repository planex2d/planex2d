// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // tolerance: the ball a file stored the point with; 0 for what planex builds
    struct Vertex3d {
        Vector3 point;
        Properties props;
        double tolerance = 0.0;
    };

}
