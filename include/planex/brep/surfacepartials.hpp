// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/core/vector3.hpp"

namespace planex2d {

    // a surface map's first, second and third partial derivatives at a point of its (u, v)
    struct SurfacePartials {
        Vector3 u, v, uu, uv, vv, uuu, uuv, uvv, vvv;
    };

}
