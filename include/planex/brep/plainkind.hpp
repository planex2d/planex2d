// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>

#include "planex/brep/surfacemap.hpp"

namespace planex2d {

    // isTurned: map's normal runs against the B-spline surface's own
    struct PlainKind {
        SurfaceMap map;
        bool isTurned = false;
    };

    // the plane, cylinder or cone a B-spline surface, one moved along its normal or a thickened surface's side face lies on, to
    // rounding; else none
    std::optional<PlainKind> PlainKindOf(const SurfaceMap &map);

}
