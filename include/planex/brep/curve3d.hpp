// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <variant>

#include "planex/brep/freespline3d.hpp"
#include "planex/brep/mapped.hpp"

namespace planex2d {

    using Curve3d = std::variant<Line3d, Arc3d, Circle3d, Spline3d, FreeSpline3d>;

}
