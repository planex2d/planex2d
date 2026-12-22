// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <string>
#include <variant>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    // one view of a curve in space: a wire on its plane, or curves in space end to end, seen along a unit direction
    struct CurveView {
        std::variant<Wire, std::vector<Curve<double, Vector3>>> curve;
        Vector3 direction;
    };

    // the curve whose views along the two directions are the two curves: where their sheets along the directions cut. The
    // edges along the first view's course; several connected pieces with a warning
    Shape3d CombinedCurve(const std::array<CurveView, 2> &views, const std::string &call);

}
