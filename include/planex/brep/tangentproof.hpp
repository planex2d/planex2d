// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>
#include <vector>

#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    struct LoftEnd;

    // sin of the largest angle between the face's tangent plane and the cross vector (poles d1) along the section c, none
    // where the face's kind has no proof; atCrease: the first or last piece touches a crease of the supports, its miss in
    // creaseMiss instead
    std::optional<double> ProvenMiss(const LoftEnd &end, const Curve<double, Vector3> &c, const std::vector<Vector3> &d1, const std::array<bool, 2> &atCrease = {},
                                     double *creaseMiss = nullptr);
    // the largest miss, in 1 / length, of the face's normal curvature along the cross vector (d2: the acceleration's poles)
    std::optional<double> ProvenCurvature(const LoftEnd &end, const Curve<double, Vector3> &c, const std::vector<Vector3> &d1, const std::vector<Vector3> &d2);

}
