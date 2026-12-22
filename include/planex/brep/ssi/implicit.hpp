// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <stdexcept>
#include <variant>

#include "planex/brep/ssi/quadric.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    struct Implicit {
        double value = 0.0;
        Vector3 gradient;
        Matrix3 hessian;
    };

    Implicit ImplicitOf(const SurfaceMap &map, const Vector3 &x);
    // the distance of x from the frame's origin the equation is taken about (0 for the kinds with no equation)
    double EquationReach(const SurfaceMap &map, const Vector3 &x);
    // the surface's equation near it: the five kinds' own; a surface with no equation (B-spline, offset, side face) the
    // signed distance at x's foot with the unit normal there as gradient (exact where x lies on the surface, and its first
    // order beside it); no second derivatives (left zero)
    Implicit EquationNear(const SurfaceMap &map, const Vector3 &x);

    // the equation's degree in a point's coordinates: a plane's 1, a torus's 4, the other kinds' 2
    inline size_t DegreeOf(const SurfaceMap &map) {
        if (std::holds_alternative<RollingBallMap>(map))
            throw std::invalid_argument("a fillet face has no polynomial equation of its own");
        if (std::holds_alternative<BSplineMap>(map))
            throw std::invalid_argument("a B-spline face's equation is not used yet");
        if (std::holds_alternative<OffsetMap>(map))
            throw std::invalid_argument("an offset face's equation is not used yet");
        if (std::holds_alternative<NormalSweepMap>(map))
            throw std::invalid_argument("a thickened surface's side face's equation is not used yet");
        return std::holds_alternative<PlaneMap>(map) ? 1 : std::holds_alternative<TorusMap>(map) ? 4 : 2;
    }

}
