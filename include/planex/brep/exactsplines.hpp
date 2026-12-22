// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/bbox.hpp"

namespace planex2d {

    // a plane, cylinder, cone, sphere or torus as an exact B-spline surface over (at least) the window of its picture: a
    // plane bilinear, the turns rational quadratic arcs of at most a quarter turn each, a cone's and a cylinder's rulings
    // linear, a whole turn a closed direction; its own (U, V) not the face's (the arcs' rational parameter): a point is
    // placed back on the face from 3D. Raised for the other kinds
    BSplineMap ExactBSplineOf(const SurfaceMap &map, const BBox &window);

}
