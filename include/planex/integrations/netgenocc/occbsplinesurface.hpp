// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <Geom_BSplineSurface.hxx>
#include <Geom_Surface.hxx>

#include <array>

#include "planex/brep/bsplinemap.hpp"

namespace planex2d {

    BSplineMap BSplineMapOf(const Handle(Geom_Surface) &surface);
    // a surface of revolution or of extrusion as an exact B-spline (U from u0 to u1 and V from v0 to v1 where a line or the
    // extrusion's length needs a range); isTurned: the directions whose OCC parameter is an angle, run through quarter arcs
    struct SweptMap {
        BSplineMap map;
        std::array<bool, 2> isTurned{};
    };
    SweptMap SweptMapOf(const Handle(Geom_Surface) &swept, double u0, double u1, double v0, double v1);
    // an angle's parameter on quarter arcs (weights 1, cos 45, 1) whose knots are the angles of the quarter turns: about an
    // arc's middle tan(phi / 2) = tan(pi / 8) (2 t - 1), t its own parameter from 0 to 1
    double QuarterArcsAt(double angle);
    Handle(Geom_BSplineSurface) OccSurfaceOf(const BSplineMap &map);

}
