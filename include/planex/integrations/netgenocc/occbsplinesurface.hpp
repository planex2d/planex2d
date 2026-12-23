// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <Geom_BSplineSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/readbody.hpp"

namespace planex2d {

    BSplineMap BSplineMapOf(const Handle(Geom_Surface) &surface);
    // a line, a conic or a B-spline as it is stored, first and last only where it is trimmed; a Bezier curve as a B-spline
    ReadCurve ReadCurveOf(const Handle(Geom_Curve) &curve);
    // a surface of revolution or of extrusion as it is stored
    ReadSurface SweptSurfaceOf(const Handle(Geom_Surface) &swept);
    Handle(Geom_BSplineSurface) OccSurfaceOf(const BSplineMap &map);

}
