// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <map>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/core/config.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/interpolate.hpp"

namespace planex2d {

    // OCC's Precision::Confusion and Precision::Angular, which px3's curves in space keep as on OCC
    inline constexpr double curveConfusion = 1e-7, curveAngular = 1e-12;

    Line3d FreeLine(const Vector3 &a, const Vector3 &b);
    Arc3d FreeArc(const Vector3 &a, const Vector3 &through, const Vector3 &b);
    Line3d FreeLineBetween(const Vector3 &a, const Vector3 &b);
    // the arc from a to b about the axis through centre along normal, counterclockwise about it
    Arc3d FreeArcAbout(const Vector3 &centre, const Vector3 &normal, const Vector3 &a, const Vector3 &b);
    Arc3d FreeArcThrough(const Vector3 &a, const Vector3 &through, const Vector3 &b);
    Arc3d FreeArcAround(const Vector3 &a, const Vector3 &b, const Vector3 &center, bool longWay);
    Arc3d FreeArcLeaving(const Vector3 &a, const Vector3 &tangent, const Vector3 &b);
    Arc3d FreeArcOfRadius(const Vector3 &a, const Vector3 &b, double r, const Vector3 &normal, bool longWay);
    Curve3d FreeSplineThrough(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                              SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings);
    Curve3d FreeConnect(const Vector3 &p0, const Vector3 &t0, const Vector3 &k0, const Vector3 &p1, const Vector3 &t1, const Vector3 &k1,
                        bool curvature, double tension0, double tension1);
    Circle3d FreeCircle(const Vector3 &centre, const Vector3 &normal, double radius);
    Curve3d FreeSpline(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                       SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings);

}
