// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <map>
#include <optional>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // a shape of one vertex
    Shape3d PointShape(const Vector3 &p);

    // free edges end to end: edge k from vertex k to the next, the last to the first where the vertices are as many as the edges
    Shape3d ChainShape(const std::vector<Curve3d> &edges, const std::vector<Vector3> &points);

    // the edges' lines and corner arcs, a corner of radius r taking r tan(turn / 2) off each of its lines
    Shape3d PolylineShape(const std::vector<Vector3> &points, bool closed, const std::map<size_t, double> &radii);

    // the distance along the unit direction from origin to the plane, none where it runs along it or the plane lies behind
    std::optional<double> HitOnPlane(const Vector3 &origin, const Vector3 &direction, const AxisSystem &plane);

}
