// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>
#include <vector>

#include "planex/brep/edge3d.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    // the edge's exact NURBS curve, in its own direction
    Curve<double, Vertex> PlaneCurveOf(const Edge &e);
    // the edge's exact curve in its own direction between its vertices' points (ends) where it lies in a plane or free in
    // space; none on a curved face
    std::optional<Curve<double, Vector3>> ExactSpaceCurve(const Edge3d &e, const std::array<Vector3, 2> &ends);
    // the exact one, else a curve on a curved face as a quintic spline through its exact points, tangents and curvatures,
    // proven at three points between each two nodes; none on a face without second partials (a fillet's rolling ball)
    std::optional<Curve<double, Vector3>> SpaceCurve(const Edge3d &e, const std::array<Vector3, 2> &ends);
    // edges end to end, all curves on curved faces that go on into each other without a corner or a jump of the curvature, as one
    // such spline; none where they are not
    std::optional<Curve<double, Vector3>> SmoothRun(const std::vector<Edge3d> &run, const std::array<Vector3, 2> &ends);

}
