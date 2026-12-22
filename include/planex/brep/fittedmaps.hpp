// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/normalsweepmap.hpp"
#include "planex/brep/rollingballmap.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // the own procedural kinds as B-spline surfaces for the export: exact across, fitted along within tolerance (decision
    // 0573's log, 2026-12-19). A side face ruled between its borders at w0 and w1 over s0 <= s <= s1, its (U, V) the
    // picture's (s, w); a fillet face of the rolling ball's surface rational of degree 2 across (its arcs exact), its U the
    // surface's own u, its V the arc's rational parameter (`FittedUV`). Raised where the fit does not come within tolerance
    BSplineMap FittedOf(const NormalSweepMap &m, double s0, double s1, double tolerance);
    BSplineMap FittedOf(const RollingBallMap &m, double tolerance);
    BSplineMap FittedOf(const RollingBallMap &m, double u0, double u1, double tolerance);
    // a side face as a rolling ball's support: its (U, V) the picture's own (s, w), so that a picture on the one is the other's within
    // tolerance; rows of degree 7 from the three partials along the line, so that the surface moved along its normal keeps an unbroken curvature
    // beyond: how far the copy runs on past an open line's ends and past w0 and w1 (its rulings are straight)
    constexpr double supportFit = 1e-8;
    BSplineMap SupportOf(const NormalSweepMap &m, double tolerance, double beyond = 0.0);
    // a fillet face as a further fillet's support: the (U, V) of `FittedOf`, `UnfittedUV` leads back to the picture's
    BSplineMap SupportOf(const RollingBallMap &m, double tolerance);
    Vertex UnfittedUV(const RollingBallMap &m, const Vertex &own);
    // a point of the face's picture in the fitted surface's own (U, V)
    Vertex FittedUV(const RollingBallMap &m, const Vertex &uv);

}
