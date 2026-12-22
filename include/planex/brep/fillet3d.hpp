// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <map>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/wire/propagation.hpp"

namespace planex2d {

    // per corner vertex, per edge ending there: the distance along the edge from the vertex at which its fillet stops
    using Setbacks = std::map<uint32_t, std::map<uint32_t, double>>;

    Shape3d Filleted(const Shape3d &s, uint32_t edge, double r);
    Shape3d Filleted(const Shape3d &s, const std::vector<uint32_t> &edges, double r);
    Shape3d Filleted(const Shape3d &s, const std::vector<uint32_t> &edges, double r, const Setbacks &setbacks);
    // Curvature: the section takes up each face's normal curvature (G2), between the circular fillet's contact lines
    Shape3d Filleted(const Shape3d &s, const std::vector<uint32_t> &edges, double r, const Setbacks &setbacks, Continuity continuity);
    Shape3d Chamfered(const Shape3d &s, const std::vector<uint32_t> &edges, double d, double d2);
    // on: every chamfer by its borders along the edge, planes and cones too (test hook)
    bool &ChamfersByBorders();
    // on: two rounded edges meeting at an angle mitred as two tangent chains of several faces are (test hook)
    bool &MitresSingleChains();
    // px3's chamfer by an angle: the length on one face of the edge of a chamfer d long on the other at degrees to it;
    // refused where the faces' angle changes along the edge
    double ChamferLength(const Shape3d &s, uint32_t edge, double d, double degrees);

}
