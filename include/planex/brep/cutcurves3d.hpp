// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // where a cutter meets a curve: the curve's edge, the fraction along it and the point, the one vertex of the pieces
    // either side of it
    struct CurveCut {
        uint32_t edge = 0;
        double at = 0.0;
        Vector3 point;
    };

    // the stretch of the edge's own curve between the parameter's fractions a and b (a spline's exactly by knot insertion,
    // from parameter 0); first, last: the points its ends are made, a spline's end poles
    Edge3d Reversed(Edge3d e);
    // the edges of a shape of curves as runs connected by their vertices, each end to end, an edge turned round where it must be
    std::vector<std::vector<Edge3d>> ConnectedRuns(const Shape3d &curves);
    // the curves as one chain in order, ends at one point joined; refused where they branch or leave a gap
    Shape3d ChainInOrder(const Shape3d &curves, const std::string &call);
    Curve3d PieceOf(const Edge3d &e, double a, double b, const Vector3 *first, const Vector3 *last);

    // the cuts of each kind, in order along the curve, none at an edge's end vertices: a point on the curve (its foot, within
    // the last bits of the curve's size), the roots of a plane's equation along it, the crossings with other edges (Gauss-
    // Newton from sampled pairs, met within the last bits), its crossings with faces inside them
    std::vector<CurveCut> CutsAtPoint(const Shape3d &curve, const Vector3 &p);
    std::vector<CurveCut> CutsAtPlane(const Shape3d &curve, const AxisSystem &plane);
    std::vector<CurveCut> CutsAtEdges(const Shape3d &curve, const std::vector<const Edge3d *> &others);
    std::vector<CurveCut> CutsAtFaces(const Shape3d &curve, const std::vector<const Face3d *> &faces);

    // the curve cut at the cuts: an edge cut into pieces named id.1, id.2 along it, under its own id (a curve of several
    // unnamed edges: curveId.Edge.2.1); raises where the cuts are none. A cut within the last bits of a point the curve
    // runs through (a spline's through point) is that point
    Shape3d SplitCurve(const Shape3d &curve, const std::vector<CurveCut> &cuts, const std::vector<Vector3> &through, const std::string &curveId);
    // as the sketch's Trim: the run of pieces between the cuts nearest near goes (reverse: the next nearest); an edge left
    // in one piece keeps its id, in several its pieces are numbered again along it
    Shape3d TrimCurve(const Shape3d &curve, const std::vector<CurveCut> &cuts, const std::vector<Vector3> &through, const Vector3 &near, bool reverse,
                      const std::string &curveId);
    Shape3d SectionOf(const Shape3d &a, const Shape3d &b, const std::string &call);

}
