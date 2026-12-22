// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/cutcurves3d.hpp"
#include "planex/brep/edge3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // a corner of two curves rounded: each curve's piece kept, in its own direction from its far end to where the arc
    // touches it (ends: the piece's start and end points), and the arc (px.Curvature: the blend) from a's touch point to b's
    struct RoundedCorner {
        Curve3d keptA, keptB, arc;
        std::array<Vector3, 2> endsA, endsB, arcEnds;
    };
    // a curve's edge made longer, its new far end and the old end's fraction of the new parameter
    struct ExtendedCurve {
        Curve3d curve;
        Vector3 far;
        double joint = 0.0;
    };

    // ends: each edge's start and end vertex points; the arc of radius r touching both in the corner's plane (OCC's
    // Newton on the two distances from the corner, from the lines' r tan(turn / 2))
    RoundedCorner CornerRounded(const Edge3d &a, const std::array<Vector3, 2> &endsA, const Edge3d &b, const std::array<Vector3, 2> &endsB,
                                const Vector3 &corner, double r, bool curvature);
    // by length at an end (atEnd: its end, else its start). With curvature: a line along its line, an arc along its circle,
    // any other curve in space along the circle that keeps the end's curvature, a curve on a curved face along the line or
    // circle of its picture there; without: straight on, on a curved face in its picture. asFarAs: up to the length, less
    // where the circle would close or the face's surface ends
    ExtendedCurve Extended(const Edge3d &e, const std::array<Vector3, 2> &ends, bool atEnd, double length, bool curvature, bool asFarAs = false);
    // the longer curve up to the first of the cuts (of it alone) past the old end
    ExtendedCurve CutBack(const ExtendedCurve &longer, const Vector3 &end, bool atEnd, const std::vector<CurveCut> &cuts);
    // the edges of a shape of curves with ends within tol of each other joined: a later end takes the point of the nearest
    // earlier one kept, its curve made to end there (a line's end set, an arc through its own middle, a spline's end pole);
    // the earlier curves stay as they are. A closed curve has no end to move
    Shape3d EndsJoinedWithin(const Shape3d &curves, double tol, const std::string &call);
    // the curve with edges replaced, each by the one edge of its shape: an end at its old vertex's point keeps that vertex
    Shape3d EdgesReplaced(const Shape3d &curve, const std::vector<uint32_t> &olds, const std::vector<const Shape3d *> &news);

}
