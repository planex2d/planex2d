// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <optional>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // a circle or an arc in space: it starts at center + radius * u and turns right-handed about axis by sweep
    struct Round3d {
        Vector3 center, u, axis;
        double radius = 0.0, sweep = 0.0;
    };

    // an arc of a circle in space: center + across cos(t) + along sin(t), t from `from` over `span`
    struct ArcInSpace {
        Vector3 center, across, along;
        double from = 0.0, span = 0.0;

        Vector3 At(double t) const { return center + across * std::cos(t) + along * std::sin(t); }
        bool Covers(double t) const {
            const double turn = 2.0 * std::numbers::pi, past = (t - std::min(from, from + span)) / turn;
            return (past - std::floor(past)) * turn <= std::abs(span);
        }
        // as Arc::Box: its ends and the farthest point along each axis and side that it covers
        BBox3 Box() const {
            BBox3 box;
            box.Grow(At(from));
            box.Grow(At(from + span));
            for (const Vector3 &axis : {Vector3{1.0, 0.0, 0.0}, Vector3{0.0, 1.0, 0.0}, Vector3{0.0, 0.0, 1.0}})
                for (const double side : {-1.0, 1.0})
                    if (const double t = std::atan2(side * Dot(axis, along), side * Dot(axis, across)); Covers(t))
                        box.Grow(At(t));
            return box;
        }
    };

    // quadratic rational arcs of at most a quarter turn (The NURBS Book A7.1), its ends from and to; their count by the
    // quadrant the end lies in, from the signs of the cross and dot products `Arc::Param` takes the sweep's atan2 of
    // (a full turn four)
    Curve<double, Vertex> RationalArc(const Vertex &from, const Vertex &to, const Vertex &center, double radius, bool isCcw, double sweep);

    // second: the integral of r r^T about center
    struct Moments3d {
        double mass = 0.0;
        Vector3 center;
        std::array<std::array<double, 3>, 3> second{};
    };

    // a closed edge starts and ends at one vertex
    struct Edge3d {
        Curve3d curve;
        uint32_t start = 0;
        uint32_t end = 0;
        // one entry per face, a seam's face once
        std::vector<uint32_t> faces;
        Properties props;
        // the tube a file stored the curve with; 0 for what planex builds
        double tolerance = 0.0;

        Edge3d &Translate(const Vector3 &v);
        Edge3d &Rotate(const Axis &axis, double degrees);
        Edge3d &Mirror(const AxisSystem &plane);
        Edge3d &Scale(const Vector3 &p, double s);
        std::optional<Vector3> Center() const;
        bool IsLine() const;
        std::optional<Round3d> Round() const;
        // the exact NURBS curve in the edge's own direction: a free spline its curve, a line degree 1, a round its rational quarter arcs
        // in the frame of its center, axis and u; the end poles are from and to, the edge's vertices; none for an imported spline
        std::optional<Curve<double, Vector3>> Nurbs(const Vector3 &from, const Vector3 &to) const;
        // px3's word: 'line', 'circle', 'arc', else 'bspline' as OCC's export reports it
        const char *Kind() const;
        // by the fraction along the curve's parameter
        Vector3 PointAtFraction(double t) const;
        Vector3 TangentAtFraction(double t) const;
        double Length() const;
        // the fraction of the parameter at the share (0 to 1) of the length
        double FractionAtLength(double share) const;
        // the point and the unit tangent a share of the length along the edge's own direction
        Vector3 PointAlong(double share) const { return PointAtFraction(FractionAtLength(share)); }
        Vector3 TangentAlong(double share) const { return Normalized(TangentAtFraction(FractionAtLength(share))); }
        // the fraction of the parameter nearest p: lines, rounds and free splines
        double NearestFraction(const Vector3 &p) const;
        // the curvature times the unit normal toward the center, the same either way along the edge; none where it runs
        // straight: lines, rounds and free splines
        Vector3 CurvatureAlong(double share) const;
        // halfway along the length
        Vector3 Midpoint() const;
        BBox3 TightBox() const;
        Moments3d Moments() const;
    };

}
