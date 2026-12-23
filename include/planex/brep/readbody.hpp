// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    // a file's points of one place, and its curves from their surfaces, lie within this of each other
    inline constexpr double fileTube = 1e-7;

    // a B-rep as a file gives it, before it is one of ours: indices into the body's lists, every number as stored

    // unit directions; the normal against x cross y where the file mirrored the frame
    struct ReadFrame {
        Vector3 origin, normal, x, y;

        AxisSystem Axes() const { return AxisSystem(origin, Cross(x, y), x); }
        double Side() const { return Dot(Cross(x, y), normal) > 0.0 ? 1.0 : -1.0; }
    };

    // from first to last of its own parameter t: a line's the length from the origin along x, a circle's and an ellipse's
    // the angle from x; a parabola origin + x t^2 / (4 radius) + y t, radius its focal length; a hyperbola origin +
    // x radius cosh t + y minorRadius sinh t. An edge's line runs between its vertices. name: the kind as the file calls it
    struct ReadCurve {
        enum class Kind { Line, Circle, Ellipse, Parabola, Hyperbola, BSpline, Other };
        Kind kind = Kind::Line;
        ReadFrame frame;
        double radius = 0.0, minorRadius = 0.0;
        Curve<double, Vector3> spline;
        double first = 0.0, last = 0.0;
        std::string name;

        Vector3 At(double t) const;
        // the same stretch as a B-spline, exact; a conic's parameter is not kept
        ReadCurve AsBSpline() const;
    };

    // a cone's origin is its tip, its half angle negative where it closes along the normal and radius the one at v = 0. Swept:
    // curve (its first and last equal where the file does not trim it) moved along frame.normal (Extrusion) or turned about it through frame.origin (Revolution); isOffset: moved
    // by offset along its normal
    struct ReadSurface {
        enum class Kind { Plane, Cylinder, Cone, Sphere, Torus, BSpline, Extrusion, Revolution };
        Kind kind = Kind::Plane;
        ReadFrame frame;
        double radius = 0.0, minorRadius = 0.0, halfAngle = 0.0;
        BSplineMap spline;
        ReadCurve curve;
        bool isOffset = false;
        double offset = 0.0;
    };

    // an edge's picture in the file's (u, v): at the edge's start, middle and end; direction: a straight one's; curve: a
    // curved one's, only where its face or a face beside it needs it
    struct ReadPicture {
        std::array<Vertex, 3> at;
        std::optional<Vertex> direction;
        std::optional<Curve<double, Vertex>> curve;
    };

    // corner: the vertex the loop meets the edge at first; picture: none where the file has none
    struct ReadUse {
        uint32_t edge = 0, corner = 0;
        bool isReversed = false;
        std::optional<ReadPicture> picture;
    };

    struct ReadVertex {
        Vector3 point;
        double tolerance = 0.0;
        Properties props;
    };

    // isPole: one point in space, a surface's pole or a cone's tip: no curve
    struct ReadEdge {
        ReadCurve curve;
        uint32_t start = 0, end = 0;
        bool isPole = false;
        double tolerance = 0.0;
        Properties props;
    };

    // range: the outline's box in the file's (u, v), u then v, where the file has the edges' pictures; isClosed: per
    // direction, the file holds the surface closed there
    struct ReadFace {
        ReadSurface surface;
        std::vector<std::vector<ReadUse>> loops;
        std::array<double, 4> range{};
        std::array<bool, 2> isClosed{};
        double tolerance = 0.0;
        Properties props;

        // the file draws every edge of its outline
        bool HasPictures() const;
    };

    // isReversed: the face's surface normal, as the file has it, points into the material
    struct ReadFaceUse {
        uint32_t face = 0;
        bool isReversed = false;
    };

    // isMirrored: put in its place by a mirror, after which systems differ in which way its faces' flags count: its volume tells
    struct ReadSolid {
        std::vector<uint32_t> shells;
        Properties props;
        bool isMirrored = false;
    };

    struct ReadBody {
        std::vector<ReadVertex> vertices;
        std::vector<ReadEdge> edges;
        std::vector<ReadFace> faces;
        std::vector<std::vector<ReadFaceUse>> shells;
        std::vector<ReadSolid> solids;
        // in no shell
        std::vector<ReadFaceUse> looseFaces;

        // one vertex, or two no farther apart than their own stored tolerances
        bool IsOnePlace(uint32_t a, uint32_t b) const;
        // the uses in the order the outlines run: from an edge's end on with one that starts there; where several do, the one whose picture
        // goes on from this one's, else another edge than the one just left. What is left over makes outlines of its own
        std::vector<std::vector<ReadUse>> Chained(std::vector<ReadUse> uses) const;
        // the point a share of the edge's own parameter from its start; its vertices at 0 and 1
        Vector3 PointOn(uint32_t edge, double share) const;
        // points along the edge as the loop runs, its corners first and last
        std::vector<Vector3> CourseOf(const ReadUse &use) const;
    };

    // the body with an edge along every seam its closed surfaces need: where a face without pictures has a loop that runs once
    // round its surface, or no loop. Edges the seam crosses are split there
    ReadBody WithSeams(ReadBody body, const std::string &call);

    // vertices, edges and faces in the body's order (its poles no edges of their own), each edge made by its preferred
    // face; call: the name its refusals start with
    Shape3d Shape3dOf(const ReadBody &body, const std::string &call);

}
