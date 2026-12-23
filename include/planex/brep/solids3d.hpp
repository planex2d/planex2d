// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/curves/curve.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/face.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    // the names stand in until px3 moves onto these
    // from start to end along the plane's normal, end below start for a solid against it; carriesProps: px3.Pad's
    // properties from the profile
    Shape3d ExtrudedSolid(const Face &profile, const AxisSystem &plane, double end, double start = 0.0, bool carriesProps = false);
    Shape3d SlantedSolid(const Face &profile, const Vector3 &from, const Vector3 &to);
    // the wire, open or closed, swept into a shell: a side face per edge, no caps; its faces and edges the properties of
    // the edges and vertices they come from
    Shape3d ExtrudedSurface(const Wire &wire, const AxisSystem &plane, double end, double start, const std::string &call);
    // the point's line from start to end, with props
    Shape3d ExtrudedEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, double end, double start, const std::string &call);
    Shape3d BoxSolid(const AxisSystem &corner, double l, double w, double h);
    // a square face of the plane about its origin, its normal the plane's: px3's cutter of a plane
    Shape3d PlaneSheet(const AxisSystem &plane, double size);
    // degrees below 360: the sector from the frame's x direction counterclockwise about its normal, its two cut faces the
    // first and the last
    Shape3d CylinderSolid(const AxisSystem &base, double radius, double height, double degrees = 360.0);
    Shape3d SphereSolid(const AxisSystem &frame, double radius, double degrees = 360.0);
    Shape3d ConeSolid(const AxisSystem &base, double baseRadius, double topRadius, double height, double degrees = 360.0);
    Shape3d TorusSolid(const AxisSystem &frame, double radius, double tubeRadius, double degrees = 360.0);
    // a box whose top is only topLength long along x from the same corner; 0 for a ramp
    Shape3d WedgeSolid(const AxisSystem &corner, double l, double w, double h, double topLength);
    // carriesProps: px3.Revolve's properties from the profile; call: the name its refusals start with
    Shape3d RevolvedSolid(const Face &profile, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection, double degrees,
                          bool carriesProps = false, const std::string &call = "RevolvedSolid");
    // the wire, open or closed, turned into a shell: no caps, no solid; its faces px3.Revolve's properties
    Shape3d RevolvedSurface(const Wire &wire, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection, double degrees, const std::string &call);
    // about an axis off the profile's plane, not along its normal: a line from a point on the axis or along it a cone,
    // plane or cylinder, any other edge a B-spline face
    Shape3d RevolvedSolid(const Face &profile, const AxisSystem &plane, const Axis &axis, double degrees, bool carriesProps, const std::string &call);
    Shape3d RevolvedSurface(const Wire &wire, const AxisSystem &plane, const Axis &axis, double degrees, const std::string &call);
    // a ruled surface: the straight lines between the points of a and b at equal fractions of their own parameters; two
    // lines in one plane a plane, two arcs about one axis over the same angle a cone, cylinder or plane, any other a
    // B-spline face
    Shape3d RuledSurface(const Edge &a, const AxisSystem &planeA, const Edge &b, const AxisSystem &planeB, const std::string &call);
    // px3.MultiSections' coupling: Auto vertex to vertex where the sections have as many, else as Ratio; Ratio at equal
    // fractions of the sections' lengths; Vertices vertex to vertex
    enum class LoftCoupling { Auto, Ratio, Vertices };
    // a curve in space (not in a plane) as one or more pieces end to end, each a NURBS curve: the section of a blend between
    // a part's own curves
    struct Chain3 {
        std::vector<Curve<double, Vector3>> pieces;

        // a clamped piece ends at its end poles, exactly (its evaluation there may differ by a rounding)
        bool IsClosed() const { return pieces.front().poles.front() == pieces.back().poles.back(); }
        void Reverse();
        // the point at the fraction s of the pieces' parameter ranges, the pieces taken as equal in length
        Vector3 PointAt(double s) const;
    };
    // a wire on its plane (Wire::Axes), a curve in space, or a point as the first or the last section
    using LoftSection = std::variant<Wire, Vector3, Chain3>;
    // an end section's continuity to a face it meets: order 1 tangent (G1), 2 curvature (G2), 0 none; the derivative
    // across of tension times the averaged total chord length; face names the face in refusals; tolerance: the face's
    // stored tube (`Face3d::Tolerance`, 0 for planex's own); isBlend: instead the 2D Connect's speed per pole row
    // (`G1Blend`, `G2Blend`) times the law (fraction of the section's length, tension), a smooth step between the pairs;
    // miss: the tangent plane's largest miss in rad where the section is none of the exact kinds
    struct LoftEnd {
        size_t order = 0;
        SurfaceMap support;
        double tension = 1.0;
        std::string face;
        double tolerance = 0.0;
        bool isBlend = false;
        std::vector<std::pair<double, double>> law{{0.0, 1.0}, {1.0, 1.0}};
        double miss = 1e-4;
        // trim=: the edges of the loft's base shape this end's section pieces are, in order (the face is built on them, no new edges)
        std::vector<uint32_t> edges;
        // several faces (a list, from any shapes): each segment of the section takes the one it lies on (`OnSegment`); bounded:
        // a choice's face, so that faces on one surface are told apart
        std::vector<LoftEnd> choices;
        std::optional<Face3d> bounded;
        // a blend's borders=, per end of its open curve (start, end): the side edge leaves along the face's border there
        std::array<bool, 2> borders{false, false};
    };
    // px3.MultiSections: isRuled neighbouring sections joined by straight lines (a strip per section pair), else one
    // smooth face per coupled segment across all sections; ends: the first and the last section's continuity; guides: two or more curves from vertices
    // of the first section through the coupled vertices of the others to the last's (the Gordon sum); spine: a wire the
    // loft follows. isSolid: closed sections, their faces the caps
    Shape3d Loft(const std::vector<LoftSection> &sections, bool isSolid, LoftCoupling coupling, bool isRuled, const std::array<LoftEnd, 2> &ends,
                 const std::vector<Curve<double, Vector3>> &guides, const std::optional<Wire> &spine, const std::string &call, size_t across = 3,
                 const Shape3d *base = nullptr);
    // the closed wire started at the point (a vertex, or inside a line, arc or circle, found exactly on the wire's plane):
    // the edge cut there and the edges rotated; named: how the wire is called in the refusal
    Wire StartedAt(const Wire &wire, const Vector3 &point, const std::string &named, const std::string &call);
    // each section after the first lined up with the one before: closed ones started where they meet its start (but those with a start of their own),
    // and turned to run as it does (isTurnedAsGiven: left as they run)
    void AlignSections(std::vector<LoftSection> &sections, const std::vector<bool> &isStarted, bool isTurnedAsGiven, LoftCoupling coupling, const std::string &call);
    // one curve of px3.Blend: its curve (on its plane or in space), the face it leaves tangent or curved (order 0: it only meets the
    // curve) with its tension law, a start for a closed curve, whether to run it the other way (none: the rule)
    struct BlendCurve {
        std::variant<Wire, Chain3> curve;
        LoftEnd end;
        std::optional<Vector3> start;
        std::optional<bool> reverse;
        // trim=True: the shape of the support face and the face's index in it
        std::optional<std::pair<Shape3d, uint32_t>> trimmed;

        bool IsClosed() const { return std::visit([](const auto &c) { return c.IsClosed(); }, curve); }
    };
    // px3.Blend: the surface between the two curves, leaving each along its face (`Loft` with the 2D Connect's speeds)
    Shape3d Blended(const std::array<BlendCurve, 2> &sides, LoftCoupling coupling, const std::string &call);
    // the pieces end to end and closing within the points' rounding (else refused naming the piece), each end made the next start
    void CloseEnds(std::vector<Curve<double, Vector3>> &pieces, const std::string &call);
    // a wire's edges on its plane as one NURBS curve on [0, 1]
    Curve<double, Vector3> JoinedCurveOf(const Wire &wire);
    // curves one after the other as one NURBS curve on [0, 1], each an equal part of it
    Curve<double, Vector3> JoinedCurveOf(const std::vector<Curve<double, Vector3>> &cs);
    // the edges of a shape of curves end to end (in no one plane), each turned about the axis, their faces sewn at the
    // circles they share; a surface running through itself within one edge's face is not told
    Shape3d RevolvedChain(const Shape3d &chain, const Axis &axis, double degrees, const std::string &call);
    // the point's circle (a full turn) or arc, with props; a point on the axis refused
    Shape3d RevolvedEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection, double degrees,
                         const std::string &call);
    Shape3d RevolvedEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, const Axis &axis, double degrees, const std::string &call);
    // how px3.Sweep turns its profile along the spine: fixed keeps it parallel to itself; binormal (direction=, or a plane
    // reference surface's normal) keeps its angle to the spine's tangent and that direction; neither keeps its angle to
    // the spine (a planar spine's own normal, else the rotation-minimising frame); angles (fraction of the spine's
    // length, degrees) turn it further about the tangent, from the profile as drawn, one pair or a number a steady turn, two pairs linear in
    // between; moveToPath first moves the profile's plane origin onto the spine's start with its normal along the
    // tangent; guide (on [0, 1], alone: the other ways to turn left out) the curve the profile's point at its start keeps to:
    // the profile moves in its own plane so that this point lies on the guide at every station
    struct SweepTurn {
        bool isFixed = false;
        std::optional<Vector3> binormal;
        std::vector<std::pair<double, double>> angles;
        bool moveToPath = false;
        bool isRound = false;
        std::optional<Curve<double, Vector3>> guide;

        // the angles change along the spine; one angle all along only turns the profile at the start
        bool IsTwisted() const {
            return std::ranges::any_of(angles, [&](const std::pair<double, double> &a) { return a.second != angles.front().second; });
        }
    };
    // px3.Sweep's exact kinds: along one line (any frame) the extrusion by the line's shift, a pad's where it runs along the
    // profile's normal; along one arc or circle with the keep-angle frame, or with a binormal along its axis, the revolve
    // about its axis; with the fixed frame along any spine the profile moved unturned. False for the rest (`SweptSolid`
    // sweeps those as one surface per profile edge); a binormal along a line spine refused
    bool IsSweptExactly(const Wire &spine, const SweepTurn &turn, const std::string &call);
    // the spine a wire on its plane (Wire::Axes), the profile as it lies; start cap, the sides in the profile's edge order,
    // end cap, a side face its edge's properties, a rail its vertex's, the caps the profile's colour and maxh, the solid its
    // name, maxh and colour
    Shape3d SweptSolid(const Face &profile, const Wire &spine, const SweepTurn &turn, const std::string &call);
    // the wire swept into a shell, no caps
    Shape3d SweptSurface(const Wire &wire, const Wire &spine, const SweepTurn &turn, const std::string &call);
    // the edges of a shape of curves end to end (in no one plane) swept along the spine; flat: the spine's wire where it is
    // planar
    Shape3d SweptChain(const Shape3d &chain, const Curve<double, Vector3> &spine, const std::optional<Wire> &flat, const SweepTurn &turn, const std::string &call);
    // the point's rail, with props
    Shape3d SweptEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, const Wire &spine, const SweepTurn &turn, const std::string &call);
    // the profile swept along any spine curve on [0, 1]: keep the spine's plane normal where the spine is planar, else the
    // rotation-minimising frame (keep none); a binormal in turn overrides
    Shape3d SweptAlong(const Face &profile, const Curve<double, Vector3> &spine, const std::optional<Vector3> &keep, const SweepTurn &turn, const std::string &call);
    // px3.Face on the own kernel. Wires on one plane (an outer loop and its holes): the plane's face. Else pieces in order
    // around as 3D curves, each from one corner to the next (exact meeting, else refused): four a Coons patch, n others n
    // patches about a centre (the through point, else the mean of the corners) sharing the spokes to it; the pieces' own
    // curves are the edges. One or two pieces are first cut into four at equal fractions of their arc length (item 23) and
    // filled about a centre
    Shape3d FaceOnSurface(const Shape3d &support, const std::vector<Curve<double, Vector3>> &pieces, const std::string &call);
    Shape3d PlanarFill(const std::vector<Wire> &wires, const std::string &call);
    Properties Carried(const Properties &p);
    std::optional<AxisSystem> PlaneOfCurves(const std::vector<Curve<double, Vector3>> &cs);
    Wire WireOn(const AxisSystem &plane, const std::vector<Curve<double, Vector3>> &cs);
    std::optional<Wire> FlatWireOf(const Shape3d &curves);
    std::vector<std::vector<Curve<double, Vector3>>> ClosedChains(const Shape3d &s, const std::vector<bool> &isOn, const std::string &call);
    Shape3d ClosedSurface(const Shape3d &sheet, const std::string &call);
    std::vector<Curve<double, Vector3>> PiecesOf(const Wire &wire);
    Shape3d FilledBoundary(const std::vector<Curve<double, Vector3>> &pieces, const std::optional<Vector3> &through, const std::string &call,
                           const std::vector<LoftEnd> &supports = {}, const std::vector<Curve<double, Vector3>> &curves = {});

}
