// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/solids3d.hpp"

#include <algorithm>
#include <functional>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <numbers>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/bezier.hpp"
#include "planex/brep/boolean3d.hpp"
#include "planex/brep/curve3d.hpp"
#include "planex/brep/edge3d.hpp"
#include "planex/brep/face3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/mapped.hpp"
#include "planex/brep/mitredsweep.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/skin.hpp"
#include "planex/brep/solid3d.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/spineframe.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/brep/tangentproof.hpp"
#include "planex/core/config.hpp"
#include "planex/core/properties.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/blend.hpp"
#include "planex/curves/edge.hpp"
#include "planex/curves/spline.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        struct Side {
            SurfaceMap map;
            Face domain;
            bool isReversed;
        };

        Edge Linked(Edge e, uint32_t edge3d) {
            SetProps(e, ChangedProperties(PropsOf(e), [&](ShapeProperties &q) { q.edge3d = edge3d; }));
            return e;
        }

        Properties CapProps(const Properties &given) {
            return given ? ChangedProperties(nullptr, [&](ShapeProperties &q) {
                q.col = given->col;
                q.maxh = given->maxh;
            }) : nullptr;
        }

        Properties SolidProps(const Properties &given) {
            return given ? ChangedProperties(nullptr, [&](ShapeProperties &q) {
                q.name = given->name;
                q.maxh = given->maxh;
                q.col = given->col;
            }) : nullptr;
        }

        Face Domain(const std::vector<Edge> &pictures) {
            Wire w;
            for (const Edge &e : pictures)
                w.Add(e);
            return Face(std::move(w));
        }

        Face StartedAt(const Face &domain, size_t k) {
            std::vector<Edge> loop = domain.Loops()[0].Edges();
            std::rotate(loop.begin(), loop.begin() + (std::ptrdiff_t)k, loop.end());
            return Domain(loop);
        }

        // u from 0 to reach, v the height; counterclockwise from the post at u = 0, as a pad's side runs from the post at
        // its profile edge's start
        Face SideDomain(double reach, double length, uint32_t low, uint32_t high, uint32_t atZero, uint32_t atReach) {
            return Domain({Linked(Line({0.0, length}, {0.0, 0.0}), atZero), Linked(Line({0.0, 0.0}, {reach, 0.0}), low), Linked(Line({reach, 0.0}, {reach, length}), atReach),
                           Linked(Line({reach, length}, {0.0, length}), high)});
        }

        // the material lies to the left of a profile's edge: its outer loop runs counterclockwise, its holes clockwise. A
        // side's v runs from the profile's plane the way the solid goes: down a side's frame faces into the material
        Side SideOf(const Line &e, const AxisSystem &plane, double length, bool isDown, uint32_t low, uint32_t high, uint32_t atStart, uint32_t atEnd) {
            const Vector3 along = plane.ToXYZ(e.End()) - plane.ToXYZ(e.Start());
            const AxisSystem frame(plane.ToXYZ(e.Start()), Cross(along, plane.Normal()) * (isDown ? -1.0 : 1.0), along);
            return {PlaneMap{frame}, SideDomain(e.Length(), length, low, high, atStart, atEnd), isDown};
        }

        // a cylinder's u grows counterclockwise about its frame's normal from its x: towards the end the arc runs that
        // way from; isCcw about the profile's normal
        Side RoundSideOf(const Vertex &center, const Vertex &start, const Vertex &end, double radius, double reach, bool isCcw, const AxisSystem &plane, double length,
                         bool isDown, uint32_t low, uint32_t high, uint32_t atStart, uint32_t atEnd) {
            const bool isCcwInFrame = isCcw != isDown;
            const AxisSystem frame(plane.ToXYZ(center), plane.Normal() * (isDown ? -1.0 : 1.0), plane.ToXYZ(isCcwInFrame ? start : end) - plane.ToXYZ(center));
            return {CylinderMap{frame, radius},
                    isCcwInFrame ? SideDomain(reach, length, low, high, atStart, atEnd) : SideDomain(reach, length, low, high, atEnd, atStart), !isCcw};
        }

        Side SideOf(const Arc &e, const AxisSystem &plane, double length, bool isDown, uint32_t low, uint32_t high, uint32_t atStart, uint32_t atEnd) {
            return RoundSideOf(e.Center(), e.Start(), e.End(), e.Radius(), e.Length(), e.CCW(), plane, length, isDown, low, high, atStart, atEnd);
        }

        Side SideOf(const Circle &e, const AxisSystem &plane, double length, bool isDown, uint32_t low, uint32_t high, uint32_t atStart, uint32_t atEnd) {
            return RoundSideOf(e.Center(), e.Start(), e.Start(), e.Radius(), 2.0 * std::numbers::pi * e.Radius(), e.CCW(), plane, length, isDown, low, high, atStart,
                               atEnd);
        }

        // the curve (from 0) moved along the path in OCC's layout, U along the curve, V along the path: the first and the
        // last rows the curve's poles in the planes of the side's edges, the rows between moved by the path's poles (its
        // first 0, its last the top's shift); without a path degree 1 from the bottom's row to the top's. Its normal runs
        // as a line's side's, outwards where the prism rises
        Side SideOf(const Curve<double, Vertex> &c, bool isClosed, const AxisSystem &bottom, const AxisSystem &top, const std::optional<Curve<double, Vector3>> &path,
                    bool isDown, uint32_t low, uint32_t high, uint32_t atStart, uint32_t atEnd) {
            const size_t rows = path ? path->poles.size() : 2;
            const bool isPathRational = path && !path->weights.empty();
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < c.poles.size(); ++i)
                for (size_t j = 0; j < rows; ++j) {
                    poles.push_back(j == 0 ? bottom.ToXYZ(c.poles[i]) : j + 1 == rows ? top.ToXYZ(c.poles[i]) : bottom.ToXYZ(c.poles[i]) + path->poles[j]);
                    if (!c.weights.empty() || isPathRational)
                        weights.push_back((c.weights.empty() ? 1.0 : c.weights[i]) * (isPathRational ? path->weights[j] : 1.0));
                }
            BSplineMap map(c.degree, path ? path->degree : 1, c.knots, path ? path->knots : std::vector<double>{0.0, 0.0, 1.0, 1.0}, std::move(poles), std::move(weights),
                           isClosed, false);
            const double reach = map.uScale * c.Last(), height = map.vScale * map.vKnots.back();
            return {std::move(map), SideDomain(reach, height, low, high, atStart, atEnd), isDown};
        }

        // a line moved along a shift slanted to the profile's normal: the parallelogram's plane, x along the line, its normal
        // the line times the shift, outwards where the prism rises; counterclockwise from the post at the line's start
        Side SlantedSideOf(const Line &e, const AxisSystem &bottom, const AxisSystem &top, bool isDown, uint32_t low, uint32_t high, uint32_t atStart, uint32_t atEnd) {
            const Vector3 a = bottom.ToXYZ(e.Start()), b = bottom.ToXYZ(e.End()), c = top.ToXYZ(e.End()), d = top.ToXYZ(e.Start());
            const AxisSystem frame(a, Cross(b - a, d - a), b - a);
            const Vertex atB = frame.ToHV(b), atC = frame.ToHV(c), atD = frame.ToHV(d);
            return {PlaneMap{frame},
                    Domain({Linked(Line(atD, {0.0, 0.0}), atStart), Linked(Line({0.0, 0.0}, atB), low), Linked(Line(atB, atC), atEnd), Linked(Line(atC, atD), high)}),
                    isDown};
        }

        Curve3d On(const AxisSystem &plane, const Edge &e) {
            return std::visit([&](const auto &c) -> Curve3d { return Mapped<std::decay_t<decltype(c)>>{PlaneMap{plane}, c}; }, e);
        }

        Edge LinkedIf(Edge e, const std::optional<uint32_t> &edge3d) {
            return edge3d ? Linked(std::move(e), *edge3d) : e;
        }

        // a primitive's half profile turned about the frame's normal from its x direction: x from the axis, y along it
        Shape3d Turned(const std::vector<Edge> &half, const AxisSystem &frame, double degrees, const char *call) {
            return RevolvedSolid(Domain(half), AxisSystem(frame.Origin(), frame.YDirection() * -1.0, frame.XDirection()), Vertex{0.0, 0.0}, Vertex{0.0, 1.0}, degrees, false,
                                 call);
        }

        std::vector<Edge> Polygon(const std::vector<Vertex> &corners) {
            std::vector<Edge> out;
            for (size_t k = 0; k < corners.size(); ++k)
                out.push_back(Line(corners[k], corners[(k + 1) % corners.size()]));
            return out;
        }

        // the faces in the order given, the edges and vertices in the order the faces' loops meet them: an edge's
        // start before its end, a picture of no edge (a pole) at the vertex its loop is at, as the export to OCC lists them;
        // a vertex on no edge goes
        Shape3d InFaceOrder(const Shape3d &s, const std::vector<uint32_t> &order) {
            Shape3d out;
            std::vector<std::optional<uint32_t>> edgeTo(s.Edges().size()), vertexTo(s.Vertices().size());
            const auto vertex = [&](uint32_t v) {
                if (!vertexTo[v]) {
                    vertexTo[v] = out.AddVertex(s.Vertices()[v].point);
                    out.SetVertexProps(*vertexTo[v], s.Vertices()[v].props);
                }
                return *vertexTo[v];
            };
            const auto edge = [&](uint32_t e) {
                const Edge3d &d = s.Edges()[e];
                const uint32_t from = vertex(d.start), to = vertex(d.end);
                if (!edgeTo[e]) {
                    edgeTo[e] = out.Add(Edge3d{d.curve, from, to});
                    out.SetEdgeProps(*edgeTo[e], d.props);
                }
                return *edgeTo[e];
            };
            for (uint32_t f : order)
                for (const Wire &loop : s.Faces()[f].Domain().Loops()) {
                    std::optional<uint32_t> at;
                    for (const Edge &e : loop.Edges())
                        if (const Properties &p = PropsOf(e); p && p->edge3d)
                            at = s.RunsAlong(f, e) ? s.Edges()[*p->edge3d].end : s.Edges()[*p->edge3d].start;
                    for (const Edge &e : loop.Edges()) {
                        const Properties &p = PropsOf(e);
                        if (!(p && p->edge3d)) {
                            if (at)
                                vertex(*at);
                            continue;
                        }
                        edge(*p->edge3d);
                        at = s.RunsAlong(f, e) ? s.Edges()[*p->edge3d].end : s.Edges()[*p->edge3d].start;
                    }
                }
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                edge(e);
            for (uint32_t f : order) {
                const Face3d &face = s.Faces()[f];
                Wire w;
                for (const Wire &loop : face.Domain().Loops())
                    for (const Edge &e : loop.Edges())
                        w.Add(LinkedIf(e, PropsOf(e) && PropsOf(e)->edge3d ? std::optional<uint32_t>(*edgeTo[*PropsOf(e)->edge3d]) : std::nullopt));
                out.AddFace(Face3d(face.Map(), Face(std::move(w), face.Domain().Props())));
            }
            std::vector<uint32_t> faceTo(s.Faces().size());
            for (uint32_t k = 0; k < (uint32_t)order.size(); ++k)
                faceTo[order[k]] = k;
            for (Shell3d shell : s.Shells()) {
                for (OrientedFace &o : shell.faces)
                    o.face = faceTo[o.face];
                out.AddShell(std::move(shell));
            }
            for (const Solid3d &solid : s.Solids())
                out.AddSolid(solid);
            return out;
        }

        // the faces in their shells' order
        Shape3d InTraversalOrder(const Shape3d &s) {
            std::vector<bool> isListed(s.Faces().size());
            std::vector<uint32_t> order;
            for (const Shell3d &shell : s.Shells())
                for (const OrientedFace &o : shell.faces)
                    if (!isListed[o.face]) {
                        isListed[o.face] = true;
                        order.push_back(o.face);
                    }
            return InFaceOrder(s, order);
        }

        // a profile edge's 3D edges at the turn's start and end (one edge for a full turn); the turning circles of its
        // start and end, none where that point is on the axis
        struct Links {
            uint32_t atZero = 0;
            uint32_t atTurn = 0;
            std::optional<uint32_t> fromCircle;
            std::optional<uint32_t> toCircle;
        };

        // u from 0 at the turn's start to length at its end, v from the profile edge's start to its end; a missing
        // circle is a sphere's pole, a whole line of the picture; counterclockwise from the circle of the edge's start;
        // isToFirst: from the circle of its end where v rises
        Face Band(double length, double v0, double v1, const Links &l, bool isToFirst) {
            if (v1 > v0) {
                std::vector<Edge> pictures{LinkedIf(Line({0.0, v0}, {length, v0}), l.fromCircle), Linked(Line({length, v0}, {length, v1}), l.atTurn),
                                           LinkedIf(Line({length, v1}, {0.0, v1}), l.toCircle), Linked(Line({0.0, v1}, {0.0, v0}), l.atZero)};
                if (isToFirst)
                    std::rotate(pictures.begin(), pictures.begin() + 2, pictures.end());
                return Domain(pictures);
            }
            return Domain({LinkedIf(Line({length, v0}, {0.0, v0}), l.fromCircle), Linked(Line({0.0, v0}, {0.0, v1}), l.atZero),
                           LinkedIf(Line({0.0, v1}, {length, v1}), l.toCircle), Linked(Line({length, v1}, {length, v0}), l.atTurn)});
        }

        // a cone's sector between the slant lengths s0 and s1, angles from 0 clockwise to the turn's; along: the line at
        // angle 0, across: the one at the turn; counterclockwise from the arc at s0, the one at s1 where s0 is the apex;
        // isToFirst: from the arc at s1 where there are two
        std::vector<Edge> Sector(double s0, double s1, const Vertex &around, uint32_t along, uint32_t across, const std::optional<uint32_t> &from,
                                 const std::optional<uint32_t> &to, bool isToFirst) {
            const Edge zero = Linked(Line({s0, 0.0}, {s1, 0.0}), along), turned = Linked(Line(around * s0, around * s1), across);
            std::vector<Edge> pictures;
            if (s1 > s0) {
                if (from)
                    pictures.push_back(Linked(Arc({s0, 0.0}, around * s0, {0.0, 0.0}, false), *from));
                pictures.push_back(turned);
                pictures.push_back(Linked(Arc(around * s1, {s1, 0.0}, {0.0, 0.0}, true), *to));
                pictures.push_back(ReversedOf(zero));
            } else {
                pictures.push_back(Linked(Arc(around * s0, {s0, 0.0}, {0.0, 0.0}, true), *from));
                pictures.push_back(zero);
                if (to)
                    pictures.push_back(Linked(Arc({s1, 0.0}, around * s1, {0.0, 0.0}, false), *to));
                pictures.push_back(ReversedOf(turned));
            }
            if (!from)
                std::rotate(pictures.begin(), pictures.begin() + 1, pictures.end());
            else if (isToFirst && to)
                std::rotate(pictures.begin(), pictures.begin() + 2, pictures.end());
            return pictures;
        }

        // the line from (r0, z0) to (r1, z1) in the frame's (x, normal) turned by turn about its normal: a cylinder where
        // isTube, else a cone; reversed as a revolve's side, by where its material lies
        Side TurnedSide(const AxisSystem &frame, double r0, double z0, double r1, double z1, double turn, bool isFull, bool isMirrored, const Links &l, bool isTube) {
            if (isTube)
                return {CylinderMap{frame, r0}, Band(r0 * turn, z0, z1, l, !isFull && l.toCircle), (z1 > z0) == isMirrored};
            const double dr = std::abs(r1 - r0), dz = std::abs(z1 - z0), halfAngle = std::atan(dr / dz), sine = std::sin(halfAngle);
            // a turn about the axis is a turn of the opposite sense about a tip frame facing down it: that frame's x is
            // the profile at the turn's end, so its angles run from 0 there
            const bool isOpeningUp = (r1 - r0) * (z1 - z0) > 0.0;
            const AxisSystem tip(frame.Origin() + frame.Normal() * (z0 + (z1 - z0) * (r0 / (r0 - r1))), frame.Normal() * (isOpeningUp ? 1.0 : -1.0),
                                 isOpeningUp || isFull ? frame.XDirection() : frame.InPlaneDirection(turn));
            const double s0 = r0 / sine, s1 = r1 / sine, w = turn * sine;
            const Vertex around{std::cos(w), -std::sin(w)};
            // the window about the face's own angles, 0 to the turn: its flat ends within it, not on its border
            return {ConeMap{tip, halfAngle, 0.5 * turn},
                    Domain(Sector(s0, s1, around, isOpeningUp ? l.atZero : l.atTurn, isOpeningUp ? l.atTurn : l.atZero, l.fromCircle, l.toCircle,
                                  !isFull && (s1 > s0) == isOpeningUp)),
                    (z1 > z0) == isMirrored};
        }

        // the profile's (h, v) read as r, the distance from the axis towards the profile's side, and z along the axis;
        // the turn is right-handed about the axis, from the profile at angle 0 to it at turn; the material lies to the
        // left of a profile's edge
        class Revolution {
            private:
                const AxisSystem &plane;
                const std::string &call;
                bool carriesProps = false;
                Properties sideProps;
                Vertex axisPoint, along, out;
                AxisSystem frame, turned;
                double turn = 0.0;
                bool isFull = false;
                Vertex turnEnd;
                Shape3d shape;
                Shell3d shell;
                std::vector<Edge> zeroCap, turnCap;
                std::vector<uint32_t> first, last;
                std::vector<std::optional<uint32_t>> circles;
                // a profile point met again: its vertices at the turn's start and end, a circle per loop between them
                // (one shared circle would join four faces)
                struct Corner {
                    Vertex at;
                    uint32_t first;
                    uint32_t last;
                };
                std::vector<Corner> corners;
                // an axis off the profile's plane: its unit direction; frame's x then the radial direction of the edge
                // being swept
                bool isSkew = false;
                Axis axis;
                Vector3 given;
                // the material's side: where the profile's out and the axis turn clockwise; for a skew axis where the
                // profile lies on the side of the turning line that n x a points to
                bool isMirrored = false;
                // a ruled face's lines at the turn's start and end: the merged properties of the points they join
                Properties zeroProps, turnProps;
                // a profile point's distance from the axis (0 on it), its height along it and, for a skew axis, its offset
                // from the axis
                struct Place {
                    double r;
                    double z;
                    Vector3 radial;
                };

                double R(const Vertex &p) const { return Dot(p - axisPoint, out); }
                double Z(const Vertex &p) const { return Dot(p - axisPoint, along); }
                bool IsOnAxis(const Vertex &p) const { return std::abs(R(p)) <= Tol(Norm(p - axisPoint)); }
                double RadiusOf(const Vertex &p) const { return IsOnAxis(p) ? 0.0 : R(p); }
                AxisSystem Level(double z) const {
                    AxisSystem a = frame;
                    a.Offset(z);
                    return a;
                }
                Place PlaceOf(const Vertex &p) const {
                    return isSkew ? PlaceAt(plane.ToXYZ(p)) : Place{RadiusOf(p), Z(p), {}};
                }
                Place PlaceAt(const Vector3 &p) const {
                    const Vector3 d = p - axis.origin;
                    const double z = Dot(d, axis.direction);
                    const Vector3 radial = d - axis.direction * z;
                    return {Norm(radial) <= Tol(Norm(d)) ? 0.0 : Norm(radial), z, radial};
                }
                AxisSystem LevelOf(const Place &q) const { return isSkew ? AxisSystem(axis.origin + axis.direction * q.z, axis.direction, q.radial) : Level(q.z); }
                Vertex Turned(const Vertex &p) const { return {turnEnd.x * p.x - turnEnd.y * p.y, turnEnd.y * p.x + turnEnd.x * p.y}; }
                Edge Round(const Vertex &p) const { return isFull ? Edge(Circle({0.0, 0.0}, p, true)) : Edge(Arc(p, Turned(p), {0.0, 0.0}, true)); }
                Edge Round(double r) const { return Round(Vertex{r, 0.0}); }
                void AddFace(SurfaceMap map, Face domain, bool isReversed) {
                    domain.SetProps(sideProps);
                    shell.faces.push_back({shape.AddFace(Face3d(std::move(map), std::move(domain))), isReversed});
                }
                Links LinksOf(const Edge &e, size_t k, size_t next, bool isSeam);
                void Sweep(const Line &e, const Edge &, size_t k, size_t next);
                void Sweep(const Arc &e, const Edge &edge, size_t k, size_t next) { SweepRound(edge, e.Center(), e.Radius(), e.CCW(), e.Sweep(), k, next); }
                void Sweep(const Circle &e, const Edge &edge, size_t k, size_t next) {
                    SweepRound(edge, e.Center(), e.Radius(), e.CCW(), 2.0 * std::numbers::pi, k, next);
                }
                void Sweep(const Spline &e, const Edge &edge, size_t k, size_t next) { Sweep(e.Segment(), edge, k, next); }
                void Sweep(const Curve<double, Vertex> &c, const Edge &edge, size_t k, size_t next);
                BSplineMap NetOf(const Curve<double, Vector3> &start, const std::vector<Vector3> &end, const std::vector<Place> &places) const;
                void Ring(const Curve<double, Vector3> &c, const Place &q0, const Place &q1, const Links &l);
                void SweepRound(const Edge &e, const Vertex &center, double radius, bool isCcw, double sweep, size_t k, size_t next);

            public:
                Revolution(const WireList &loops, const std::vector<Vertex> &points, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection,
                           double degrees, bool carriesProps, const std::string &call, const std::optional<Axis> &skew = std::nullopt);
                void Add(const Wire &loop);
                void Turn(const Vertex &p, const Properties &props);
                // one piece of a chain in space about a skew axis, from and to its ends: in a plane square to the axis (isSquare) a
                // flat ring, else its net
                void AddInSpace(const Curve<double, Vector3> &c, const Properties &props, bool isSquare);
                void Rule(Properties atZero, Properties atTurn) {
                    zeroProps = std::move(atZero);
                    turnProps = std::move(atTurn);
                }
                Shape3d Solid(const Properties &given) &&;
                Shape3d Surface() &&;
                Shape3d Curves() && { return InTraversalOrder(shape); }
        };

        // a spline's reach: its poles where they lie on one side, else its extremes across the axis. A skew axis: the
        // profile turns along its own plane on the line through the axis's foot across m = n x a, the reach across that
        // line
        Revolution::Revolution(const WireList &loops, const std::vector<Vertex> &points, const AxisSystem &plane, const Vertex &axisPoint,
                               const Vertex &axisDirection, double degrees, bool carriesProps, const std::string &call, const std::optional<Axis> &skew)
            : plane(plane), call(call), carriesProps(carriesProps), axisPoint(axisPoint), along(Normalized(axisDirection)), turn(Radians(degrees)),
              isFull(degrees == 360.0), turnEnd{std::cos(turn), std::sin(turn)}, isSkew(skew.has_value()) {
            if (!(degrees > 0.0 && degrees <= 360.0))
                throw std::invalid_argument(call + ": the angle must be more than 0 and at most 360 degrees");
            const Vector3 m = skew ? Cross(plane.Normal(), Normalized(skew->direction)) : Vector3{};
            if (skew && !(Norm(m) > 0.0))
                throw std::invalid_argument(call + "(axis): the axis runs along the profile's normal, so the profile would turn within its own plane; give "
                                            "an axis in the profile's plane or beside it");
            if (!(Norm(axisDirection) > 0.0))
                throw std::invalid_argument(call + ": the axis direction has no length");
            const Vertex across = skew ? Normalized(Vertex{Dot(m, plane.XDirection()), Dot(m, plane.YDirection())}) : Vertex{along.y, -along.x};
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            std::vector<double> inner;
            const auto reach = [&](const Vertex &p) {
                const double d = Dot(p - axisPoint, across);
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            };
            for (const Vertex &p : points)
                reach(p);
            for (const Wire &loop : loops)
                for (const Edge &e : loop.Edges())
                    std::visit([&](const auto &c) {
                        using E = std::decay_t<decltype(c)>;
                        reach(c.Start());
                        reach(c.End());
                        if constexpr (std::is_same_v<E, Arc>) {
                            for (const Vertex &p : {c.Center() + across * c.Radius(), c.Center() - across * c.Radius()})
                                if (c.IsInSweep(p))
                                    reach(p);
                        } else if constexpr (std::is_same_v<E, Circle>) {
                            reach(c.Center() + across * c.Radius());
                            reach(c.Center() - across * c.Radius());
                        } else if constexpr (std::is_same_v<E, Spline>) {
                            const Curve<double, Vertex> s = c.Segment();
                            const auto side = [&](const Vertex &p) { return Dot(p - axisPoint, across); };
                            if (std::ranges::all_of(s.poles, [&](const Vertex &p) { return side(p) >= 0.0; }) ||
                                std::ranges::all_of(s.poles, [&](const Vertex &p) { return side(p) <= 0.0; })) {
                                for (const Vertex &p : s.poles)
                                    reach(p);
                                return;
                            }
                            // the extremes across the axis per knot span: the roots of d' W^2 = A' W - A W', of degree at
                            // most 2 p - 2, through 2 p + 1 Chebyshev points
                            Curve<double, Vertex> w = s;
                            w.poles.clear();
                            for (const double x : s.weights)
                                w.poles.push_back({x, 0.0});
                            w.weights.clear();
                            const size_t d = 2 * s.degree;
                            for (size_t i = s.degree; i < s.poles.size(); ++i) {
                                const double a = s.knots[i], b = s.knots[i + 1];
                                if (!(b > a))
                                    continue;
                                const auto at = [&](double x) { return 0.5 * (a + b) + 0.5 * (b - a) * x; };
                                std::vector<double> values;
                                for (size_t j = 0; j <= d; ++j) {
                                    const double t = at(std::cos(std::numbers::pi * (double)j / (double)d));
                                    const double weight = s.weights.empty() ? 1.0 : w.At(t).x;
                                    values.push_back(Dot(s.At(t, 1), across) * weight * weight);
                                }
                                for (const double x : ssi::ChebyshevRoots(ssi::ChebyshevOf(values))) {
                                    const Vertex p = s.At(at(x));
                                    reach(p);
                                    inner.push_back(side(p));
                                }
                            }
                        }
                    }, e);
            const double tol = Tol(hi - lo);
            if (lo < -tol && hi > tol && skew)
                throw std::invalid_argument(call + "(axis): the profile lies on both sides of the line where it would turn along its own plane, so the solid "
                                            "would cut through itself; give an axis beside the profile");
            if (lo < -tol && hi > tol)
                throw std::invalid_argument(call + "(axis): the profile lies on both sides of the axis, so the solid would cut through itself; give an axis "
                                            "along the profile's edge or beside it");
            if (!skew && std::ranges::any_of(inner, [&](double x) { return std::abs(x) <= tol; }))
                throw std::invalid_argument(call + ": a spline touching the axis inside the profile is not built yet");
            out = hi > tol ? across : across * -1.0;
            turned = plane;
            if (skew) {
                axis = {skew->origin, Normalized(skew->direction)};
                given = skew->direction;
                isMirrored = hi > tol;
                frame = AxisSystem(axis.origin, axis.direction, m);
                turned.Rotate(axis, degrees);
                return;
            }
            const Vector3 origin = plane.ToXYZ(axisPoint);
            const Vector3 direction = plane.XDirection() * along.x + plane.YDirection() * along.y;
            frame = AxisSystem(origin, direction, plane.XDirection() * out.x + plane.YDirection() * out.y);
            isMirrored = Cross(out, along) < 0.0;
            turned.Rotate(Axis{origin, direction}, degrees);
        }

        // in a full turn a plane's face needs no seam: its edges at the turn's start and end are not made
        Links Revolution::LinksOf(const Edge &e, size_t k, size_t next, bool isSeam) {
            Links l{0, 0, circles[k], circles[next]};
            if (isFull && !isSeam)
                return l;
            l.atZero = shape.Add(Edge3d{On(plane, e), first[k], first[next]});
            shape.SetEdgeProps(l.atZero, zeroProps);
            l.atTurn = isFull ? l.atZero : shape.Add(Edge3d{On(turned, e), last[k], last[next]});
            if (!isFull) {
                shape.SetEdgeProps(l.atTurn, turnProps);
                zeroCap.push_back(Linked(e, l.atZero));
                turnCap.push_back(Linked(e, l.atTurn));
            }
            return l;
        }

        // an open wire has a point more than edges, its last the last edge's end; a circle takes its point's properties,
        // a face its edge's
        void Revolution::Add(const Wire &loop) {
            const std::vector<Edge> &edges = loop.Edges();
            const size_t n = edges.size(), points = loop.IsClosed() ? n : n + 1;
            first.assign(points, 0);
            last.assign(points, 0);
            circles.assign(points, std::nullopt);
            for (size_t k = 0; k < points; ++k) {
                const Vertex p = k < n ? StartOf(edges[k]) : EndOf(edges[n - 1]);
                const Place q = PlaceOf(p);
                const double r = q.r;
                auto met = std::ranges::find(corners, p, &Corner::at);
                if (met == corners.end()) {
                    const uint32_t v = shape.AddVertex(plane.ToXYZ(p));
                    corners.push_back({p, v, isFull || r == 0.0 ? v : shape.AddVertex(turned.ToXYZ(p))});
                    met = corners.end() - 1;
                }
                first[k] = met->first;
                last[k] = met->last;
                if (r <= 0.0)
                    continue;
                circles[k] = shape.Add(Edge3d{On(LevelOf(q), Round(r)), first[k], last[k]});
                if (!carriesProps)
                    continue;
                std::vector<size_t> ends;
                if (k < n)
                    ends.push_back(2 * k);
                if (k > 0 || points == n)
                    ends.push_back(2 * ((k + n - 1) % n) + 1);
                shape.SetEdgeProps(*circles[k], Carried(loop.VertexProps(ends)));
            }
            for (size_t k = 0; k < n; ++k) {
                sideProps = carriesProps ? Carried(PropsOf(edges[k])) : nullptr;
                std::visit([&](const auto &c) { Sweep(c, edges[k], k, (k + 1) % points); }, edges[k]);
            }
        }

        void Revolution::Turn(const Vertex &p, const Properties &props) {
            const Place q = PlaceOf(p);
            if (q.r <= 0.0)
                throw std::invalid_argument(call + ": the vertex " + PointText(p) + " is on the axis, so it would turn into itself; give a vertex off the axis");
            const uint32_t v = shape.AddVertex(plane.ToXYZ(p));
            const uint32_t e = shape.Add(Edge3d{On(LevelOf(q), Round(q.r)), v, isFull ? v : shape.AddVertex(turned.ToXYZ(p))});
            shape.SetEdgeProps(e, Carried(props));
        }

        // the map normals: a plane's along the axis, a cylinder's and a cone's away from it, a sphere's and a torus's
        // away from the arc's centre. In a partial turn px3's (OCC's sweep's) loops meet the circle of the edge's start,
        // the edge at angle 0, the circle of its end, the edge at the turn: a loop running the other way starts at the
        // circle of its end
        void Revolution::Sweep(const Line &e, const Edge &edge, size_t k, size_t next) {
            const Place q0 = PlaceOf(e.Start()), q1 = PlaceOf(e.End());
            const double r0 = q0.r, r1 = q1.r, z0 = q0.z, z1 = q1.z;
            Vertex p0{r0, 0.0}, p1{r1, 0.0};
            std::optional<bool> isFlat, isTube;
            if (isSkew) {
                // a skew axis, by exact tests on the given data: a line across it a plane, along it
                // a cylinder, meeting it (from a point on it, or coplanar with it) a cone; in the frame through its farther
                // end; any other, or a test not exactly 0 in rounding, a B-spline face of the same surface
                const Vector3 t = plane.XDirection() * (e.End().x - e.Start().x) + plane.YDirection() * (e.End().y - e.Start().y);
                const Vector3 c = Cross(t, given);
                const bool isAcross = Dot(t, given) == 0.0, isAlong = c.x == 0.0 && c.y == 0.0 && c.z == 0.0;
                const bool isMeeting = r0 == 0.0 || r1 == 0.0 || Dot(plane.ToXYZ(e.Start()) - axis.origin, c) == 0.0;
                const double sine = std::sin(std::atan(Norm(q1.radial - q0.radial) / std::abs(z1 - z0)));
                if (!(isAcross || isAlong || (isMeeting && !(isFull && 1.0 - sine <= Tol(1.0))))) {
                    Curve<double, Vertex> curve;
                    curve.degree = 1;
                    curve.knots = {0.0, 0.0, 1.0, 1.0};
                    curve.poles = {e.Start(), e.End()};
                    Sweep(curve, edge, k, next);
                    return;
                }
                const bool isStart = r0 >= r1;
                frame = AxisSystem(axis.origin, axis.direction, isStart ? q0.radial : q1.radial);
                if (isAcross && !isMeeting)
                    (isStart ? p1 : p0) = Level(isStart ? z0 : z1).ToHV(plane.ToXYZ(isStart ? e.End() : e.Start()));
                isFlat = isAcross;
                isTube = isAlong;
            }
            if (r0 == 0.0 && r1 == 0.0) {
                if (!isFull) {
                    const uint32_t onAxis = shape.Add(Edge3d{On(plane, edge), first[k], first[next]});
                    zeroCap.push_back(Linked(edge, onAxis));
                    turnCap.push_back(Linked(edge, onAxis));
                }
                return;
            }
            // a line across the axis or along it, as far as the rounding of the profile's and the axis's own data tells, or
            // as far as its cone's sector picture can: in a full turn the sector's 2 pi sin(halfAngle) must stay short of a
            // whole turn; its slant lengths (r0 + r1) / sin(halfAngle) round by more than a cylinder misses
            const double dr = std::abs(r1 - r0), dz = std::abs(z1 - z0), halfAngle = std::atan(dr / dz), sine = std::sin(halfAngle);
            const bool isDisc = isFlat.value_or(dz <= Tol(std::abs(z0) + std::abs(z1)) || (isFull && 1.0 - sine <= Tol(1.0)));
            const bool isRound = isTube.value_or(dr <= Tol((r0 + r1) / sine));
            // the plane or the cylinder would lie farther from the line than a shape may lie off itself
            if (isDisc ? dz > ssi::fitTolerance : isRound && dr > ssi::fitTolerance)
                throw std::invalid_argument(call + ": the line from " + PointText(e.Start()) + " to " + PointText(e.End()) + " is so nearly " + (isDisc ? "square to" : "parallel to") +
                                            " the axis (" + NumberText(isDisc ? dz : dr) + " off over its length) that its cone cannot be held yet; draw it exactly " +
                                            (isDisc ? "square" : "parallel") + ", or farther off");
            if (isDisc) {
                const Links l = LinksOf(edge, k, next, false);
                std::vector<Edge> pictures;
                if (isFull) {
                    if (l.fromCircle)
                        pictures.push_back(Linked(Round(p0), *l.fromCircle));
                    if (l.toCircle)
                        pictures.push_back(Linked(Round(p1), *l.toCircle));
                } else if (r1 > r0) {
                    if (l.toCircle)
                        pictures.push_back(Linked(Round(p1), *l.toCircle));
                    pictures.push_back(Linked(Line(Turned(p1), Turned(p0)), l.atTurn));
                    if (l.fromCircle)
                        pictures.push_back(Linked(ReversedOf(Round(p0)), *l.fromCircle));
                    pictures.push_back(Linked(Line(p0, p1), l.atZero));
                    if (l.fromCircle)
                        std::rotate(pictures.begin(), pictures.begin() + 2, pictures.end());
                } else {
                    pictures.push_back(Linked(Round(p0), *l.fromCircle));
                    pictures.push_back(Linked(Line(Turned(p0), Turned(p1)), l.atTurn));
                    if (l.toCircle)
                        pictures.push_back(Linked(ReversedOf(Round(p1)), *l.toCircle));
                    pictures.push_back(Linked(Line(p1, p0), l.atZero));
                    if (l.toCircle)
                        std::rotate(pictures.begin(), pictures.begin() + 2, pictures.end());
                }
                AddFace(PlaneMap{Level(z0)}, Domain(pictures), (r1 > r0) != isMirrored);
                return;
            }
            Side side = TurnedSide(frame, r0, z0, r1, z1, turn, isFull, isMirrored, LinksOf(edge, k, next, true), isRound);
            AddFace(std::move(side.map), std::move(side.domain), side.isReversed);
        }

        // a sphere's v = radius * latitude, a torus's v = radius * the angle about the tube from the outer equator,
        // counterclockwise in (r, z)
        void Revolution::SweepRound(const Edge &e, const Vertex &center, double radius, bool isCcw, double sweep, size_t k, size_t next) {
            const Vertex from = StartOf(e), to = EndOf(e);
            if (isSkew) {
                Sweep(RationalArc(from, to, center, radius, isCcw, sweep), e, k, next);
                return;
            }
            const Links l = LinksOf(e, k, next, true);
            const double zc = Z(center);
            if (IsOnAxis(center)) {
                const double v0 = radius * std::atan2(Z(from) - zc, RadiusOf(from)), v1 = radius * std::atan2(Z(to) - zc, RadiusOf(to));
                AddFace(SphereMap{Level(zc), radius}, Band(radius * turn, v0, v1, l, !isFull && l.toCircle), !isCcw);
                return;
            }
            // major < 0: the centre across the axis, the arc on a spindle's inner part
            const TorusMap torus{Level(zc), R(center), radius};
            const double major = torus.majorRadius, sense = isCcw == (Cross(out, along) > 0.0) ? 1.0 : -1.0;
            const double angle = PositiveAngleOf({R(from) - major, Z(from) - zc});
            double v0 = radius * angle, v1 = radius * (angle + sense * sweep);
            // a spindle's arc within +-TubeEnd, an end on the axis one of the two by the way the arc runs
            if (torus.IsSpindle()) {
                v0 = IsOnAxis(from) ? -sense * torus.TubeEnd() : radius * std::atan2(Z(from) - zc, R(from) - major);
                v1 = IsOnAxis(to) ? sense * torus.TubeEnd() : v0 + sense * radius * sweep;
            }
            AddFace(torus, Band((major + radius) * turn, v0, v1, l, !isFull && l.toCircle), !isCcw);
        }

        // the curve (a spline's, any edge's about a skew axis) times the rational circle (The NURBS Book A7.1, arcs of at
        // most a quarter turn) in OCC's layout, U the turn, V the curve: the first row the profile's poles in its plane, the
        // last in the turned one (a full turn's the first again), a pole on the axis one point in every row. S_U x S_V =
        // R (z' x - r' n): away from the material where the profile's out and the axis turn counterclockwise; for any axis
        // S_U . n = (r - p) . (n x a) at angle 0
        void Revolution::Sweep(const Curve<double, Vertex> &c, const Edge &edge, size_t k, size_t next) {
            const Links l = LinksOf(edge, k, next, true);
            std::vector<Place> places;
            for (const Vertex &p : c.poles)
                places.push_back(PlaceOf(p));
            Curve<double, Vector3> start;
            start.degree = c.degree;
            start.knots = c.knots;
            start.weights = c.weights;
            std::vector<Vector3> end;
            for (const Vertex &p : c.poles) {
                start.poles.push_back(plane.ToXYZ(p));
                end.push_back(turned.ToXYZ(p));
            }
            BSplineMap map = NetOf(start, end, places);
            Face domain = Band(map.uScale * turn, map.vScale * c.First(), map.vScale * c.Last(), l, !isFull && l.toCircle);
            AddFace(std::move(map), std::move(domain), isMirrored);
        }

        // start: the curve at the turn's start, end its poles at the turn's end, places each pole's place about the axis; a
        // curve closed off the axis closes the surface along V, its first row the seam both sides share
        BSplineMap Revolution::NetOf(const Curve<double, Vector3> &c, const std::vector<Vector3> &end, const std::vector<Place> &places) const {
            const size_t arcs = isFull ? 4 : (size_t)std::ceil(2.0 * turn / std::numbers::pi), rows = 2 * arcs + 1;
            const double half = 0.5 * turn / (double)arcs, middle = std::cos(half);
            std::vector<double> uKnots{0.0, 0.0, 0.0};
            for (size_t a = 1; a < arcs; ++a)
                uKnots.insert(uKnots.end(), 2, (double)a * 2.0 * half);
            uKnots.insert(uKnots.end(), 3, turn);
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < rows; ++i) {
                const bool isMiddle = i % 2 == 1;
                const Vertex around = Vertex{std::cos((double)i * half), std::sin((double)i * half)} * (isMiddle ? 1.0 / middle : 1.0);
                for (size_t j = 0; j < c.poles.size(); ++j) {
                    if (i == 0 || places[j].r == 0.0 || (i + 1 == rows && isFull))
                        poles.push_back(c.poles[j]);
                    else if (i + 1 == rows)
                        poles.push_back(end[j]);
                    else
                        poles.push_back(LevelOf(places[j]).ToXYZ(around * places[j].r));
                    weights.push_back((isMiddle ? middle : 1.0) * (c.weights.empty() ? 1.0 : c.weights[j]));
                }
            }
            const bool isClosed = c.poles.front() == c.poles.back() && (c.weights.empty() || c.weights.front() == c.weights.back()) && places.front().r > 0.0;
            return BSplineMap(2, c.degree, std::move(uKnots), c.knots, std::move(poles), std::move(weights), isFull, isClosed);
        }

        void Revolution::AddInSpace(const Curve<double, Vector3> &c, const Properties &props, bool isSquare) {
            const double cosine = std::cos(turn), sine = std::sin(turn);
            std::vector<Vector3> end;
            std::vector<Place> places;
            for (const Vector3 &p : c.poles) {
                places.push_back(PlaceAt(p));
                end.push_back(isFull || places.back().r == 0.0 ? p : axis.origin + Rotated(p - axis.origin, axis.direction, cosine, sine));
            }
            const bool isClosed = c.poles.front() == c.poles.back();
            const auto post = [&](size_t j) {
                const uint32_t v = shape.AddVertex(c.poles[j]);
                first.push_back(v);
                last.push_back(isFull || places[j].r == 0.0 ? v : shape.AddVertex(end[j]));
                circles.push_back(places[j].r > 0.0 ? std::optional<uint32_t>(shape.Add(Edge3d{On(LevelOf(places[j]), Round(places[j].r)), first.back(), last.back()})) : std::nullopt);
            };
            post(0);
            if (!isClosed)
                post(c.poles.size() - 1);
            const size_t next = isClosed ? 0 : 1;
            sideProps = Carried(props);
            Links l{0, 0, circles[0], circles[next]};
            if (!isFull || !isSquare) {
                Curve<double, Vector3> later = c;
                later.poles = end;
                l.atZero = shape.Add(Edge3d{FreeSpline3d{c}, first[0], first[next]});
                l.atTurn = isFull ? l.atZero : shape.Add(Edge3d{FreeSpline3d{std::move(later)}, last[0], last[next]});
            }
            if (isSquare) {
                Ring(c, places.front(), places.back(), l);
                return;
            }
            BSplineMap map = NetOf(c, end, places);
            Face domain = Band(map.uScale * turn, map.vScale * c.First(), map.vScale * c.Last(), l, !isFull && l.toCircle);
            AddFace(std::move(map), std::move(domain), false);
        }

        // the curve's distance from the axis must grow or shrink all along it, else the ring is covered twice: with the
        // numerator N and the weight W about the axis's point the slope of |N|^2 / W^2 is 2 ((N . N') W - |N|^2 W') / W^3, a
        // polynomial of degree 3 p - 1 per span
        void Revolution::Ring(const Curve<double, Vector3> &c, const Place &q0, const Place &q1, const Links &l) {
            const AxisSystem flat = LevelOf(q0.r > 0.0 ? q0 : q1);
            Curve<double, Vertex> picture;
            picture.degree = c.degree;
            picture.knots = c.knots;
            picture.weights = c.weights;
            for (const Vector3 &p : c.poles)
                picture.poles.push_back(flat.ToHV(p));
            const size_t d = 3 * c.degree;
            double sign = 0.0;
            for (size_t i = c.degree; i < c.poles.size(); ++i) {
                const double a = c.knots[i], b = c.knots[i + 1];
                if (!(b > a))
                    continue;
                // the slope of |p|^2, its sign that of the polynomial
                std::vector<double> values;
                double largest = 0.0;
                for (size_t j = 0; j <= d; ++j) {
                    const double t = 0.5 * (a + b) + 0.5 * (b - a) * std::cos(std::numbers::pi * (double)j / (double)d);
                    const Vertex p = picture.At(t), slope = picture.At(t, 1);
                    values.push_back(Dot(p, slope));
                    largest = std::max(largest, Norm(p) * Norm(slope));
                }
                for (const double x : values) {
                    if (std::abs(x) <= Tol(largest))
                        continue;
                    if (sign * x < 0.0 || q0.r == q1.r)
                        sign = std::numeric_limits<double>::quiet_NaN();
                    else if (sign == 0.0)
                        sign = x;
                }
            }
            if (!(sign > 0.0 || sign < 0.0))
                throw std::invalid_argument(call + "(profile): a curve in a plane square to the axis whose distance from the axis does not grow all along it would cover "
                                            "its flat ring twice; split it at its nearest or farthest point from the axis");
            const auto turnedBy = [&](const Vertex &p) { return Turned(p); };
            std::vector<Edge> pictures;
            const Vertex p0 = picture.poles.front(), p1 = picture.poles.back();
            const bool isOut = sign > 0.0;
            if (isFull) {
                if (l.fromCircle)
                    pictures.push_back(Linked(Round(p0), *l.fromCircle));
                if (l.toCircle)
                    pictures.push_back(Linked(Round(p1), *l.toCircle));
            } else {
                Curve<double, Vertex> later = picture;
                for (Vertex &p : later.poles)
                    p = turnedBy(p);
                const auto along = [&](const Curve<double, Vertex> &q, uint32_t link, bool isBack) {
                    const Edge e = Spline::FromCurve(q).front();
                    pictures.push_back(Linked(isBack ? ReversedOf(e) : e, link));
                };
                const std::optional<uint32_t> &inner = isOut ? l.fromCircle : l.toCircle, &outer = isOut ? l.toCircle : l.fromCircle;
                pictures.push_back(Linked(Round(isOut ? p1 : p0), *outer));
                along(later, l.atTurn, isOut);
                if (inner)
                    pictures.push_back(Linked(ReversedOf(Round(isOut ? p0 : p1)), *inner));
                along(picture, l.atZero, !isOut);
            }
            AddFace(PlaneMap{flat}, Domain(pictures), false);
        }

        // the caps' outward normals: at the turn's start against the turn, at its end along it; the start cap first, the
        // end cap last
        Shape3d Revolution::Solid(const Properties &given) && {
            sideProps = CapProps(given);
            if (!isFull) {
                AddFace(PlaneMap{plane}, Domain(zeroCap), isMirrored);
                std::rotate(shell.faces.begin(), shell.faces.end() - 1, shell.faces.end());
                AddFace(PlaneMap{turned}, Domain(turnCap), !isMirrored);
            }
            // in a full turn no cap joins a hole's faces to the others: a tunnel, a shell of its own
            shape.AddShell(std::move(shell));
            shape.Assemble();
            shape.SetSolidProps(0, SolidProps(given));
            return InTraversalOrder(shape);
        }

        Shape3d Revolution::Surface() && {
            shape.AddShell(std::move(shell));
            return InTraversalOrder(shape);
        }

        // the bottom at start, the top at end along the plane's normal; an open wire has a post more than edges, its last
        // at the last edge's end
        class Extrusion {
            private:
                bool isDown = false;
                double length = 0.0;
                AxisSystem bottom, top;
                bool carriesProps = false;
                Shape3d shape;
                std::vector<Edge> lows, highs;
                std::vector<Side> sides;
                std::vector<Properties> sideProps;
                // a pinched corner: one vertex below and one above, a post per loop (one shared post would join four faces)
                struct Corner {
                    Vertex at;
                    uint32_t below;
                    uint32_t above;
                };
                std::vector<Corner> corners;
                std::string call;
                // a sweep's: the top moved by a shift off the normal (isSlanted), along a path from 0 to the shift where given
                std::optional<Curve<double, Vector3>> path;
                bool isSlanted = false;

                Properties CarriedIf(const Properties &p) const { return carriesProps ? Carried(p) : nullptr; }

            public:
                Extrusion(const AxisSystem &plane, double end, double start, bool carriesProps, const std::string &call)
                    : isDown(end < start), length(std::abs(end - start)), bottom(plane), top(plane.Origin() + plane.Normal() * end, plane.Normal(), plane.XDirection()),
                      carriesProps(carriesProps), call(call) {
                    if (!(end != start && std::isfinite(end) && std::isfinite(start)))
                        throw std::invalid_argument(call + ": the length must be positive");
                    bottom.Offset(start);
                }
                Extrusion(const AxisSystem &plane, const Vector3 &shift, std::optional<Curve<double, Vector3>> path, const std::string &call)
                    : isDown(Dot(shift, plane.Normal()) < 0.0), bottom(plane), top(plane), carriesProps(true), call(call), path(std::move(path)), isSlanted(true) {
                    top.Translate(shift);
                }
                uint32_t Post(const Vertex &at, const Properties &props);
                void Add(const Wire &loop);
                Shape3d Solid(const Properties &given) &&;
                Shape3d Surface() &&;
                Shape3d Curves() && { return InTraversalOrder(shape); }
        };

        uint32_t Extrusion::Post(const Vertex &at, const Properties &props) {
            const Vector3 foot = bottom.ToXYZ(at), head = top.ToXYZ(at);
            auto met = std::ranges::find(corners, at, &Corner::at);
            if (met == corners.end()) {
                corners.push_back({at, shape.AddVertex(foot), shape.AddVertex(head)});
                met = corners.end() - 1;
            }
            Curve3d rail = FreeLine(foot, head);
            if (path) {
                Curve<double, Vector3> c = *path;
                for (size_t j = 0; j < c.poles.size(); ++j)
                    c.poles[j] = j == 0 ? foot : j + 1 == c.poles.size() ? head : foot + c.poles[j];
                rail = FreeSpline3d{std::move(c)};
            }
            const uint32_t post = shape.Add(Edge3d{std::move(rail), met->below, met->above});
            shape.SetEdgeProps(post, CarriedIf(props));
            return post;
        }

        void Extrusion::Add(const Wire &loop) {
            const std::vector<Edge> &edges = loop.Edges();
            const size_t n = edges.size(), points = loop.IsClosed() ? n : n + 1;
            std::vector<uint32_t> post(points);
            for (size_t k = 0; k < points; ++k) {
                std::vector<size_t> ends;
                if (k < n)
                    ends.push_back(2 * k);
                if (k > 0 || points == n)
                    ends.push_back(2 * ((k + n - 1) % n) + 1);
                post[k] = Post(k < n ? StartOf(edges[k]) : EndOf(edges[n - 1]), loop.VertexProps(ends));
            }
            for (size_t k = 0; k < n; ++k) {
                const size_t next = (k + 1) % points;
                const Edge3d &from = shape.Edges()[post[k]], &to = shape.Edges()[post[next]];
                const uint32_t low = shape.Add(Edge3d{On(bottom, edges[k]), from.start, to.start}), high = shape.Add(Edge3d{On(top, edges[k]), from.end, to.end});
                lows.push_back(Linked(edges[k], low));
                highs.push_back(Linked(edges[k], high));
                sides.push_back(std::visit([&](const auto &c) {
                    using E = std::decay_t<decltype(c)>;
                    if constexpr (std::is_same_v<E, Line>)
                        if (isSlanted && !path)
                            return SlantedSideOf(c, bottom, top, isDown, low, high, post[k], post[next]);
                    if constexpr (!std::is_same_v<E, Spline>)
                        if (!isSlanted)
                            return SideOf(c, bottom, length, isDown, low, high, post[k], post[next]);
                    const Curve<double, Vertex> curve = PlaneCurveOf(edges[k]);
                    return SideOf(curve.Shifted(-curve.First()), StartOf(edges[k]) == EndOf(edges[k]), bottom, top, path, isDown, low, high, post[k], post[next]);
                }, edges[k]));
                if (path)
                    Skin::CheckUnfolded(std::get<BSplineMap>(sides.back().map), {0.0, 1.0}, {false, false}, call);
                sideProps.push_back(CarriedIf(PropsOf(edges[k])));
            }
        }

        Shape3d Extrusion::Solid(const Properties &given) && {
            const Properties cap = CapProps(given);
            Face low = Domain(lows), high = Domain(highs);
            low.SetProps(cap);
            high.SetProps(cap);
            Shell3d shell;
            shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{bottom}, std::move(low))), !isDown});
            for (size_t k = 0; k < sides.size(); ++k) {
                sides[k].domain.SetProps(sideProps[k]);
                shell.faces.push_back({shape.AddFace(Face3d(std::move(sides[k].map), std::move(sides[k].domain))), sides[k].isReversed});
            }
            shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{top}, std::move(high))), isDown});
            Solid3d solid{{{shape.AddShell(std::move(shell)), false}}};
            solid.props = SolidProps(given);
            shape.AddSolid(std::move(solid));
            return InTraversalOrder(shape);
        }

        Shape3d Extrusion::Surface() && {
            Shell3d shell;
            for (size_t k = 0; k < sides.size(); ++k) {
                sides[k].domain.SetProps(sideProps[k]);
                shell.faces.push_back({shape.AddFace(Face3d(std::move(sides[k].map), std::move(sides[k].domain))), sides[k].isReversed});
            }
            shape.AddShell(std::move(shell));
            return InTraversalOrder(shape);
        }

        // the curve with its parameter scaled to [0, 1]
        Curve<double, Vector3> Unit(Curve<double, Vector3> c) {
            const double first = c.First(), span = c.Last() - c.First();
            for (double &t : c.knots)
                t = (t - first) / span;
            return c;
        }

        // the edge's own curve in 3D, its parameter scaled to [0, 1]
        Curve<double, Vector3> NurbsOf(const Edge &e, const AxisSystem &plane) {
            const Curve<double, Vertex> c = PlaneCurveOf(e);
            Curve<double, Vector3> out;
            out.degree = c.degree;
            out.weights = c.weights;
            out.knots = c.knots;
            for (const Vertex &p : c.poles)
                out.poles.push_back(plane.ToXYZ(p));
            return Unit(std::move(out));
        }

        // a curve on [0, 1] run the other way
        Curve<double, Vector3> Backwards(Curve<double, Vector3> c) {
            std::reverse(c.poles.begin(), c.poles.end());
            std::reverse(c.weights.begin(), c.weights.end());
            std::reverse(c.knots.begin(), c.knots.end());
            for (double &t : c.knots)
                t = 1.0 - t;
            return c;
        }

        // the curves to one degree and one knot vector, exactly: degree elevation, then each inner knot inserted up to the
        // most times any curve has it, on the poles times the weights; knots within `ssi::PointRounding` of one another are one
        // knot (the same parameter on sections fitted apart, differing in the last bits)
        void Matched(std::vector<Curve<double, Vector3>> &cs) {
            size_t degree = 0;
            bool isRational = false;
            for (const Curve<double, Vector3> &c : cs) {
                degree = std::max(degree, c.degree);
                isRational = isRational || !c.weights.empty();
            }
            std::vector<double> inner;
            for (Curve<double, Vector3> &c : cs) {
                if (c.degree < degree)
                    c = c.Elevated(degree - c.degree);
                if (isRational && c.weights.empty())
                    c.weights.assign(c.poles.size(), 1.0);
                for (size_t i = 0; i < c.weights.size(); ++i)
                    c.poles[i] = c.poles[i] * c.weights[i];
                inner.insert(inner.end(), c.knots.begin() + (std::ptrdiff_t)degree + 1, c.knots.end() - (std::ptrdiff_t)degree - 1);
            }
            std::sort(inner.begin(), inner.end());
            std::vector<double> same;
            for (const double u : inner)
                if (same.empty() || u - same.back() > ssi::PointRounding(1.0))
                    same.push_back(u);
            for (Curve<double, Vector3> &c : cs)
                for (size_t i = degree + 1; i + degree + 1 < c.knots.size(); ++i)
                    c.knots[i] = *(std::upper_bound(same.begin(), same.end(), c.knots[i]) - 1);
            inner = std::move(same);
            for (const double u : inner) {
                std::ptrdiff_t most = 0;
                for (const Curve<double, Vector3> &c : cs)
                    most = std::max(most, std::count(c.knots.begin(), c.knots.end(), u));
                for (Curve<double, Vector3> &c : cs)
                    while (std::count(c.knots.begin(), c.knots.end(), u) < most) {
                        if (isRational) {
                            std::vector<double> t = c.knots;
                            InsertKnot(t, c.weights, c.degree, u);
                        }
                        InsertKnot(c.knots, c.poles, c.degree, u);
                    }
            }
            for (Curve<double, Vector3> &c : cs)
                for (size_t i = 0; i < c.weights.size(); ++i)
                    c.poles[i] = c.poles[i] * (1.0 / c.weights[i]);
        }

        // an arc's or a circle's centre, radius, sense and sweep (a circle's a full turn)
        struct RoundEdge {
            Vertex center;
            double radius;
            bool isCcw;
            double sweep;
        };

        std::optional<RoundEdge> RoundOf(const Edge &e) {
            return std::visit([](const auto &x) -> std::optional<RoundEdge> {
                using E = std::decay_t<decltype(x)>;
                if constexpr (std::is_same_v<E, Arc>)
                    return RoundEdge{x.Center(), x.Radius(), x.CCW(), x.Sweep()};
                else if constexpr (std::is_same_v<E, Circle>)
                    return RoundEdge{x.Center(), x.Radius(), x.CCW(), 2.0 * std::numbers::pi};
                else
                    return std::nullopt;
            }, e);
        }

        // how px3.Sweep moves the profile along the spine, exactly: along one line by the shift (an extrusion), along one arc
        // or circle with the keep-angle frame by the turn about its axis (a revolve), with the fixed frame along any other
        // spine along the path, the spine less its start
        struct SpineMove {
            Vector3 shift;
            std::optional<Axis> axis;
            double degrees = 0.0;
            std::optional<Curve<double, Vector3>> path;

            SpineMove(const Wire &spine, const AxisSystem &plane, bool isFixed, const std::string &call);
            // fixed along a 3D curve: the path
            SpineMove(const Curve<double, Vector3> &spine, const AxisSystem &plane, const std::string &call) { Along(spine, plane.Normal(), call); }
            void Along(Curve<double, Vector3> c, const Vector3 &n, const std::string &call);
            Extrusion Extruded(const AxisSystem &plane, const std::string &call) const;
            Revolution Revolved(const WireList &loops, const std::vector<Vertex> &points, const AxisSystem &plane, const std::string &call) const;
        };

        // the path's poles all rising (or all falling) along the profile's normal: its rise never turns (the variation
        // diminishing property of positive weights)
        SpineMove::SpineMove(const Wire &spine, const AxisSystem &plane, bool isFixed, const std::string &call) {
            const std::vector<Edge> edges = spine.Edges();
            const AxisSystem at = spine.Axes();
            const Vector3 n = plane.Normal(), zero{};
            const std::optional<RoundEdge> round = edges.size() == 1 ? RoundOf(edges[0]) : std::nullopt;
            if (round && !isFixed) {
                axis = Axis{at.ToXYZ(round->center), at.Normal() * (round->isCcw ? 1.0 : -1.0)};
                if (Cross(n, axis->direction) == zero)
                    throw std::invalid_argument(call + "(spine): the spine turns about the profile's normal, so the profile would turn within its own plane; give "
                                                "a spine that leaves the profile's plane");
                degrees = std::holds_alternative<Circle>(edges[0]) ? 360.0 : round->sweep * 180.0 / std::numbers::pi;
                return;
            }
            shift = at.ToXYZ(EndOf(edges.back())) - at.ToXYZ(StartOf(edges.front()));
            if (edges.size() == 1 && std::holds_alternative<Line>(edges[0])) {
                if (Dot(shift, n) == 0.0)
                    throw std::invalid_argument(call + "(spine): the spine runs along the profile's plane, so the sweep is flat; give a spine that leaves it");
                return;
            }
            Along(JoinedCurveOf(spine), n, call);
        }

        // the path: the spine less its start, its poles all rising along n (or all falling)
        void SpineMove::Along(Curve<double, Vector3> c, const Vector3 &n, const std::string &call) {
            const Vector3 start = c.poles.front();
            for (Vector3 &p : c.poles)
                p = p - start;
            shift = c.poles.back();
            const double rise = Dot(shift, n);
            for (size_t j = 0; j + 1 < c.poles.size(); ++j)
                if (!(Dot(c.poles[j + 1] - c.poles[j], n) * rise > 0.0))
                    throw std::invalid_argument(call + "(spine): with fixed=True the spine's poles must all rise along the profile's normal (or all fall), so the "
                                                "profile never runs back into itself; give a spine that leaves the profile's plane steadily");
            path = std::move(c);
        }

        // along the profile's normal exactly a pad's extrusion
        Extrusion SpineMove::Extruded(const AxisSystem &plane, const std::string &call) const {
            if (!path && Cross(shift, plane.Normal()) == Vector3{})
                return Extrusion(plane, Dot(shift, plane.Normal()), 0.0, true, call);
            return Extrusion(plane, shift, path, call);
        }

        // an axis in the profile's plane by exact tests a revolve's in-plane axis, else a skew one
        Revolution SpineMove::Revolved(const WireList &loops, const std::vector<Vertex> &points, const AxisSystem &plane, const std::string &call) const {
            const Vertex point = plane.ToHV(axis->origin), direction{Dot(axis->direction, plane.XDirection()), Dot(axis->direction, plane.YDirection())};
            if (Dot(axis->direction, plane.Normal()) == 0.0 && Dot(axis->origin - plane.Origin(), plane.Normal()) == 0.0)
                return Revolution(loops, points, plane, point, direction, degrees, true, call);
            return Revolution(loops, points, plane, point, direction, degrees, true, call, axis);
        }

        // a loft's sections as `Loft` couples them: chains of one segment count (a point section's empty), their vertices
        // and edges made once (a point section's one vertex at every coupled point) and the props at the coupled points
        struct LoftNet {
            const std::vector<LoftSection> &sections;
            std::vector<std::vector<Edge>> chains;
            std::vector<std::vector<uint32_t>> vertices, edges;
            std::vector<std::vector<Properties>> corners;
            size_t segments = 0, points = 0;
            bool isClosed = false;
            // a mitred sweep's sections: the lines between them parallel by construction, so each strip of lines a plane
            bool isMitred = false;

            size_t Count() const { return sections.size(); }
            AxisSystem PlaneOf(size_t i) const { return std::get<Wire>(sections[i]).Axes(); }
            bool IsSpatial(size_t i) const { return std::holds_alternative<Chain3>(sections[i]); }
            const Chain3 &Spatial(size_t i) const { return std::get<Chain3>(sections[i]); }
            std::optional<uint32_t> Low(size_t i, size_t j) const { return chains[i].empty() ? std::nullopt : std::optional<uint32_t>(edges[i][j]); }
            Properties PropsAcross(size_t j) const {
                Properties p;
                for (const std::vector<Edge> &c : chains)
                    if (!c.empty())
                        p = MergedProperties(p, PropsOf(c[j]));
                return Carried(p);
            }
            Properties CornersAcross(size_t j) const {
                Properties p;
                for (const std::vector<Properties> &c : corners)
                    p = MergedProperties(p, c[j]);
                return Carried(p);
            }
        };

        // per pole of an end row: the unit direction across into the loft (the face's tangent square to the section) and
        // the cross curve's curvature vector
        struct CrossRow {
            Vector3 d, k;
        };

        // faces between two curves, joined by straight lines at equal parameters: low the curve at v = 0, high at v = 1;
        // a line of no length (two curves meeting there) is a picture of no edge. Its normal S_u x S_v
        using Chain = std::vector<uint32_t>;

        class Ruling {
            private:
                const std::string &call;
                size_t degreeAcross;
                Shape3d shape;
                Shell3d shell;

                Curve<double, Vector3> CurveOf(const LoftNet &net, size_t i, size_t j) const;
                void MatchedAt(std::vector<Curve<double, Vector3>> &cs, const LoftNet &net, const std::vector<size_t> &at, size_t j) const;
                std::vector<std::vector<Curve<double, Vector3>>> Sections(const LoftNet &net) const;
                std::vector<std::optional<Curve<double, Vector3>>> Along(const LoftNet &net, const std::vector<Curve<double, Vector3>> &guides, std::vector<size_t> &named) const;
                std::vector<double> Crossings(const LoftNet &net, const Curve<double, Vector3> &guide, size_t j, size_t g) const;
                void Faces(const LoftNet &net, std::vector<BSplineMap> maps, size_t from, size_t to);
                std::vector<std::vector<CrossRow>> Crosses(const LoftEnd &end, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets,
                                                           size_t e, bool &isGeneral, std::vector<double> *turns = nullptr) const;
                std::array<Skin::End, 2> Connected(const std::array<LoftEnd, 2> &ends, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets,
                                                   const std::array<std::vector<std::vector<CrossRow>>, 2> &rows, const std::array<bool, 2> &isGeneral, size_t j) const;

            public:
                // base: a shape the faces are built into, whose edges a section may be (LoftEnd::edges)
                explicit Ruling(const std::string &call, size_t degreeAcross = 3, Shape3d base = {}) : call(call), degreeAcross(degreeAcross), shape(std::move(base)) {}
                uint32_t AddVertex(const Vector3 &p) { return shape.AddVertex(p); }
                const Vector3 &PointOf(uint32_t v) const { return shape.Vertices()[v].point; }
                const std::vector<Edge3d> &Edges() const { return shape.Edges(); }
                uint32_t AddEdge(Curve3d c, uint32_t from, uint32_t to, const Properties &props) {
                    const uint32_t e = shape.Add(Edge3d{std::move(c), from, to});
                    shape.SetEdgeProps(e, props);
                    return e;
                }
                std::optional<uint32_t> Rule(uint32_t from, uint32_t to, const Properties &props) {
                    if (from == to)
                        return std::nullopt;
                    return AddEdge(FreeLine(PointOf(from), PointOf(to)), from, to, props);
                }
                void Strip(Curve<double, Vector3> a, Curve<double, Vector3> b, uint32_t low, const std::optional<uint32_t> &high,
                           const std::optional<uint32_t> &atZero, const std::optional<uint32_t> &atReach, const Properties &props, bool isReversed);
                void Net(BSplineMap map, const std::optional<uint32_t> &low, const std::optional<uint32_t> &high, const std::optional<uint32_t> &atZero,
                         const std::optional<uint32_t> &atReach, const Properties &props, bool isReversed);
                void NetOf(BSplineMap map, const Chain &low, const Chain &high, const Chain &atZero, const Chain &atReach, const Properties &props, bool isReversed);
                bool Turned(const Edge &a, const AxisSystem &planeA, const std::optional<Edge> &b, const AxisSystem &planeB, const Vector3 &tip, uint32_t low,
                            const std::optional<uint32_t> &high, const std::optional<uint32_t> &atZero, const std::optional<uint32_t> &atReach,
                            const Properties &props, bool isReversed);
                void Flat(uint32_t low, const std::optional<uint32_t> &high, const std::optional<uint32_t> &atZero, const std::optional<uint32_t> &atReach,
                          const Properties &props, bool isReversed);
                void Ruled(const LoftNet &net);
                void Gordon(const LoftNet &net, const std::vector<Curve<double, Vector3>> &guides);
                void Smooth(const LoftNet &net, const std::array<LoftEnd, 2> &ends);
                void Network(const LoftNet &net, const std::vector<Curve<double, Vector3>> &guides, const std::array<LoftEnd, 2> &ends);
                // a network's guides: per coupled point the guide in the net's V, none where none runs
                using Guides = std::vector<std::optional<Curve<double, Vector3>>>;
                Curve<double, Vector3> LevelAtEnds(const Curve<double, Vector3> &guide, const std::vector<double> &v, const std::array<size_t, 2> &orders, size_t g) const;
                std::array<Skin::End, 2> GuidedEnds(const std::array<LoftEnd, 2> &ends, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets,
                                                    const std::array<std::vector<std::vector<CrossRow>>, 2> &rows, const Guides &guides, double length, size_t j) const;
                void CheckGuide(const LoftEnd &end, const Curve<double, Vector3> &section, bool isLast, const Curve<double, Vector3> &guide, bool isAtEnd, size_t g) const;
                std::vector<BSplineMap> SkinnedToFaces(const LoftNet &net, std::vector<std::vector<Curve<double, Vector3>>> &nets, const std::vector<double> &v, const Guides &guides,
                                                       const std::vector<size_t> &named, const std::array<LoftEnd, 2> &ends) const;
                void Swept(const LoftNet &net, const SpineFrame &frame);
                void Mitred(const LoftNet &net, std::span<const SpineFrame> frames);
                void Cap(const AxisSystem &plane, const std::vector<Edge> &edges, const std::vector<uint32_t> &ids, bool isReversed, const Properties &given) {
                    std::vector<Edge> pictures;
                    for (size_t j = 0; j < edges.size(); ++j)
                        pictures.push_back(Linked(edges[j], ids[j]));
                    Face domain = Domain(pictures);
                    domain.SetProps(CapProps(given));
                    shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{plane}, std::move(domain))), isReversed});
                }
                Shape3d Surface() && {
                    shape.AddShell(std::move(shell));
                    return InTraversalOrder(shape);
                }
                Shape3d Solid(const Properties &given) &&;
        };

        // U along the curves, V from a's row to b's, degree 1 across: in homogeneous coordinates each line of the map
        // joins a(u) to b(u)
        void Ruling::Strip(Curve<double, Vector3> a, Curve<double, Vector3> b, uint32_t low, const std::optional<uint32_t> &high,
                           const std::optional<uint32_t> &atZero, const std::optional<uint32_t> &atReach, const Properties &props, bool isReversed) {
            std::vector<Curve<double, Vector3>> pair{std::move(a), std::move(b)};
            Matched(pair);
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < pair[0].poles.size(); ++i) {
                poles.push_back(pair[0].poles[i]);
                poles.push_back(pair[1].poles[i]);
                if (!pair[0].weights.empty()) {
                    weights.push_back(pair[0].weights[i]);
                    weights.push_back(pair[1].weights[i]);
                }
            }
            const Edge3d &bottom = shape.Edges()[low];
            const bool isClosed = bottom.start == bottom.end && (!high || shape.Edges()[*high].start == shape.Edges()[*high].end);
            Net(BSplineMap(pair[0].degree, 1, pair[0].knots, {0.0, 0.0, 1.0, 1.0}, std::move(poles), std::move(weights), isClosed, false), low, high, atZero, atReach,
                props, isReversed);
        }

        // its picture the rectangle of its (u, v), counterclockwise from the line at u = 0; a side of no edge a pole's
        void Ruling::Net(BSplineMap map, const std::optional<uint32_t> &low, const std::optional<uint32_t> &high, const std::optional<uint32_t> &atZero,
                         const std::optional<uint32_t> &atReach, const Properties &props, bool isReversed) {
            const auto chain = [](const std::optional<uint32_t> &e) { return e ? Chain{*e} : Chain{}; };
            NetOf(std::move(map), chain(low), chain(high), chain(atZero), chain(atReach), props, isReversed);
        }

        // `Net` with each side a chain of edges, end to end in the order of the rectangle's counterclockwise run, the j-th of m an
        // equal part of the side (the chain's curve as `JoinedCurveOf` makes it); an empty chain a side of no edge
        void Ruling::NetOf(BSplineMap map, const Chain &low, const Chain &high, const Chain &atZero, const Chain &atReach, const Properties &props, bool isReversed) {
            const double reach = map.uScale * map.uKnots.back(), height = map.vScale * map.vKnots.back();
            std::vector<Edge> pictures;
            const auto add = [&](const Chain &edges, double x0, double y0, double x1, double y1) {
                const size_t m = std::max<size_t>(edges.size(), 1);
                double x = x0, y = y0;
                for (size_t j = 0; j < m; ++j) {
                    const double nx = j + 1 == m ? x1 : x0 + (x1 - x0) * (double)(j + 1) / (double)m, ny = j + 1 == m ? y1 : y0 + (y1 - y0) * (double)(j + 1) / (double)m;
                    pictures.push_back(edges.empty() ? Edge(Line({x, y}, {nx, ny})) : Linked(Line({x, y}, {nx, ny}), edges[j]));
                    x = nx;
                    y = ny;
                }
            };
            add(atZero, 0.0, height, 0.0, 0.0);
            add(low, 0.0, 0.0, reach, 0.0);
            add(atReach, reach, 0.0, reach, height);
            add(high, reach, height, 0.0, height);
            Face domain = Domain(pictures);
            domain.SetProps(props);
            shell.faces.push_back({shape.AddFace(Face3d(std::move(map), std::move(domain))), isReversed});
        }

        // two arcs or circles about one axis over the same angle, their starts on one half-plane of it, or an arc or
        // circle and a point on its axis: the line between their
        // starts turned about the axis, a cylinder or a cone as a revolve makes it, turned to the strip's normal S_u x S_v
        // (u along a, v towards b); false where the tests do not hold
        bool Ruling::Turned(const Edge &a, const AxisSystem &planeA, const std::optional<Edge> &b, const AxisSystem &planeB, const Vector3 &tip, uint32_t low,
                            const std::optional<uint32_t> &high, const std::optional<uint32_t> &atZero, const std::optional<uint32_t> &atReach,
                            const Properties &props, bool isReversed) {
            const std::optional<RoundEdge> ra = RoundOf(a);
            if (!ra || !atZero || !atReach)
                return false;
            const Vector3 na = planeA.Normal() * (ra->isCcw ? 1.0 : -1.0), ca = planeA.ToXYZ(ra->center), sa = planeA.ToXYZ(StartOf(a)) - ca, zero{};
            Vector3 cb = tip, far = tip;
            double rb = 0.0;
            if (b) {
                const std::optional<RoundEdge> round = RoundOf(*b);
                if (!round || round->sweep != ra->sweep)
                    return false;
                const Vector3 nb = planeB.Normal() * (round->isCcw ? 1.0 : -1.0);
                cb = planeB.ToXYZ(round->center);
                far = planeB.ToXYZ(StartOf(*b));
                const Vector3 sb = far - cb;
                if (!(Cross(na, nb) == zero && Dot(na, nb) > 0.0 && Cross(cb - ca, na) == zero && Cross(sa, sb) == zero && Dot(sa, sb) > 0.0))
                    return false;
                rb = round->radius;
            } else if (!(Cross(tip - ca, na) == zero))
                return false;
            const Vector3 axis = Normalized(na), out = Normalized(sa);
            const double h = Dot(cb - ca, axis), facing = Dot(Cross(Cross(na, sa), far - planeA.ToXYZ(StartOf(a))), out);
            if (h == 0.0 || facing == 0.0)
                return false;
            const bool isFull = std::holds_alternative<Circle>(a);
            Side side = TurnedSide(AxisSystem(ca, axis, out), ra->radius, 0.0, rb, h, ra->sweep, isFull, false, Links{*atZero, *atReach, low, high}, rb == ra->radius);
            side.domain.SetProps(props);
            shell.faces.push_back({shape.AddFace(Face3d(std::move(side.map), std::move(side.domain))), (facing < 0.0) != isReversed});
            return true;
        }

        // two lines in one plane: that plane, its normal S_u x S_v of the ruling, the quadrilateral's sides the edges;
        // rulings crossing each other or the lines refused (the face would fold)
        void Ruling::Flat(uint32_t low, const std::optional<uint32_t> &high, const std::optional<uint32_t> &atZero, const std::optional<uint32_t> &atReach,
                          const Properties &props, bool isReversed) {
            const Edge3d &bottom = shape.Edges()[low];
            const auto across = [&](const std::optional<uint32_t> &rule, uint32_t at) {
                if (!rule)
                    return at;
                const Edge3d &d = shape.Edges()[*rule];
                return d.start == at ? d.end : d.start;
            };
            const uint32_t top0 = across(atZero, bottom.start), top1 = across(atReach, bottom.end);
            const Vector3 a0 = PointOf(bottom.start), a1 = PointOf(bottom.end), b0 = PointOf(top0), b1 = PointOf(top1);
            const Vector3 n0 = Cross(a1 - a0, b0 - a0);
            const AxisSystem frame(a0, Norm(n0) > 0.0 ? n0 : Cross(a1 - a0, b1 - a0), a1 - a0);
            const Vertex p0 = frame.ToHV(a0), p1 = frame.ToHV(a1), q0 = frame.ToHV(b0), q1 = frame.ToHV(b1);
            const auto turn = [](const Vertex &o, const Vertex &x, const Vertex &y) { return Cross(x - o, y - o); };
            const auto isCrossing = [&](const Vertex &s0, const Vertex &s1, const Vertex &t0, const Vertex &t1) {
                return turn(s0, s1, t0) * turn(s0, s1, t1) < 0.0 && turn(t0, t1, s0) * turn(t0, t1, s1) < 0.0;
            };
            if (isCrossing(p0, q0, p1, q1) || isCrossing(p0, p1, q0, q1))
                throw std::invalid_argument(call + ": the lines between the two curves cross each other, so the surface would fold through itself");
            std::vector<Edge> pictures{Linked(Line(p0, p1), low)};
            if (atReach)
                pictures.push_back(Linked(Line(p1, q1), *atReach));
            if (high)
                pictures.push_back(Linked(Line(q1, q0), *high));
            if (atZero)
                pictures.push_back(Linked(Line(q0, p0), *atZero));
            Face domain = Domain(pictures);
            domain.SetProps(props);
            shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{frame}, std::move(domain))), isReversed});
        }

        // the start cap used against its loop, the end cap along it: turned all the other way where that encloses a
        // negative volume
        Shape3d Ruling::Solid(const Properties &given) && {
            if (!shell.IsFacingOut(shape))
                for (OrientedFace &o : shell.faces)
                    o.isReversed = !o.isReversed;
            Solid3d solid{{{shape.AddShell(std::move(shell)), false}}};
            solid.props = SolidProps(given);
            shape.AddSolid(std::move(solid));
            return InTraversalOrder(shape);
        }

        // px3 on OCC's coupling by length: each vertex's fraction of the chain's length from its start
        std::vector<double> VertexFractions(const std::vector<Edge> &edges) {
            double total = 0.0;
            for (const Edge &e : edges)
                total += LengthOf(e);
            std::vector<double> out;
            double along = 0.0;
            for (const Edge &e : edges) {
                out.push_back(along / total);
                along += LengthOf(e);
            }
            return out;
        }

        // each edge cut where a fraction of the chain's length falls inside it by more than px3 on OCC's 1e-9 of the
        // length; a line at the fraction of its length, an arc or circle at that of its angle (exact), a spline at its exact
        // curve's parameter where the exact length reaches the fraction (`ExactParamAt`, both pieces ending on that point)
        std::vector<Edge> SplitAt(const std::vector<Edge> &edges, const std::vector<double> &fractions) {
            double total = 0.0;
            for (const Edge &e : edges)
                total += LengthOf(e);
            std::vector<Edge> out;
            double along = 0.0;
            for (const Edge &e : edges) {
                const double length = LengthOf(e);
                std::vector<double> cuts;
                for (const double f : fractions)
                    if (f * total > along + 1e-9 * total && f * total < along + length - 1e-9 * total)
                        cuts.push_back((f * total - along) / length);
                std::sort(cuts.begin(), cuts.end());
                if (cuts.empty()) {
                    out.push_back(e);
                    along += length;
                    continue;
                }
                cuts.push_back(1.0);
                std::visit([&](const auto &c) {
                    using E = std::decay_t<decltype(c)>;
                    if constexpr (std::is_same_v<E, Spline>) {
                        std::vector<double> at;
                        for (const double t : cuts)
                            if (t < 1.0)
                                at.push_back(c.ExactParamAt(t * c.ExactLength()));
                        for (const Spline &piece : c.ExactSplit(at)) {
                            Edge split = piece;
                            SetProps(split, PropsOf(e));
                            out.push_back(std::move(split));
                        }
                    } else {
                        Vertex from = c.Start();
                        for (const double t : cuts) {
                            const Vertex to = t == 1.0 ? c.End() : c.PointAtFraction(t);
                            Edge piece = [&]() -> Edge {
                                if constexpr (std::is_same_v<E, Line>)
                                    return Line(from, to);
                                else
                                    return Arc(from, to, c.Center(), c.CCW());
                            }();
                            SetProps(piece, PropsOf(e));
                            out.push_back(std::move(piece));
                            from = to;
                        }
                    }
                }, e);
                along += length;
            }
            return out;
        }

        // two arcs or circles about one axis, over the same angle, starting on one half-plane of it: the line between their
        // starts turned about that axis, a cone, cylinder or plane as Revolution builds them
        std::optional<Shape3d> RevolvedRuling(const Edge &a, const AxisSystem &planeA, const Edge &b, const AxisSystem &planeB, const std::string &call) {
            const std::optional<RoundEdge> ra = RoundOf(a), rb = RoundOf(b);
            if (!ra || !rb || ra->sweep != rb->sweep)
                return std::nullopt;
            const Vector3 na = planeA.Normal() * (ra->isCcw ? 1.0 : -1.0), nb = planeB.Normal() * (rb->isCcw ? 1.0 : -1.0);
            const Vector3 ca = planeA.ToXYZ(ra->center), cb = planeB.ToXYZ(rb->center);
            const Vector3 sa = planeA.ToXYZ(StartOf(a)) - ca, sb = planeB.ToXYZ(StartOf(b)) - cb;
            const Vector3 zero{};
            if (!(Cross(na, nb) == zero && Dot(na, nb) > 0.0 && Cross(cb - ca, na) == zero && Cross(sa, sb) == zero && Dot(sa, sb) > 0.0))
                return std::nullopt;
            const Vector3 axis = Normalized(na), out = Normalized(sa);
            const AxisSystem profile(ca, Cross(out, axis), out);
            Edge line = Line({ra->radius, 0.0}, {rb->radius, Dot(cb - ca, axis)});
            SetProps(line, MergedProperties(PropsOf(a), PropsOf(b)));
            Wire w;
            w.Add(line);
            w.SetEndpointProps(0, PropsOf(a));
            w.SetEndpointProps(1, PropsOf(b));
            const bool isFull = std::holds_alternative<Circle>(a);
            WireList loops;
            loops.push_back(w);
            Revolution r(loops, {}, profile, {0.0, 0.0}, {0.0, 1.0}, isFull ? 360.0 : ra->sweep * 180.0 / std::numbers::pi, true, call);
            r.Rule(Carried(MergedProperties(PropsAtEnd(EndsOf(a), false), PropsAtEnd(EndsOf(b), false))),
                   Carried(MergedProperties(PropsAtEnd(EndsOf(a), true), PropsAtEnd(EndsOf(b), true))));
            r.Add(w);
            return std::move(r).Surface();
        }

        // segment j's curve on section i, its ends the vertices' points by knowing
        Curve<double, Vector3> Ruling::CurveOf(const LoftNet &net, size_t i, size_t j) const {
            Curve<double, Vector3> c = net.IsSpatial(i) ? Unit(net.Spatial(i).pieces[j]) : NurbsOf(net.chains[i][j], net.PlaneOf(i));
            c.poles.front() = PointOf(net.vertices[i][j]);
            c.poles.back() = PointOf(net.vertices[i][(j + 1) % net.points]);
            return c;
        }

        // segment j's curves on the sections at, matched, their ends again the vertices' points
        void Ruling::MatchedAt(std::vector<Curve<double, Vector3>> &cs, const LoftNet &net, const std::vector<size_t> &at, size_t j) const {
            Matched(cs);
            for (size_t k = 0; k < cs.size(); ++k) {
                cs[k].poles.front() = PointOf(net.vertices[at[k]][j]);
                cs[k].poles.back() = PointOf(net.vertices[at[k]][(j + 1) % net.points]);
            }
        }

        // strips between neighbouring sections' coupled edges, listed section pair by section pair: the plane of two lines
        // in one plane, the cylinder or cone of coaxial arcs, else the ruled B-spline; a point section's strips run from the
        // next section to it, used reversed where the point comes first
        void Ruling::Ruled(const LoftNet &net) {
            for (size_t i = 0; i + 1 < net.Count(); ++i) {
                std::vector<std::optional<uint32_t>> rules;
                for (size_t j = 0; j < net.points; ++j)
                    rules.push_back(Rule(net.vertices[i][j], net.vertices[i + 1][j], Carried(MergedProperties(net.corners[i][j], net.corners[i + 1][j]))));
                const bool isPointFirst = net.chains[i].empty();
                const size_t from = isPointFirst ? i + 1 : i, to = isPointFirst ? i : i + 1;
                for (size_t j = 0; j < net.segments; ++j) {
                    const Edge &a = net.chains[from][j];
                    const std::optional<uint32_t> high = net.Low(to, j);
                    const Properties props = Carried(MergedProperties(net.chains[i].empty() ? Properties() : PropsOf(net.chains[i][j]),
                                                                      net.chains[i + 1].empty() ? Properties() : PropsOf(net.chains[i + 1][j])));
                    const std::optional<uint32_t> atZero = rules[j], atReach = rules[(j + 1) % net.points];
                    const bool isPoint = net.chains[to].empty();
                    const bool isSpace = net.IsSpatial(from) || (!isPoint && net.IsSpatial(to));
                    const bool isLines = std::holds_alternative<Line>(a) && (isPoint || std::holds_alternative<Line>(net.chains[to][j]));
                    const Vector3 a0 = PointOf(net.vertices[from][j]), a1 = PointOf(net.vertices[from][(j + 1) % net.points]);
                    const Vector3 b0 = PointOf(net.vertices[to][j]), b1 = PointOf(net.vertices[to][(j + 1) % net.points]);
                    if (isLines && (net.isMitred || Dot(Cross(a1 - a0, b0 - a0), b1 - a0) == 0.0))
                        Flat(net.edges[from][j], high, atZero, atReach, props, isPointFirst);
                    else if (isSpace || !Turned(a, net.PlaneOf(from), isPoint ? std::nullopt : std::optional<Edge>(net.chains[to][j]), net.PlaneOf(isPoint ? from : to), b0,
                                                net.edges[from][j], high, atZero, atReach, props, isPointFirst)) {
                        const Curve<double, Vector3> curve = net.IsSpatial(from) ? CurveOf(net, from, j) : NurbsOf(a, net.PlaneOf(from));
                        Curve<double, Vector3> other = curve;
                        if (isPoint)
                            other.poles.assign(curve.poles.size(), std::get<Vector3>(net.sections[to]));
                        else
                            other = net.IsSpatial(to) ? CurveOf(net, to, j) : NurbsOf(net.chains[to][j], net.PlaneOf(to));
                        Strip(curve, other, net.edges[from][j], high, atZero, atReach, props, isPointFirst);
                    }
                }
            }
        }

        // per coupled point the guide from the first section's vertex to the last's (turned where it runs the other way), its
        // parameter scaled to [0, 1]; named: the guide's index
        std::vector<std::optional<Curve<double, Vector3>>> Ruling::Along(const LoftNet &net, const std::vector<Curve<double, Vector3>> &guides,
                                                                        std::vector<size_t> &named) const {
            const size_t points = net.points;
            std::vector<std::optional<Curve<double, Vector3>>> along(points);
            named.assign(points, 0);
            for (size_t g = 0; g < guides.size(); ++g) {
                Curve<double, Vector3> c = Unit(guides[g]);
                const auto runs = [&](size_t j) { return c.poles.front() == PointOf(net.vertices[0][j]) && c.poles.back() == PointOf(net.vertices[net.Count() - 1][j]); };
                std::optional<size_t> at;
                for (size_t turn = 0; turn < 2 && !at; ++turn) {
                    for (size_t j = 0; j < points && !at; ++j)
                        if (runs(j))
                            at = j;
                    if (at || turn == 1)
                        break;
                    c = Backwards(std::move(c));
                }
                if (!at)
                    throw std::invalid_argument(call + "(guides): guide " + std::to_string(g + 1) +
                                                " does not run from a vertex of the first section to the coupled vertex of the last; a guide crossing a section "
                                                "inside an edge is not built yet");
                if (along[*at])
                    throw std::invalid_argument(call + "(guides): guide " + std::to_string(g + 1) + " runs through the vertices of an earlier guide");
                along[*at] = std::move(c);
                named[*at] = g;
            }
            return along;
        }

        // the bilinear Coons patch in homogeneous coordinates, in the matched space of u (the curves at v = 0 and v = 1) and v
        // (the curves at u = 0 and u = 1): S = Su + Sv - T, Su the ruled surface between the u curves, Sv between the v
        // curves, T the corners' bilinear surface, each at the Greville abscissae; the four borders are the given curves'
        // poles. said: the message's name of the call, of the curves, and what to give instead
        BSplineMap Coons(const std::vector<Curve<double, Vector3>> &u, const std::vector<Curve<double, Vector3>> &v, bool isClosed, const std::array<std::string, 3> &said) {
            const auto weightOf = [](const Curve<double, Vector3> &c, size_t k) { return c.weights.empty() ? 1.0 : c.weights[k]; };
            const auto greville = [](const Curve<double, Vector3> &c) {
                std::vector<double> out;
                for (size_t i = 0; i < c.poles.size(); ++i) {
                    double s = 0.0;
                    for (size_t k = 1; k <= c.degree; ++k)
                        s += c.knots[i + k];
                    out.push_back(s / (double)c.degree);
                }
                return out;
            };
            const size_t nu = u[0].poles.size(), nv = v[0].poles.size();
            const std::array<double, 2> scale{weightOf(u[0], 0) / weightOf(v[0], 0), weightOf(u[0], nu - 1) / weightOf(v[1], 0)};
            if (!(weightOf(v[0], nv - 1) * scale[0] == weightOf(u[1], 0) && weightOf(v[1], nv - 1) * scale[1] == weightOf(u[1], nu - 1)))
                throw std::invalid_argument(said[0] + ": the weights of " + said[1] + " do not agree where they meet (rational curves); such a network is not built yet");
            const std::vector<double> xi = greville(u[0]), eta = greville(v[0]);
            const auto homogeneous = [&](const Curve<double, Vector3> &c, size_t k, double s) { return std::pair{c.poles[k] * (weightOf(c, k) * s), weightOf(c, k) * s}; };
            const std::array<std::pair<Vector3, double>, 4> x{homogeneous(u[0], 0, 1.0), homogeneous(u[0], nu - 1, 1.0), homogeneous(u[1], 0, 1.0),
                                                              homogeneous(u[1], nu - 1, 1.0)};
            const bool isRational = !u[0].weights.empty() || !v[0].weights.empty();
            std::vector<Vector3> poles(nu * nv);
            std::vector<double> weights(isRational ? nu * nv : 0);
            for (size_t i = 0; i < nu; ++i)
                for (size_t k = 0; k < nv; ++k) {
                    const double s = xi[i], t = eta[k];
                    const auto [c0, w0] = homogeneous(u[0], i, 1.0);
                    const auto [c1, w1] = homogeneous(u[1], i, 1.0);
                    const auto [g0, v0] = homogeneous(v[0], k, scale[0]);
                    const auto [g1, v1] = homogeneous(v[1], k, scale[1]);
                    const double b00 = (1.0 - s) * (1.0 - t), b10 = s * (1.0 - t), b01 = (1.0 - s) * t, b11 = s * t;
                    Vector3 p = c0 * (1.0 - t) + c1 * t + g0 * (1.0 - s) + g1 * s - (x[0].first * b00 + x[1].first * b10 + x[2].first * b01 + x[3].first * b11);
                    double w = w0 * (1.0 - t) + w1 * t + v0 * (1.0 - s) + v1 * s - (x[0].second * b00 + x[1].second * b10 + x[2].second * b01 + x[3].second * b11);
                    if (k == 0 || k + 1 == nv) {
                        p = (k == 0 ? c0 : c1);
                        w = (k == 0 ? w0 : w1);
                    } else if (i == 0 || i + 1 == nu) {
                        p = (i == 0 ? g0 : g1);
                        w = (i == 0 ? v0 : v1);
                    }
                    if (!(w > 0.0))
                        throw std::invalid_argument(said[0] + ": the surface through " + said[1] + " gets weights zero or negative; " + said[2]);
                    poles[i * nv + k] = p * (1.0 / w);
                    if (isRational)
                        weights[i * nv + k] = w;
                }
            return BSplineMap(u[0].degree, v[0].degree, u[0].knots, v[0].knots, std::move(poles), std::move(weights), isClosed, false);
        }

        // the Gordon sum of two sections and guides from their coupled vertices: per
        // segment S = Ss + Sg - T in homogeneous coordinates, Ss the ruled surface between the sections, Sg the guides at
        // the segment's ends (a straight line where none runs) blended linearly across, T the corners' bilinear surface,
        // each in the segments' and the guides' matched spaces by their Greville abscissae
        void Ruling::Gordon(const LoftNet &net, const std::vector<Curve<double, Vector3>> &guides) {
            const size_t points = net.points;
            std::vector<size_t> named;
            const std::vector<std::optional<Curve<double, Vector3>>> along = Along(net, guides, named);
            std::vector<std::optional<uint32_t>> columns;
            for (size_t j = 0; j < points; ++j)
                columns.push_back(along[j] ? std::optional<uint32_t>(AddEdge(FreeSpline3d{*along[j]}, net.vertices[0][j], net.vertices[1][j], net.CornersAcross(j)))
                                           : Rule(net.vertices[0][j], net.vertices[1][j], net.CornersAcross(j)));
            const std::array<bool, 2> isPoint{net.chains[0].empty(), net.chains[1].empty()};
            const std::vector<std::vector<Curve<double, Vector3>>> toPoint = isPoint[0] || isPoint[1] ? Sections(net) : std::vector<std::vector<Curve<double, Vector3>>>{};
            for (size_t j = 0; j < net.segments; ++j) {
                std::vector<Curve<double, Vector3>> u;
                if (toPoint.empty()) {
                    u = {CurveOf(net, 0, j), CurveOf(net, 1, j)};
                    MatchedAt(u, net, {0, 1}, j);
                } else
                    u = toPoint[j];
                std::vector<Curve<double, Vector3>> v;
                for (const size_t at : {j, (j + 1) % points}) {
                    if (along[at]) {
                        v.push_back(*along[at]);
                        continue;
                    }
                    Curve<double, Vector3> line;
                    line.degree = 1;
                    line.knots = {0.0, 0.0, 1.0, 1.0};
                    line.poles = {PointOf(net.vertices[0][at]), PointOf(net.vertices[1][at])};
                    v.push_back(std::move(line));
                }
                Matched(v);
                BSplineMap map = Coons(u, v, net.isClosed && net.segments == 1,
                                       {call + "(guides)", "the sections and the guides", "give guides whose weights change less"});
                Skin::CheckUnfolded(map, {0.0, 1.0}, isPoint, call);
                Net(std::move(map), net.Low(0, j), net.Low(1, j), columns[j], columns[(j + 1) % points], net.PropsAcross(j), false);
            }
        }

        // an end's face about the section's centre: the derivative across D = alpha a + beta (P - c) / r and the curvature's
        // d2 = gamma a + delta (P - c) / r, affine in the pole P, so exact in the section's space; sign: towards the next
        // section
        struct Across {
            Vector3 axis, center;
            double radius = 1.0, alpha = 0.0, beta = 0.0, gamma = 0.0, delta = 0.0, sign = 1.0;

            Vector3 Direction(const Vector3 &p, double scale) const {
                const Vector3 radial = (p - center) * (1.0 / radius);
                return (axis * alpha + radial * beta) * (sign * scale);
            }
            Vector3 Curvature(const Vector3 &p, double scale) const {
                const Vector3 radial = (p - center) * (1.0 / radius);
                return (axis * gamma + radial * delta) * (scale * scale);
            }
        };

        std::optional<Across> AcrossAbout(const LoftEnd &end, const Vector3 &center, double radius, const Vector3 &normal, const Vector3 &p0, const Vector3 &next,
                           const std::string &call);

        // a section of a circle or arcs about one centre on a plane, cylinder, cone, sphere or torus whose axis runs along
        // its normal through its centre; on the face within its stored tube, own faces within the last bits (a computed
        // section rounds), else refused naming the face; none where the section is no such circle or the
        // face none of these. p0: the section's first pole, next: the next section's
        std::optional<Across> AcrossOf(const LoftEnd &end, const std::vector<Edge> &chain, const AxisSystem &plane, const Vector3 &p0, const Vector3 &next, const std::string &call) {
            const std::string named = call + "(" + end.face + ")";
            std::optional<RoundEdge> round;
            bool isRound = true;
            for (const Edge &e : chain) {
                const std::optional<RoundEdge> q = RoundOf(e);
                isRound = isRound && q && (!round || q->center == round->center);
                if (!round)
                    round = q;
            }
            if (!isRound || !round)
                return std::nullopt;
            return AcrossAbout(end, plane.ToXYZ(round->center), round->radius, plane.Normal(), p0, next, call);
        }

        // the face's derivative across along a circle about center of radius whose plane has the normal (`AcrossOf`'s rest)
        std::optional<Across> AcrossAbout(const LoftEnd &end, const Vector3 &center, double radius, const Vector3 &normal, const Vector3 &p0, const Vector3 &next,
                           const std::string &call) {
            const std::string named = call + "(" + end.face + ")";
            Across x;
            x.center = center;
            x.radius = radius;
            const double r0 = x.radius, tube = end.tolerance;
            bool isOn = true;
            const bool isKnown = std::visit([&](const auto &m) {
                using T = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<T, PlaneMap> || std::is_same_v<T, CylinderMap> || std::is_same_v<T, ConeMap> || std::is_same_v<T, SphereMap> ||
                              std::is_same_v<T, TorusMap>) {
                    x.axis = m.frame.Normal();
                    const Vector3 o = m.frame.Origin();
                    const double h = Dot(x.center - o, x.axis);
                    const bool isAbout = r0 * Norm(Cross(x.axis, normal)) <= tube;
                    if constexpr (std::is_same_v<T, PlaneMap>) {
                        x.beta = 1.0;
                        isOn = std::abs(h) <= std::max(tube, ssi::PointRounding(Norm(x.center - o)));
                        return isAbout;
                    } else {
                        if constexpr (std::is_same_v<T, CylinderMap>) {
                            x.alpha = 1.0;
                            isOn = std::abs(r0 - m.radius) <= std::max(tube, ssi::PointRounding(r0));
                        } else if constexpr (std::is_same_v<T, ConeMap>) {
                            const double l = std::sqrt(h * h + r0 * r0);
                            x.alpha = h / l;
                            x.beta = r0 / l;
                            isOn = std::abs(r0 * std::cos(m.halfAngle) - h * std::sin(m.halfAngle)) <= std::max(tube, ssi::PointRounding(l));
                        } else {
                            double out = r0, radius = 0.0;
                            if constexpr (std::is_same_v<T, TorusMap>) {
                                out = r0 - m.majorRadius;
                                radius = m.minorRadius;
                            } else
                                radius = m.radius;
                            const double l = std::sqrt(out * out + h * h);
                            x.alpha = out / l;
                            x.beta = -h / l;
                            x.gamma = -h / (l * l);
                            x.delta = -out / (l * l);
                            isOn = std::abs(l - radius) <= std::max(tube, ssi::PointRounding(l));
                        }
                        return isAbout && Norm(Cross(x.center - o, x.axis)) <= tube;
                    }
                } else
                    return false;
            }, end.support);
            if (!isKnown)
                return std::nullopt;
            if (!isOn)
                throw std::invalid_argument(named + ": the section does not lie on " + end.face);
            const double facing = Dot(x.axis * x.alpha + (p0 - x.center) * (x.beta / x.radius), next - p0);
            if (facing == 0.0)
                throw std::invalid_argument(named + ": the face's direction across the section runs along the next section, so the loft has no side "
                                            "to leave it to");
            x.sign = facing > 0.0 ? 1.0 : -1.0;
            return x;
        }

        // a line's direction across N x t, the cross curve's curvature vector, and how far that direction points towards the
        // next section's point
        struct LineRow {
            Vector3 d, k;
            double facing;
        };

        // a line on a plane (any line in it), a cylinder (along its axis) or a cone (through its tip), its ends a and b on the
        // face within its stored tube, own faces within the last bits: the direction across N x t, one vector for the whole
        // line, and the curvature vector 0 on the plane, -N / r on the cylinder (curvature on no other)
        LineRow LineCross(const LoftEnd &end, const Vector3 &a, const Vector3 &b, const Vector3 &next, const std::string &call) {
            const std::string named = call + "(" + end.face + ")";
            const Vector3 t = Normalized(b - a);
            const double size = Norm(b - a), tube = end.tolerance;
            const auto within = [&](double miss, const Vector3 &p) { return std::abs(miss) <= std::max(tube, ssi::PointRounding(Norm(p))); };
            Vector3 normal, curvature{};
            bool isRound = false, isKnown = true;
            const bool isOn = std::visit([&](const auto &m) {
                using T = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<T, PlaneMap>) {
                    normal = m.frame.Normal();
                    isRound = true;
                    return within(Dot(a - m.frame.Origin(), normal), a) && within(Dot(b - m.frame.Origin(), normal), b);
                } else if constexpr (std::is_same_v<T, CylinderMap>) {
                    const Vector3 axis = m.frame.Normal(), o = m.frame.Origin();
                    normal = m.Normal(m.ToUV(a));
                    curvature = normal * (-1.0 / m.radius);
                    isRound = true;
                    return within(Norm(Cross(a - o, axis)) - m.radius, a) && within(Norm(Cross(b - o, axis)) - m.radius, b) && within(size * Norm(Cross(t, axis)), b);
                } else if constexpr (std::is_same_v<T, ConeMap>) {
                    const Vector3 axis = m.frame.Normal(), o = m.frame.Origin();
                    normal = m.Normal(m.ToUV(a));
                    const auto miss = [&](const Vector3 &p) { return Norm(Cross(p - o, axis)) * std::cos(m.halfAngle) - Dot(p - o, axis) * std::sin(m.halfAngle); };
                    return within(miss(a), a) && within(miss(b), b) && within(Norm(Cross(t, a - o)), a);
                } else {
                    isKnown = false;
                    return false;
                }
            }, end.support);
            if (!isKnown)
                throw std::invalid_argument(named + ": continuity to this face along a line is not built yet; built: a plane, cylinder or cone along its ruling");
            if (!isOn)
                throw std::invalid_argument(named + ": the section does not lie on " + end.face + " along a ruling");
            if (end.order == 2 && !isRound)
                throw std::invalid_argument(named + ": curvature continuity along a line is built for a plane and a cylinder");
            const Vector3 d = Normalized(Cross(normal, t));
            return {d, curvature, Dot(d, next - a)};
        }

        // at a corner of a section on one plane the two faces share their cross curve there, leaving along the bisector of the
        // two segments' directions across (any direction in the face's tangent plane keeps the border tangent); equal ones
        // as they are
        Vector3 Bisector(const Vector3 &before, const Vector3 &after, const std::string &call) {
            if (before == after)
                return after;
            const Vector3 sum = before + after;
            if (Norm(sum) == 0.0)
                throw std::invalid_argument(call + ": a corner of the curve turns back on itself, so its two faces have no common direction across; "
                                            "give a curve without a cusp");
            return Normalized(sum);
        }

        // the poles' Greville abscissae as fractions of the curve's parameter range
        std::vector<double> Greville(const Curve<double, Vector3> &c) {
            std::vector<double> out;
            for (size_t k = 0; k < c.poles.size(); ++k) {
                double sum = 0.0;
                for (size_t i = k + 1; i <= k + c.degree; ++i)
                    sum += c.knots[i];
                out.push_back((sum / (double)c.degree - c.knots.front()) / (c.knots.back() - c.knots.front()));
            }
            return out;
        }

        // the curvature vector of the normal section of the face at p along the unit tangent d: n (n . S_dd), S_dd the face's
        // second derivative along d (d = a S_u + b S_v, S_dd = a^2 S_uu + 2 a b S_uv + b^2 S_vv), the vector the cross curve
        // must have there to be curved as the face (n's sign does not matter)
        Vector3 NormalCurvature(const SurfaceMap &support, const Vector3 &p, const Vector3 &d) {
            const SurfacePartials s = Partials(support, ToUV(support, p));
            const double e = Dot(s.u, s.u), f = Dot(s.u, s.v), g = Dot(s.v, s.v), det = e * g - f * f, du = Dot(d, s.u), dv = Dot(d, s.v);
            const double a = (du * g - dv * f) / det, b = (dv * e - du * f) / det;
            const Vector3 n = Normalized(Cross(s.u, s.v)), dd = s.uu * (a * a) + s.uv * (2.0 * a * b) + s.vv * (b * b);
            return n * Dot(n, dd);
        }

        // the foot of p along a curve on the map: on a B-spline face by Newton from the last foot where it settles within
        // reach, else ToUV's search of the whole face; last set to it
        Vertex FootAlong(const SurfaceMap &map, const Vector3 &p, std::optional<Vertex> &last, double reach) {
            const BSplineMap *m = std::get_if<BSplineMap>(&map);
            const std::optional<Vertex> near = m && last ? m->FootNear(p, *last, reach) : std::nullopt;
            last = near ? *near : ToUV(map, p);
            return *last;
        }

        // the end for one segment of its section: with several faces the one the segment lies on (its points at five inner
        // fractions within the face's tolerance or the rounding of its foot, its middle not outside the face), refused where it
        // lies on none or on two
        LoftEnd OnSegment(const LoftEnd &end, const Curve<double, Vector3> &c, const std::string &call) {
            if (end.choices.empty())
                return end;
            std::vector<size_t> on;
            for (size_t k = 0; k < end.choices.size(); ++k) {
                const LoftEnd &x = end.choices[k];
                bool isOn = true;
                for (int j = 1; j <= 5 && isOn; ++j) {
                    const Vector3 p = c.At(c.First() + (c.Last() - c.First()) * j / 6.0);
                    isOn = Norm(ToXYZ(x.support, ToUV(x.support, p)) - p) <= std::max(x.tolerance, ssi::PointRounding(Norm(p)));
                }
                if (isOn && x.bounded)
                    isOn = x.bounded->Locate(c.At(0.5 * (c.First() + c.Last()))) != Where::Outside;
                if (isOn)
                    on.push_back(k);
            }
            const Vector3 middle = c.At(0.5 * (c.First() + c.Last()));
            if (on.size() != 1)
                throw std::invalid_argument(call + ": the curve's piece through " + PointText(middle) + " lies on " + (on.empty() ? "none of the faces given" : end.choices[on[0]].face + " and " +
                                            end.choices[on[1]].face) + "; give the faces the curve's pieces bound, each piece on one");
            LoftEnd out = end;
            out.choices.clear();
            out.support = end.choices[on[0]].support;
            out.face = end.choices[on[0]].face;
            out.tolerance = end.choices[on[0]].tolerance;
            out.bounded = end.choices[on[0]].bounded;
            return out;
        }

        // 1 at an end, 0 from half the curve on, a smooth step between
        double Fade(double t) {
            const double u = std::min(t / 0.5, 1.0);
            return 1.0 - u * u * (3.0 - 2.0 * u);
        }

        // the face's border edge at p (a picture edge with an end there whose direction is not the curve's, along: the curve's
        // own edge), its direction continued past p away from the face; none where no border ends at p
        std::optional<Vector3> BorderOut(const Face3d &f, const Vector3 &p, const Vector3 &along, double tol, double miss) {
            for (const Edge &e : f.Domain().Edges().Edges())
                for (const bool isStart : {true, false}) {
                    const Vertex uv = isStart ? StartOf(e) : EndOf(e);
                    if (!(Norm(f.PointAt(uv) - p) <= tol))
                        continue;
                    const Vertex past = TangentAtFraction(e, isStart ? 0.0 : 1.0) * (isStart ? -1.0 : 1.0);
                    const SurfacePartials d = Partials(f.Map(), uv);
                    const Vector3 b = d.u * past.x + d.v * past.y;
                    if (!(Norm(b) > 0.0) || Norm(Cross(Normalized(b), Normalized(along))) <= miss)
                        continue;
                    return Normalized(b);
                }
            return std::nullopt;
        }

        // the border direction at the start or end of the section's piece c (its face's, `BorderOut`)
        std::optional<Vector3> BorderAt(const LoftEnd &end, const Curve<double, Vector3> &c, bool isStart, const std::string &call) {
            const double at = isStart ? c.First() : c.Last();
            const Vector3 p = c.At(at);
            const LoftEnd e = OnSegment(end, c, call);
            return e.bounded ? BorderOut(*e.bounded, p, c.At(at, 1), std::max(e.tolerance, ssi::PointRounding(Norm(p))), e.miss) : std::nullopt;
        }

        // borders=: at an open section's end with its flag the direction across leaves along the face's border there
        // (`BorderOut`), turned into the square one over half the section (`Fade`, the segments' parameters taken as equal),
        // each pole's direction then taken into the face's tangent plane there (G1 needs the plane)
        void Bordered(const LoftEnd &end, const std::vector<std::vector<Curve<double, Vector3>>> &nets, size_t i, bool isClosed, std::vector<std::vector<CrossRow>> &rows,
                      const std::string &call) {
            if (!end.isBlend || isClosed || end.order == 0 || (!end.borders[0] && !end.borders[1]))
                return;
            const size_t m = rows.size();
            for (size_t side = 0; side < 2; ++side) {
                if (!end.borders[side])
                    continue;
                const std::optional<Vector3> border = BorderAt(end, nets[side == 0 ? 0 : m - 1][i], side == 0, call);
                if (!border)
                    continue;
                for (size_t j = 0; j < m; ++j) {
                    const Curve<double, Vector3> &q = nets[j][i];
                    const LoftEnd own = OnSegment(end, q, call);
                    const std::vector<double> xi = Greville(q);
                    // the feet chained along the segment (`FootAlong`)
                    std::optional<Vertex> last;
                    for (size_t k = 0; k < rows[j].size() && k < xi.size(); ++k) {
                        const double s = ((double)j + xi[k]) / (double)m, w = Fade(side == 0 ? s : 1.0 - s);
                        if (w == 0.0)
                            continue;
                        const Vector3 x = q.At(q.First() + (q.Last() - q.First()) * xi[k]);
                        const Vector3 n = Normalized(Normal(own.support, FootAlong(own.support, x, last, std::max(own.tolerance, ssi::PointRounding(Norm(x))))));
                        const Vector3 d = rows[j][k].d * (1.0 - w) + *border * w;
                        rows[j][k].d = Normalized(d - n * Dot(d, n));
                    }
                }
            }
        }

        // any curves on a face (a B-spline row, a circle off a sphere's axis, a spline on a plane, ...): per pole at its
        // Greville abscissa the curve's point p on the face (within its tube, for own faces the last bits) and D = N x C'
        // normalized, N the face's normal at p, the side one for the whole curve (the sum of the facings, as for lines) and
        // at the corners between segments the bisector; the curvature vector 0 (curvature continuity is refused by the caller)
        // turns: per segment j the angle between its direction across and the next segment's at their joint (0 where none)
        std::vector<std::vector<CrossRow>> GeneralRows(const LoftEnd &end, const std::vector<std::vector<Curve<double, Vector3>>> &nets, size_t i, size_t next,
                                                       bool isClosed, const std::string &call, std::vector<double> *turns = nullptr) {
            std::vector<std::vector<CrossRow>> rows(nets.size());
            std::vector<std::vector<Vector3>> points(nets.size());
            std::vector<LoftEnd> own;
            double facing = 0.0;
            for (size_t j = 0; j < nets.size(); ++j) {
                const Curve<double, Vector3> &c = nets[j][i], &o = nets[j][next];
                own.push_back(OnSegment(end, c, call));
                const LoftEnd &e = own.back();
                const std::string named = call + "(" + e.face + ")";
                const double first = c.knots.front(), range = c.knots.back() - first;
                std::optional<Vertex> last;
                for (const double xi : Greville(c)) {
                    const double u = first + range * xi;
                    const Vector3 p = c.At(u), t = c.At(u, 1);
                    const Vertex uv = FootAlong(e.support, p, last, std::max(e.tolerance, ssi::PointRounding(Norm(p))));
                    if (Norm(ToXYZ(e.support, uv) - p) > std::max(e.tolerance, ssi::PointRounding(Norm(p))))
                        throw std::invalid_argument(named + ": the section does not lie on " + e.face);
                    const Vector3 d = Normalized(Cross(Normal(e.support, uv), t));
                    facing += Dot(d, o.At(u) - p);
                    rows[j].push_back({d, {}});
                    points[j].push_back(p);
                }
            }
            if (facing == 0.0)
                throw std::invalid_argument(call + "(" + end.face + "): the face's direction across the section runs along the next section, so the loft has no side to leave it to");
            const double sign = facing > 0.0 ? 1.0 : -1.0;
            for (std::vector<CrossRow> &row : rows)
                for (CrossRow &x : row)
                    x.d = x.d * sign;
            const size_t m = rows.size();
            if (turns)
                turns->assign(m, 0.0);
            for (size_t j = 0; j < m && m > 1; ++j) {
                const Vector3 &after = rows[j].back().d, &before = rows[(j + 1) % m].front().d;
                if (j + 1 < m || isClosed) {
                    if (turns)
                        (*turns)[j] = std::atan2(Norm(Cross(after, before)), Dot(after, before));
                    rows[j].back().d = rows[(j + 1) % m].front().d = Bisector(after, before, call);
                }
            }
            for (size_t j = 0; j < m && end.order == 2; ++j)
                for (size_t k = 0; k < rows[j].size(); ++k)
                    rows[j][k].k = NormalCurvature(own[j].support, points[j][k], rows[j][k].d);
            return rows;
        }

        // the proven normal curvature miss of the section along its cross curve (`ProvenCurvature`) relative to the largest of
        // the face's normal curvatures at the stations and 1 / length; refused naming the face where it is not proven (offset)
        double CurvatureMiss(const LoftEnd &end, const Curve<double, Vector3> &section, const Skin::End &condition, const std::vector<CrossRow> &row, double length,
                             const std::string &call) {
            const std::optional<double> proven = ProvenCurvature(end, section, condition.d1, condition.d2);
            if (!proven)
                throw std::invalid_argument(call + "(" + end.face + "): curvature continuity is proven for a plane, cylinder, sphere, cone, torus and B-spline face, not for an offset "
                                            "face; blend to it with px.Tangent");
            double scale = 1.0 / length;
            for (const CrossRow &x : row)
                scale = std::max(scale, Norm(x.k));
            return *proven / scale;
        }

        // knots inserted into each of the matched curves, exactly (on the poles times the weights)
        void Inserted(std::vector<Curve<double, Vector3>> &cs, const std::vector<double> &middles) {
            for (Curve<double, Vector3> &c : cs) {
                for (size_t i = 0; i < c.weights.size(); ++i)
                    c.poles[i] = c.poles[i] * c.weights[i];
                for (const double u : middles) {
                    if (!c.weights.empty()) {
                        std::vector<double> t = c.knots;
                        InsertKnot(t, c.weights, c.degree, u);
                    }
                    InsertKnot(c.knots, c.poles, c.degree, u);
                }
                for (size_t i = 0; i < c.weights.size(); ++i)
                    c.poles[i] = c.poles[i] * (1.0 / c.weights[i]);
            }
        }

        // every span of the matched curves halved by a knot at its middle
        void Halved(std::vector<Curve<double, Vector3>> &cs) {
            std::vector<double> middles;
            for (size_t i = cs[0].degree; i < cs[0].poles.size(); ++i)
                if (cs[0].knots[i + 1] > cs[0].knots[i])
                    middles.push_back(0.5 * (cs[0].knots[i] + cs[0].knots[i + 1]));
            Inserted(cs, middles);
        }

        // a border row of a B-spline support, with its cross derivative inwards: the numerators A and A_v (poles times
        // weights), the weights W and W_v (in x), each a non rational curve on the row's knots scaled to [0, 1]; the tangent
        // plane's vector there is (A_v W - A W_v) / W^2
        struct BorderRow {
            std::array<Curve<double, Vector3>, 4> parts;

            Vector3 Tangent(double u) const {
                const double w = parts[2].At(u).x, wv = parts[3].At(u).x;
                return (parts[1].At(u) * w - parts[0].At(u) * wv) * (1.0 / w);
            }
        };

        // the pole d rows inwards from the border row's pole i
        size_t BorderPole(const BSplineMap &m, bool isAlongU, bool isAtEnd, size_t i, size_t d) {
            const size_t nu = m.UCount(), nv = m.VCount();
            return isAlongU ? i * nv + (isAtEnd ? nv - 1 - d : d) : (isAtEnd ? nu - 1 - d : d) * nv + i;
        }

        // the border row of the support's that the section is (degree, knots scaled to [0, 1], poles and weights within the
        // rounding or the stored tube), none where it is none; a border across a closed direction is none
        std::optional<BorderRow> BorderOf(const LoftEnd &end, const Curve<double, Vector3> &section) {
            const BSplineMap *m = std::get_if<BSplineMap>(&end.support);
            if (!m)
                return std::nullopt;
            const double range = section.knots.back() - section.knots.front();
            for (const bool isAlongU : {true, false})
                for (const bool isAtEnd : {false, true}) {
                    const size_t p = isAlongU ? m->uDegree : m->vDegree, q = isAlongU ? m->vDegree : m->uDegree;
                    const std::vector<double> &along = isAlongU ? m->uKnots : m->vKnots, &across = isAlongU ? m->vKnots : m->uKnots;
                    const size_t count = isAlongU ? m->UCount() : m->VCount(), depth = isAlongU ? m->VCount() : m->UCount();
                    if (p != section.degree || count != section.poles.size() || (isAlongU ? m->isVClosed : m->isUClosed) || m->weights.empty() != section.weights.empty())
                        continue;
                    bool isRow = true;
                    for (size_t k = 0; k < along.size() && isRow; ++k)
                        isRow = std::abs((along[k] - along.front()) / (along.back() - along.front()) - (section.knots[k] - section.knots.front()) / range) <= ssi::PointRounding(1.0);
                    for (size_t i = 0; i < count && isRow; ++i) {
                        const size_t k = BorderPole(*m, isAlongU, isAtEnd, i, 0);
                        isRow = Norm(m->poles[k] - section.poles[i]) <= std::max(end.tolerance, ssi::PointRounding(Norm(section.poles[i]))) &&
                                (m->weights.empty() || std::abs(m->weights[k] - section.weights[i]) <= ssi::PointRounding(1.0));
                    }
                    if (!isRow)
                        continue;
                    const double factor = (double)q / (isAtEnd ? across[depth + q - 1] - across[depth - 1] : across[q + 1] - across[1]);
                    BorderRow row;
                    for (Curve<double, Vector3> &c : row.parts) {
                        c.degree = p;
                        for (const double t : along)
                            c.knots.push_back((t - along.front()) / (along.back() - along.front()));
                    }
                    for (size_t i = 0; i < count; ++i) {
                        const size_t k0 = BorderPole(*m, isAlongU, isAtEnd, i, 0), k1 = BorderPole(*m, isAlongU, isAtEnd, i, 1);
                        const double w0 = m->weights.empty() ? 1.0 : m->weights[k0], w1 = m->weights.empty() ? 1.0 : m->weights[k1];
                        row.parts[0].poles.push_back(m->poles[k0] * w0);
                        row.parts[1].poles.push_back((m->poles[k1] * w1 - m->poles[k0] * w0) * factor);
                        row.parts[2].poles.push_back({w0, 0.0, 0.0});
                        row.parts[3].poles.push_back({(w1 - w0) * factor, 0.0, 0.0});
                    }
                    return row;
                }
            return std::nullopt;
        }

        // the pieces (all of one degree) joined at the breaks with knots of full multiplicity: the poles, and the weights
        // where the pieces carry them
        Curve<double, Vector3> Assembled(const std::vector<Bezier<Homogeneous>> &pieces, const std::vector<double> &breaks, bool isRational) {
            const size_t d = pieces[0].Degree();
            Curve<double, Vector3> c;
            c.degree = d;
            c.knots.assign(d + 1, breaks.front());
            for (size_t m = 1; m + 1 < breaks.size(); ++m)
                c.knots.insert(c.knots.end(), d, breaks[m]);
            c.knots.insert(c.knots.end(), d + 1, breaks.back());
            for (size_t m = 0; m < pieces.size(); ++m)
                for (size_t i = m == 0 ? 0 : 1; i <= d; ++i) {
                    c.poles.push_back(isRational ? pieces[m].poles[i].p * (1.0 / pieces[m].poles[i].w) : pieces[m].poles[i].p);
                    if (isRational)
                        c.weights.push_back(pieces[m].poles[i].w);
                }
            return c;
        }

        // exact G1 to a B-spline support along its border row: the cross
        // derivative a W S_v = a (A_v W - A W_v) / W is a NURBS curve on the section's weights W, its numerator the product of
        // the speed spline a (the 2D Connect's speed over the length of the tangent vector at each pole's Greville abscissa)
        // and A_v W - A W_v, both exactly in Bezier form per span. All sections and the end conditions are raised to the
        // product's degree, each span's knot of full multiplicity (the same functions), so the cross vector's plane
        // is the support's tangent plane at every parameter, as far as the data are rounded. The side: the one the next
        // section lies on
        void ExactAcross(std::vector<Curve<double, Vector3>> &nets, std::array<Skin::End, 2> &conditions, const std::array<std::optional<BorderRow>, 2> &borders,
                         const std::string &call) {
            const size_t n = nets.size();
            std::vector<double> breaks;
            for (size_t i = nets[0].degree; i + nets[0].degree < nets[0].knots.size(); ++i)
                if (breaks.empty() || nets[0].knots[i] > breaks.back())
                    breaks.push_back(nets[0].knots[i]);
            const bool isRational = !nets[0].weights.empty();
            const auto scaled = [](const Vector3 &a, double b) { return a * b; };
            const auto negated = [](Bezier<Vector3> b) {
                for (Vector3 &x : b.poles)
                    x = x * -1.0;
                return b;
            };
            const auto numerator = [](const Bezier<Homogeneous> &b) { return Bezier<Vector3>{[&] { std::vector<Vector3> q; for (const Homogeneous &x : b.poles) q.push_back(x.p); return q; }()}; };
            const auto scalar = [](const Bezier<Homogeneous> &b) { return Bezier<double>{[&] { std::vector<double> q; for (const Homogeneous &x : b.poles) q.push_back(x.p.x); return q; }()}; };
            std::array<std::vector<Bezier<Homogeneous>>, 2> pieces;
            for (size_t e = 0; e < 2; ++e) {
                const size_t i = e == 0 ? 0 : n - 1, next = e == 0 ? 1 : n - 2;
                const Curve<double, Vector3> &c = nets[i];
                if (conditions[e].order == 0)
                    continue;
                if (conditions[e].order == 2)
                    throw std::invalid_argument(call + ": curvature continuity at one end of a blend with a B-spline border row at the other is not built yet");
                Curve<double, Vector3> speed = c, cross = c;
                speed.weights.clear();
                cross.poles = conditions[e].d1;
                if (!borders[e]) {
                    pieces[e] = BezierPieces(cross, breaks);
                    continue;
                }
                const BorderRow &b = *borders[e];
                const double first = c.knots.front(), range = c.knots.back() - first;
                const std::vector<double> xi = Greville(c);
                double facing = 0.0;
                for (size_t k = 0; k < xi.size(); ++k) {
                    const double u = first + range * xi[k];
                    const Vector3 t = b.Tangent(u);
                    speed.poles[k] = {Norm(conditions[e].d1[k]) / Norm(t), 0.0, 0.0};
                    facing += Dot(t, nets[next].At(u) - c.At(u));
                }
                const double sign = facing > 0.0 ? 1.0 : -1.0;
                const std::vector<Bezier<Homogeneous>> a = BezierPieces(speed, breaks), av = BezierPieces(b.parts[1], breaks), aa = BezierPieces(b.parts[0], breaks),
                                                       w = BezierPieces(b.parts[2], breaks), wv = BezierPieces(b.parts[3], breaks);
                for (size_t m = 0; m < a.size(); ++m) {
                    Bezier<Vector3> t = numerator(av[m]).Times(scalar(w[m]), scaled).Plus(negated(numerator(aa[m]).Times(scalar(wv[m]), scaled)));
                    t = t.Times(scalar(a[m]), scaled);
                    for (Vector3 &x : t.poles)
                        x = x * sign;
                    const Bezier<double> weight = scalar(w[m]);
                    Bezier<Homogeneous> piece;
                    const size_t d = t.Degree();
                    Bezier<Vector3> weights{[&] { std::vector<Vector3> q; for (const double x : weight.Elevated(d).poles) q.push_back({x, 0.0, 0.0}); return q; }()};
                    for (size_t k = 0; k <= d; ++k)
                        piece.poles.push_back({t.poles[k], weights.poles[k].x});
                    pieces[e].push_back(std::move(piece));
                }
            }
            size_t degree = 0;
            for (const std::vector<Bezier<Homogeneous>> &q : pieces)
                if (!q.empty())
                    degree = std::max(degree, q[0].Degree());
            for (Curve<double, Vector3> &c : nets) {
                std::vector<Bezier<Homogeneous>> q = BezierPieces(c, breaks);
                for (Bezier<Homogeneous> &b : q)
                    b = b.Elevated(degree);
                c = Assembled(q, breaks, isRational);
            }
            for (size_t e = 0; e < 2; ++e) {
                if (pieces[e].empty())
                    continue;
                for (Bezier<Homogeneous> &b : pieces[e])
                    b = b.Elevated(degree);
                conditions[e].d1 = Assembled(pieces[e], breaks, true).poles;
            }
        }

        bool IsLines(const std::vector<Edge> &chain) {
            return std::ranges::all_of(chain, [](const Edge &e) { return std::holds_alternative<Line>(e); });
        }

        // end e's rows per segment: for lines the segment's one `LineCross`, else `AcrossOf`'s (a circle or arcs about one
        // centre), D unit at the section and affine in the pole
        std::vector<std::vector<CrossRow>> Ruling::Crosses(const LoftEnd &end, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets,
                                                          size_t e, bool &isGeneral, std::vector<double> *turns) const {
            const size_t n = net.Count(), i = e == 0 ? 0 : n - 1, next = e == 0 ? 1 : n - 2;
            std::vector<std::vector<CrossRow>> rows(net.segments);
            isGeneral = false;
            if (net.IsSpatial(i) || !end.choices.empty() || (end.isBlend && (end.borders[0] || end.borders[1]))) {
                isGeneral = true;
                return GeneralRows(end, nets, i, next, net.isClosed, call, turns);
            }
            if (IsLines(net.chains[i])) {
                std::vector<CrossRow> own;
                double facing = 0.0;
                for (size_t j = 0; j < net.segments; ++j) {
                    const LineRow x = LineCross(end, nets[j][i].poles.front(), nets[j][i].poles.back(), nets[j][next].poles.front(), call);
                    own.push_back({x.d, x.k});
                    facing += x.facing;
                }
                if (facing == 0.0)
                    throw std::invalid_argument(call + "(" + end.face + "): the face's direction across the section runs along the next section, so the loft has "
                                                "no side to leave it to");
                for (CrossRow &x : own)
                    x.d = x.d * (facing > 0.0 ? 1.0 : -1.0);
                for (size_t j = 0; j < net.segments; ++j) {
                    const bool isFirst = j == 0 && !net.isClosed, isLast = j + 1 == net.segments && !net.isClosed;
                    const Vector3 from = isFirst ? own[j].d : Bisector(own[(j + net.segments - 1) % net.segments].d, own[j].d, call);
                    const Vector3 to = isLast ? own[j].d : Bisector(own[j].d, own[(j + 1) % net.segments].d, call);
                    for (const double xi : Greville(nets[j][i]))
                        rows[j].push_back({from * (1.0 - xi) + to * xi, own[j].k});
                }
                return rows;
            }
            const std::optional<Across> x = AcrossOf(end, net.chains[i], net.PlaneOf(i), nets[0][i].poles[0], nets[0][next].poles[0], call);
            if (!x) {
                isGeneral = true;
                return GeneralRows(end, nets, i, next, net.isClosed, call, turns);
            }
            for (size_t j = 0; j < net.segments; ++j)
                for (const Vector3 &p : nets[j][i].poles) {
                    const Vector3 radial = (p - x->center) * (1.0 / x->radius);
                    rows[j].push_back({(x->axis * x->alpha + radial * x->beta) * x->sign, x->axis * x->gamma + radial * x->delta});
                }
            return rows;
        }

        // the length of the curve from a to b: five-point Gauss-Legendre of the speed on the interval, halved until the halves
        // agree with the whole to 4 rounding errors of it (at most 10 halvings)
        double LengthBetween(const Curve<double, Vector3> &c, double a, double b, int depth = 0) {
            static constexpr std::array<double, 5> x{0.14887433898163121, 0.43339539412924719, 0.67940956829902441, 0.86506336668898451, 0.97390652851717172};
            static constexpr std::array<double, 5> w{0.29552422471475287, 0.26926671930999636, 0.21908636251598204, 0.14945134915058059, 0.06667134430868814};
            const auto gauss = [&](double lo, double hi) {
                double sum = 0.0;
                for (size_t k = 0; k < 5; ++k)
                    for (const double side : {-1.0, 1.0})
                        sum += w[k] * Norm(c.Derivative(0.5 * (lo + hi) + 0.5 * (hi - lo) * side * x[k]));
                return 0.5 * (hi - lo) * sum;
            };
            const double whole = gauss(a, b), mid = 0.5 * (a + b), halves = gauss(a, mid) + gauss(mid, b);
            if (std::abs(halves - whole) <= 4.0 * std::numeric_limits<double>::epsilon() * halves || depth == 10)
                return halves;
            return LengthBetween(c, a, mid, depth + 1) + LengthBetween(c, mid, b, depth + 1);
        }

        // the law's value at a fraction of the curve's length: the pairs' values joined by a smooth step, the first's and the
        // last's beyond, on a closed curve the last one's joined to the first one's through its start
        double LawValue(const std::vector<std::pair<double, double>> &law, double f, bool isClosed) {
            const auto joined = [&](double x0, double y0, double x1, double y1) {
                const double t = (f - x0) / (x1 - x0);
                return y0 + (y1 - y0) * (t * t * (3.0 - 2.0 * t));
            };
            const auto &[first, atFirst] = law.front();
            const auto &[last, atLast] = law.back();
            if (f <= first)
                return isClosed && f < first ? joined(last - 1.0, atLast, first, atFirst) : atFirst;
            for (size_t k = 1; k < law.size(); ++k)
                if (f <= law[k].first)
                    return joined(law[k - 1].first, law[k - 1].second, law[k].first, law[k].second);
            return isClosed ? joined(last, atLast, first + 1.0, atFirst) : atLast;
        }

        bool IsVarying(const LoftEnd &end) {
            return std::ranges::any_of(end.law, [&](const std::pair<double, double> &x) { return x.second != end.law.front().second; });
        }

        bool IsOfLines(const LoftNet &net, size_t i) { return !net.IsSpatial(i) && IsLines(net.chains[i]); }

        // a blend's end whose tension varies along a curved section
        bool IsVaryingAlongCurve(const LoftEnd &end, const LoftNet &net, size_t i) { return end.order > 0 && IsVarying(end) && !IsOfLines(net, i); }

        // the law at each pole of segment j of section i, at its Greville abscissa's fraction of the section's length: a line's
        // as its own fraction, any other curve's measured
        std::vector<double> LawRows(const LoftEnd &end, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets, size_t i, size_t j,
                                    const std::string &call) {
            const Curve<double, Vector3> &c = nets[j][i];
            if (!IsVarying(end))
                return std::vector<double>(c.poles.size(), end.law.front().second);
            if (net.isClosed && end.law.front().first == 0.0 && end.law.back().first == 1.0 && end.law.front().second != end.law.back().second)
                throw std::invalid_argument(call + "(tensions=): on a closed curve the tensions at 0 and 1 are the same place; give one of them");
            std::vector<double> out;
            if (IsOfLines(net, i)) {
                const std::vector<double> at = VertexFractions(net.chains[i]);
                const double from = at[j], to = j + 1 < net.chains[i].size() ? at[j + 1] : 1.0;
                for (const double xi : Greville(c))
                    out.push_back(LawValue(end.law, from + (to - from) * xi, net.isClosed));
                return out;
            }
            double before = 0.0, whole = 0.0;
            for (size_t k = 0; k < nets.size(); ++k) {
                const double length = LengthBetween(nets[k][i], nets[k][i].First(), nets[k][i].Last());
                before += k < j ? length : 0.0;
                whole += length;
            }
            for (const double xi : Greville(c))
                out.push_back(LawValue(end.law, (before + LengthBetween(c, c.First(), c.First() + (c.Last() - c.First()) * xi)) / whole, net.isClosed));
            return out;
        }

        // the speeds of the 2D Connect's curve between the points q and p with its end directions t0 and t1 (the one
        // leaving p travelling away from the loft), tensions w0 and w1: both ends of order 2 `G2Blend`'s, else `G1Blend`'s
        std::array<double, 2> ConnectSpeeds(const std::array<size_t, 2> &orders, const Vector3 &q, const Vector3 &t0, const Vector3 &k0, const Vector3 &p, const Vector3 &t1,
                                            const Vector3 &k1, double w0, double w1) {
            if (orders[0] == 2 && orders[1] == 2) {
                const Curve<double, Vector3> c = G2Blend(q, t0, k0, p, t1, k1, w0, w1);
                return {5.0 * Norm(c.poles[1] - c.poles[0]), 5.0 * Norm(c.poles[5] - c.poles[4])};
            }
            const Curve<double, Vector3> c = G1Blend<double, Vector3>(q, t0, p, t1, w0, w1);
            return {3.0 * Norm(c.poles[1] - c.poles[0]), 3.0 * Norm(c.poles[3] - c.poles[2])};
        }

        // a blend's end conditions of segment j: per pole row the Connect's speeds between the two sections' rows (`ConnectSpeeds`),
        // the end without a face leaving along the chord; circles' rows the first's (constant by symmetry), so exact in the
        // sections' space; the derivatives across D a and D' a, K a^2
        std::array<Skin::End, 2> Ruling::Connected(const std::array<LoftEnd, 2> &ends, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets,
                                                    const std::array<std::vector<std::vector<CrossRow>>, 2> &rows, const std::array<bool, 2> &isGeneral, size_t j) const {
            const size_t last = net.Count() - 1;
            const std::array<size_t, 2> orders{ends[0].order, ends[1].order};
            const bool isStation = isGeneral[0] || isGeneral[1] || IsVaryingAlongCurve(ends[0], net, 0) || IsVaryingAlongCurve(ends[1], net, last);
            const bool isRound = !isStation && ((orders[0] > 0 && !IsLines(net.chains[0])) || (orders[1] > 0 && !IsLines(net.chains[last])));
            const std::vector<double> xi = Greville(nets[j][0]);
            const auto at = [&](size_t i, size_t k) {
                const Curve<double, Vector3> &c = nets[j][i];
                return isStation ? c.At(c.knots.front() + (c.knots.back() - c.knots.front()) * xi[k]) : c.poles[k];
            };
            std::array<std::vector<double>, 2> laws;
            for (size_t e = 0; e < 2; ++e) {
                const size_t i = e == 0 ? 0 : last;
                laws[e] = orders[e] > 0 ? LawRows(ends[e], net, nets, i, j, call) : std::vector<double>(nets[j][i].poles.size(), 1.0);
            }
            std::array<Skin::End, 2> out;
            std::array<double, 2> speed{};
            for (size_t k = 0; k < nets[j][0].poles.size(); ++k) {
                if (k == 0 || !isRound) {
                    const Vector3 q = at(0, k), p = at(last, k), chord = p - q;
                    if (Norm(chord) == 0.0)
                        throw std::invalid_argument(call + ": the curves meet at (" + NumberText(q.x) + ", " + NumberText(q.y) + ", " + NumberText(q.z) +
                                                    "); a blend needs a gap between them");
                    const Vector3 along = Normalized(chord), zero{};
                    const Vector3 t0 = orders[0] > 0 ? Normalized(rows[0][j][k].d) : along, t1 = orders[1] > 0 ? Normalized(rows[1][j][k].d) * -1.0 : along;
                    speed = ConnectSpeeds(orders, q, t0, orders[0] > 0 ? rows[0][j][k].k : zero, p, t1, orders[1] > 0 ? rows[1][j][k].k : zero, laws[0][k], laws[1][k]);
                }
                for (size_t e = 0; e < 2; ++e) {
                    out[e].order = orders[e];
                    if (orders[e] == 0)
                        continue;
                    out[e].d1.push_back(rows[e][j][k].d * speed[e]);
                    out[e].d2.push_back(rows[e][j][k].k * (speed[e] * speed[e]));
                }
            }
            return out;
        }

        // per coupled segment its curves on every section matched, a point section's curve its neighbour's of one point
        std::vector<std::vector<Curve<double, Vector3>>> Ruling::Sections(const LoftNet &net) const {
            const size_t n = net.Count(), segments = net.segments;
            std::vector<std::vector<Curve<double, Vector3>>> nets(segments);
            std::vector<size_t> all(n);
            for (size_t i = 0; i < n; ++i)
                all[i] = i;
            for (size_t j = 0; j < segments; ++j) {
                for (size_t i = 0; i < n; ++i)
                    nets[j].push_back(net.chains[i].empty() ? Curve<double, Vector3>() : CurveOf(net, i, j));
                for (size_t i : {(size_t)0, n - 1})
                    if (net.chains[i].empty()) {
                        nets[j][i] = nets[j][i == 0 ? 1 : n - 2];
                        nets[j][i].poles.assign(nets[j][i].poles.size(), PointOf(net.vertices[i][0]));
                    }
                MatchedAt(nets[j], net, all, j);
                for (size_t i : {(size_t)0, n - 1})
                    if (net.chains[i].empty())
                        nets[j][i].poles.assign(nets[j][i].poles.size(), PointOf(net.vertices[i][0]));
            }
            for (size_t j = 0; j + 1 < segments || (net.isClosed && j < segments && segments > 1); ++j)
                for (size_t i = 0; i < n; ++i) {
                    const Curve<double, Vector3> &a = nets[j][i], &b = nets[(j + 1) % segments][i];
                    if (!a.weights.empty() && a.weights.back() != b.weights.front())
                        throw std::invalid_argument(call + ": section " + std::to_string(i + 1) + "'s edges meet at a coupled point with different weights; "
                                                    "such a loft is not built yet");
                }
            return nets;
        }

        // one face per coupled segment across every section (`Skin`), a point section's curve its neighbour's of one point,
        // the ends' conditions from `Crosses`: tension times the averaged chord length, or for a blend the 2D Connect's
        // speeds (`Connected`). Where a section is not one of the exact kinds the cross data are taken at the poles'
        // Greville abscissae and the tangent plane's miss measured (`ProvenMiss`; a rolling-ball face is refused); above 1e-4 rad
        // every span is halved by exact knot insertion, up to seven times (nine for curvature continuity), else refused naming the face; the bound is `LoftEnd::miss`
        // At a crease of the supports (two segments' directions across turned by more than the bound) the pieces touching it
        // are left out of the bound: their worst miss measured and warned
        void Ruling::Smooth(const LoftNet &net, const std::array<LoftEnd, 2> &ends) {
            const double tangent = ends[0].order > 0 ? ends[0].miss : ends[1].miss;
            const size_t most = ends[0].order == 2 || ends[1].order == 2 ? 9 : 7;
            const size_t n = net.Count(), segments = net.segments;
            std::vector<std::vector<Curve<double, Vector3>>> nets = Sections(net);
            std::array<std::vector<std::vector<CrossRow>>, 2> rows;
            std::vector<std::array<Skin::End, 2>> all(segments);
            std::array<std::optional<BorderRow>, 2> borders;
            for (size_t e = 0; e < 2 && ends[0].isBlend && segments == 1; ++e)
                if (ends[e].order == 1 && !ends[e].borders[0] && !ends[e].borders[1])
                    borders[e] = BorderOf(ends[e], CurveOf(net, e == 0 ? 0 : n - 1, 0));
            const bool isExact = borders[0] || borders[1];
            const bool isVarying = IsVaryingAlongCurve(ends[0], net, 0) || IsVaryingAlongCurve(ends[1], net, n - 1);
            const std::string advice = isVarying ? "a constant tension, a section that follows the face more closely or a smaller blend"
                                                 : "a section that follows the face more closely or a smaller blend";
            std::array<std::vector<double>, 2> turns;
            static const Timer rounds("planex brep blend rounds", false), crossing("planex brep blend crosses"), proving("planex brep blend tangent proofs"),
                skinning("planex brep blend skin");
            for (size_t attempt = 0;; ++attempt) {
                Profiler::Get().Record(rounds, Clock::now(), Clock::now());
                std::array<bool, 2> isGeneral{false, false};
                std::optional<Region> phase(std::in_place, crossing);
                for (size_t e = 0; e < 2; ++e)
                    if (ends[e].order > 0)
                        rows[e] = Crosses(ends[e], net, nets, e, isGeneral[e], &turns[e]);
                // speeds that change from pole to pole keep a round section's exact directions in the tangent planes only on a plane
                const bool isUneven = ends[0].isBlend && (isGeneral[0] || isGeneral[1] || isVarying);
                for (size_t e = 0; e < 2; ++e) {
                    if (ends[e].order == 0)
                        continue;
                    const size_t i = e == 0 ? 0 : n - 1;
                    if (isUneven && !isGeneral[e] && !IsOfLines(net, i) && !std::holds_alternative<PlaneMap>(ends[e].support)) {
                        isGeneral[e] = true;
                        rows[e] = GeneralRows(ends[e], nets, i, e == 0 ? 1 : n - 2, net.isClosed, call, &turns[e]);
                    }
                    Bordered(ends[e], nets, i, net.isClosed, rows[e], call);
                }
                if (isExact) {
                    all[0] = Connected(ends, net, nets, rows, isGeneral, 0);
                    ExactAcross(nets[0], all[0], borders, call);
                }
                phase.emplace(skinning);
                const Skin skin(nets, ends[0].order, ends[1].order, call, degreeAcross);
                phase.emplace(proving);
                double miss = 0.0, bend = 0.0, crease = 0.0;
                std::optional<Vector3> creasedAt;
                for (size_t j = 0; j < segments; ++j) {
                    std::array<Skin::End, 2> &conditions = all[j];
                    if (!isExact) {
                        conditions = {};
                        if (ends[0].isBlend)
                            conditions = Connected(ends, net, nets, rows, isGeneral, j);
                        else
                            for (size_t e = 0; e < 2; ++e) {
                                conditions[e].order = ends[e].order;
                                if (ends[e].order == 0)
                                    continue;
                                const double lambda = ends[e].tension * skin.Length();
                                for (const CrossRow &x : rows[e][j]) {
                                    conditions[e].d1.push_back(x.d * lambda);
                                    conditions[e].d2.push_back(x.k * (lambda * lambda));
                                }
                            }
                    }
                    for (size_t e = 0; e < 2; ++e)
                        if (isGeneral[e] && !borders[e]) {
                            const Curve<double, Vector3> &section = nets[j][e == 0 ? 0 : n - 1];
                            const LoftEnd onSegment = OnSegment(ends[e], section, call);
                            // a joint where the segments' directions across turn by more than the bound: a crease of the
                            // supports, the piece touching it measured apart (the direction across there their bisector)
                            const auto isCrease = [&](size_t at) { return turns[e].size() == segments && turns[e][at] > tangent; };
                            const std::array<bool, 2> atCrease{(j > 0 || net.isClosed) && isCrease((j + segments - 1) % segments),
                                                               (j + 1 < segments || net.isClosed) && isCrease(j)};
                            double creaseMiss = 0.0;
                            const std::optional<double> proven = ProvenMiss(onSegment, section, conditions[e].d1, atCrease, &creaseMiss);
                            if (creaseMiss > crease) {
                                crease = creaseMiss;
                                creasedAt = atCrease[0] ? section.At(section.First()) : section.At(section.Last());
                            }
                            if (!proven)
                                throw std::invalid_argument(call + "(" + onSegment.face + "): the tangent plane along a section is proven for a plane, cylinder, sphere, cone, torus, B-spline "
                                                            "and offset face, not for a fillet's rolling-ball surface; blend to a face of one of those kinds");
                            miss = std::max(miss, *proven);
                            if (ends[e].order == 2)
                                bend = std::max(bend, CurvatureMiss(onSegment, section, conditions[e], rows[e][j], skin.Length(), call));
                        }
                }
                if (miss <= tangent && bend <= tangent) {
                    phase.emplace(skinning);
                    std::vector<BSplineMap> maps;
                    for (size_t j = 0; j < segments; ++j) {
                        maps.push_back(skin.Map(nets[j], all[j], net.isClosed && segments == 1));
                        Skin::CheckUnfolded(maps.back(), skin.At(), {net.chains[0].empty(), net.chains[n - 1].empty()}, call);
                    }
                    Faces(net, std::move(maps), 0, net.Count() - 1);
                    if (crease > tangent)
                        Warning() << call + ": the faces given meet in a crease at " + PointText(*creasedAt) + "; next to it the blend is tangent to them within " +
                                         NumberText(crease, 3) + " rad, more than " + NumberText(tangent, 3) + " (its direction across there their bisector)";
                    return;
                }
                if (attempt == most && !std::isfinite(miss))
                    throw std::invalid_argument(call + ": a section does not follow " + (isGeneral[0] ? ends[0].face : ends[1].face) + " within 5e-8 (a polynomial pre-image of its points on "
                                                "the face is not proven that close after " + std::to_string(most) + " halvings); give a section that lies on the face");
                if (attempt == most && miss <= tangent)
                    throw std::invalid_argument(call + ": the normal curvature of " + (isGeneral[0] ? ends[0].face : ends[1].face) + " is met within " + NumberText(bend, 3) +
                                                " of its largest (relative) after " + std::to_string(most) + " halvings of the section's spans, more than " + NumberText(tangent, 3) +
                                                "; give " + advice);
                if (attempt == most)
                    throw std::invalid_argument(call + ": the tangent plane of " + (isGeneral[0] ? ends[0].face : ends[1].face) + " is met within " +
                                                NumberText(miss, 3) + " rad after " + std::to_string(most) + " halvings of the section's spans, more than " + NumberText(tangent, 3) + "; give " + advice);
                for (std::vector<Curve<double, Vector3>> &cs : nets)
                    Halved(cs);
            }
        }

        // the map's border curve along V at the U pole index at
        Curve<double, Vector3> UColumn(const BSplineMap &map, size_t at) {
            const size_t m = map.VCount();
            Curve<double, Vector3> column;
            column.degree = map.vDegree;
            column.knots = map.vKnots;
            column.poles.assign(map.poles.begin() + (std::ptrdiff_t)(at * m), map.poles.begin() + (std::ptrdiff_t)((at + 1) * m));
            if (!map.weights.empty())
                column.weights.assign(map.weights.begin() + (std::ptrdiff_t)(at * m), map.weights.begin() + (std::ptrdiff_t)((at + 1) * m));
            return column;
        }

        // the column edges at the coupled points made once from the faces' border columns (none where a column is one
        // point), then the faces
        void Ruling::Faces(const LoftNet &net, std::vector<BSplineMap> maps, size_t from, size_t to) {
            const size_t segments = net.segments, points = net.points;
            std::vector<std::optional<uint32_t>> columns;
            for (size_t j = 0; j < points; ++j) {
                const BSplineMap &map = j < segments ? maps[j] : maps[segments - 1];
                Curve<double, Vector3> column = UColumn(map, j < segments ? 0 : map.UCount() - 1);
                const bool isOnePoint = std::ranges::all_of(column.poles, [&](const Vector3 &p) { return p == column.poles[0]; });
                columns.push_back(isOnePoint ? std::nullopt
                                             : std::optional<uint32_t>(AddEdge(FreeSpline3d{std::move(column)}, net.vertices[from][j], net.vertices[to][j], net.CornersAcross(j))));
            }
            for (size_t j = 0; j < segments; ++j)
                Net(std::move(maps[j]), net.Low(from, j), net.Low(to, j), columns[j], columns[(j + 1) % points], net.PropsAcross(j), false);
        }

        // along a spine: the sections' curves in the frames at their stations skinned at the stations' V, carried back with
        // the frame (`SpineFrame`)
        void Ruling::Swept(const LoftNet &net, const SpineFrame &frame) {
            const size_t n = net.Count();
            const std::vector<std::vector<Curve<double, Vector3>>> nets = Sections(net);
            const Skin skin(frame.At(), call);
            std::vector<BSplineMap> maps;
            for (size_t j = 0; j < net.segments; ++j) {
                std::vector<Curve<double, Vector3>> locals;
                for (size_t i = 0; i < n; ++i)
                    locals.push_back(frame.Local(nets[j][frame.IsSweep() ? 0 : i], frame.IsSweep() ? 0 : i));
                const bool isClosed = net.isClosed && net.segments == 1;
                maps.push_back(frame.Map(frame.IsGuided() ? frame.Moved(nets[j][0], isClosed) : skin.Net(locals, {}, isClosed), nets[j][0], nets[j][n - 1]));
                Skin::CheckUnfolded(maps.back(), frame.At(), {false, false}, call);
            }
            Faces(net, std::move(maps), 0, n - 1);
        }

        // a mitred sweep's legs: span i along its own frame, its local net from section i's curve in the frame at the leg's
        // start to section i + 1's in the frame at its end, so each point turns with the frame and moves along the leg from
        // one corner's plane to the next's
        void Ruling::Mitred(const LoftNet &net, std::span<const SpineFrame> frames) {
            const std::vector<std::vector<Curve<double, Vector3>>> nets = Sections(net);
            const bool isClosed = net.isClosed && net.segments == 1;
            for (size_t i = 0; i < frames.size(); ++i) {
                const SpineFrame &frame = frames[i];
                const Skin skin(frame.At(), call);
                std::vector<BSplineMap> maps;
                for (size_t j = 0; j < net.segments; ++j) {
                    maps.push_back(frame.Map(skin.Net({frame.Local(nets[j][i], 0), frame.Local(nets[j][i + 1], 1)}, {}, isClosed), nets[j][i], nets[j][i + 1]));
                    Skin::CheckUnfolded(maps.back(), frame.At(), {false, false}, call);
                }
                Faces(net, std::move(maps), i, i + 1);
            }
        }

        // the guide's parameters at the sections' coupled vertices j: 0, at each inner section the knot of full multiplicity
        // whose pole is the vertex (the guide's own through point), else its root on the section's plane meeting the vertex
        // exactly, then 1; increasing, else refused naming the guide
        std::vector<double> Ruling::Crossings(const LoftNet &net, const Curve<double, Vector3> &guide, size_t j, size_t g) const {
            const size_t n = net.Count(), p = guide.degree;
            std::vector<double> t{0.0};
            for (size_t k = 1; k + 1 < n; ++k) {
                const Vector3 x = PointOf(net.vertices[k][j]);
                std::optional<double> at;
                for (size_t i = p + 1; i + p + 1 < guide.knots.size() && !at; ++i)
                    if (guide.knots[i] != guide.knots[i - 1] && guide.knots[i] > t.back() && guide.poles[i - 1] == x &&
                        (size_t)std::count(guide.knots.begin(), guide.knots.end(), guide.knots[i]) >= p)
                        at = guide.knots[i];
                if (!at)
                    for (const double r : Skin::PlaneCrossings(guide, net.PlaneOf(k).Origin(), net.PlaneOf(k).Normal()))
                        if (!at && r > t.back() && r < 1.0 && guide.At(r) == x)
                            at = r;
                if (!at)
                    throw std::invalid_argument(call + "(guides): guide " + std::to_string(g + 1) + " does not cross section " + std::to_string(k + 1) +
                                                " at its coupled vertex; a guide crossing a section inside an edge or at another vertex is not built yet");
                t.push_back(*at);
            }
            t.push_back(1.0);
            return t;
        }

        // a rational guide times one polynomial m, 1 at the sections: the same curve, its weight level at an end that has
        // conditions (the net's rows there carry the section's weight): m' = -w' / w, and for order 2 m'' = (2 w'^2 / w - w'') / w.
        // m a quintic on the first and the last stretch between sections (1, level and unbent at the inner section), else 1
        Curve<double, Vector3> Ruling::LevelAtEnds(const Curve<double, Vector3> &guide, const std::vector<double> &v, const std::array<size_t, 2> &orders, size_t g) const {
            Curve<double, Vector3> w = guide;
            w.weights.clear();
            for (size_t k = 0; k < w.poles.size(); ++k)
                w.poles[k] = {guide.weights[k], 0.0, 0.0};
            struct Hermite {
                double slope = 0.0, bend = 0.0;
            };
            std::array<Hermite, 2> at;
            for (size_t e = 0; e < 2; ++e) {
                if (orders[e] == 0)
                    continue;
                const double u = e == 0 ? 0.0 : 1.0, w0 = w.At(u).x, w1 = w.At(u, 1).x, w2 = w.At(u, 2).x;
                at[e] = {-w1 / w0, orders[e] == 2 ? (2.0 * w1 * w1 / w0 - w2) / w0 : 0.0};
            }
            const auto quintic = [](const Hermite &a, const Hermite &b, double h) {
                return Bezier<double>{{1.0, 1.0 + a.slope * h / 5.0, 1.0 + 2.0 * a.slope * h / 5.0 + a.bend * h * h / 20.0, 1.0 - 2.0 * b.slope * h / 5.0 + b.bend * h * h / 20.0,
                                       1.0 - b.slope * h / 5.0, 1.0}};
            };
            std::vector<double> breaks = v;
            for (const double t : guide.knots)
                breaks.push_back(t);
            std::sort(breaks.begin(), breaks.end());
            breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());
            std::vector<Bezier<Homogeneous>> pieces = BezierPieces(guide, breaks);
            const size_t n = v.size();
            for (size_t m = 0; m < pieces.size(); ++m) {
                const bool isFirst = breaks[m] < v[1], isLast = breaks[m] >= v[n - 2];
                Bezier<double> factor{{1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};
                if (isFirst || isLast) {
                    const double from = isFirst ? 0.0 : v[n - 2], to = isLast ? 1.0 : v[1], h = to - from;
                    factor = quintic(isFirst ? at[0] : Hermite{}, isLast ? at[1] : Hermite{}, h).Part((breaks[m] - from) / h, breaks[m + 1] == to ? 1.0 : (breaks[m + 1] - from) / h);
                }
                if (std::ranges::any_of(factor.poles, [](double x) { return !(x > 0.0); }))
                    throw std::invalid_argument(call + "(guides): the weights of guide " + std::to_string(g + 1) + " change too fast at the face it leaves (a long arc); split it at a "
                                                "section, or give it as a spline");
                pieces[m] = pieces[m].Times(factor, [](const Homogeneous &p, double x) { return p * x; });
            }
            return Assembled(pieces, breaks, true);
        }

        // the guide leaves in the face's tangent plane and, for curvature, bends as the face does along it
        void Ruling::CheckGuide(const LoftEnd &end, const Curve<double, Vector3> &section, bool isLast, const Curve<double, Vector3> &guide, bool isAtEnd, size_t g) const {
            const LoftEnd on = OnSegment(end, section, call);
            const double u = isLast ? section.Last() : section.First(), t = isAtEnd ? 1.0 : 0.0;
            const Vector3 p = section.At(u), n = Normalized(Normal(on.support, ToUV(on.support, p))), d1 = guide.At(t, 1), d2 = guide.At(t, 2), d = Normalized(d1);
            const std::string named = call + "(guides): guide " + std::to_string(g + 1);
            const double sine = std::abs(Dot(d, n));
            if (sine > end.miss)
                throw std::invalid_argument(named + " leaves " + on.face + " at " + NumberText(std::asin(std::min(1.0, sine)) * 180.0 / std::numbers::pi, 3) +
                                            " degrees to its tangent plane; a guide that ends on a face with a continuity must be tangent to it");
            if (Norm(Cross(d, Normalized(section.At(u, 1)))) <= end.miss)
                throw std::invalid_argument(named + " leaves " + on.face + " along the section, so the surface would fold there; give a guide that crosses the section");
            if (end.order < 2)
                return;
            const double wanted = Dot(NormalCurvature(on.support, p, d), n), found = Dot(d2, n) / Dot(d1, d1);
            if (std::abs(found - wanted) > end.miss * std::max(std::abs(wanted), 1.0 / Norm(guide.poles.back() - guide.poles.front())))
                throw std::invalid_argument(named + " bends by " + NumberText(found, 3) + " (1 / length) where it leaves " + on.face + ", which bends by " + NumberText(wanted, 3) +
                                            "; with px.Curvature a guide bends as the face does");
        }

        // the rows of segment j's ends: across the section (D unit, T its unit tangent, both in the face's tangent plane) the
        // derivative a D + b T, at a guided column the guide's own, else tension times the length along D, linear between; the
        // column's pole is the guide's derivative itself, so the Gordon sum's guides and columns cancel in these rows and the
        // skin's row is the surface's
        std::array<Skin::End, 2> Ruling::GuidedEnds(const std::array<LoftEnd, 2> &ends, const LoftNet &net, const std::vector<std::vector<Curve<double, Vector3>>> &nets,
                                                    const std::array<std::vector<std::vector<CrossRow>>, 2> &rows, const Guides &guides, double length, size_t j) const {
            std::array<Skin::End, 2> out;
            for (size_t e = 0; e < 2; ++e) {
                out[e].order = ends[e].order;
                if (ends[e].order == 0)
                    continue;
                const Curve<double, Vector3> &c = nets[j][e == 0 ? 0 : net.Count() - 1];
                const LoftEnd on = OnSegment(ends[e], c, call);
                const std::vector<double> xi = Greville(c);
                const double inwards = e == 0 ? 1.0 : -1.0, t = e == 0 ? 0.0 : 1.0;
                const size_t last = xi.size() - 1;
                std::array<Vector3, 2> first, second;
                std::array<std::array<double, 4>, 2> along;
                const auto frameAt = [&](size_t k) {
                    const Vector3 T = Normalized(c.At(c.First() + (c.Last() - c.First()) * xi[k], 1)), d = rows[e][j][k].d;
                    return std::array<Vector3, 2>{Normalized(d - T * Dot(d, T)), T};
                };
                for (size_t k = 0; k < 2; ++k) {
                    const std::optional<Curve<double, Vector3>> &g = guides[(j + k) % net.points];
                    const std::array<Vector3, 2> frame = frameAt(k == 0 ? 0 : last);
                    first[k] = g ? g->At(t, 1) * inwards : frame[0] * (ends[e].tension * length);
                    second[k] = g && ends[e].order == 2 ? g->At(t, 2) : Vector3{};
                    along[k] = {Dot(first[k], frame[0]), Dot(first[k], frame[1]), Dot(second[k], frame[0]), Dot(second[k], frame[1])};
                }
                for (size_t k = 0; k <= last; ++k) {
                    const std::array<Vector3, 2> frame = frameAt(k);
                    std::array<double, 4> a;
                    for (size_t i = 0; i < 4; ++i)
                        a[i] = along[0][i] * (1.0 - xi[k]) + along[1][i] * xi[k];
                    const bool isGuided = (k == 0 && guides[j]) || (k == last && guides[(j + 1) % net.points]);
                    const Vector3 d = isGuided ? first[k == 0 ? 0 : 1] : frame[0] * a[0] + frame[1] * a[1];
                    out[e].d1.push_back(d);
                    if (ends[e].order < 2)
                        continue;
                    const Vector3 p = c.At(c.First() + (c.Last() - c.First()) * xi[k]);
                    out[e].d2.push_back(isGuided ? second[k == 0 ? 0 : 1] : frame[0] * a[2] + frame[1] * a[3] + NormalCurvature(on.support, p, Normalized(d)) * Dot(d, d));
                }
            }
            return out;
        }

        // the segments' skins with their ends' conditions, the sections' spans halved until the tangent planes (and curvatures) are
        // proven met as `Smooth` does
        std::vector<BSplineMap> Ruling::SkinnedToFaces(const LoftNet &net, std::vector<std::vector<Curve<double, Vector3>>> &nets, const std::vector<double> &v, const Guides &guides,
                                                       const std::vector<size_t> &named, const std::array<LoftEnd, 2> &ends) const {
            const size_t n = net.Count(), segments = net.segments, most = ends[0].order == 2 || ends[1].order == 2 ? 9 : 7;
            const double tangent = ends[0].order > 0 ? ends[0].miss : ends[1].miss, length = Skin(nets, 0, 0, call).Length();
            for (size_t e = 0; e < 2; ++e)
                for (size_t j = 0; j < segments && ends[e].order > 0; ++j)
                    for (const size_t k : {(size_t)0, (size_t)1})
                        if (const size_t at = (j + k) % net.points; guides[at])
                            CheckGuide(ends[e], nets[j][e == 0 ? 0 : n - 1], k == 1, *guides[at], e == 1, named[at]);
            const Skin skin(v, call, ends[0].order, ends[1].order);
            for (size_t attempt = 0;; ++attempt) {
                std::array<std::vector<std::vector<CrossRow>>, 2> rows;
                for (size_t e = 0; e < 2; ++e) {
                    if (ends[e].order == 0)
                        continue;
                    const size_t i = e == 0 ? 0 : n - 1;
                    bool isGeneral = false;
                    rows[e] = IsOfLines(net, i) ? Crosses(ends[e], net, nets, e, isGeneral, nullptr) : GeneralRows(ends[e], nets, i, e == 0 ? 1 : n - 2, net.isClosed, call);
                }
                double miss = 0.0, bend = 0.0;
                std::vector<BSplineMap> out;
                for (size_t j = 0; j < segments; ++j) {
                    const std::array<Skin::End, 2> conditions = GuidedEnds(ends, net, nets, rows, guides, length, j);
                    for (size_t e = 0; e < 2; ++e) {
                        if (ends[e].order == 0)
                            continue;
                        const Curve<double, Vector3> &section = nets[j][e == 0 ? 0 : n - 1];
                        const LoftEnd on = OnSegment(ends[e], section, call);
                        const std::optional<double> proven = ProvenMiss(on, section, conditions[e].d1);
                        if (!proven)
                            throw std::invalid_argument(call + "(" + on.face + "): the tangent plane along a section is not proven on a fillet's surface; loft to another face");
                        miss = std::max(miss, *proven);
                        if (ends[e].order == 2) {
                            std::vector<CrossRow> bends;
                            for (size_t k = 0; k < conditions[e].d1.size(); ++k)
                                bends.push_back({conditions[e].d1[k], conditions[e].d2[k] * (1.0 / Dot(conditions[e].d1[k], conditions[e].d1[k]))});
                            bend = std::max(bend, CurvatureMiss(on, section, conditions[e], bends, length, call));
                        }
                    }
                    out.push_back(skin.Map(nets[j], conditions, false));
                }
                if (miss <= tangent && bend <= tangent)
                    return out;
                if (attempt == most)
                    throw std::invalid_argument(call + "(guides): the " + (miss <= tangent ? std::string("curvature") : std::string("tangent plane")) + " of the end faces is met within " +
                                                NumberText(std::max(miss, bend), 3) + " after " + std::to_string(most) + " halvings of the sections' spans, more than " +
                                                NumberText(tangent, 3) + "; give guides that leave the faces more alike, or sections that follow them more closely");
                for (std::vector<Curve<double, Vector3>> &cs : nets)
                    Halved(cs);
            }
        }

        // the Gordon sum over three sections or more: the sections' V the mean of the guides' crossing
        // fractions, a guide crossing elsewhere moved onto them exactly (`Reparametrisation`); per segment S = Ss + Sg - T in
        // homogeneous coordinates in one tensor space (`Matched`): Ss the sections' skin at those V, Sg the segment's border
        // guides (the skin's own border column where none runs) blended linearly across, T the skin's border columns blended
        // likewise, by the Greville abscissae; one constant per guide makes its weights the sections' where they meet, else
        // refused; every section and guide checked against the result
        void Ruling::Network(const LoftNet &net, const std::vector<Curve<double, Vector3>> &guides, const std::array<LoftEnd, 2> &ends) {
            const size_t n = net.Count(), points = net.points, segments = net.segments;
            std::vector<size_t> named;
            const std::vector<std::optional<Curve<double, Vector3>>> along = Along(net, guides, named);
            std::vector<std::vector<double>> t(points);
            std::vector<double> v(n, 0.0);
            size_t count = 0;
            for (size_t j = 0; j < points; ++j)
                if (along[j]) {
                    t[j] = Crossings(net, *along[j], j, named[j]);
                    ++count;
                    for (size_t k = 1; k + 1 < n; ++k)
                        v[k] += t[j][k];
                }
            for (size_t k = 1; k + 1 < n; ++k)
                v[k] /= (double)count;
            v[n - 1] = 1.0;
            std::vector<std::optional<Reparametrisation>> moved(points);
            std::vector<std::optional<Curve<double, Vector3>>> composed(points);
            for (size_t j = 0; j < points; ++j) {
                if (!along[j])
                    continue;
                if (t[j] == v) {
                    composed[j] = *along[j];
                    continue;
                }
                std::vector<Vector3> at;
                for (size_t k = 0; k < n; ++k)
                    at.push_back(PointOf(net.vertices[k][j]));
                moved[j].emplace(*along[j], v, t[j], at, "guide " + std::to_string(named[j] + 1), call);
                composed[j] = moved[j]->Composed();
            }
            for (size_t j = 0; j < points; ++j)
                if (composed[j] && !composed[j]->weights.empty() && (ends[0].order > 0 || ends[1].order > 0))
                    composed[j] = LevelAtEnds(*composed[j], v, {ends[0].order, ends[1].order}, named[j]);
            std::vector<std::vector<Curve<double, Vector3>>> nets = Sections(net);
            const std::vector<BSplineMap> ss = ends[0].order > 0 || ends[1].order > 0 ? SkinnedToFaces(net, nets, v, composed, named, ends) : [&] {
                const Skin skin(v, call);
                std::vector<BSplineMap> out;
                for (size_t j = 0; j < segments; ++j)
                    out.push_back(skin.Map(nets[j], {}, false));
                return out;
            }();
            const auto columnOf = [](const BSplineMap &map, size_t i) {
                const size_t m = map.VCount();
                Curve<double, Vector3> c;
                c.degree = map.vDegree;
                c.knots = map.vKnots;
                c.poles.assign(map.poles.begin() + (std::ptrdiff_t)(i * m), map.poles.begin() + (std::ptrdiff_t)((i + 1) * m));
                if (!map.weights.empty())
                    c.weights.assign(map.weights.begin() + (std::ptrdiff_t)(i * m), map.weights.begin() + (std::ptrdiff_t)((i + 1) * m));
                return c;
            };
            const auto weightAt = [](const Curve<double, Vector3> &c, double x) {
                if (c.weights.empty())
                    return 1.0;
                const size_t span = FindSpan(c.knots, c.degree, c.poles.size(), x);
                const std::vector<std::vector<double>> basis = BasisDerivatives(c.knots, c.degree, span, x, 0);
                double w = 0.0;
                for (size_t k = 0; k <= c.degree; ++k)
                    w += c.weights[span - c.degree + k] * basis[0][k];
                return w;
            };
            std::vector<std::optional<uint32_t>> columns;
            for (size_t j = 0; j < points; ++j) {
                const BSplineMap &map = j < segments ? ss[j] : ss[segments - 1];
                columns.push_back(AddEdge(FreeSpline3d{composed[j] ? *composed[j] : columnOf(map, j < segments ? 0 : map.UCount() - 1)}, net.vertices[0][j],
                                          net.vertices[n - 1][j], net.CornersAcross(j)));
            }
            for (size_t j = 0; j < segments; ++j) {
                const BSplineMap &s0 = ss[j];
                const size_t nu = s0.UCount();
                std::vector<Curve<double, Vector3>> cs;
                for (size_t i = 0; i < nu; ++i)
                    cs.push_back(columnOf(s0, i));
                for (size_t e = 0; e < 2; ++e) {
                    const size_t c = (j + e) % points;
                    if (!composed[c]) {
                        cs.push_back(cs[e == 0 ? 0 : nu - 1]);
                        continue;
                    }
                    Curve<double, Vector3> g = *composed[c];
                    const auto cornerOf = [&](size_t k) {
                        const Curve<double, Vector3> &x = nets[j][k];
                        return x.weights.empty() ? 1.0 : e == 0 ? x.weights.front() : x.weights.back();
                    };
                    if (!g.weights.empty() || !nets[j][0].weights.empty()) {
                        const double scale = cornerOf(0) / weightAt(g, 0.0);
                        for (size_t k = 0; k < n; ++k)
                            if (weightAt(g, v[k]) * scale != cornerOf(k))
                                throw std::invalid_argument(call + "(guides): the weights of the sections and the guides do not agree where they meet (rational curves); "
                                                            "such a network is not built yet");
                        if (g.weights.empty())
                            g.weights.assign(g.poles.size(), 1.0);
                        for (double &w : g.weights)
                            w *= scale;
                    }
                    cs.push_back(std::move(g));
                }
                Matched(cs);
                const size_t m = cs[0].poles.size();
                const bool isRational = !cs[0].weights.empty();
                std::vector<double> xi;
                for (size_t i = 0; i < nu; ++i) {
                    double sum = 0.0;
                    for (size_t k = 1; k <= s0.uDegree; ++k)
                        sum += s0.uKnots[i + k];
                    xi.push_back(sum / (double)s0.uDegree);
                }
                const auto homogeneous = [&](size_t c, size_t k) {
                    const double w = isRational ? cs[c].weights[k] : 1.0;
                    return std::pair{cs[c].poles[k] * w, w};
                };
                std::vector<Vector3> poles(nu * m);
                std::vector<double> weights(isRational ? nu * m : 0);
                for (size_t i = 0; i < nu; ++i)
                    for (size_t k = 0; k < m; ++k) {
                        const double s = xi[i];
                        auto [p, w] = homogeneous(i, k);
                        const auto [g0, w0] = homogeneous(nu, k);
                        const auto [g1, w1] = homogeneous(nu + 1, k);
                        const auto [t0, u0] = homogeneous(0, k);
                        const auto [t1, u1] = homogeneous(nu - 1, k);
                        if (k > 0 && k + 1 < m) {
                            if (i == 0 || i + 1 == nu) {
                                p = i == 0 ? g0 : g1;
                                w = i == 0 ? w0 : w1;
                            } else {
                                p = p + g0 * (1.0 - s) + g1 * s - (t0 * (1.0 - s) + t1 * s);
                                w = w + w0 * (1.0 - s) + w1 * s - (u0 * (1.0 - s) + u1 * s);
                            }
                        }
                        if (!(w > 0.0))
                            throw std::invalid_argument(call + "(guides): the surface through the sections and the guides gets weights zero or negative; "
                                                        "give guides whose weights change less");
                        poles[i * m + k] = p * (1.0 / w);
                        if (isRational)
                            weights[i * m + k] = w;
                    }
                BSplineMap map(s0.uDegree, cs[0].degree, s0.uKnots, cs[0].knots, std::move(poles), std::move(weights), net.isClosed && segments == 1, false);
                Skin::CheckUnfolded(map, v, {net.chains[0].empty(), net.chains[n - 1].empty()}, call);
                for (size_t k = 0; k < n; ++k)
                    Skin::CheckMeets(map, true, v[k], nets[j][k], nullptr, "section " + std::to_string(k + 1), call);
                for (size_t e = 0; e < 2; ++e) {
                    const size_t c = (j + e) % points;
                    if (along[c])
                        Skin::CheckMeets(map, false, e == 0 ? map.uKnots.front() : map.uKnots.back(), *along[c], moved[c] ? &*moved[c] : nullptr,
                                         "guide " + std::to_string(named[c] + 1), call);
                }
                Net(std::move(map), net.Low(0, j), net.Low(n - 1, j), columns[j], columns[(j + 1) % points], net.PropsAcross(j), false);
            }
        }
    }

    // a pad's order: the start cap, the sides in the profile's edge order, the end cap; from start to end along the
    // plane's normal, the start cap first either way. With carriesProps px3.Pad's properties: a side face takes its
    // profile edge's, a side edge its profile vertex's, the caps the profile's colour and maxh, the solid its name, maxh
    // and colour
    Shape3d ExtrudedSolid(const Face &profile, const AxisSystem &plane, double end, double start, bool carriesProps) {
        Extrusion e(plane, end, start, carriesProps, "ExtrudedSolid");
        for (const Wire &loop : profile.Loops())
            e.Add(loop);
        return std::move(e).Solid(carriesProps ? profile.Props() : nullptr);
    }

    // px3's prism along a dir tilted from the profile's normal: the profile moved by from, extruded by to - from
    Shape3d SlantedSolid(const Face &profile, const Vector3 &from, const Vector3 &to) {
        AxisSystem base = profile.Axes();
        base.Translate(from);
        Extrusion e(base, to - from, std::nullopt, "ExtrudedSolid");
        for (const Wire &loop : profile.Loops())
            e.Add(loop);
        return std::move(e).Solid(profile.Props());
    }

    Shape3d ExtrudedSurface(const Wire &wire, const AxisSystem &plane, double end, double start, const std::string &call) {
        Extrusion e(plane, end, start, true, call);
        e.Add(wire);
        return std::move(e).Surface();
    }

    Shape3d ExtrudedEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, double end, double start, const std::string &call) {
        Extrusion e(plane, end, start, true, call);
        e.Post(point, props);
        return std::move(e).Curves();
    }

    // px3's box (OCC's wedge): a pad's faces and edges, but its bottom loop runs from the -x side clockwise seen from
    // above and its sides' loops start where the wedge meets its first new edge
    Shape3d BoxSolid(const AxisSystem &corner, double l, double w, double h) {
        if (!(l > 0.0 && w > 0.0 && h > 0.0))
            throw std::invalid_argument("BoxSolid: the three sizes must be positive");
        const AxisSystem bottom(corner.Origin(), corner.Normal() * -1.0, corner.YDirection()), top(corner.Origin() + corner.Normal() * h, corner.Normal(), corner.XDirection());
        const std::array<Vertex, 4> p{{{0.0, 0.0}, {l, 0.0}, {l, w}, {0.0, w}}};
        // the sides' loops from the bottom edge on -y, the top edge elsewhere
        constexpr std::array<size_t, 4> starts{1, 3, 3, 3};
        Shape3d shape;
        std::array<uint32_t, 4> below{}, above{}, post{};
        for (size_t k = 0; k < 4; ++k) {
            below[k] = shape.AddVertex(corner.ToXYZ(p[k]));
            above[k] = shape.AddVertex(top.ToXYZ(p[k]));
            post[k] = shape.Add(Edge3d{FreeLine(corner.ToXYZ(p[k]), top.ToXYZ(p[k])), below[k], above[k]});
        }
        std::vector<Edge> lows, highs;
        std::vector<Face> sides;
        std::vector<SurfaceMap> maps;
        for (size_t k = 0; k < 4; ++k) {
            const size_t next = (k + 1) % 4;
            const Line under({p[k].y, p[k].x}, {p[next].y, p[next].x});
            const uint32_t low = shape.Add(Edge3d{On(bottom, under), below[k], below[next]}), high = shape.Add(Edge3d{On(top, Line(p[k], p[next])), above[k], above[next]});
            lows.insert(lows.begin(), Linked(ReversedOf(Edge(under)), low));
            highs.push_back(Linked(Line(p[k], p[next]), high));
            Side s = SideOf(Line(p[k], p[next]), corner, h, false, low, high, post[k], post[next]);
            maps.push_back(std::move(s.map));
            sides.push_back(StartedAt(s.domain, starts[k]));
        }
        Shell3d shell;
        shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{bottom}, Domain(lows))), false});
        for (size_t k = 0; k < 4; ++k)
            shell.faces.push_back({shape.AddFace(Face3d(std::move(maps[k]), std::move(sides[k]))), false});
        shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{top}, Domain(highs))), false});
        shape.AddSolid(Solid3d{{{shape.AddShell(std::move(shell)), false}}});
        return InTraversalOrder(shape);
    }

    Shape3d PlaneSheet(const AxisSystem &plane, double size) {
        const double h = 0.5 * size;
        const std::array<Vertex, 4> p{{{-h, -h}, {h, -h}, {h, h}, {-h, h}}};
        Shape3d shape;
        std::array<uint32_t, 4> at{};
        for (size_t k = 0; k < 4; ++k)
            at[k] = shape.AddVertex(plane.ToXYZ(p[k]));
        std::vector<Edge> loop;
        for (size_t k = 0; k < 4; ++k) {
            const Line side(p[k], p[(k + 1) % 4]);
            loop.push_back(Linked(side, shape.Add(Edge3d{On(plane, side), at[k], at[(k + 1) % 4]})));
        }
        Shell3d shell;
        shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{plane}, Domain(loop))), false});
        shape.AddShell(std::move(shell));
        return shape;
    }

    // px3's cylinder: a pad's of a circle, its side's loop from the top circle
    Shape3d CylinderSolid(const AxisSystem &base, double radius, double height, double degrees) {
        if (!(radius > 0.0 && height > 0.0))
            throw std::invalid_argument("CylinderSolid: the radius and the height must be positive");
        if (degrees < 360.0)
            return Turned(Polygon({{0.0, 0.0}, {radius, 0.0}, {radius, height}, {0.0, height}}), base, degrees, "CylinderSolid");
        const AxisSystem top(base.Origin() + base.Normal() * height, base.Normal(), base.XDirection());
        const Circle c({0.0, 0.0}, radius);
        Shape3d shape;
        const uint32_t v0 = shape.AddVertex(base.ToXYZ(c.Start())), v1 = shape.AddVertex(top.ToXYZ(c.Start()));
        const uint32_t seam = shape.Add(Edge3d{FreeLine(base.ToXYZ(c.Start()), top.ToXYZ(c.Start())), v0, v1});
        const uint32_t e0 = shape.Add(Edge3d{On(base, c), v0, v0}), e1 = shape.Add(Edge3d{On(top, c), v1, v1});
        Side side = SideOf(c, base, height, false, e0, e1, seam, seam);
        Shell3d shell;
        shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{base}, Domain({Linked(c, e0)}))), true});
        shell.faces.push_back({shape.AddFace(Face3d(std::move(side.map), StartedAt(side.domain, 3))), side.isReversed});
        shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{top}, Domain({Linked(c, e1)}))), false});
        shape.AddSolid(Solid3d{{{shape.AddShell(std::move(shell)), false}}});
        return InTraversalOrder(shape);
    }

    // its (u, v) a rectangle: the two poles whole lines, the seam at both ends of the turn; counterclockwise from the
    // north pole
    Shape3d SphereSolid(const AxisSystem &frame, double radius, double degrees) {
        if (!(radius > 0.0))
            throw std::invalid_argument("SphereSolid: the radius must be positive");
        if (degrees < 360.0) {
            const Vertex south{0.0, -radius}, north{0.0, radius};
            return Turned({Arc(south, north, {0.0, 0.0}, true), Line(north, south)}, frame, degrees, "SphereSolid");
        }
        const SphereMap map{frame, radius};
        const double turn = 2.0 * std::numbers::pi * radius, pole = 0.5 * std::numbers::pi * radius;
        const Line seam({0.0, -pole}, {0.0, pole});
        Shape3d shape;
        const uint32_t south = shape.AddVertex(frame.Origin() - frame.Normal() * radius), north = shape.AddVertex(frame.Origin() + frame.Normal() * radius);
        const uint32_t e = shape.Add(Edge3d{Line3d{map, seam}, south, north});
        Shell3d shell;
        shell.faces.push_back({shape.AddFace(Face3d(map, Domain({Line({turn, pole}, {0.0, pole}), Linked(ReversedOf(Edge(seam)), e), Line({0.0, -pole}, {turn, -pole}),
                                                                 Linked(Line({turn, -pole}, {turn, pole}), e)}))),
                               false});
        shape.AddSolid(Solid3d{{{shape.AddShell(std::move(shell)), false}}});
        return InTraversalOrder(shape);
    }

    // a cone's (u, v) is its unrolled sector about the apex: the slant length from it, a turn about the axis 2 pi sin(half
    // angle) clockwise; the map's own normal runs from the apex towards the wider circle. A radius 0 is the apex: a
    // vertex the sector runs into, no circle and no cap there. Bottom, side, top; the side from the top circle, from the
    // tip where the top is one, as px3's (OCC's) loop starts at the tip's degenerated edge
    Shape3d ConeSolid(const AxisSystem &base, double baseRadius, double topRadius, double height, double degrees) {
        if (!(baseRadius >= 0.0 && topRadius >= 0.0 && height > 0.0) || baseRadius == topRadius)
            throw std::invalid_argument("ConeSolid: two different radii, neither negative, and a positive height");
        if (degrees < 360.0) {
            std::vector<Vertex> half{{0.0, 0.0}};
            if (baseRadius > 0.0)
                half.push_back({baseRadius, 0.0});
            if (topRadius > 0.0)
                half.push_back({topRadius, height});
            half.push_back({0.0, height});
            return Turned(Polygon(half), base, degrees, "ConeSolid");
        }
        const double slope = std::abs(baseRadius - topRadius) / height, halfAngle = std::atan(slope), sine = std::sin(halfAngle);
        const AxisSystem top(base.Origin() + base.Normal() * height, base.Normal(), base.XDirection());
        const AxisSystem apex = baseRadius > topRadius ? AxisSystem(base.Origin() + base.Normal() * (baseRadius / slope), base.Normal() * -1.0, base.XDirection())
                                                       : AxisSystem(base.Origin() - base.Normal() * (baseRadius / slope), base.Normal(), base.XDirection());
        const ConeMap map{apex, halfAngle};
        const double low = baseRadius / sine, high = topRadius / sine, turn = 2.0 * std::numbers::pi * sine;
        const Vertex around{std::cos(turn), -std::sin(turn)};
        const Line seam({low, 0.0}, {high, 0.0});
        Shape3d shape;
        const uint32_t v0 = shape.AddVertex(baseRadius > 0.0 ? base.ToXYZ({baseRadius, 0.0}) : apex.Origin());
        const uint32_t v1 = shape.AddVertex(topRadius > 0.0 ? top.ToXYZ({topRadius, 0.0}) : apex.Origin());
        std::optional<uint32_t> e0, e1;
        if (baseRadius > 0.0)
            e0 = shape.Add(Edge3d{Circle3d{PlaneMap{base}, Circle({0.0, 0.0}, baseRadius)}, v0, v0});
        if (topRadius > 0.0)
            e1 = shape.Add(Edge3d{Circle3d{PlaneMap{top}, Circle({0.0, 0.0}, topRadius)}, v1, v1});
        const uint32_t e2 = shape.Add(Edge3d{Line3d{map, seam}, v0, v1});
        Shell3d shell;
        if (e0)
            shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{base}, Domain({Linked(Circle({0.0, 0.0}, baseRadius), *e0)}))), true});
        std::vector<Edge> side = Sector(low, high, around, e2, e2, e0, e1, true);
        if (!e1)
            std::rotate(side.begin(), side.end() - 1, side.end());
        shell.faces.push_back({shape.AddFace(Face3d(map, Domain(side))), false});
        if (e1)
            shell.faces.push_back({shape.AddFace(Face3d(PlaneMap{top}, Domain({Linked(Circle({0.0, 0.0}, topRadius), *e1)}))), false});
        shape.AddSolid(Solid3d{{{shape.AddShell(std::move(shell)), false}}});
        return InTraversalOrder(shape);
    }

    Shape3d TorusSolid(const AxisSystem &frame, double radius, double tubeRadius, double degrees) {
        if (!(tubeRadius > 0.0 && radius > tubeRadius))
            throw std::invalid_argument("TorusSolid: the tube's radius must be positive and below the torus's");
        return Turned({Circle({radius, 0.0}, tubeRadius)}, frame, degrees, "TorusSolid");
    }

    // the -y side extruded against its normal; its faces in a box's order: bottom, -y, +x, +y, -x, top
    Shape3d WedgeSolid(const AxisSystem &corner, double l, double w, double h, double topLength) {
        if (!(l > 0.0 && w > 0.0 && h > 0.0 && topLength >= 0.0))
            throw std::invalid_argument("WedgeSolid: the three sizes must be positive, the top's length at least 0");
        std::vector<Vertex> side{{0.0, 0.0}, {l, 0.0}, {topLength, h}};
        if (topLength > 0.0)
            side.push_back({0.0, h});
        const Shape3d s = ExtrudedSolid(Domain(Polygon(side)), AxisSystem(corner.Origin(), corner.YDirection() * -1.0, corner.XDirection()), -w);
        return InFaceOrder(s, topLength > 0.0 ? std::vector<uint32_t>{1, 0, 2, 5, 4, 3} : std::vector<uint32_t>{1, 0, 2, 4, 3});
    }

    Shape3d RevolvedSolid(const Face &profile, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection, double degrees, bool carriesProps,
                          const std::string &call) {
        const WireList loops = profile.Loops();
        Revolution r(loops, {}, plane, axisPoint, axisDirection, degrees, carriesProps, call);
        for (const Wire &loop : loops)
            r.Add(loop);
        return std::move(r).Solid(carriesProps ? profile.Props() : nullptr);
    }

    Shape3d RevolvedSurface(const Wire &wire, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection, double degrees, const std::string &call) {
        WireList loops;
        loops.push_back(wire);
        Revolution r(loops, {}, plane, axisPoint, axisDirection, degrees, true, call);
        r.Add(wire);
        return std::move(r).Surface();
    }

    Shape3d RevolvedSolid(const Face &profile, const AxisSystem &plane, const Axis &axis, double degrees, bool carriesProps, const std::string &call) {
        const WireList loops = profile.Loops();
        Revolution r(loops, {}, plane, plane.ToHV(axis.origin), {Dot(axis.direction, plane.XDirection()), Dot(axis.direction, plane.YDirection())}, degrees, carriesProps,
                     call, axis);
        for (const Wire &loop : loops)
            r.Add(loop);
        return std::move(r).Solid(carriesProps ? profile.Props() : nullptr);
    }

    Shape3d RevolvedSurface(const Wire &wire, const AxisSystem &plane, const Axis &axis, double degrees, const std::string &call) {
        WireList loops;
        loops.push_back(wire);
        Revolution r(loops, {}, plane, plane.ToHV(axis.origin), {Dot(axis.direction, plane.XDirection()), Dot(axis.direction, plane.YDirection())}, degrees, true, call,
                     axis);
        r.Add(wire);
        return std::move(r).Surface();
    }

    // per edge first in the plane through the axis or a plane beside it (a line on the plane that runs along the axis), so its
    // plain kind; the pieces sewn at their circles
    Shape3d RevolvedChain(const Shape3d &chain, const Axis &given, double degrees, const std::string &call) {
        const Axis axis{given.origin, Normalized(given.direction)};
        std::optional<Shape3d> all;
        for (uint32_t k = 0; k < (uint32_t)chain.Edges().size(); ++k) {
            const Edge3d &e = chain.Edges()[k];
            const std::array<Vector3, 2> ends{chain.Vertices()[e.start].point, chain.Vertices()[e.end].point};
            const std::optional<Curve<double, Vector3>> c = SpaceCurve(e, ends);
            if (!c)
                throw std::invalid_argument(call + "(profile): a curve on a fillet's surface is not swept yet");
            std::optional<Wire> flat;
            bool isSquare = false;
            if (e.IsLine()) {
                const Vector3 t = ends[1] - ends[0], off = ends[0] - axis.origin, across = Cross(axis.direction, t);
                const Vector3 normal = Norm(across) > 0.0 ? across : Cross(axis.direction, off);
                if (!(Norm(normal) > 0.0))
                    throw std::invalid_argument(call + "(profile): an edge lies on the axis, so it would turn into itself; leave it out");
                const AxisSystem plane(ends[0], Normalized(normal), axis.direction);
                flat.emplace(plane);
                Edge line = Line({0.0, 0.0}, plane.ToHV(ends[1]));
                SetProps(line, Carried(e.props));
                flat->Add(line);
            } else {
                flat = FlatWireOf(CurvesOf(chain, {k}));
                isSquare = flat && Cross(flat->Axes().Normal(), axis.direction) == Vector3{};
            }
            Shape3d piece;
            if (flat && !isSquare) {
                const AxisSystem plane = flat->Axes();
                const bool isInPlane = std::abs(Dot(axis.direction, plane.Normal())) <= 1e-9 && std::abs(Dot(axis.origin - plane.Origin(), plane.Normal())) <= curveConfusion;
                piece = isInPlane ? RevolvedSurface(*flat, plane, plane.ToHV(axis.origin), {Dot(axis.direction, plane.XDirection()), Dot(axis.direction, plane.YDirection())}, degrees, call)
                                  : RevolvedSurface(*flat, plane, axis, degrees, call);
            } else {
                const AxisSystem beside(axis.origin, Normalized(Cross(axis.direction, std::abs(axis.direction.x) < 0.5 ? Vector3{1.0, 0.0, 0.0} : Vector3{0.0, 1.0, 0.0})), axis.direction);
                Revolution r({}, {}, beside, {0.0, 0.0}, {1.0, 0.0}, degrees, true, call, axis);
                r.AddInSpace(*c, e.props, isSquare);
                piece = std::move(r).Surface();
            }
            all = all ? Sewn(*all, piece) : std::move(piece);
        }
        return *all;
    }

    // the face's properties a's and b's merged, a ruling's those of the two points it joins
    Shape3d RuledSurface(const Edge &a, const AxisSystem &planeA, const Edge &b, const AxisSystem &planeB, const std::string &call) {
        if (std::optional<Shape3d> turned = RevolvedRuling(a, planeA, b, planeB, call))
            return std::move(*turned);
        Ruling r(call);
        std::vector<uint32_t> known;
        const auto vertex = [&](const Vector3 &p) {
            for (const uint32_t v : known)
                if (r.PointOf(v) == p)
                    return v;
            known.push_back(r.AddVertex(p));
            return known.back();
        };
        const auto edge = [&](const Edge &e, const AxisSystem &plane) {
            const uint32_t v0 = vertex(plane.ToXYZ(StartOf(e))), v1 = vertex(plane.ToXYZ(EndOf(e)));
            return r.AddEdge(On(plane, e), v0, v1, Carried(PropsOf(e)));
        };
        const uint32_t low = edge(a, planeA), high = edge(b, planeB);
        const Edge3d bottom = r.Edges()[low], top = r.Edges()[high];
        const Properties ends0 = Carried(MergedProperties(PropsAtEnd(EndsOf(a), false), PropsAtEnd(EndsOf(b), false)));
        const Properties ends1 = Carried(MergedProperties(PropsAtEnd(EndsOf(a), true), PropsAtEnd(EndsOf(b), true)));
        const std::optional<uint32_t> atZero = r.Rule(bottom.start, top.start, ends0);
        const std::optional<uint32_t> atReach = bottom.start == bottom.end && top.start == top.end ? atZero : r.Rule(bottom.end, top.end, ends1);
        const Properties props = Carried(MergedProperties(PropsOf(a), PropsOf(b)));
        const Vector3 a0 = r.PointOf(bottom.start), a1 = r.PointOf(bottom.end), b0 = r.PointOf(top.start), b1 = r.PointOf(top.end);
        if (std::holds_alternative<Line>(a) && std::holds_alternative<Line>(b) && Dot(Cross(a1 - a0, b0 - a0), b1 - a0) == 0.0)
            r.Flat(low, high, atZero, atReach, props, false);
        else
            r.Strip(NurbsOf(a, planeA), NurbsOf(b, planeB), low, high, atZero, atReach, props, false);
        return std::move(r).Surface();
    }

    // the pieces end to end and closing within the points' rounding (else refused naming the piece), each end made the next start
    void CloseEnds(std::vector<Curve<double, Vector3>> &pieces, const std::string &call) {
        double size = 0.0;
        for (const Curve<double, Vector3> &c : pieces)
            size = std::max({size, Norm(c.poles.front()), Norm(c.poles.back())});
        for (size_t k = 0; k < pieces.size(); ++k) {
            const Vector3 &end = pieces[k].poles.back(), &next = pieces[(k + 1) % pieces.size()].poles.front();
            if (!(Norm(end - next) <= ssi::PointRounding(size)))
                throw std::invalid_argument(call + "(boundary): piece " + std::to_string(k + 1) + " ends " + std::to_string(Norm(end - next)) +
                                            " from where piece " + std::to_string((k + 1) % pieces.size() + 1) +
                                            " starts; the pieces must meet end to end and close; reverse or reorder them");
        }
        for (size_t k = 0; k < pieces.size(); ++k)
            pieces[k].poles.back() = pieces[(k + 1) % pieces.size()].poles.front();
    }

    // each edge an equal part of [0, 1], all raised to the highest degree, all rational where one is
    Curve<double, Vector3> JoinedCurveOf(const Wire &wire) {
        const AxisSystem plane = wire.Axes();
        std::vector<Curve<double, Vector3>> cs;
        for (const Edge &e : wire.Edges())
            cs.push_back(NurbsOf(e, plane));
        return JoinedCurveOf(cs);
    }

    Curve<double, Vector3> JoinedCurveOf(const std::vector<Curve<double, Vector3>> &cs) {
        size_t degree = 0;
        bool isRational = false;
        for (const Curve<double, Vector3> &c : cs) {
            degree = std::max(degree, c.degree);
            isRational = isRational || !c.weights.empty();
        }
        Curve<double, Vector3> out;
        // each piece on [0, 1] before its shift by k (a part spline keeps its chord-length parameters)
        for (size_t k = 0; k < cs.size(); ++k) {
            Curve<double, Vector3> c = Unit(cs[k].degree < degree ? cs[k].Elevated(degree - cs[k].degree) : cs[k]);
            if (isRational && c.weights.empty())
                c.weights.assign(c.poles.size(), 1.0);
            c = c.Shifted((double)k);
            out = k == 0 ? c : out.Joined(c);
        }
        for (double &t : out.knots)
            t /= (double)cs.size();
        return out;
    }

    // the sections checked and coupled (`LoftNet`), their vertices and edges made once (an inner section's edges only for
    // the ruled loft: the other lofts' faces run across it, so no face would use them); then ruled (and two sections
    // without ends or guides, the same surface) `Ruling::Ruled`, with guides `Ruling::Gordon`, else `Ruling::Smooth`.
    // With isSolid the start cap first and the end cap last
    namespace {

    // `Loft`, or with a frame given (a sweep's: its two sections the profile and its image at the spine's end) the sections
    // swept along it; carried: the profile's properties for the caps and the solid
    Shape3d LoftAlong(const std::vector<LoftSection> &sections, bool isSolid, LoftCoupling coupling, bool isRuled, const std::array<LoftEnd, 2> &ends,
                      const std::vector<Curve<double, Vector3>> &guides, const std::optional<Wire> &spine, std::span<const SpineFrame> frames, const Properties &carried,
                      bool isMitred, const std::string &call, size_t across = 3, const Shape3d *base = nullptr) {
        const size_t n = sections.size();
        if (n < 2)
            throw std::invalid_argument(call + ": give two sections or more");
        std::vector<std::vector<Edge>> chains(n);
        std::optional<bool> isClosed;
        for (size_t i = 0; i < n; ++i) {
            const Wire *w = std::get_if<Wire>(&sections[i]);
            const Chain3 *space = std::get_if<Chain3>(&sections[i]);
            if (!w && !space) {
                if (i > 0 && i + 1 < n)
                    throw std::invalid_argument(call + ": section " + std::to_string(i + 1) + " is a point; a point can only be the first or the last section");
                continue;
            }
            const bool isLoop = w ? w->IsClosed() : space->IsClosed();
            if (isClosed && *isClosed != isLoop)
                throw std::invalid_argument(call + ": the sections are closed and open mixed; give all closed or all open");
            isClosed = isLoop;
            if (w)
                chains[i] = w->Edges();
            else
                chains[i].assign(space->pieces.size(), Circle({0.0, 0.0}, {1.0, 0.0}, true));
        }
        if (!isClosed)
            throw std::invalid_argument(call + ": the sections are all points");
        if (isSolid && !*isClosed)
            throw std::invalid_argument(call + ": a solid needs closed sections");
        const bool hasEnds = ends[0].order > 0 || ends[1].order > 0;
        if (isRuled && (hasEnds || !guides.empty()))
            throw std::invalid_argument(call + ": a ruled loft joins its sections by straight lines; leave the end continuity and the guides out");
        for (size_t e = 0; e < 2; ++e) {
            if (ends[e].order > 2)
                throw std::invalid_argument(call + "(" + ends[e].face + "): the continuity is 1 (tangent) or 2 (curvature)");
            if (ends[e].order > 0 && chains[e == 0 ? 0 : n - 1].empty())
                throw std::invalid_argument(call + "(" + ends[e].face + "): a point section takes no continuity to a face");
        }
        if (spine) {
            if (isRuled)
                throw std::invalid_argument(call + "(spine): a ruled loft joins its sections by straight lines; leave the spine out");
            if (!guides.empty() || hasEnds)
                throw std::invalid_argument(call + "(spine): a spine with guides or with an end's continuity to a face is not built yet");
            if (chains[0].empty() || chains[n - 1].empty())
                throw std::invalid_argument(call + "(spine): a spine with a point section is not built yet");
        }
        const bool hasSpine = !frames.empty() || (spine && !(spine->Edges().size() == 1 && std::holds_alternative<Line>(spine->Edges()[0])));
        if (!guides.empty()) {
            if (guides.size() < 2)
                throw std::invalid_argument(call + "(guides): give two guides or more; one guide leaves the surface between the sections open");
        }
        std::optional<size_t> count;
        bool isEqual = true;
        for (size_t i = 0; i < n; ++i)
            if (!chains[i].empty()) {
                if (count && chains[i].size() != *count) {
                    if (coupling == LoftCoupling::Vertices)
                        throw std::invalid_argument(call + "(coupling=px3.Vertices): section " + std::to_string(i + 1) + " has " + std::to_string(chains[i].size()) +
                                                    (chains[i].size() == 1 ? " vertex" : " vertices") + ", an earlier section " + std::to_string(*count));
                    isEqual = false;
                }
                count = chains[i].size();
            }
        const bool hasSpace = std::ranges::any_of(sections, [](const LoftSection &x) { return std::holds_alternative<Chain3>(x); });
        if (hasSpace && (coupling == LoftCoupling::Ratio || !isEqual))
            throw std::invalid_argument(call + ": curves in space are coupled vertex to vertex, so give them as many pieces each and px3.Vertices or px.Auto");
        if (coupling == LoftCoupling::Ratio || !isEqual) {
            std::vector<double> all;
            for (const std::vector<Edge> &c : chains)
                if (!c.empty())
                    for (const double f : VertexFractions(c))
                        all.push_back(f);
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            std::optional<size_t> first;
            for (size_t i = 0; i < n; ++i)
                if (!chains[i].empty()) {
                    chains[i] = SplitAt(chains[i], all);
                    if (!first)
                        first = i;
                    else if (chains[i].size() != chains[*first].size())
                        throw std::invalid_argument(call + "(coupling=" + (coupling == LoftCoupling::Ratio ? "px3.Ratio" : "px.Auto") + "): sections " +
                                                    std::to_string(*first + 1) + " and " + std::to_string(i + 1) + " split into " +
                                                    std::to_string(chains[*first].size()) + " and " + std::to_string(chains[i].size()) +
                                                    " edges at the sections' length fractions: two coupled points lie within 1e-9 of the length of each "
                                                    "other without being one; such a loft is not built yet");
                }
        }
        size_t segments = 0;
        for (const std::vector<Edge> &c : chains)
            segments = std::max(segments, c.size());
        const size_t points = *isClosed ? segments : segments + 1;
        Ruling r(call, across, base ? *base : Shape3d{});
        LoftNet net{sections, std::move(chains), std::vector<std::vector<uint32_t>>(n), std::vector<std::vector<uint32_t>>(n), std::vector<std::vector<Properties>>(n),
                    segments, points, *isClosed, isMitred};
        for (size_t i = 0; i < n; ++i) {
            if (const Vector3 *p = std::get_if<Vector3>(&sections[i])) {
                net.vertices[i].assign(points, r.AddVertex(*p));
                net.corners[i].assign(points, nullptr);
                continue;
            }
            if (const std::vector<uint32_t> &given = i == 0 ? ends[0].edges : i + 1 == n ? ends[1].edges : std::vector<uint32_t>{}; !given.empty()) {
                net.edges[i] = given;
                for (size_t j = 0; j < points; ++j) {
                    net.vertices[i].push_back(j < segments ? r.Edges()[given[j]].start : r.Edges()[given[segments - 1]].end);
                    net.corners[i].push_back(nullptr);
                }
                continue;
            }
            if (net.IsSpatial(i)) {
                const std::vector<Curve<double, Vector3>> &pieces = net.Spatial(i).pieces;
                for (size_t j = 0; j < points; ++j) {
                    net.vertices[i].push_back(r.AddVertex(j < segments ? pieces[j].At(pieces[j].First()) : pieces[segments - 1].At(pieces[segments - 1].Last())));
                    net.corners[i].push_back(nullptr);
                }
                if (isRuled || i == 0 || i + 1 == n)
                    for (size_t j = 0; j < segments; ++j)
                        net.edges[i].push_back(r.AddEdge(FreeSpline3d{pieces[j]}, net.vertices[i][j], net.vertices[i][(j + 1) % points], nullptr));
                continue;
            }
            const AxisSystem plane = net.PlaneOf(i);
            const std::vector<Edge> &c = net.chains[i];
            for (size_t j = 0; j < points; ++j) {
                net.vertices[i].push_back(r.AddVertex(plane.ToXYZ(j < segments ? StartOf(c[j]) : EndOf(c[segments - 1]))));
                const Properties before = j > 0 || *isClosed ? PropsAtEnd(EndsOf(c[(j + segments - 1) % segments]), true) : nullptr;
                net.corners[i].push_back(MergedProperties(j < segments ? PropsAtEnd(EndsOf(c[j]), false) : nullptr, before));
            }
            if (isRuled || frames.size() > 1 || i == 0 || i + 1 == n)
                for (size_t j = 0; j < segments; ++j)
                    net.edges[i].push_back(r.AddEdge(On(plane, c[j]), net.vertices[i][j], net.vertices[i][(j + 1) % points], Carried(PropsOf(c[j]))));
        }
        if (isSolid && !net.chains[0].empty())
            r.Cap(net.PlaneOf(0), net.chains[0], net.edges[0], true, carried);
        if (isRuled || (n == 2 && !hasEnds && guides.empty() && !hasSpine))
            r.Ruled(net);
        else if (!guides.empty() && n == 2 && !hasEnds)
            r.Gordon(net, guides);
        else if (!guides.empty())
            r.Network(net, guides, ends);
        else if (frames.size() == 1)
            r.Swept(net, frames[0]);
        else if (!frames.empty())
            r.Mitred(net, frames);
        else if (hasSpine) {
            std::optional<Axis> arcAxis;
            if (spine->Edges().size() == 1)
                if (const std::optional<RoundEdge> round = RoundOf(spine->Edges()[0]))
                    arcAxis = Axis{spine->Axes().ToXYZ(round->center), spine->Axes().Normal()};
            std::vector<AxisSystem> planes;
            for (size_t i = 0; i < n; ++i)
                planes.push_back(net.PlaneOf(i));
            r.Swept(net, SpineFrame(JoinedCurveOf(*spine), arcAxis, planes, call));
        } else
            r.Smooth(net, ends);
        if (!isSolid)
            return std::move(r).Surface();
        if (!net.chains[n - 1].empty())
            r.Cap(net.PlaneOf(n - 1), net.chains[n - 1], net.edges[n - 1], false, carried);
        return std::move(r).Solid(carried);
    }

    }

    Shape3d Loft(const std::vector<LoftSection> &sections, bool isSolid, LoftCoupling coupling, bool isRuled, const std::array<LoftEnd, 2> &ends,
                 const std::vector<Curve<double, Vector3>> &guides, const std::optional<Wire> &spine, const std::string &call, size_t across, const Shape3d *base) {
        return LoftAlong(sections, isSolid, coupling, isRuled, ends, guides, spine, {}, nullptr, false, call, across, base);
    }

    namespace {

        // a line, arc or circle's two pieces at the point x inside it; the properties of the edge kept
        std::pair<Edge, Edge> CutAt(const Edge &e, const Vertex &x) {
            Edge a = e, b = e;
            std::visit([&](const auto &c) {
                using E = std::decay_t<decltype(c)>;
                if constexpr (std::is_same_v<E, Line>) {
                    a = Line(c.Start(), x);
                    b = Line(x, c.End());
                } else if constexpr (std::is_same_v<E, Arc>) {
                    a = Arc(c.Start(), x, c.Center(), c.CCW());
                    b = Arc(x, c.End(), c.Center(), c.CCW());
                }
            }, e);
            SetProps(a, PropsOf(e));
            SetProps(b, PropsOf(e));
            return {a, b};
        }

        // the edge and fraction of its length where the point q lies on the chain, a spline's inside refused by the caller
        std::optional<std::pair<size_t, double>> FoundOn(const std::vector<Edge> &edges, const Vertex &q) {
            const double reach = ssi::PointRounding(Norm(q));
            for (size_t k = 0; k < edges.size(); ++k) {
                if (Norm(StartOf(edges[k]) - q) <= reach)
                    return std::pair{k, 0.0};
                if (std::holds_alternative<Spline>(edges[k]))
                    continue;
                const double f = LengthFraction(edges[k], q);
                if (f > 0.0 && f < 1.0 && Norm(PointAtFraction(edges[k], f) - q) <= reach)
                    return std::pair{k, f};
            }
            return std::nullopt;
        }

        Wire WireOf(const AxisSystem &plane, const std::vector<Edge> &edges) {
            Wire w(plane);
            for (const Edge &e : edges)
                w.Add(e);
            return w;
        }

        // the point at the fraction s of the wire's length from its start
        Vector3 PointOnWire(const Wire &w, double s) {
            const std::vector<Edge> edges = w.Edges();
            double total = 0.0;
            for (const Edge &e : edges)
                total += LengthOf(e);
            double along = 0.0;
            for (size_t k = 0; k < edges.size(); ++k) {
                const double length = LengthOf(edges[k]);
                if (s * total <= along + length || k + 1 == edges.size())
                    return w.Axes().ToXYZ(PointAtFraction(edges[k], std::clamp((s * total - along) / length, 0.0, 1.0)));
                along += length;
            }
            return {};
        }

        Vector3 PointOnWire(const Chain3 &c, double s) { return c.PointAt(s); }

        // twice the area the closed wire circles, as a vector along the way it turns (64 steps)
        template <class T>
        Vector3 AreaOf(const T &w) {
            Vector3 sum{}, before = PointOnWire(w, 0.0);
            for (int k = 1; k <= 64; ++k) {
                const Vector3 p = PointOnWire(w, (double)k / 64.0);
                sum = sum + Cross(before, p);
                before = p;
            }
            return sum;
        }

        // the second curve turned when it then circles the way the first does (their areas within 84 degrees of each other's
        // directions), else when its points then lie closer to their partners: open curves compared at their ends, closed
        // ones round the loop
        template <class T>
        bool SecondTurned(const T &a, const T &b) {
            if (!a.IsClosed())
                return Norm(PointOnWire(a, 0.0) - PointOnWire(b, 1.0)) + Norm(PointOnWire(a, 1.0) - PointOnWire(b, 0.0)) <
                       Norm(PointOnWire(a, 0.0) - PointOnWire(b, 0.0)) + Norm(PointOnWire(a, 1.0) - PointOnWire(b, 1.0));
            const Vector3 ea = AreaOf(a), eb = AreaOf(b);
            if (std::abs(Dot(ea, eb)) > 0.1 * Norm(ea) * Norm(eb))
                return Dot(ea, eb) < 0.0;
            double forward = 0.0, turned = 0.0;
            for (const double s : {0.125, 0.375, 0.625, 0.875}) {
                forward += Norm(PointOnWire(a, s) - PointOnWire(b, s));
                turned += Norm(PointOnWire(a, s) - PointOnWire(b, 1.0 - s));
            }
            return turned < forward;
        }

        template <class T>
        Vector3 MiddleOf(const T &w) {
            Vector3 sum{};
            for (int k = 0; k < 64; ++k)
                sum = sum + PointOnWire(w, (double)k / 64.0);
            return sum * (1.0 / 64.0);
        }

        // the second closed curve started where it meets the first's start: at its vertex nearest to it when both have as
        // many edges, else at its point in the same direction from its middle (the mean of 64 points along it) as the first's start from the first's;
        // a start inside a spline is not built: there the vertex nearest to that direction. Vertex by vertex (LoftCoupling::Vertices) no edge is cut
        Wire StartedNear(const Wire &first, const Wire &second, LoftCoupling coupling, const std::string &call) {
            const std::vector<Edge> a = first.Edges(), b = second.Edges();
            if (coupling == LoftCoupling::Vertices && a.size() != b.size())
                return second;
            const Vector3 start = first.Axes().ToXYZ(StartOf(a.front()));
            if (a.size() == b.size() && !std::holds_alternative<Circle>(b.front())) {
                size_t nearest = 0;
                for (size_t k = 1; k < b.size(); ++k)
                    if (Norm(second.Axes().ToXYZ(StartOf(b[k])) - start) < Norm(second.Axes().ToXYZ(StartOf(b[nearest])) - start))
                        nearest = k;
                return StartedAt(second, second.Axes().ToXYZ(StartOf(b[nearest])), "the second curve", call);
            }
            if (const Circle *c = std::get_if<Circle>(&b.front())) {
                const Vertex q = second.Axes().ToHV(start) - c->Center();
                return StartedAt(second, second.Axes().ToXYZ(c->Center() + q * (c->Radius() / Norm(q))), "the second curve", call);
            }
            const Vector3 middle = MiddleOf(second);
            const Vertex c = second.Axes().ToHV(middle), d = second.Axes().ToHV(middle + start - MiddleOf(first)) - c;
            double reach = 0.0;
            for (const Edge &e : b)
                reach = std::max({reach, Norm(StartOf(e) - c), Norm(MidPointOf(e) - c)});
            Vertex nearest = StartOf(b.front());
            if (Norm(d) > Tol(reach)) {
                const Vertex along = Normalized(d);
                std::vector<Vertex> hits;
                for (const Edge &e : b)
                    if (!std::holds_alternative<Spline>(e))
                        std::visit([&](const auto &x) {
                            ForEachPart(x, [&](const auto &part) {
                                for (const Vertex &p : CommonPoints(Line(c, c + along * (4.0 * reach)), part, Tol(reach)))
                                    hits.push_back(p);
                            });
                        }, e);
                if (hits.empty())
                    for (const Edge &e : b)
                        if (Dot(Normalized(StartOf(e) - c), along) > Dot(Normalized(nearest - c), along))
                            nearest = StartOf(e);
                if (!hits.empty())
                    nearest = *std::max_element(hits.begin(), hits.end(), [&](const Vertex &p, const Vertex &q) { return Norm(p - c) < Norm(q - c); });
            }
            return StartedAt(second, second.Axes().ToXYZ(nearest), "the second curve", call);
        }

        // in space at a vertex: the one nearest the first's start where both have as many pieces, else the one in the
        // same direction from its middle
        Chain3 StartedNear(const Chain3 &first, Chain3 second, LoftCoupling coupling) {
            const bool isPaired = first.pieces.size() == second.pieces.size();
            if (coupling == LoftCoupling::Vertices && !isPaired)
                return second;
            const Vector3 start = first.pieces.front().poles.front(), along = Normalized(start - MiddleOf(first)), middle = MiddleOf(second);
            const auto away = [&](const Curve<double, Vector3> &c) {
                return isPaired ? Norm(c.poles.front() - start) : -Dot(Normalized(c.poles.front() - middle), along);
            };
            std::rotate(second.pieces.begin(), std::ranges::min_element(second.pieces, {}, away), second.pieces.end());
            return second;
        }

    }

    void AlignSections(std::vector<LoftSection> &sections, const std::vector<bool> &isStarted, bool isTurnedAsGiven, LoftCoupling coupling, const std::string &call) {
        for (size_t i = 1; i < sections.size(); ++i) {
            const Wire *before = std::get_if<Wire>(&sections[i - 1]);
            Wire *own = std::get_if<Wire>(&sections[i]);
            if (!before || !own || before->IsClosed() != own->IsClosed())
                continue;
            if (own->IsClosed() && !isStarted[i])
                *own = StartedNear(*before, *own, coupling, call);
            if (!isTurnedAsGiven && SecondTurned(*before, *own))
                own->Reverse();
        }
    }

    Wire StartedAt(const Wire &wire, const Vector3 &point, const std::string &named, const std::string &call) {
        if (!wire.IsClosed())
            throw std::invalid_argument(call + "(starts=): a start is for a closed curve; " + named + " is open");
        const std::vector<Edge> edges = wire.Edges();
        const AxisSystem plane = wire.Axes();
        const std::optional<std::pair<size_t, double>> at = plane.IsOn(point, ssi::PointRounding(Norm(point - plane.Origin()))) ? FoundOn(edges, plane.ToHV(point))
                                                                                                                                  : std::nullopt;
        if (!at)
            throw std::invalid_argument(call + "(starts=): the point (" + NumberText(point.x) + ", " + NumberText(point.y) + ", " + NumberText(point.z) +
                                        ") is not on " + named + "; a start inside a spline is not built yet, give a vertex or a point on a line, arc or circle");
        const auto [k, f] = *at;
        const size_t m = edges.size();
        std::vector<Edge> out;
        if (const Circle *c = std::get_if<Circle>(&edges[k]))
            out.push_back(Circle(c->Center(), plane.ToHV(point), c->CCW()));
        else if (f == 0.0)
            for (size_t i = 0; i < m; ++i)
                out.push_back(edges[(k + i) % m]);
        else {
            const auto [head, tail] = CutAt(edges[k], plane.ToHV(point));
            out.push_back(tail);
            for (size_t i = 1; i < m; ++i)
                out.push_back(edges[(k + i) % m]);
            out.push_back(head);
        }
        return WireOf(plane, out);
    }

    void Chain3::Reverse() {
        std::reverse(pieces.begin(), pieces.end());
        for (Curve<double, Vector3> &c : pieces)
            c = c.Reversed();
    }

    Vector3 Chain3::PointAt(double s) const {
        const size_t m = pieces.size(), k = std::min((size_t)(s * (double)m), m - 1);
        const Curve<double, Vector3> &c = pieces[k];
        return c.At(c.First() + (c.Last() - c.First()) * (s * (double)m - (double)k));
    }

    namespace {

        // a section's pieces as NURBS curves in space
        std::vector<Curve<double, Vector3>> PiecesOf(const LoftSection &section) {
            if (const Chain3 *x = std::get_if<Chain3>(&section))
                return x->pieces;
            std::vector<Curve<double, Vector3>> out;
            const Wire &w = std::get<Wire>(section);
            for (const Edge &e : w.Edges())
                out.push_back(NurbsOf(e, w.Axes()));
            return out;
        }

        // the curve's length by 32 chords per piece
        double ChordLength(const std::vector<Curve<double, Vector3>> &pieces) {
            double length = 0.0;
            for (const Curve<double, Vector3> &c : pieces)
                for (int k = 0; k < 32; ++k)
                    length += Norm(c.At(c.First() + (c.Last() - c.First()) * (k + 1) / 32.0) - c.At(c.First() + (c.Last() - c.First()) * k / 32.0));
            return length;
        }

        // trim=: the support's face alone with the section curve imprinted on it as a drawn curve, one edge per piece (a piece the
        // face's picture cuts into several edges is refused); the imprint's edges are the section's, in order
        struct Imprinted {
            Shape3d shape;
            std::vector<uint32_t> edges;
        };

        Imprinted ImprintedOn(const std::pair<Shape3d, uint32_t> &support, const std::vector<Curve<double, Vector3>> &pieces, const std::string &call) {
            std::vector<bool> isOff(support.first.Faces().size(), true);
            isOff[support.second] = false;
            Imprinted out{Shape3dBuilder(support.first, call, isOff).Build(), {}};
            const Face3d &face = out.shape.Faces()[0];
            std::vector<FaceCurve> cuts;
            Vertex from = face.UVOf(pieces.front().At(pieces.front().First()));
            for (const Curve<double, Vector3> &piece : pieces) {
                const std::optional<std::vector<Edge>> picture = ssi::CurvePicture(face.Map(), piece, from);
                if (!picture)
                    throw std::invalid_argument(call + "(trim=): the curve does not lie on its face within the fit of its picture there; give a curve on the face");
                if (picture->size() != 1)
                    throw std::invalid_argument(call + "(trim=): the face's picture of the curve has " + std::to_string(picture->size()) +
                                                " pieces for one curve piece; trim= is built for a curve piece that is one smooth span (a line, an arc up to a quarter turn)");
                cuts.push_back({0, picture->front(), FaceCurve::Kind::Drawn});
                from = ExactPointAtFraction(picture->front(), 1.0);
            }
            out.edges = out.shape.Imprint(cuts);
            if (out.edges.size() != pieces.size())
                throw std::invalid_argument(call + "(trim=): the curve does not cut its face from border to border (it made " + std::to_string(out.edges.size()) +
                                            " edges for " + std::to_string(pieces.size()) + " pieces); a trimmed curve runs across its face");
            return out;
        }

        // the edges two shells use both
        std::vector<uint32_t> SharedEdges(const Shape3d &s, const Shell3d &a, const Shell3d &b) {
            const auto used = [&](const Shell3d &shell) {
                std::set<uint32_t> out;
                for (const OrientedFace &o : shell.faces)
                    for (const Wire &loop : s.Faces()[o.face].Domain().Loops())
                        for (const Edge &e : loop.Edges())
                            if (const Properties &p = PropsOf(e); p && p->edge3d)
                                out.insert(*p->edge3d);
                return out;
            };
            const std::set<uint32_t> first = used(a), second = used(b);
            std::vector<uint32_t> out;
            std::ranges::set_intersection(first, second, std::back_inserter(out));
            return out;
        }

        // a point on the support behind the curve, away from the blend as px3occ's trim takes it: the curve's middle moved
        // a hundredth of its length along the face, against the blend's leaving direction there
        Vector3 BehindThe(const BSplineMap &blend, bool isFirstSide, double length) {
            const double u = 0.5 * (blend.uKnots.front() + blend.uKnots.back()) * blend.uScale;
            const double v0 = (isFirstSide ? blend.vKnots.front() : blend.vKnots.back()) * blend.vScale;
            const double v1 = (isFirstSide ? blend.vKnots.back() : blend.vKnots.front()) * blend.vScale;
            const Vector3 p = blend.ToXYZ({u, v0});
            return p - Normalized(blend.ToXYZ({u, v0 + 0.01 * (v1 - v0)}) - p) * (0.01 * length);
        }

        // the blend with trim= on a side: that support's face alone, the curve imprinted on it, the blend built on those
        // edges in the same shape, then the part of the support on the blend's side of the curve dropped (the shape's
        // shells: the trimmed supports in order, the blend last)
        Shape3d TrimmedBlend(const std::array<BlendCurve, 2> &sides, const std::array<LoftSection, 2> &sections, std::array<LoftEnd, 2> ends, LoftCoupling coupling,
                             const std::string &call) {
            std::array<std::vector<Curve<double, Vector3>>, 2> pieces{PiecesOf(sections[0]), PiecesOf(sections[1])};
            Shape3d base;
            std::array<bool, 2> isTrimmed{sides[0].trimmed.has_value(), sides[1].trimmed.has_value()};
            for (size_t k = 0; k < 2; ++k)
                if (isTrimmed[k]) {
                    Imprinted one = ImprintedOn(*sides[k].trimmed, pieces[k], call);
                    const uint32_t shift = (uint32_t)base.Edges().size();
                    for (const uint32_t e : one.edges)
                        ends[k].edges.push_back(shift + e);
                    base.Add(one.shape);
                }
            const Shape3d blend = Loft({sections[0], sections[1]}, false, coupling, false, ends, {}, std::nullopt, call, 5, &base);
            const Shell3d &last = blend.Shells().back();
            std::vector<bool> isDropped(blend.Faces().size(), false);
            size_t shell = 0;
            for (size_t k = 0; k < 2; ++k)
                if (isTrimmed[k]) {
                    const std::vector<uint32_t> made = SharedEdges(blend, blend.Shells()[shell++], last);
                    const Face3d &first = blend.Faces()[last.faces.front().face];
                    const BSplineMap &map = std::get<BSplineMap>(first.Map());
                    const std::vector<bool> off = blend.DroppedBeside(made, BehindThe(map, k == 0, ChordLength(pieces[k])));
                    for (size_t f = 0; f < off.size(); ++f)
                        isDropped[f] = isDropped[f] || off[f];
                }
            return Shape3dBuilder(blend, call, isDropped).Build();
        }

    }

    // two wires on their planes, or where one is a curve in space both as chains of pieces end to end (a start inside a
    // curve in space is refused: the loft couples at the pieces' own vertices); with trim= the supports' faces cut along the
    // curves and joined with the blend
    Shape3d Blended(const std::array<BlendCurve, 2> &sides, LoftCoupling coupling, const std::string &call) {
        if (sides[0].IsClosed() != sides[1].IsClosed())
            throw std::invalid_argument(call + ": the curves are both open or both closed");
        std::array<LoftEnd, 2> ends{sides[0].end, sides[1].end};
        for (LoftEnd &end : ends)
            end.isBlend = true;
        std::array<LoftSection, 2> sections;
        if (std::ranges::any_of(sides, [](const BlendCurve &x) { return std::holds_alternative<Chain3>(x.curve); })) {
            std::array<Chain3, 2> c;
            for (size_t k = 0; k < 2; ++k) {
                if (sides[k].start)
                    throw std::invalid_argument(call + "(starts=): a start is not built for a curve in space; the matching starts at its first vertex");
                if (const Chain3 *x = std::get_if<Chain3>(&sides[k].curve))
                    c[k] = *x;
                else
                    for (const Edge &e : std::get<Wire>(sides[k].curve).Edges())
                        c[k].pieces.push_back(NurbsOf(e, std::get<Wire>(sides[k].curve).Axes()));
            }
            if (c[0].IsClosed())
                c[1] = StartedNear(c[0], std::move(c[1]), coupling);
            if (sides[0].reverse || sides[1].reverse) {
                for (size_t k = 0; k < 2; ++k)
                    if (sides[k].reverse.value_or(false)) {
                        c[k].Reverse();
                        std::swap(ends[k].borders[0], ends[k].borders[1]);
                    }
            } else if (SecondTurned(c[0], c[1])) {
                c[1].Reverse();
                std::swap(ends[1].borders[0], ends[1].borders[1]);
            }
            sections = {c[0], c[1]};
        } else {
            std::array<Wire, 2> w{std::get<Wire>(sides[0].curve), std::get<Wire>(sides[1].curve)};
            for (size_t k = 0; k < 2; ++k)
                if (sides[k].start)
                    w[k] = StartedAt(w[k], *sides[k].start, k == 0 ? "the first curve" : "the second curve", call);
            if (w[0].IsClosed() && !sides[1].start)
                w[1] = StartedNear(w[0], w[1], coupling, call);
            if (sides[0].reverse || sides[1].reverse) {
                for (size_t k = 0; k < 2; ++k)
                    if (sides[k].reverse.value_or(false)) {
                        w[k].Reverse();
                        std::swap(ends[k].borders[0], ends[k].borders[1]);
                    }
            } else if (SecondTurned(w[0], w[1])) {
                w[1].Reverse();
                std::swap(ends[1].borders[0], ends[1].borders[1]);
            }
            sections = {w[0], w[1]};
        }
        // borders= only where the curve is open and a border of its face ends at that end of it
        for (size_t k = 0; k < 2; ++k) {
            const std::vector<Curve<double, Vector3>> pieces = PiecesOf(sections[k]);
            for (size_t side = 0; side < 2; ++side)
                if (ends[k].borders[side] && (sides[k].IsClosed() || ends[k].order == 0 || !BorderAt(ends[k], side == 0 ? pieces.front() : pieces.back(), side == 0, call)))
                    ends[k].borders[side] = false;
        }
        if (sides[0].trimmed || sides[1].trimmed)
            return TrimmedBlend(sides, sections, ends, coupling, call);
        return Loft({sections[0], sections[1]}, false, coupling, false, ends, {}, std::nullopt, call, 5);
    }

    Shape3d RevolvedEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, const Vertex &axisPoint, const Vertex &axisDirection, double degrees,
                         const std::string &call) {
        Revolution r({}, {point}, plane, axisPoint, axisDirection, degrees, true, call);
        r.Turn(point, props);
        return std::move(r).Curves();
    }

    Shape3d RevolvedEdge(const Vertex &point, const Properties &props, const AxisSystem &plane, const Axis &axis, double degrees, const std::string &call) {
        Revolution r({}, {point}, plane, plane.ToHV(axis.origin), {Dot(axis.direction, plane.XDirection()), Dot(axis.direction, plane.YDirection())}, degrees, true,
                     call, axis);
        r.Turn(point, props);
        return std::move(r).Curves();
    }

    namespace {

    // move_to_path: the plane's origin on the spine's start, its normal turned the shortest way onto the spine's tangent
    // and its x direction with it
    AxisSystem PlacedOnSpine(const AxisSystem &plane, const Curve<double, Vector3> &c) {
        const Vector3 t = Normalized(c.At(0.0, 1)), n = plane.Normal(), across = Cross(n, t);
        Vector3 x = plane.XDirection();
        if (Norm(across) > 0.0) {
            const Vector3 a = Normalized(across);
            const double cosine = Dot(n, t);
            x = x * cosine + Cross(a, x) * Norm(across) + a * (Dot(a, x) * (1.0 - cosine));
        }
        return AxisSystem(c.poles.front(), t, x);
    }

    // the frame a profile's loops (the outline first) on the plane are carried in along the spine: a guide's start on the
    // outline, the reach over every loop's poles, so the holes move and turn as the outline does
    SpineFrame SweptFrame(const WireList &loops, const AxisSystem &plane, const Curve<double, Vector3> &o, const std::optional<Vector3> &keep, const SweepTurn &turn,
                          const std::string &call) {
        if (o.poles.front() == o.poles.back())
            throw std::invalid_argument(call + "(spine): a closed spine is swept only as one circle; give an open spine, or split the sweep in two");
        if (Dot(plane.Normal(), o.At(0.0, 1)) == 0.0)
            throw std::invalid_argument(call + "(profile): its plane holds the spine's direction at the spine's start, so the sweep is flat; turn the profile "
                                        "square to the spine, or move_to_path=True");
        SweepFrame law;
        law.binormal = turn.binormal ? turn.binormal : keep;
        if (turn.IsTwisted())
            law.angles = turn.angles;
        if (turn.guide) {
            law.guide = &*turn.guide;
            law.anchor = turn.guide->poles.front();
            law.normal = plane.Normal();
            if (!plane.IsOn(law.anchor, ssi::PointRounding(Norm(law.anchor - plane.Origin()))) || !FoundOn(loops[0].Edges(), plane.ToHV(law.anchor)))
                throw std::invalid_argument(call + "(guides): the guide's start (" + NumberText(law.anchor.x) + ", " + NumberText(law.anchor.y) + ", " + NumberText(law.anchor.z) +
                                            ") does not touch the profile's outline; start the guide on the outline's edge");
        }
        for (const Wire &loop : loops)
            for (const Edge &e : loop.Edges())
                for (const Vector3 &p : NurbsOf(e, plane).poles)
                    law.reach = std::max(law.reach, Norm(p - o.poles.front()));
        return SpineFrame(o, law, call);
    }

    // the profile's start and its image at the spine's end as two sections swept along the frame `SweptFrame` carries it in
    Shape3d SweptGeneral(const Wire &wire, const Properties &props, bool isSolid, const SpineFrame &frame, const std::string &call) {
        const AxisSystem plane = wire.Axes();
        Wire end = wire;
        end.SetAxes(AxisSystem(frame.CarriedToEnd(plane.Origin()), frame.TurnedToEnd(plane.Normal()), frame.TurnedToEnd(plane.XDirection())));
        return LoftAlong({wire, end}, isSolid, LoftCoupling::Auto, false, {}, {}, std::nullopt, {&frame, 1}, props, false, call);
    }

    // the spine's corners: the junctions of its pieces where the tangent jumps (the cross product exactly nonzero, or the
    // tangent reversed), as the indices of the junction poles
    std::vector<size_t> CornersOf(const Curve<double, Vector3> &o) {
        std::vector<size_t> corners;
        for (size_t i = o.degree + 1; i + o.degree + 2 <= o.knots.size(); ++i)
            if (o.knots[i] != o.knots[i - 1] && (size_t)std::count(o.knots.begin(), o.knots.end(), o.knots[i]) >= o.degree) {
                const Vector3 in = o.poles[i - 1] - o.poles[i - 2], out = o.poles[i] - o.poles[i - 1];
                if (Cross(in, out) != Vector3{} || Dot(in, out) < 0.0)
                    corners.push_back(i - 1);
            }
        return corners;
    }

    // a leg's frame as a sweep keeps it: the tangent, the binormal's cross with it, and the part of the binormal square to it
    std::array<Vector3, 3> LegFrame(const Vector3 &tangent, const Vector3 &binormal, const std::string &call) {
        const Vector3 across = Cross(binormal, tangent);
        if (across == Vector3{})
            throw std::invalid_argument(call + "(direction=): the direction runs along the spine at a point; give a direction that crosses the spine's tangent everywhere");
        const Vector3 e1 = Normalized(tangent), e2 = Normalized(across);
        return {e1, e2, Cross(e1, e2)};
    }

    // the turn from the first leg's frame to this leg's, applied to a direction
    Vector3 TurnedBetween(const std::array<Vector3, 3> &from, const std::array<Vector3, 3> &to, const Vector3 &v) {
        return to[0] * Dot(from[0], v) + to[1] * Dot(from[1], v) + to[2] * Dot(from[2], v);
    }

    // a polyline spine's legs: the corner points c (legs + 1), the unit tangents t, each leg's frame as a sweep keeps it (the
    // binormal's, the spine plane's normal if none), the first leg's turned onto it
    struct Legs {
        std::vector<Vector3> c, t;
        std::vector<std::array<Vector3, 3>> frames;

        Legs(const Wire &spine, const AxisSystem &plane, const SweepTurn &turn, const std::string &call) {
            const AxisSystem at = spine.Axes();
            const std::vector<Edge> legs = spine.Edges();
            for (const Edge &e : legs) {
                c.push_back(at.ToXYZ(StartOf(e)));
                t.push_back(Normalized(at.ToXYZ(EndOf(e)) - c.back()));
            }
            c.push_back(at.ToXYZ(EndOf(legs.back())));
            if (Dot(plane.Normal(), t[0]) == 0.0)
                throw std::invalid_argument(call + "(profile): its plane holds the spine's direction at the spine's start, so the sweep is flat; turn the profile "
                                            "square to the spine, or move_to_path=True");
            const Vector3 binormal = turn.binormal ? *turn.binormal : at.Normal();
            for (const Vector3 &d : t)
                frames.push_back(LegFrame(d, binormal, call));
        }
        Vector3 Turned(size_t leg, const Vector3 &v) const { return TurnedBetween(frames[0], frames[leg], v); }
        Vector3 Carried(size_t leg, const Vector3 &p) const { return c[leg] + Turned(leg, p - c[0]); }
        // a direction turned about the leg's tangent by the angle in degrees
        Vector3 Rolled(size_t leg, double degrees, const Vector3 &v) const {
            const double a = degrees * std::numbers::pi / 180.0;
            return Rotated(v, t[leg], std::cos(a), std::sin(a));
        }
    };

    // a polyline spine of lines swept, Sharp: the profile at the start, at each corner the section where the profile, moved
    // along its leg and turned about it by the angle law's angle there (from the angle at the start), meets the corner's
    // bisector plane (the legs' mitre: each edge's poles moved so, an affine map of the curve, its ends the vertices' meets by
    // knowing), then the profile at the end turned so; each leg's profile the first's turned as the sweep's frame turns.
    // Without a law ruled section to section; with one each leg along its own frame with the law over its share of the
    // spine's length (`Ruling::Mitred`)
    Shape3d SweptMitred(const Wire &wire, const Properties &props, bool isSolid, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        const AxisSystem plane = wire.Axes();
        const std::vector<Edge> edges = wire.Edges(), legs = spine.Edges();
        const Legs l(spine, plane, turn, call);
        const std::vector<Vector3> &c = l.c, &t = l.t;
        std::vector<double> at{0.0};
        for (size_t k = 0; k < legs.size(); ++k)
            at.push_back(at.back() + Norm(c[k + 1] - c[k]));
        const auto degrees = [&](size_t k) { return turn.IsTwisted() ? AngleAt(turn.angles, at[k] / at.back()) - AngleAt(turn.angles, 0.0) : 0.0; };
        const auto carried = [&](size_t leg, double turned, const Vector3 &p) { return c[leg] + l.Rolled(leg, turned, l.Carried(leg, p) - c[leg]); };
        std::vector<Vector3> points;
        for (const Edge &e : edges)
            points.push_back(plane.ToXYZ(StartOf(e)));
        if (!wire.IsClosed())
            points.push_back(plane.ToXYZ(EndOf(edges.back())));
        std::vector<LoftSection> sections{wire};
        for (size_t k = 1; k < legs.size(); ++k) {
            const Vector3 bisector = t[k - 1] + t[k];
            if (bisector == Vector3{})
                throw std::invalid_argument(call + "(spine): the spine folds back on itself at corner " + std::to_string(k) + "; give a spine that turns less than a half turn");
            const auto meet = [&](const Vector3 &p) {
                const Vector3 q = carried(k - 1, degrees(k), p);
                return q + t[k - 1] * (Dot(c[k] - q, bisector) / Dot(t[k - 1], bisector));
            };
            std::vector<Vector3> meets;
            for (const Vector3 &p : points)
                meets.push_back(meet(p));
            Wire section(AxisSystem(c[k], bisector, l.Turned(k, plane.XDirection())));
            for (size_t i = 0; i < edges.size(); ++i) {
                Curve<double, Vector3> side = NurbsOf(edges[i], plane);
                for (Vector3 &p : side.poles)
                    p = meet(p);
                side.poles.front() = meets[i];
                side.poles.back() = meets[(i + 1) % meets.size()];
                Edge e = WireOn(section.Axes(), {side}).Edges().front();
                SetProps(e, PropsOf(edges[i]));
                section.Add(e);
            }
            sections.push_back(std::move(section));
        }
        const size_t last = legs.size() - 1;
        const double turned = degrees(legs.size());
        Wire end = wire;
        end.SetAxes(AxisSystem(carried(last, turned, plane.Origin()) + (c.back() - c[last]), l.Rolled(last, turned, l.Turned(last, plane.Normal())),
                               l.Rolled(last, turned, l.Turned(last, plane.XDirection()))));
        sections.push_back(std::move(end));
        std::vector<SpineFrame> frames;
        if (turn.IsTwisted())
            for (size_t k = 0; k < legs.size(); ++k) {
                SweepFrame law;
                law.binormal = turn.binormal ? turn.binormal : spine.Axes().Normal();
                law.angles = turn.angles;
                law.from = at[k] / at.back();
                law.to = at[k + 1] / at.back();
                const Wire &start = std::get<Wire>(sections[k]);
                for (const Edge &e : start.Edges())
                    for (const Vector3 &p : NurbsOf(e, start.Axes()).poles)
                        law.reach = std::max(law.reach, Norm(p - c[k]));
                frames.emplace_back(NurbsOf(legs[k], spine.Axes()), law, call);
            }
        return LoftAlong(sections, isSolid, LoftCoupling::Auto, frames.empty(), {}, {}, std::nullopt, frames, props, true, call);
    }

    // the polygon wire's part on the side of the plane through a point with the given normal where Dot(p - point, side) >= 0
    // (Sutherland and Hodgman), on the wire's own plane; empty where none of it lies there
    std::vector<Vector3> PolygonOnSide(const Wire &wire, const Vector3 &point, const Vector3 &side) {
        const AxisSystem plane = wire.Axes();
        std::vector<Vector3> in;
        for (const Edge &e : wire.Edges())
            in.push_back(plane.ToXYZ(StartOf(e)));
        std::vector<Vector3> out;
        for (size_t i = 0; i < in.size(); ++i) {
            const Vector3 &a = in[i], &b = in[(i + 1) % in.size()];
            const double da = Dot(a - point, side), db = Dot(b - point, side);
            if (da >= 0.0)
                out.push_back(a);
            if ((da > 0.0 && db < 0.0) || (da < 0.0 && db > 0.0))
                out.push_back(a + (b - a) * (da / (da - db)));
        }
        return out;
    }

    // a polyline spine of lines, px.Round: a prism along each leg, at each corner the profile's part on the outer side of the
    // axis (the corner's tangents' cross product through the corner point) revolved about it through the turn, all united (the
    // profile wholly on the outer side revolved whole, wholly on the inner side not at all)
    Shape3d SweptRounded(const Wire &wire, const Properties &props, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        if (turn.IsTwisted())
            throw std::invalid_argument(call + "(angle=): an angle law along a spine with corners is not built yet");
        for (const Edge &e : spine.Edges())
            if (!std::holds_alternative<Line>(e))
                throw std::invalid_argument(call + "(spine): a round corner next to a curved piece is not built yet; give a spine of lines");
        for (const Edge &e : wire.Edges())
            if (!std::holds_alternative<Line>(e))
                throw std::invalid_argument(call + "(profile): a profile with a curved edge swept round a corner is not built yet; give a polygon");
        const AxisSystem plane = wire.Axes();
        const std::vector<Edge> legs = spine.Edges();
        const Legs l(spine, plane, turn, call);
        SweepTurn straight = turn;
        straight.moveToPath = false;
        straight.angles.clear();
        const auto profileAt = [&](size_t leg) {
            Wire w = wire;
            w.SetAxes(AxisSystem(l.Carried(leg, plane.Origin()), l.Turned(leg, plane.Normal()), l.Turned(leg, plane.XDirection())));
            return w;
        };
        const auto prism = [&](size_t leg) {
            Wire one(spine.Axes());
            one.Add(legs[leg]);
            return SweptSolid(Face(profileAt(leg), props), one, straight, call);
        };
        Shape3d all = prism(0);
        for (size_t k = 1; k < legs.size(); ++k) {
            const Vector3 axis = Cross(l.t[k - 1], l.t[k]);
            if (axis == Vector3{})
                throw std::invalid_argument(call + "(spine): the spine folds back on itself at corner " + std::to_string(k) + "; give a spine that turns less than a half turn");
            Wire ended = profileAt(k - 1);
            ended.SetAxes(AxisSystem(ended.Axes().Origin() + (l.c[k] - l.c[k - 1]), ended.Axes().Normal(), ended.Axes().XDirection()));
            const std::vector<Vector3> outer = PolygonOnSide(ended, l.c[k], Cross(l.t[k - 1], Normalized(axis)));
            if (outer.size() >= 3) {
                Wire part(ended.Axes());
                for (size_t i = 0; i < outer.size(); ++i)
                    part.Add(Line(ended.Axes().ToHV(outer[i]), ended.Axes().ToHV(outer[(i + 1) % outer.size()])));
                const double degrees = std::atan2(Norm(axis), Dot(l.t[k - 1], l.t[k])) * 180.0 / std::numbers::pi;
                const AxisSystem turned = ended.Axes();
                const Vector3 direction = Normalized(axis);
                all = Unite(all, RevolvedSolid(Face(part, props), turned, turned.ToHV(l.c[k]), {Dot(direction, turned.XDirection()), Dot(direction, turned.YDirection())}, degrees, true,
                                               call));
            }
            all = Unite(all, prism(k));
        }
        return all;
    }

    // a corner's extension: the profile at the corner station carried along the tangent t (forward: after the station, else
    // before it) as far as the bisector plane through c can lie, cut by the half space the station's piece is on (the plane's
    // side the piece lies on); empty where the profile lies wholly on the other side of the axis, so no point of it reaches the plane
    std::optional<Shape3d> MitreExtension(const Wire &station, const Vector3 &c, const Vector3 &bisector, const Vector3 &t, bool isForward) {
        const AxisSystem plane = station.Axes();
        if (PolygonOnSide(station, c, isForward ? -bisector : bisector).size() < 3)
            return std::nullopt;
        double reach = 0.0;
        for (const Edge &e : station.Edges())
            reach = std::max(reach, Norm(plane.ToXYZ(StartOf(e)) - c));
        const double length = 2.0 * reach * Norm(bisector) / Dot(t, bisector), size = 4.0 * (reach + length), sign = Dot(plane.Normal(), t) > 0.0 ? 1.0 : -1.0;
        const AxisSystem slab(c, isForward ? -bisector : bisector, plane.XDirection());
        Wire square(slab);
        const std::array<Vertex, 4> corners{Vertex{-size, -size}, Vertex{size, -size}, Vertex{size, size}, Vertex{-size, size}};
        for (size_t i = 0; i < 4; ++i)
            square.Add(Line(corners[i], corners[(i + 1) % 4]));
        return Intersect(ExtrudedSolid(Face(station), plane, (isForward ? sign : -sign) * length), ExtrudedSolid(Face(square), slab, size));
    }

    // a spine of lines and arcs in one plane swept with a polygon profile, Sharp: each piece swept on its own (as a piece alone), its
    // profile the first's turned as the planar frame turns; at a corner each piece's end profile extended along its end tangent
    // (`MitreExtension`) up to the corner's bisector plane, the two extensions meeting in
    // the same polygon there; all united (the inner side of the corner is the union of the two pieces); a curved piece keeps
    // its own surface up to the corner station
    Shape3d SweptMitredCurved(const Wire &wire, const Properties &props, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        for (const Edge &e : wire.Edges())
            if (!std::holds_alternative<Line>(e))
                throw std::invalid_argument(call + "(profile): a profile with a curved edge swept round a sharp corner next to a curved piece is not built yet; give a "
                                            "polygon, or a spine of lines");
        const AxisSystem plane = wire.Axes();
        const std::vector<Edge> edges = spine.Edges();
        const Vector3 binormal = turn.binormal ? *turn.binormal : spine.Axes().Normal();
        std::vector<Vector3> a, b, ts, te;
        std::vector<std::array<Vector3, 3>> from, to;
        for (const Edge &e : edges) {
            const Curve<double, Vector3> c = NurbsOf(e, spine.Axes());
            a.push_back(c.At(c.First()));
            b.push_back(c.At(c.Last()));
            ts.push_back(Normalized(c.At(c.First(), 1)));
            te.push_back(Normalized(c.At(c.Last(), 1)));
            from.push_back(LegFrame(ts.back(), binormal, call));
            to.push_back(LegFrame(te.back(), binormal, call));
        }
        if (Dot(plane.Normal(), ts[0]) == 0.0)
            throw std::invalid_argument(call + "(profile): its plane holds the spine's direction at the spine's start, so the sweep is flat; turn the profile "
                                        "square to the spine, or move_to_path=True");
        const std::array<Vector3, 3> first = from[0];
        const auto profileAt = [&](const std::array<Vector3, 3> &frame, const Vector3 &base) {
            Wire w = wire;
            w.SetAxes(AxisSystem(base + TurnedBetween(first, frame, plane.Origin() - a[0]), TurnedBetween(first, frame, plane.Normal()), TurnedBetween(first, frame, plane.XDirection())));
            return w;
        };
        SweepTurn straight = turn;
        straight.moveToPath = false;
        straight.angles.clear();
        Shape3d all;
        for (size_t k = 0; k < edges.size(); ++k) {
            const bool isCorner = k > 0 && (Cross(te[k - 1], ts[k]) != Vector3{} || Dot(te[k - 1], ts[k]) < 0.0);
            if (k > 0 && !isCorner)
                from[k] = to[k - 1];
            const Wire start = profileAt(from[k], a[k]);
            Wire one(spine.Axes());
            one.Add(edges[k]);
            const Shape3d body = SweptSolid(Face(start, props), one, straight, call);
            all = k == 0 ? body : Unite(all, body);
            if (!isCorner)
                continue;
            const Vector3 bisector = te[k - 1] + ts[k];
            if (bisector == Vector3{})
                throw std::invalid_argument(call + "(spine): the spine folds back on itself at corner " + std::to_string(k) + "; give a spine that turns less than a half turn");
            if (const std::optional<Shape3d> before = MitreExtension(profileAt(to[k - 1], b[k - 1]), a[k], bisector, te[k - 1], true))
                all = Unite(all, *before);
            if (const std::optional<Shape3d> after = MitreExtension(start, a[k], bisector, ts[k], false))
                all = Unite(all, *after);
        }
        return all;
    }

    // a spine of lines and arcs with an arc among them, the profile square to its start and turned with its plane only
    bool IsMitredByRails(const AxisSystem &profile, const Wire &spine, const SweepTurn &turn) {
        const std::vector<Edge> pieces = spine.Edges();
        const Vector3 start = Normalized(NurbsOf(pieces.front(), spine.Axes()).At(0.0, 1)), normal = spine.Axes().Normal();
        return std::ranges::all_of(pieces, [](const Edge &e) { return std::holds_alternative<Line>(e) || std::holds_alternative<Arc>(e); }) && !IsLines(pieces) &&
               !turn.IsTwisted() && Norm(Cross(profile.Normal(), start)) <= curveAngular && (!turn.binormal || Cross(*turn.binormal, normal) == Vector3{});
    }

    // a spine with corners, Sharp: lines only a mitre loft, a curved piece next to a corner the pieces' extensions cut by the
    // bisector plane
    Shape3d SweptCornered(const Wire &wire, const Properties &props, bool isSolid, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        if (IsMitredByRails(wire.Axes(), spine, turn)) {
            WireList loops;
            loops.push_back(wire);
            return MitredSweep(loops, wire.Axes(), spine, isSolid, call).Made(isSolid ? SolidProps(props) : nullptr);
        }
        for (const Edge &e : spine.Edges())
            if (!std::holds_alternative<Line>(e)) {
                if (turn.IsTwisted())
                    throw std::invalid_argument(call + "(angle=): an angle law along a spine with sharp corners next to a curved piece is not built yet; give a "
                                                "spine of lines");
                if (!isSolid)
                    throw std::invalid_argument(call + "(spine): a surface swept round a sharp corner next to a curved piece is not built yet; sweep a solid");
                return SweptMitredCurved(wire, props, spine, turn, call);
            }
        return SweptMitred(wire, props, isSolid, spine, turn, call);
    }

    // the profile's plane moved onto the spine where asked, then turned about the spine's start tangent by the law's first angle
    AxisSystem PlaneOf(const AxisSystem &given, const Curve<double, Vector3> &spine, const SweepTurn &turn) {
        const AxisSystem plane = turn.moveToPath ? PlacedOnSpine(given, spine) : given;
        if (turn.angles.empty())
            return plane;
        const Vector3 start = spine.poles.front(), tangent = Normalized(spine.At(spine.First(), 1));
        const double a = AngleAt(turn.angles, 0.0) * std::numbers::pi / 180.0, c = std::cos(a), sn = std::sin(a);
        return AxisSystem(start + Rotated(plane.Origin() - start, tangent, c, sn), Rotated(plane.Normal(), tangent, c, sn), Rotated(plane.XDirection(), tangent, c, sn));
    }

    void RefuseGuideAtCorners(const SweepTurn &turn, const std::string &call) {
        if (turn.guide)
            throw std::invalid_argument(call + "(guides): a guide along a spine with corners has no one meaning at the corner; split the sweep at the corner, or give "
                                        "a smooth spine");
    }

    }

    bool IsSweptExactly(const Wire &spine, const SweepTurn &turn, const std::string &call) {
        if (turn.guide)
            return false;
        if (turn.isFixed)
            return true;
        const std::vector<Edge> edges = spine.Edges();
        if (edges.size() != 1)
            return false;
        const AxisSystem at = spine.Axes();
        if (std::holds_alternative<Line>(edges[0])) {
            if (turn.binormal && Cross(*turn.binormal, at.ToXYZ(EndOf(edges[0])) - at.ToXYZ(StartOf(edges[0]))) == Vector3{})
                throw std::invalid_argument(call + "(direction=): the direction runs along the spine, so it sets no turn of the profile; give a direction "
                                            "across the spine");
            return !turn.IsTwisted();
        }
        return !turn.IsTwisted() && RoundOf(edges[0]) && (!turn.binormal || Cross(*turn.binormal, at.Normal()) == Vector3{});
    }

    namespace {

        // a profile with holes: each loop swept alike (the same frame, the same end planes) as a solid of its own, so turned
        // counterclockwise in its plane (a hole runs the other way), the holes' solids cut from the outline's
        Shape3d HolesCut(const WireList &loops, const AxisSystem &plane, const std::function<Shape3d(const Wire &)> &swept) {
            Shape3d out;
            for (size_t k = 0; k < loops.size(); ++k) {
                Wire loop = loops[k];
                double area = 0.0;
                for (const Edge &e : loop.Edges())
                    area += ExactSignedArea(e, Vertex{});
                if (area < 0.0)
                    loop.Reverse();
                loop.SetAxes(plane);
                out = k == 0 ? swept(loop) : Subtract(out, swept(loop));
            }
            return out;
        }

    }

    Shape3d SweptSolid(const Face &profile, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        const AxisSystem plane = PlaneOf(profile.Axes(), JoinedCurveOf(spine), turn);
        const WireList loops = profile.Loops();
        if (!IsSweptExactly(spine, turn, call)) {
            if (CornersOf(JoinedCurveOf(spine)).empty())
                return SweptAlong(profile, JoinedCurveOf(spine), spine.Axes().Normal(), turn, call);
            RefuseGuideAtCorners(turn, call);
            if (!turn.isRound && IsMitredByRails(plane, spine, turn))
                return MitredSweep(loops, plane, spine, true, call).Made(SolidProps(profile.Props()));
            return HolesCut(loops, plane, [&](const Wire &loop) {
                return turn.isRound ? SweptRounded(loop, profile.Props(), spine, turn, call) : SweptCornered(loop, profile.Props(), true, spine, turn, call);
            });
        }
        const SpineMove move(spine, plane, turn.isFixed, call);
        if (move.axis) {
            Revolution r = move.Revolved(loops, {}, plane, call);
            for (const Wire &loop : loops)
                r.Add(loop);
            return std::move(r).Solid(profile.Props());
        }
        Extrusion e = move.Extruded(plane, call);
        for (const Wire &loop : loops)
            e.Add(loop);
        return std::move(e).Solid(profile.Props());
    }

    Shape3d SweptSurface(const Wire &wire, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        const AxisSystem plane = PlaneOf(wire.Axes(), JoinedCurveOf(spine), turn);
        if (!IsSweptExactly(spine, turn, call)) {
            Wire placed = wire;
            placed.SetAxes(plane);
            if (!CornersOf(JoinedCurveOf(spine)).empty()) {
                RefuseGuideAtCorners(turn, call);
                if (turn.isRound)
                    throw std::invalid_argument(call + "(corners=px.Round): a surface swept round a corner is not built yet; sweep a solid");
                return SweptCornered(placed, nullptr, false, spine, turn, call);
            }
            WireList loops;
            loops.push_back(placed);
            return SweptGeneral(placed, nullptr, false, SweptFrame(loops, plane, JoinedCurveOf(spine), spine.Axes().Normal(), turn, call), call);
        }
        const SpineMove move(spine, plane, turn.isFixed, call);
        if (move.axis) {
            WireList loops;
            loops.push_back(wire);
            Revolution r = move.Revolved(loops, {}, plane, call);
            r.Add(wire);
            return std::move(r).Surface();
        }
        Extrusion e = move.Extruded(plane, call);
        e.Add(wire);
        return std::move(e).Surface();
    }

    Shape3d SweptChain(const Shape3d &chain, const Curve<double, Vector3> &spine, const std::optional<Wire> &flat, const SweepTurn &turn, const std::string &call) {
        const auto needsPlane = [&](const std::string &option) {
            return std::invalid_argument(call + "(" + option + "): it needs the profile's plane, and these edges lie in none; give a flat profile or leave it out");
        };
        if (turn.moveToPath)
            throw needsPlane("move_to_path=");
        if (turn.guide)
            throw needsPlane("guides=");
        if (!turn.angles.empty())
            throw needsPlane("angle=");
        const bool hasCorners = !CornersOf(spine).empty();
        if (hasCorners && (turn.isRound || turn.isFixed || !flat || !IsLines(flat->Edges())))
            throw std::invalid_argument(call + "(spine): edges in no plane are swept round sharp corners between lines only; split the sweep at the corner, or give a smooth spine");
        std::vector<Edge> edges;
        if (flat)
            edges = flat->Edges();
        const std::optional<RoundEdge> round = edges.size() == 1 ? RoundOf(edges[0]) : std::nullopt;
        if (round && !turn.isFixed && (!turn.binormal || Cross(*turn.binormal, flat->Axes().Normal()) == Vector3{}))
            return RevolvedChain(chain, Axis{flat->Axes().ToXYZ(round->center), flat->Axes().Normal() * (round->isCcw ? 1.0 : -1.0)}, round->sweep * 180.0 / std::numbers::pi, call);
        Chain3 start;
        for (const Edge3d &e : chain.Edges()) {
            const std::optional<Curve<double, Vector3>> c = SpaceCurve(e, {chain.Vertices()[e.start].point, chain.Vertices()[e.end].point});
            if (!c)
                throw std::invalid_argument(call + "(profile): a curve on a fillet's surface is not swept yet");
            start.pieces.push_back(*c);
        }
        // each corner's section the edges moved along their leg onto the corner's bisector plane
        if (hasCorners) {
            const Legs l(*flat, AxisSystem(spine.poles.front(), Normalized(spine.poles[1] - spine.poles[0]), flat->Axes().Normal()), turn, call);
            std::vector<LoftSection> sections{start};
            for (size_t k = 1; k <= l.t.size(); ++k) {
                const bool isLast = k == l.t.size();
                const Vector3 bisector = isLast ? l.t[k - 1] : l.t[k - 1] + l.t[k];
                if (bisector == Vector3{})
                    throw std::invalid_argument(call + "(spine): the spine folds back on itself at corner " + std::to_string(k) + "; give a spine that turns less than a half turn");
                Chain3 section = start;
                for (Curve<double, Vector3> &c : section.pieces)
                    for (Vector3 &p : c.poles) {
                        const Vector3 q = l.Carried(k - 1, p);
                        p = isLast ? q + (l.c[k] - l.c[k - 1]) : q + l.t[k - 1] * (Dot(l.c[k] - q, bisector) / Dot(l.t[k - 1], bisector));
                    }
                sections.push_back(std::move(section));
            }
            return LoftAlong(sections, false, LoftCoupling::Auto, true, {}, {}, std::nullopt, {}, nullptr, true, call);
        }
        Chain3 end = start;
        const bool isStraight = spine.degree == 1 && spine.poles.size() == 2;
        if (isStraight || turn.isFixed) {
            if (!isStraight)
                throw std::invalid_argument(call + "(fixed=True): edges in no plane moved along a curved spine are not built yet; leave fixed= out");
            const Vector3 shift = spine.poles.back() - spine.poles.front();
            for (Curve<double, Vector3> &c : end.pieces)
                for (Vector3 &p : c.poles)
                    p = p + shift;
            return Loft({start, end}, false, LoftCoupling::Auto, true, {}, {}, std::nullopt, call);
        }
        if (spine.poles.front() == spine.poles.back())
            throw std::invalid_argument(call + "(spine): a closed spine is swept only as one circle; give an open spine, or split the sweep in two");
        SweepFrame law;
        law.binormal = turn.binormal ? turn.binormal : flat ? std::optional<Vector3>(flat->Axes().Normal()) : std::nullopt;
        for (const Curve<double, Vector3> &c : start.pieces)
            for (const Vector3 &p : c.poles)
                law.reach = std::max(law.reach, Norm(p - spine.poles.front()));
        const SpineFrame frame(spine, law, call);
        for (Curve<double, Vector3> &c : end.pieces)
            for (Vector3 &p : c.poles)
                p = frame.CarriedToEnd(p);
        return LoftAlong({start, end}, false, LoftCoupling::Auto, false, {}, {}, std::nullopt, {&frame, 1}, nullptr, false, call);
    }

    Shape3d SweptEdge(const Vertex &point, const Properties &props, const AxisSystem &given, const Wire &spine, const SweepTurn &turn, const std::string &call) {
        if (!IsSweptExactly(spine, turn, call))
            throw std::invalid_argument(call + "(profile): an edge swept along this spine is not built yet; sweep a wire");
        const AxisSystem plane = PlaneOf(given, JoinedCurveOf(spine), turn);
        const SpineMove move(spine, plane, turn.isFixed, call);
        if (move.axis) {
            Revolution r = move.Revolved({}, {point}, plane, call);
            r.Turn(point, props);
            return std::move(r).Curves();
        }
        Extrusion e = move.Extruded(plane, call);
        e.Post(point, props);
        return std::move(e).Curves();
    }

    namespace {

        // the curve cut into `parts` pieces of equal length: the parameters found by bisection until the interval holds no
        // other double
        std::vector<Curve<double, Vector3>> EqualLengths(const Curve<double, Vector3> &c, size_t parts) {
            const double total = LengthBetween(c, c.First(), c.Last());
            std::vector<double> at{c.First()};
            for (size_t k = 1; k < parts; ++k) {
                double lo = at.back(), hi = c.Last();
                while (0.5 * (lo + hi) != lo && 0.5 * (lo + hi) != hi) {
                    const double mid = 0.5 * (lo + hi);
                    (LengthBetween(c, c.First(), mid) < total * (double)k / (double)parts ? lo : hi) = mid;
                }
                at.push_back(0.5 * (lo + hi));
            }
            at.push_back(c.Last());
            std::vector<Curve<double, Vector3>> out;
            for (size_t k = 0; k < parts; ++k)
                out.push_back(c.Segment(at[k], at[k + 1]));
            return out;
        }

    }

    namespace {

        // the curve along U at the V pole index at
        Curve<double, Vector3> URow(const BSplineMap &map, size_t at) {
            Curve<double, Vector3> row;
            row.degree = map.uDegree;
            row.knots = map.uKnots;
            for (size_t i = 0; i < map.UCount(); ++i)
                row.poles.push_back(map.poles[i * map.VCount() + at]);
            return row;
        }

        // the maps and the curves in one tensor space, exactly: the curves along U of all maps (and the curves us) matched, then
        // the curves along V of all maps (and vs)
        void Aligned(std::vector<BSplineMap> &maps, std::vector<Curve<double, Vector3>> &us, std::vector<Curve<double, Vector3>> &vs) {
            std::vector<Curve<double, Vector3>> along;
            for (const BSplineMap &m : maps)
                for (size_t j = 0; j < m.VCount(); ++j)
                    along.push_back(URow(m, j));
            along.insert(along.end(), us.begin(), us.end());
            Matched(along);
            size_t at = 0;
            for (BSplineMap &m : maps) {
                const size_t nv = m.VCount();
                std::vector<Vector3> poles(along[0].poles.size() * nv);
                for (size_t j = 0; j < nv; ++j)
                    for (size_t i = 0; i < along[0].poles.size(); ++i)
                        poles[i * nv + j] = along[at + j].poles[i];
                at += nv;
                m.uDegree = along[0].degree;
                m.uKnots = along[0].knots;
                m.poles = std::move(poles);
            }
            us.assign(along.begin() + (std::ptrdiff_t)at, along.end());
            std::vector<Curve<double, Vector3>> across;
            for (const BSplineMap &m : maps)
                for (size_t i = 0; i < m.UCount(); ++i)
                    across.push_back(UColumn(m, i));
            across.insert(across.end(), vs.begin(), vs.end());
            Matched(across);
            at = 0;
            for (BSplineMap &m : maps) {
                const size_t nu = m.UCount(), nv = across[0].poles.size();
                std::vector<Vector3> poles(nu * nv);
                for (size_t i = 0; i < nu; ++i)
                    for (size_t j = 0; j < nv; ++j)
                        poles[i * nv + j] = across[at + i].poles[j];
                at += nu;
                m.vDegree = across[0].degree;
                m.vKnots = across[0].knots;
                m.poles = std::move(poles);
            }
            vs.assign(across.begin() + (std::ptrdiff_t)at, across.end());
        }

        // the Bezier poles of the cubic with the points a, b and the derivatives da, db there
        std::array<Vector3, 4> HermitePoles(const Vector3 &a, const Vector3 &da, const Vector3 &b, const Vector3 &db) {
            return {a, a + da * (1.0 / 3.0), b - db * (1.0 / 3.0), b};
        }

        // the derivative of the curve's poles at its start (end = false) or its end, the cross data along a side
        Vector3 EndSlope(const Curve<double, Vector3> &c, bool isEnd) {
            const size_t n = c.poles.size(), p = c.degree;
            return isEnd ? (c.poles[n - 1] - c.poles[n - 2]) * ((double)p / (1.0 - c.knots[n - 1])) : (c.poles[1] - c.poles[0]) * ((double)p / c.knots[p + 1]);
        }

        // the pole next to the curve's start (isEnd = false) or end set to give the slope there
        void SetEndSlope(std::vector<Vector3> &poles, const Curve<double, Vector3> &c, bool isEnd, const Vector3 &slope) {
            const size_t n = poles.size(), p = c.degree;
            if (isEnd)
                poles[n - 2] = poles[n - 1] - slope * ((1.0 - c.knots[n - 1]) / (double)p);
            else
                poles[1] = poles[0] + slope * (c.knots[p + 1] / (double)p);
        }

        // the twist at each corner (a: u end, b: v end): the slope of the cross curve of the side that is fixed (has a face;
        // isFixed: x at v = 0, 1, y at u = 0, 1), the mean of the two sides' where both or neither is. A side that is not
        // fixed takes the twist as its cross curve's end slope (its second pole from the end), so the patch's cross derivative
        // along a fixed side has no part of the other side's twist
        std::array<std::array<Vector3, 2>, 2> Twisted(std::array<std::vector<Vector3>, 2> &x, std::array<std::vector<Vector3>, 2> &y, const Curve<double, Vector3> &u,
                                                      const Curve<double, Vector3> &v, const std::array<bool, 4> &isFixed) {
            std::array<Curve<double, Vector3>, 2> cx{u, u}, cy{v, v};
            std::array<std::array<Vector3, 2>, 2> twist;
            for (size_t a = 0; a < 2; ++a)
                for (size_t b = 0; b < 2; ++b) {
                    cx[b].poles = x[b];
                    cy[a].poles = y[a];
                    const Vector3 slopeX = EndSlope(cx[b], a == 1), slopeY = EndSlope(cy[a], b == 1);
                    twist[a][b] = isFixed[b] != isFixed[2 + a] ? (isFixed[b] ? slopeX : slopeY) : (slopeX + slopeY) * 0.5;
                    if (!isFixed[b])
                        SetEndSlope(x[b], u, a == 1, twist[a][b]);
                    if (!isFixed[2 + a])
                        SetEndSlope(y[a], v, b == 1, twist[a][b]);
                }
            return twist;
        }

        // the Hermite blended Coons patch S = P1 + P2 - T of the borders u (v = 0 and 1) and v (u = 0 and 1) with the cross
        // derivatives x (S_v along u at v = 0 and 1) and y (S_u along v at u = 0 and 1), as poles of the borders' own spaces:
        // P1 the cubic Hermite across of u and x, P2 of v and y, T the bicubic Hermite of the corners' points, x and y there
        // and the twists (twist[a][b] at u = a, v = b); the borders are the poles of u and v, exactly
        BSplineMap HermiteCoons(std::vector<Curve<double, Vector3>> u, std::vector<Curve<double, Vector3>> v, const std::array<std::vector<Vector3>, 2> &x,
                                const std::array<std::vector<Vector3>, 2> &y, const std::array<std::array<Vector3, 2>, 2> &twist) {
            const size_t nu = u[0].poles.size(), nv = v[0].poles.size();
            const std::vector<double> bezier{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
            std::vector<Vector3> across(nu * 4), along(4 * nv), corners(16);
            for (size_t i = 0; i < nu; ++i) {
                const std::array<Vector3, 4> h = HermitePoles(u[0].poles[i], x[0][i], u[1].poles[i], x[1][i]);
                std::copy(h.begin(), h.end(), across.begin() + (std::ptrdiff_t)(4 * i));
            }
            for (size_t j = 0; j < nv; ++j) {
                const std::array<Vector3, 4> h = HermitePoles(v[0].poles[j], y[0][j], v[1].poles[j], y[1][j]);
                for (size_t a = 0; a < 4; ++a)
                    along[a * nv + j] = h[a];
            }
            for (size_t a = 0; a < 2; ++a)
                for (size_t b = 0; b < 2; ++b) {
                    const Vector3 point = a == 0 ? (b == 0 ? u[0].poles.front() : u[1].poles.front()) : (b == 0 ? u[0].poles.back() : u[1].poles.back());
                    const Vector3 su = y[a][b == 0 ? 0 : nv - 1], sv = x[b][a == 0 ? 0 : nu - 1];
                    const double sa = a == 0 ? 1.0 : -1.0, sb = b == 0 ? 1.0 : -1.0;
                    for (size_t i = 0; i < 2; ++i)
                        for (size_t j = 0; j < 2; ++j)
                            corners[(a == 0 ? i : 3 - i) * 4 + (b == 0 ? j : 3 - j)] =
                                point + su * (sa * (double)i / 3.0) + sv * (sb * (double)j / 3.0) + twist[a][b] * (sa * sb * (double)(i * j) / 9.0);
                }
            std::vector<BSplineMap> parts;
            parts.emplace_back(u[0].degree, 3, u[0].knots, bezier, std::move(across), std::vector<double>{}, false, false);
            parts.emplace_back(3, v[0].degree, bezier, v[0].knots, std::move(along), std::vector<double>{}, false, false);
            parts.emplace_back(3, 3, bezier, bezier, std::move(corners), std::vector<double>{}, false, false);
            Aligned(parts, u, v);
            const size_t m = parts[0].UCount(), n = parts[0].VCount();
            std::vector<Vector3> poles(m * n);
            for (size_t k = 0; k < m * n; ++k)
                poles[k] = parts[0].poles[k] + parts[1].poles[k] - parts[2].poles[k];
            for (size_t i = 0; i < m; ++i) {
                poles[i * n] = u[0].poles[i];
                poles[i * n + n - 1] = u[1].poles[i];
            }
            for (size_t j = 0; j < n; ++j) {
                poles[j] = v[0].poles[j];
                poles[(m - 1) * n + j] = v[1].poles[j];
            }
            return BSplineMap(parts[0].uDegree, parts[0].vDegree, parts[0].uKnots, parts[0].vKnots, std::move(poles), {}, false, false);
        }

        // the poles of the map's cross derivative along its border side (0: v = 0, 1: v = 1, 2: u = 0, 3: u = 1; inwards at 1 and
        // 3): the first inner pole row's step over the knot, as the skins' own end conditions
        std::vector<Vector3> BorderSlopes(const BSplineMap &map, size_t side) {
            const size_t nu = map.UCount(), nv = map.VCount(), p = map.uDegree, q = map.vDegree;
            std::vector<Vector3> out;
            for (size_t k = 0; k < (side < 2 ? nu : nv); ++k) {
                const auto at = [&](size_t i, size_t j) { return map.poles[i * nv + j]; };
                if (side == 0)
                    out.push_back((at(k, 1) - at(k, 0)) * ((double)q / map.vKnots[q + 1]));
                else if (side == 1)
                    out.push_back((at(k, nv - 2) - at(k, nv - 1)) * ((double)q / (1.0 - map.vKnots[nv - 1])));
                else if (side == 2)
                    out.push_back((at(1, k) - at(0, k)) * ((double)p / map.uKnots[p + 1]));
                else
                    out.push_back((at(nu - 2, k) - at(nu - 1, k)) * ((double)p / (1.0 - map.uKnots[nu - 1])));
            }
            return out;
        }

        // a fill's boundary: its pieces in order around, each from one corner to the next, the pieces' own curves the edges
        class Filling {
            private:
                const std::string &call;
                std::vector<Curve<double, Vector3>> pieces;
                Ruling &r;
                std::vector<uint32_t> corners;
                std::vector<Chain> sides;
                std::vector<LoftEnd> supports;

                static Curve<double, Vector3> Line1(const Vector3 &from, const Vector3 &to) {
                    Curve<double, Vector3> c;
                    c.degree = 1;
                    c.knots = {0.0, 0.0, 1.0, 1.0};
                    c.poles = {from, to};
                    return c;
                }
                const Vector3 &Corner(size_t k) const { return pieces[k % pieces.size()].poles.front(); }
                static std::vector<std::vector<Curve<double, Vector3>>> Singles(const std::vector<Curve<double, Vector3>> &given) {
                    std::vector<std::vector<Curve<double, Vector3>>> out;
                    for (const Curve<double, Vector3> &c : given)
                        out.push_back({c});
                    return out;
                }

            public:
                Filling(const std::vector<Curve<double, Vector3>> &given, const std::string &call, Ruling &ruling) : Filling(Singles(given), call, ruling) {}
                Filling(const std::vector<std::vector<Curve<double, Vector3>>> &chains, const std::string &call, Ruling &ruling) : call(call), r(ruling) {
                    for (const std::vector<Curve<double, Vector3>> &chain : chains)
                        pieces.push_back(JoinedCurveOf(chain));
                    CloseEnds(pieces, call);
                    for (size_t k = 0; k < pieces.size(); ++k)
                        corners.push_back(r.AddVertex(Corner(k)));
                    for (size_t k = 0; k < chains.size(); ++k) {
                        std::vector<uint32_t> at{corners[k]};
                        for (size_t j = 1; j < chains[k].size(); ++j)
                            at.push_back(r.AddVertex(chains[k][j].poles.front()));
                        at.push_back(corners[(k + 1) % pieces.size()]);
                        sides.emplace_back();
                        for (size_t j = 0; j < chains[k].size(); ++j)
                            sides.back().push_back(r.AddEdge(FreeSpline3d{chains[k][j]}, at[j], at[j + 1], nullptr));
                    }
                }
                Filling(std::vector<Curve<double, Vector3>> given, const std::string &call, Ruling &ruling, std::vector<uint32_t> at, std::vector<Chain> edges)
                    : call(call), pieces(std::move(given)), r(ruling), corners(std::move(at)), sides(std::move(edges)) {}
                Vector3 Mean() const {
                    Vector3 sum;
                    for (size_t k = 0; k < pieces.size(); ++k)
                        sum = sum + Corner(k);
                    return sum / (double)pieces.size();
                }
                void Support(std::vector<LoftEnd> ends) {
                    supports = std::move(ends);
                    supports.resize(pieces.size());
                }
                bool IsSupported() const;
                bool HasStraightCorner() const;
                void Coons4();
                void Hermite4();
                void OnSupports();
                void Sided(const Vector3 &centre);
                void SidedOnSupport();
                void Lens(const std::array<std::vector<LoftEnd>, 2> &each);
                void Fill(const std::optional<Vector3> &through);
                void Passing(Curve<double, Vector3> curve);

            private:
                std::array<std::vector<Curve<double, Vector3>>, 2> Opposite() const;
                bool IsHermite() const;
                std::vector<Vector3> SideCross(size_t k, const std::vector<Curve<double, Vector3>> &row, const Vector3 &a, const Vector3 &b) const;
                std::optional<Across> AcrossAt(size_t k, const Vector3 &toward) const;
                std::vector<Vector3> Crosses(size_t k, const std::vector<Curve<double, Vector3>> &row, const std::optional<Across> &exact) const;
                Vector3 PlaneNormal(const std::vector<std::optional<Vector3>> &start) const;
                Vector3 LiftedCentre(const std::vector<std::optional<Vector3>> &start) const;
                void TellSeams(const std::vector<BSplineMap> &maps) const;
                Vector3 InWedge(size_t k, size_t j, const Vector3 &w) const;
                std::vector<Vector3> CornerDirections(const std::vector<std::vector<Vector3>> &first, const Vector3 &centre) const;
                std::vector<Vector3> CrossPoles(size_t k, std::vector<Curve<double, Vector3>> &row, const std::optional<Across> &exact, const std::vector<Vector3> &corner, double length) const;
        };

        // a corner where the piece's end tangent and the next piece's start tangent are parallel and the same way, to the last bits
        bool Filling::HasStraightCorner() const {
            for (size_t k = 0; k < pieces.size(); ++k) {
                const Curve<double, Vector3> &in = pieces[k], &out = pieces[(k + 1) % pieces.size()];
                const Vector3 a = in.poles.back() - in.poles[in.poles.size() - 2], b = out.poles[1] - out.poles.front();
                if (Norm(Cross(a, b)) <= 16.0 * std::numeric_limits<double>::epsilon() * Norm(a) * Norm(b) && Dot(a, b) > 0.0)
                    return true;
            }
            return false;
        }

        // four pieces as two pairs of opposite curves, piece 1 and 3 across from one another, 2 and 4: u along piece 1 (v = 0) and
        // piece 3 turned (v = 1), v along piece 4 turned (u = 0) and piece 2 (u = 1); each pair matched, the ends the corners
        std::array<std::vector<Curve<double, Vector3>>, 2> Filling::Opposite() const {
            std::vector<Curve<double, Vector3>> u{Unit(pieces[0]), Backwards(Unit(pieces[2]))}, v{Backwards(Unit(pieces[3])), Unit(pieces[1])};
            Matched(u);
            Matched(v);
            const std::array<std::array<size_t, 2>, 2> ends{{{0, 1}, {3, 2}}};
            for (size_t k = 0; k < 2; ++k) {
                u[k].poles.front() = Corner(ends[k][0]);
                u[k].poles.back() = Corner(ends[k][1]);
                v[k].poles.front() = Corner(k == 0 ? 0 : 1);
                v[k].poles.back() = Corner(k == 0 ? 3 : 2);
            }
            return {std::move(u), std::move(v)};
        }

        // four pieces: the bilinear Coons patch, so the pieces are the patch's borders and its edges
        void Filling::Coons4() {
            const auto [u, v] = Opposite();
            BSplineMap map = Coons(u, v, false, {call + "(boundary)", "the opposite pieces", "give pieces whose weights change less"});
            Skin::CheckUnfolded(map, {0.0, 1.0}, {false, false}, call);
            r.NetOf(std::move(map), sides[0], sides[2], sides[3], sides[1], nullptr, false);
        }

        // four polynomial pieces with real corners
        bool Filling::IsHermite() const {
            return pieces.size() == 4 && !HasStraightCorner() && std::ranges::all_of(pieces, [](const Curve<double, Vector3> &c) { return c.weights.empty(); });
        }

        // piece k's cross derivative at each pole of its row (towards the row's other curve): the corners' vectors a and b blended
        // along the row, on a piece with a face projected to the face's tangent plane there
        std::vector<Vector3> Filling::SideCross(size_t k, const std::vector<Curve<double, Vector3>> &row, const Vector3 &a, const Vector3 &b) const {
            const bool isSupported = supports[k].order > 0;
            std::vector<Vector3> directions;
            if (isSupported)
                directions = Crosses(k, row, std::nullopt);
            std::vector<Vector3> out;
            const std::vector<double> xi = Greville(row[0]);
            for (size_t i = 0; i < xi.size(); ++i) {
                Vector3 d = a * (1.0 - xi[i]) + b * xi[i];
                if (isSupported) {
                    const Vector3 t = Normalized(row[0].At(row[0].First() + (row[0].Last() - row[0].First()) * xi[i], 1));
                    d = directions[i] * Dot(d, directions[i]) + t * Dot(d, t);
                }
                out.push_back(d);
            }
            return out;
        }

        // four pieces with real corners, some with faces: the one face of the Hermite blended Coons patch (`HermiteCoons`), the
        // cross derivatives along a side the corners' vectors (the neighbouring pieces' tangents) blended, in the face's tangent
        // plane on a piece with a face. The tangent plane's proven miss measured on the patch's own cross derivative along each
        // piece with a face; above the bound every span of the pieces is halved (exact knot insertion), up to seven times, then
        // told (a crease at a corner, where the corner's twists of the two sides' faces cannot agree) or refused
        void Filling::Hermite4() {
            constexpr size_t most = 7;
            std::array<std::vector<Curve<double, Vector3>>, 2> pairs = Opposite();
            std::vector<Curve<double, Vector3>> &u = pairs[0], &v = pairs[1];
            const std::array<size_t, 4> piece{0, 2, 3, 1};
            double previous = std::numeric_limits<double>::infinity();
            while (u[0].poles.size() < 4)
                Halved(u);
            while (v[0].poles.size() < 4)
                Halved(v);
            for (size_t attempt = 0;; ++attempt) {
                const auto slope = [](const Curve<double, Vector3> &c, bool isEnd) { return c.At(isEnd ? c.Last() : c.First(), 1); };
                std::array<std::vector<Vector3>, 2> x{SideCross(0, {u[0], u[1]}, slope(v[0], false), slope(v[1], false)),
                                                           SideCross(2, {u[1], u[0]}, slope(v[0], true), slope(v[1], true))};
                std::array<std::vector<Vector3>, 2> y{SideCross(3, {v[0], v[1]}, slope(u[0], false), slope(u[1], false)),
                                                           SideCross(1, {v[1], v[0]}, slope(u[0], true), slope(u[1], true))};
                const std::array<bool, 4> isFixed{supports[0].order > 0, supports[2].order > 0, supports[3].order > 0, supports[1].order > 0};
                const std::array<std::array<Vector3, 2>, 2> twist = Twisted(x, y, u[0], v[0], isFixed);
                BSplineMap map = HermiteCoons(u, v, x, y, twist);
                const std::array<Curve<double, Vector3>, 4> borders{URow(map, 0), URow(map, map.VCount() - 1), UColumn(map, 0), UColumn(map, map.UCount() - 1)};
                double worst = 0.0;
                size_t at = 0;
                for (size_t s = 0; s < 4; ++s) {
                    const size_t k = piece[s];
                    if (supports[k].order == 0)
                        continue;
                    const std::optional<double> proven = ProvenMiss(supports[k], borders[s], BorderSlopes(map, s));
                    if (!proven)
                        throw std::invalid_argument(call + "(" + supports[k].face + "): the tangent plane along a piece is proven for a plane, cylinder, sphere, cone, torus, B-spline "
                                                    "and offset face, not for a fillet's rolling-ball surface; fill to a face of one of those kinds");
                    if (*proven / supports[k].miss > worst) {
                        worst = *proven / supports[k].miss;
                        at = k;
                    }
                }
                const double bound = supports[at].miss;
                if (worst > 1.0 && !std::isfinite(worst) && attempt == most)
                    throw std::invalid_argument(call + "(boundary): piece " + std::to_string(at + 1) + " does not follow " + supports[at].face + " within 5e-8 (a polynomial pre-image of its points "
                                                "on the face is not proven that close after " + std::to_string(most) + " halvings); give a piece that lies on the face");
                if (worst <= 1.0 || (std::isfinite(worst) && (attempt == most || worst > 0.9 * previous))) {
                    if (worst > 1.0)
                        Warning() << call + "(boundary): piece " + std::to_string(at + 1) + " is tangent to " + supports[at].face + " within " + NumberText(worst * bound, 3) +
                                         " rad, more than " + NumberText(bound, 3) + "; the creases told at its corners keep it from closer";
                    Skin::CheckUnfolded(map, {0.0, 1.0}, {false, false}, call);
                    r.NetOf(std::move(map), sides[0], sides[2], sides[3], sides[1], nullptr, false);
                    return;
                }
                previous = worst;
                Halved(u);
                Halved(v);
            }
        }

        // n pieces: n patches about the centre, patch k from piece k to the centre by the spokes from its two corners,
        // each spoke one edge of its two patches; a Coons patch whose side across from the piece is the centre
        void Filling::Sided(const Vector3 &centre) {
            const uint32_t middle = r.AddVertex(centre);
            const size_t n = pieces.size();
            std::vector<uint32_t> spokes;
            for (size_t k = 0; k < n; ++k) {
                const std::optional<uint32_t> spoke = r.Rule(corners[k], middle, nullptr);
                if (!spoke)
                    throw std::invalid_argument(call + "(through=): the point is corner " + std::to_string(k + 1) + " of the boundary; give a point off the boundary");
                spokes.push_back(*spoke);
            }
            for (size_t k = 0; k < n; ++k) {
                std::vector<Curve<double, Vector3>> u{Unit(pieces[k]), Unit(pieces[k])}, v{Line1(Corner(k), centre), Line1(Corner(k + 1), centre)};
                Matched(u);
                Matched(v);
                u[0].poles.front() = Corner(k);
                u[0].poles.back() = Corner(k + 1);
                u[1].poles.assign(u[1].poles.size(), centre);
                BSplineMap map = Coons(u, v, false, {call + "(boundary)", "the piece, the spokes and the centre", "give pieces whose weights change less"});
                Skin::CheckUnfolded(map, {0.0, 1.0}, {false, true}, call);
                r.NetOf(std::move(map), sides[k], {}, {spokes[k]}, {spokes[(k + 1) % n]}, nullptr, false);
            }
        }


        // four polynomial pieces with real corners one face, else patches about a centre
        void Filling::OnSupports() {
            if (IsHermite())
                Hermite4();
            else
                SidedOnSupport();
        }

        // some piece has a face: tangent to the faces of those pieces, free along the others; curvature continuity is not built
        bool Filling::IsSupported() const {
            if (std::ranges::any_of(supports, [](const LoftEnd &e) { return e.order > 1; }))
                throw std::invalid_argument(call + "(boundary): curvature continuity of a fill is built on four pieces with one smooth face only; give a tangent continuity");
            return std::ranges::any_of(supports, [](const LoftEnd &e) { return e.order > 0; });
        }

        // four pieces with real corners a Coons patch, else (and with a through point) patches about a centre, the point or the
        // mean of the corners
        void Filling::Fill(const std::optional<Vector3> &through) {
            if (pieces.size() == 4 && !through && !HasStraightCorner())
                Coons4();
            else
                Sided(through ? *through : Mean());
        }

        // a curve from one corner to another that is not next to it splits the fill in two, the curve one edge of both and each
        // filled about its own boundary (the seam G0)
        void Filling::Passing(Curve<double, Vector3> curve) {
            const size_t n = pieces.size();
            const auto cornerAt = [&](const Vector3 &p, const std::string &end) {
                for (size_t k = 0; k < n; ++k)
                    if (Norm(p - Corner(k)) <= ssi::PointRounding(Norm(Corner(k))))
                        return k;
                throw std::invalid_argument(call + "(through=): the curve's " + end + " is not a corner of the boundary; a passing curve runs from corner to corner");
            };
            const size_t i = cornerAt(curve.poles.front(), "start"), j = cornerAt(curve.poles.back(), "end");
            if (i == j || (i + 1) % n == j || (j + 1) % n == i)
                throw std::invalid_argument(call + "(through=): the curve joins corners " + std::to_string(i + 1) + " and " + std::to_string(j + 1) +
                                            ", the same or next to one another; a passing curve runs between corners with a piece between on both sides");
            curve.poles.front() = Corner(i);
            curve.poles.back() = Corner(j);
            const uint32_t shared = r.AddEdge(FreeSpline3d{curve}, corners[i], corners[j], nullptr);
            for (const std::array<size_t, 2> &run : {std::array<size_t, 2>{i, j}, std::array<size_t, 2>{j, i}}) {
                std::vector<Curve<double, Vector3>> ps;
                std::vector<uint32_t> at;
                std::vector<Chain> edges;
                for (size_t k = run[0]; k != run[1]; k = (k + 1) % n) {
                    ps.push_back(pieces[k]);
                    at.push_back(corners[k]);
                    edges.push_back(sides[k]);
                }
                ps.push_back(run[0] == i ? curve.Reversed() : curve);
                at.push_back(corners[run[1]]);
                edges.push_back({shared});
                Filling(std::move(ps), call, r, std::move(at), std::move(edges)).Fill(std::nullopt);
            }
        }

        // the support's derivative across piece k where the piece is a circle through its ends and middle (its fourth point
        // checked, within the stored tube or the last bits) about the axis of a plane, cylinder, cone, sphere or torus, pointing
        // towards the point toward; none where it is not
        std::optional<Across> Filling::AcrossAt(size_t k, const Vector3 &toward) const {
            const Curve<double, Vector3> &c = pieces[k];
            const double first = c.First(), last = c.Last();
            const Vector3 p0 = Corner(k), a = Corner(k + 1) - p0, b = c.At(0.5 * (first + last)) - p0, n = Cross(a, b);
            const double along = Dot(n, n);
            if (!(along > 0.0))
                return std::nullopt;
            const Vector3 centre = p0 + (Cross(b, n) * (0.5 * Dot(a, a)) + Cross(n, a) * (0.5 * Dot(b, b))) * (1.0 / along);
            const double radius = Norm(p0 - centre);
            LoftEnd end = supports[k];
            end.tolerance = std::max(end.tolerance, ssi::PointRounding(radius));
            if (!(std::abs(Norm(c.At(0.75 * first + 0.25 * last) - centre) - radius) <= end.tolerance))
                return std::nullopt;
            return AcrossAbout(end, centre, radius, n * (1.0 / std::sqrt(along)), p0, toward, call);
        }

        // the face's unit direction across piece k at each pole of the row: the circle's own (`Across`), else `GeneralRows`
        // at the poles' Greville stations, towards the row's other curve
        std::vector<Vector3> Filling::Crosses(size_t k, const std::vector<Curve<double, Vector3>> &row, const std::optional<Across> &exact) const {
            std::vector<Vector3> out;
            if (exact)
                for (const Vector3 &p : row[0].poles)
                    out.push_back(exact->Direction(p, 1.0));
            else {
                const std::vector<std::vector<CrossRow>> rows = GeneralRows(supports[k], std::vector<std::vector<Curve<double, Vector3>>>{row}, 0, 1, false, call);
                for (const CrossRow &x : rows[0])
                    out.push_back(x.d);
            }
            // the side inside the boundary: along n x t, n the corners' polygon normal in the loop's order and t the piece's
            // tangent, not towards the corners' mean (on a long curved boundary the mean lies behind a piece's tangent plane:
            // two pieces on the car's door top got opposite sides)
            const Vector3 mean = Mean();
            Vector3 normal;
            for (size_t j = 0; j < pieces.size(); ++j)
                normal = normal + Cross(Corner(j) - mean, Corner(j + 1) - mean);
            const std::vector<double> xi = Greville(row[0]);
            double facing = 0.0;
            for (size_t i = 0; i < out.size(); ++i)
                facing += Dot(out[i], Cross(normal, row[0].At(row[0].First() + (row[0].Last() - row[0].First()) * xi[i], 1)));
            if (facing < 0.0)
                for (Vector3 &d : out)
                    d = d * -1.0;
            return out;
        }

        // the corners' mean lifted along their best-fit normal (the polygon's, towards the faces' cross directions) by h sin(a) /
        // (1 + sin(a)), h the mean apex height of the pieces' faces' tangent cones, a their mean half-angle: where each corner's cross direction reaches the line along the normal
        // through the mean; start[k]: the direction across piece k at its start, none for a piece without a face
        Vector3 Filling::PlaneNormal(const std::vector<std::optional<Vector3>> &start) const {
            const Vector3 mean = Mean();
            Vector3 normal, sum;
            for (size_t k = 0; k < pieces.size(); ++k) {
                normal = normal + Cross(Corner(k) - mean, Corner(k + 1) - mean);
                if (start[k])
                    sum = sum + *start[k];
            }
            return normal * ((Dot(normal, sum) < 0.0 ? -1.0 : 1.0) / Norm(normal));
        }

        Vector3 Filling::LiftedCentre(const std::vector<std::optional<Vector3>> &start) const {
            const Vector3 mean = Mean(), normal = PlaneNormal(start);
            double apex = 0.0, sine = 0.0;
            size_t count = 0;
            for (size_t k = 0; k < pieces.size(); ++k) {
                if (!start[k])
                    continue;
                const Vector3 p = Corner(k), &x = *start[k], in = (mean - p) - normal * Dot(mean - p, normal);
                const double run = Dot(x, in) / Norm(in);
                if (!(run > 0.0))
                    throw std::invalid_argument(call + "(boundary): the face of piece " + std::to_string(k + 1) + " leaves its piece square to the fill's plane or away "
                                                "from its middle, so no centre rises from it; give a passing point (through=)");
                apex += Dot(p - mean, normal) + Norm(in) * Dot(x, normal) / run;
                sine += run / std::hypot(run, Dot(x, normal));
                ++count;
            }
            sine /= (double)count;
            return mean + normal * (apex / (double)count * sine / (1.0 + sine));
        }

        // the spoke at corner k from the one face (of piece j) there: its direction across `w` where that lies strictly between the
        // two pieces' tangents by more than the tangent bound, else (along one of them it would fold the patch of that piece) the bisector of those tangents
        // projected into the face's tangent plane, which G1 needs and not the direction across
        Vector3 Filling::InWedge(size_t k, size_t j, const Vector3 &w) const {
            const size_t n = pieces.size();
            const Curve<double, Vector3> &in = pieces[(k + n - 1) % n], &out = pieces[k];
            const Vector3 a = Normalized(out.poles[1] - out.poles.front()), b = Normalized(in.poles[in.poles.size() - 2] - in.poles.back()), wedge = Cross(a, b);
            if (Norm(wedge) == 0.0 || (Dot(Cross(a, w), wedge) > supports[j].miss * Norm(wedge) && Dot(Cross(w, b), wedge) > supports[j].miss * Norm(wedge)))
                return w;
            const Vector3 normal = Normalized(Normal(supports[j].support, ToUV(supports[j].support, Corner(k))));
            const Vector3 middle = a + b;
            return Normalized(middle - normal * Dot(middle, normal));
        }

        // the direction the spoke leaves each corner: with a face on both pieces there the bisector of their directions across
        // (told where they differ by more than the bound: a crease), with one the direction across that piece, with none the
        // chord to the centre; first[k]: the faces' unit directions at the poles of piece k, none without a face
        std::vector<Vector3> Filling::CornerDirections(const std::vector<std::vector<Vector3>> &first, const Vector3 &centre) const {
            const size_t n = pieces.size();
            std::vector<Vector3> out;
            for (size_t k = 0; k < n; ++k) {
                const size_t before = (k + n - 1) % n;
                const bool isIn = !first[before].empty(), isOut = !first[k].empty();
                if (isIn && isOut) {
                    const Vector3 w = Bisector(first[before].back(), first[k].front(), call);
                    double sine = 0.0;
                    for (const size_t j : {before, k})
                        sine = std::max(sine, std::abs(Dot(w, Normalized(Normal(supports[j].support, ToUV(supports[j].support, Corner(k)))))));
                    if (sine > supports[k].miss)
                        Warning() << call + "(boundary): the faces of pieces " + std::to_string(before + 1) + " and " + std::to_string(k + 1) + " meet at corner " + std::to_string(k + 1) +
                                         " in a crease; the fill leaves it " + NumberText(std::asin(std::min(sine, 1.0)), 3) + " rad off the tangent plane of one of them, so it is tangent to them only "
                                         "within that angle near the corner";
                    out.push_back(w);
                } else if (isIn || isOut)
                    out.push_back(InWedge(k, isIn ? before : k, isIn ? first[before].back() : first[k].front()));
                else
                    out.push_back(Normalized(centre - Corner(k)));
            }
            return out;
        }

        // piece k's cross vector (the unit direction times length) at each pole of its row, the ends the corners' spoke
        // directions: the face's directions where the piece has one, else the corners' blended along the row. Not a circle about a
        // face's axis the row is halved (exact knot insertion) until the proven miss of the face's tangent plane is within the
        // bound; where halving stops helping (a crease at a corner) the miss is told
        std::vector<Vector3> Filling::CrossPoles(size_t k, std::vector<Curve<double, Vector3>> &row, const std::optional<Across> &exact, const std::vector<Vector3> &corner,
                                                 double length) const {
            constexpr size_t most = 7;
            const bool isProven = supports[k].order > 0 && !exact;
            double previous = std::numeric_limits<double>::infinity();
            for (size_t attempt = 0;; ++attempt) {
                std::vector<Vector3> unit;
                if (supports[k].order > 0)
                    unit = Crosses(k, row, exact);
                else
                    for (const double xi : Greville(row[0]))
                        unit.push_back(corner[k] * (1.0 - xi) + corner[(k + 1) % pieces.size()] * xi);
                // the face's directions turned into a corner's spoke over half the piece (`Fade`) where the spoke is unlike the face's
                // direction there by more than the tangent bound (a bisector where that runs along the neighbouring piece), each then
                // taken into the face's tangent plane: left at the corner alone, the poles next to it led the patch onto its
                // neighbour's (the car's cowl)
                if (isProven) {
                    const std::vector<double> xi = Greville(row[0]);
                    const std::array<Vector3, 2> spoke{corner[k], corner[(k + 1) % pieces.size()]};
                    const std::array<bool, 2> isTurned{Norm(Cross(spoke[0], Normalized(unit.front()))) > supports[k].miss || Dot(spoke[0], unit.front()) < 0.0,
                                                       Norm(Cross(spoke[1], Normalized(unit.back()))) > supports[k].miss || Dot(spoke[1], unit.back()) < 0.0};
                    std::optional<Vertex> last;
                    for (size_t i = 0; i < unit.size() && i < xi.size(); ++i) {
                        Vector3 d = unit[i];
                        for (const size_t end : {size_t{0}, size_t{1}}) {
                            const double w = isTurned[end] ? Fade(end == 0 ? xi[i] : 1.0 - xi[i]) : 0.0;
                            if (w > 0.0)
                                d = d * (1.0 - w) + spoke[end] * w;
                        }
                        const Vector3 p = row[0].At(row[0].First() + (row[0].Last() - row[0].First()) * xi[i]);
                        const Vector3 n = Normalized(Normal(supports[k].support, FootAlong(supports[k].support, p, last, std::max(supports[k].tolerance, ssi::PointRounding(Norm(p))))));
                        unit[i] = Normalized(d - n * Dot(d, n));
                    }
                }
                unit.front() = corner[k];
                unit.back() = corner[(k + 1) % pieces.size()];
                std::vector<Vector3> d1;
                for (const Vector3 &u : unit)
                    d1.push_back(u * length);
                if (!isProven)
                    return d1;
                const std::optional<double> proven = ProvenMiss(supports[k], row[0], d1);
                if (!proven)
                    throw std::invalid_argument(call + "(" + supports[k].face + "): the tangent plane along a piece is proven for a plane, cylinder, sphere, cone, torus, B-spline "
                                                "and offset face, not for a fillet's rolling-ball surface; fill to a face of one of those kinds");
                const double miss = *proven, bound = supports[k].miss;
                if (miss <= bound)
                    return d1;
                if (!std::isfinite(miss) && attempt == most)
                    throw std::invalid_argument(call + "(boundary): piece " + std::to_string(k + 1) + " does not follow " + supports[k].face + " within 5e-8 (a polynomial pre-image of its points "
                                                "on the face is not proven that close after " + std::to_string(most) + " halvings); give a piece that lies on the face");
                if (std::isfinite(miss) && (attempt == most || miss > 0.9 * previous)) {
                    Warning() << call + "(boundary): piece " + std::to_string(k + 1) + " is tangent to " + supports[k].face + " within " + NumberText(miss, 3) + " rad, more than " +
                                     NumberText(bound, 3) + "; the creases told at its corners keep it from closer";
                    return d1;
                }
                previous = miss;
                Halved(row);
            }
        }

        // the patches meet along their spokes with equal points; told where the normals of two neighbours there differ by more
        // than the bound (sampled on the spoke short of the centre, where the patches' normals are undefined)
        void Filling::TellSeams(const std::vector<BSplineMap> &maps) const {
            const size_t n = maps.size();
            for (size_t k = 0; k < n; ++k) {
                double sine = 0.0;
                for (size_t i = 1; i < 32; ++i) {
                    const double v = 0.9 * (double)i / 32.0;
                    sine = std::max(sine, Norm(Cross(Normalized(maps[k].Normal({0.0, v})), Normalized(maps[(k + n - 1) % n].Normal({1.0, v})))));
                }
                if (sine > supports[k].miss)
                    Warning() << call + "(boundary): the patches of pieces " + std::to_string((k + n - 1) % n + 1) + " and " + std::to_string(k + 1) + " meet at corner " + std::to_string(k + 1) +
                                     " along a spoke tangent only within " + NumberText(std::asin(std::min(sine, 1.0)), 3) + " rad (a crease of the fill's own)";
            }
        }

        // n patches about the centre tangent to the faces of their pieces (the others free): each the piece's skin to the point
        // across, the cross derivative of tension times the mean of the patches' lengths for all of them, so the spoke from a
        // corner is one curve for the two patches that meet there; a corner takes one direction (`CornerDirections`)
        void Filling::SidedOnSupport() {
            const size_t n = pieces.size();
            const Vector3 mean = Mean();
            std::vector<std::optional<Across>> exact(n);
            std::vector<std::vector<Curve<double, Vector3>>> rows;
            std::vector<std::vector<Vector3>> first(n);
            std::vector<std::optional<Vector3>> start(n);
            for (size_t k = 0; k < n; ++k) {
                rows.push_back({Unit(pieces[k]), Unit(pieces[k])});
                rows.back()[1].poles.assign(rows.back()[1].poles.size(), mean);
                if (supports[k].order == 0)
                    continue;
                exact[k] = AcrossAt(k, mean);
                first[k] = Crosses(k, rows[k], exact[k]);
                start[k] = first[k].front();
            }
            const Vector3 centre = LiftedCentre(start), normal = PlaneNormal(start);
            const std::vector<Vector3> corner = CornerDirections(first, centre);
            std::vector<Skin> skins;
            double length = 0.0;
            for (size_t k = 0; k < n; ++k) {
                rows[k][1].poles.assign(rows[k][1].poles.size(), centre);
                skins.emplace_back(std::vector<std::vector<Curve<double, Vector3>>>{rows[k]}, 1, 1, call);
                length += supports[k].tension * skins.back().Length();
            }
            length /= (double)n;
            std::vector<BSplineMap> maps;
            for (size_t k = 0; k < n; ++k) {
                std::array<Skin::End, 2> conditions;
                conditions[0].order = conditions[1].order = 1;
                conditions[0].d1 = CrossPoles(k, rows[k], exact[k], corner, length);
                for (const Vector3 &p : rows[k][0].poles) {
                    const Vector3 chord = centre - p;
                    conditions[1].d1.push_back((chord - normal * Dot(chord, normal)) * -1.0);
                }
                maps.push_back(skins[k].Map(rows[k], conditions, false));
            }
            TellSeams(maps);
            const uint32_t middle = r.AddVertex(centre);
            std::vector<uint32_t> spokes;
            for (size_t k = 0; k < n; ++k)
                spokes.push_back(r.AddEdge(FreeSpline3d{UColumn(maps[k], 0)}, corners[k], middle, nullptr));
            for (size_t k = 0; k < n; ++k) {
                Skin::CheckUnfolded(maps[k], skins[k].At(), {false, true}, call);
                r.NetOf(std::move(maps[k]), sides[k], {}, {spokes[k]}, {spokes[(k + 1) % n]}, nullptr, false);
            }
        }
    }

    namespace {
        // the map with U and V swapped (its pole net transposed)
        BSplineMap Swapped(const BSplineMap &m) {
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t b = 0; b < m.VCount(); ++b)
                for (size_t a = 0; a < m.UCount(); ++a) {
                    poles.push_back(m.poles[a * m.VCount() + b]);
                    if (!m.weights.empty())
                        weights.push_back(m.weights[a * m.VCount() + b]);
                }
            BSplineMap out(m.vDegree, m.uDegree, m.vKnots, m.uKnots, std::move(poles), std::move(weights), m.isVClosed, m.isUClosed);
            out.uScale = m.vScale;
            out.vScale = m.uScale;
            return out;
        }

        // two real corners, some piece with a face: two sides, one face lofted from side 0 to side 1 turned. The cross vector at
        // each pole the face's direction across where its piece has one (per piece the side towards the other curve), else the
        // chord to the other side; its length the chord's, so the patch closes to a point at each corner (the fold check takes
        // them as point ends). Each supported piece's miss proven (item 19) up to the span next to a corner, where the cross vector
        // closes to zero by construction, the rows halved (exact knot insertion) until within the bound or no longer helping,
        // then the two spans at the corners halved `most` times more (the part left out a 2^-most of them); told otherwise, and
        // the spans left out at the corners told
        void Filling::Lens(const std::array<std::vector<LoftEnd>, 2> &each) {
            constexpr size_t most = 7;
            std::vector<Curve<double, Vector3>> rows{Unit(pieces[0]), Backwards(Unit(pieces[1]))};
            Matched(rows);
            rows[0].poles.front() = rows[1].poles.front() = Corner(0);
            rows[0].poles.back() = rows[1].poles.back() = Corner(1);
            const auto crosses = [&](size_t side) {
                const Curve<double, Vector3> &c = rows[side], &o = rows[1 - side];
                const size_t n = each[side].size();
                std::vector<size_t> pieceOf;
                std::vector<Vector3> unit, out;
                std::vector<double> lengths, facing(n, 0.0);
                // the feet chained along a piece (`FootAlong`)
                std::optional<Vertex> last;
                size_t lastPiece = n;
                for (const double g : Greville(c)) {
                    const double u = c.First() + (c.Last() - c.First()) * g;
                    const size_t at = std::min((size_t)(g * (double)n), n - 1), k = side == 0 ? at : n - 1 - at;
                    const Vector3 p = c.At(u), chord = o.At(o.First() + (o.Last() - o.First()) * g) - p;
                    Vector3 d = Norm(chord) > 0.0 ? chord * (1.0 / Norm(chord)) : Vector3{};
                    if (k != lastPiece) {
                        last.reset();
                        lastPiece = k;
                    }
                    if (each[side][k].order > 0) {
                        const Vertex foot = FootAlong(each[side][k].support, p, last, std::max(each[side][k].tolerance, ssi::PointRounding(Norm(p))));
                        d = Normalized(Cross(Normal(each[side][k].support, foot), c.At(u, 1)));
                    }
                    facing[k] += Dot(d, chord);
                    pieceOf.push_back(k);
                    unit.push_back(d);
                    lengths.push_back(Norm(chord));
                }
                for (size_t i = 0; i < unit.size(); ++i)
                    out.push_back(unit[i] * ((facing[pieceOf[i]] < 0.0 ? -1.0 : 1.0) * lengths[i]));
                return out;
            };
            std::array<std::vector<Vector3>, 2> d1;
            double previous = std::numeric_limits<double>::infinity(), share = 0.0;
            size_t tips = 0, halvings = 0;
            // a tip where a tangent piece meets an untangent one leaving the face's tangent plane (its sine to it above the
            // piece's bound: no surface tangent at the corner): the tip's own span as the rows stand before any halving (its
            // end's share of the row) measured and warned, the bound held outside it
            const auto isIncompatibleAt = [&](bool isLast) {
                const std::array<const LoftEnd *, 2> ends{&each[0][isLast ? each[0].size() - 1 : 0], &each[1][isLast ? 0 : each[1].size() - 1]};
                if ((ends[0]->order > 0) == (ends[1]->order > 0))
                    return false;
                const size_t tangent = ends[0]->order > 0 ? 0 : 1;
                const double t = isLast ? rows[tangent].Last() : rows[tangent].First();
                const Vector3 corner = rows[tangent].At(t), along = rows[1 - tangent].At(t, 1);
                const Vector3 normal = Normal(ends[tangent]->support, ToUV(ends[tangent]->support, corner));
                return std::abs(Dot(Normalized(along), Normalized(normal))) > ends[tangent]->miss;
            };
            const std::array<bool, 2> isIncompatible{isIncompatibleAt(false), isIncompatibleAt(true)};
            const double tipShare = [&] {
                const Curve<double, Vector3> &c = rows[0];
                return std::max(c.knots[c.degree + 1] - c.First(), c.Last() - c.knots[c.knots.size() - c.degree - 2]) / (c.Last() - c.First());
            }();
            double atTips = 0.0, tipAngle = 0.0, tipBound = 0.0;
            std::optional<std::string> tipFace;
            static const Timer rounds("planex brep fill lens rounds", false), crossing("planex brep fill lens crosses"), proving("planex brep fill lens tangent proofs"),
                folding("planex brep fill lens unfolded");
            for (;;) {
                Profiler::Get().Record(rounds, Clock::now(), Clock::now());
                std::optional<Region> phase(std::in_place, crossing);
                d1 = {crosses(0), crosses(1)};
                phase.emplace(proving);
                share = 0.0;
                atTips = 0.0;
                double worst = 0.0;
                size_t at = 0, atSide = 0;
                for (size_t side = 0; side < 2; ++side) {
                    const Curve<double, Vector3> &c = rows[side];
                    const size_t n = each[side].size();
                    Curve<double, Vector3> x = c;
                    x.poles = d1[side];
                    for (size_t k = 0; k < n; ++k) {
                        if (each[side][k].order == 0)
                            continue;
                        const size_t j = side == 0 ? k : n - 1 - k;
                        double a = c.First() + (c.Last() - c.First()) * (double)j / (double)n, b = c.First() + (c.Last() - c.First()) * (double)(j + 1) / (double)n;
                        if (j == 0) {
                            a = c.knots[c.degree + 1];
                            share = std::max(share, (a - c.First()) / (c.Last() - c.First()));
                        }
                        if (j + 1 == n) {
                            b = c.knots[c.knots.size() - c.degree - 2];
                            share = std::max(share, (c.Last() - b) / (c.Last() - c.First()));
                        }
                        const double span = c.Last() - c.First();
                        const double tipA = j == 0 && isIncompatible[0] ? std::max(a, c.First() + tipShare * span) : a,
                                     tipB = j + 1 == n && isIncompatible[1] ? std::min(b, c.Last() - tipShare * span) : b;
                        for (const auto &[from, to] : {std::pair{a, tipA}, std::pair{tipB, b}})
                            if (to > from) {
                                const std::optional<double> own = ProvenMiss(each[side][k], c.Segment(from, to), x.Segment(from, to).poles);
                                if (own && !std::isfinite(*own)) {
                                    worst = *own;
                                    at = k;
                                    atSide = side;
                                } else if (own && *own / each[side][k].miss > atTips) {
                                    atTips = *own / each[side][k].miss;
                                    tipAngle = *own;
                                    tipBound = each[side][k].miss;
                                    tipFace = each[side][k].face;
                                }
                            }
                        a = tipA;
                        b = tipB;
                        if (!(b > a))
                            continue;
                        const std::optional<double> proven = ProvenMiss(each[side][k], c.Segment(a, b), x.Segment(a, b).poles);
                        if (!proven)
                            throw std::invalid_argument(call + "(" + each[side][k].face + "): the tangent plane along a piece is proven for a plane, cylinder, sphere, cone, torus, "
                                                        "B-spline and offset face, not for a fillet's rolling-ball surface; fill to a face of one of those kinds");
                        if (*proven / each[side][k].miss > worst) {
                            worst = *proven / each[side][k].miss;
                            at = k;
                            atSide = side;
                        }
                    }
                }
                if (worst <= 1.0 && tips < most) {
                    const Curve<double, Vector3> &c = rows[0];
                    Inserted(rows, {0.5 * (c.knots[c.degree] + c.knots[c.degree + 1]), 0.5 * (c.knots[c.knots.size() - c.degree - 2] + c.knots[c.knots.size() - c.degree - 1])});
                    ++tips;
                    continue;
                }
                if (worst <= 1.0)
                    break;
                const LoftEnd &end = each[atSide][at];
                if (!std::isfinite(worst) && halvings == most)
                    throw std::invalid_argument(call + "(boundary): a piece does not follow " + end.face + " within 5e-8 (a polynomial pre-image of its points on the face is not proven "
                                                "that close after " + std::to_string(most) + " halvings); give a piece that lies on the face");
                if (std::isfinite(worst) && (halvings == most || worst > 0.9 * previous)) {
                    Warning() << call + "(boundary): a piece is tangent to " + end.face + " within " + NumberText(worst * end.miss, 3) + " rad, more than " + NumberText(end.miss, 3);
                    break;
                }
                previous = worst;
                Halved(rows);
                ++halvings;
            }
            if (atTips > 1.0)
                Warning() << call + "(boundary): at a corner where a tangent piece meets an untangent one the fill is tangent to " + *tipFace + " within " +
                                 NumberText(tipAngle, 3) + " rad, more than " + NumberText(tipBound, 3) + " (the last " + NumberText(100.0 * tipShare, 2) +
                                 "% of a side at the corner)";
            if (share > 0.0)
                Warning() << call + "(boundary): the fill closes to a point at each of its two corners; its tangency to the faces is proven but for the last " +
                                 NumberText(100.0 * share, 2) + "% of a side at a corner, where it closes";
            Skin skin(std::vector<std::vector<Curve<double, Vector3>>>{rows}, 1, 1, call);
            std::array<Skin::End, 2> ends;
            for (size_t side = 0; side < 2; ++side) {
                ends[side].order = 1;
                ends[side].d1 = d1[side];
            }
            BSplineMap map = skin.Map(rows, ends, false);
            {
                Region timed(folding);
                Skin::CheckUnfolded(Swapped(map), {0.0, 1.0}, {true, true}, call);
            }
            r.NetOf(std::move(map), sides[0], sides[1], {}, {}, nullptr, false);
        }
    }

    // each edge of the wire on its plane a piece, its ends the vertices' points
    std::vector<Curve<double, Vector3>> PiecesOf(const Wire &wire) {
        const AxisSystem plane = wire.Axes();
        std::vector<Curve<double, Vector3>> out;
        for (const Edge &e : wire.Edges()) {
            out.push_back(NurbsOf(e, plane));
            out.back().poles.front() = plane.ToXYZ(StartOf(e));
            out.back().poles.back() = plane.ToXYZ(EndOf(e));
        }
        return out;
    }

    namespace {

        // the plane through some poles: through the first, its normal across the two spanning most (for a straight run the
        // plane the run and the coordinate axis least along it span), turned so its first nonzero component is positive (the
        // same normal for sections traced in either sense)
        AxisSystem PlaneThrough(const std::vector<Vector3> &poles) {
            const Vector3 &p0 = poles.front();
            const auto from = [&](const Vector3 &a, const Vector3 &b) { return Norm(a - p0) < Norm(b - p0); };
            const Vector3 far = *std::max_element(poles.begin(), poles.end(), from) - p0;
            Vector3 across{};
            for (const Vector3 &q : poles) {
                const Vector3 c = Cross(far, q - p0);
                if (Norm(c) > Norm(across))
                    across = c;
            }
            if (Norm(across) == 0.0) {
                const double ax = std::abs(far.x), ay = std::abs(far.y), az = std::abs(far.z);
                across = Cross(far, ax <= ay && ax <= az ? Vector3{1.0, 0.0, 0.0} : ay <= az ? Vector3{0.0, 1.0, 0.0} : Vector3{0.0, 0.0, 1.0});
            }
            const double first = across.x != 0.0 ? across.x : across.y != 0.0 ? across.y : across.z;
            return AxisSystem(p0, across * (first < 0.0 ? -1.0 : 1.0), far);
        }

        // the plane x, y or z = const through the first pole, its axes along the coordinate axes, so the poles come back exactly
        AxisSystem CoordinatePlane(const Vector3 &p0, size_t axis) {
            const std::array<Vector3, 3> units{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
            return AxisSystem(units[axis] * Dot(units[axis], p0), units[axis], units[(axis + 1) % 3]);
        }

    }

    // px3's swept properties: a profile element's, without its id and its links
    Properties Carried(const Properties &p) {
        return ChangedProperties(p, [](ShapeProperties &q) {
            q.id.reset();
            q.edge3d.reset();
            q.cut.reset();
        });
    }

    // the curves' plane where all their poles lie in one (to the rounding of their coordinates, `AxisSystem::IsOn`): a
    // coordinate plane where that is one, else the plane through the poles
    std::optional<AxisSystem> PlaneOfCurves(const std::vector<Curve<double, Vector3>> &cs) {
        std::vector<Vector3> poles;
        for (const Curve<double, Vector3> &c : cs)
            poles.insert(poles.end(), c.poles.begin(), c.poles.end());
        const auto holds = [&](const AxisSystem &plane) {
            return std::all_of(poles.begin(), poles.end(), [&](const Vector3 &q) { return plane.IsOn(q); });
        };
        std::vector<AxisSystem> candidates;
        for (size_t axis = 0; axis < 3; ++axis)
            candidates.push_back(CoordinatePlane(poles.front(), axis));
        candidates.push_back(PlaneThrough(poles));
        for (const AxisSystem &plane : candidates)
            if (holds(plane))
                return plane;
        return std::nullopt;
    }

    // planar curves as a planex Wire on their plane, their poles' rounding off it dropped
    Wire WireOn(const AxisSystem &plane, const std::vector<Curve<double, Vector3>> &cs) {
        Wire w(plane);
        for (const Curve<double, Vector3> &c : cs) {
            Curve<double, Vertex> flat;
            flat.degree = c.degree;
            flat.knots = c.knots;
            flat.weights = c.weights;
            for (const Vector3 &q : c.poles)
                flat.poles.push_back(plane.ToHV(q));
            if (flat.degree == 1 && flat.poles.size() == 2)
                w.Add(Line(flat.poles.front(), flat.poles.back()));
            else
                for (Spline &sp : Spline::FromCurve(flat))
                    w.Add(std::move(sp));
        }
        return w;
    }

    // px3's curves read as a flat profile (px3 on OCC's FromOCC of them): on the plane of their exact curves, a line a Line, a
    // round an Arc or a closed one a Circle between its vertices' points, a spline its curve's; each with its edge's
    // properties carried. None where they lie in no plane
    std::optional<Wire> FlatWireOf(const Shape3d &curves) {
        std::vector<Curve<double, Vector3>> exact;
        for (const Edge3d &e : curves.Edges()) {
            const std::optional<Curve<double, Vector3>> c = SpaceCurve(e, {curves.Vertices()[e.start].point, curves.Vertices()[e.end].point});
            if (!c)
                throw std::invalid_argument("a curve on a fillet's surface has no curve in space yet");
            exact.push_back(*c);
        }
        const std::optional<AxisSystem> plane = PlaneOfCurves(exact);
        if (!plane)
            return std::nullopt;
        Wire w(*plane);
        for (size_t k = 0; k < exact.size(); ++k) {
            const Edge3d &e = curves.Edges()[k];
            const auto add = [&](Edge piece) {
                SetProps(piece, Carried(e.props));
                w.Add(std::move(piece));
            };
            const Vertex a = plane->ToHV(curves.Vertices()[e.start].point), b = plane->ToHV(curves.Vertices()[e.end].point);
            const std::optional<Round3d> round = e.IsLine() ? std::nullopt : e.Round();
            if (e.IsLine())
                add(Line(a, b));
            else if (round && e.start == e.end)
                add(Circle(plane->ToHV(round->center), a, Dot(round->axis, plane->Normal()) > 0.0));
            else if (round)
                add(Arc(a, b, plane->ToHV(round->center), Dot(round->axis, plane->Normal()) > 0.0));
            else {
                const Wire curve = WireOn(*plane, {exact[k]});
                for (const Edge &piece : curve.Edges())
                    add(piece);
            }
        }
        return w;
    }

    // wires on one plane (an outer loop and its holes, the same Wire::Axes) the plane's face, its edges the wires' own
    Shape3d PlanarFill(const std::vector<Wire> &wires, const std::string &call) {
        const AxisSystem plane = wires.front().Axes();
        Wire all(plane);
        for (const Wire &w : wires) {
            if (!w.IsClosed())
                throw std::invalid_argument(call + "(boundary): a chain of pieces does not close; end its last piece where its first starts");
            if (Norm(w.Axes().Origin() - plane.Origin()) > 0.0 || Norm(w.Axes().Normal() - plane.Normal()) > 0.0)
                throw std::invalid_argument(call + "(boundary): the wires lie on different planes; a plane's face takes loops on one plane");
            for (const Edge &e : w.Edges())
                all.Add(e);
        }
        Ruling r(call);
        std::vector<Edge> pictures;
        std::vector<uint32_t> ids;
        for (const Wire &loop : Face(std::move(all)).Loops()) {
            const std::vector<Edge> edges = loop.Edges();
            std::vector<uint32_t> at;
            for (const Edge &e : edges)
                at.push_back(r.AddVertex(plane.ToXYZ(StartOf(e))));
            for (size_t j = 0; j < edges.size(); ++j) {
                ids.push_back(r.AddEdge(On(plane, edges[j]), at[j], at[(j + 1) % edges.size()], Carried(PropsOf(edges[j]))));
                pictures.push_back(edges[j]);
            }
        }
        r.Cap(plane, pictures, ids, false, {});
        return std::move(r).Surface();
    }

    // the loops the marked edges make, each edge's exact NURBS in its loop's direction; a vertex of more than two of them,
    // a loop that does not close and an imported spline refused
    std::vector<std::vector<Curve<double, Vector3>>> ClosedChains(const Shape3d &s, const std::vector<bool> &isOn, const std::string &call) {
        const std::vector<Edge3d> &edges = s.Edges();
        std::vector<std::vector<uint32_t>> at(s.Vertices().size());
        for (uint32_t e = 0; e < (uint32_t)edges.size(); ++e)
            if (isOn[e]) {
                at[edges[e].start].push_back(e);
                at[edges[e].end].push_back(e);
            }
        for (uint32_t v = 0; v < (uint32_t)at.size(); ++v) {
            if (at[v].size() > 2)
                throw std::invalid_argument(call + ": " + std::to_string(at[v].size()) + " edges of the loops meet at " + PointText(s.Vertices()[v].point) +
                                            "; give loops that meet nowhere");
            if (at[v].size() == 1)
                throw std::invalid_argument(call + ": the loop through " + PointText(s.Vertices()[v].point) + " does not close; give closed loops");
        }
        std::vector<std::vector<Curve<double, Vector3>>> out;
        std::vector<bool> isTaken(edges.size(), false);
        for (uint32_t first = 0; first < (uint32_t)edges.size(); ++first) {
            if (!isOn[first] || isTaken[first])
                continue;
            std::vector<Curve<double, Vector3>> &pieces = out.emplace_back();
            uint32_t v = edges[first].start;
            for (uint32_t e = first; !isTaken[e];) {
                isTaken[e] = true;
                const Edge3d &edge = edges[e];
                const std::optional<Curve<double, Vector3>> c = edge.Nurbs(s.Vertices()[edge.start].point, s.Vertices()[edge.end].point);
                if (!c)
                    throw std::invalid_argument(call + ": the edge through " + PointText(edge.PointAtFraction(0.5)) +
                                                " is a curve known on a surface only (a cut curve, a projection's or an imported spline), not taken yet");
                pieces.push_back(edge.start == v ? *c : c->Reversed());
                v = edge.start == v ? edge.end : edge.start;
                e = at[v][0] == e ? at[v][1] : at[v][0];
            }
        }
        return out;
    }

    // px3.CloseSurface on the own kernel: each loop of the edges one face holds (an opening) capped by its plane's face,
    // sewn on; the closed shell then a solid
    Shape3d ClosedSurface(const Shape3d &sheet, const std::string &call) {
        if (sheet.Shells().size() != 1)
            throw std::invalid_argument(call + ": the surface is " + std::to_string(sheet.Shells().size()) + " separate surfaces; join them with px3.Join first");
        std::vector<bool> isOpen(sheet.Edges().size(), false);
        for (const auto &[e, uses] : sheet.EdgeUses(sheet.Shells()[0]))
            isOpen[e] = uses.size() == 1;
        Shape3d out = sheet;
        for (const std::vector<Curve<double, Vector3>> &pieces : ClosedChains(sheet, isOpen, call)) {
            const std::optional<AxisSystem> plane = PlaneOfCurves(pieces);
            if (!plane)
                throw std::invalid_argument(call + ": the opening through " + PointText(pieces.front().poles.front()) +
                                            " is not planar; close it with px3.Face and px3.Join first");
            out = Sewn(out, PlanarFill({WireOn(*plane, pieces)}, call));
        }
        out.Assemble();
        if (out.Solids().empty())
            throw std::invalid_argument(call + ": the surface does not close into a solid; close its openings with px3.Face and px3.Join first");
        return out;
    }

    // the one face of support, its piece inside the pieces' loop: their pictures on its map (the ends by knowing: each piece
    // starts at the copy where the one before ended) imprinted as drawn curves, the smallest of the pieces they cut kept; a
    // piece off the surface, or a loop that cuts nothing, refused
    Shape3d FaceOnSurface(const Shape3d &support, const std::vector<Curve<double, Vector3>> &pieces, const std::string &call) {
        if (support.Faces().size() != 1)
            throw std::invalid_argument(call + "(surface=): the surface is a shape of " + std::to_string(support.Faces().size()) + " faces; give one face");
        const SurfaceMap &map = support.Faces()[0].Map();
        std::vector<FaceCurve> cuts;
        Vertex at = ToUV(map, pieces[0].poles.front());
        for (size_t k = 0; k < pieces.size(); ++k) {
            const std::optional<std::vector<Edge>> picture = ssi::CurvePicture(map, Unit(pieces[k]), at);
            if (!picture)
                throw std::invalid_argument(call + "(surface=): piece " + std::to_string(k + 1) + " does not lie on the surface (or its picture there is not fitted within the fit tolerance); give a curve on the face");
            at = ExactPointAtFraction(picture->back(), 1.0);
            for (const Edge &e : *picture)
                cuts.push_back({0, e, FaceCurve::Kind::Drawn});
        }
        Shape3d out = support;
        out.Trim(cuts, TrimRule3d{TrimRule::KeepSmallest, {}});
        return out;
    }

    namespace {

        using Part = std::pair<Curve<double, Vector3>, LoftEnd>;

        // a joint whose turn exceeds the tangency bound of item 19 (a sine; or the pieces turn back): a joint within it is tangent
        // by the G1 rule, so no corner
        bool IsRealCorner(const Part &in, const Part &out) {
            const Curve<double, Vector3> &a = in.first, &b = out.first;
            const Vector3 x = Normalized(a.poles.back() - a.poles[a.poles.size() - 2]), y = Normalized(b.poles[1] - b.poles.front());
            return Dot(x, y) <= 0.0 || Norm(Cross(x, y)) > LoftEnd().miss;
        }

        size_t RealCorners(const std::vector<Part> &parts) {
            size_t count = 0;
            for (size_t k = 0; k < parts.size(); ++k)
                count += IsRealCorner(parts[(k + parts.size() - 1) % parts.size()], parts[k]);
            return count;
        }

        // the sides between the real corners (the boundary turned to start at one): consecutive pieces joined at a joint that is no
        // corner, unless one has a face (a face's piece is a side of its own)
        std::vector<std::vector<Part>> SidesOf(std::vector<Part> parts) {
            size_t first = 0;
            while (!IsRealCorner(parts[(first + parts.size() - 1) % parts.size()], parts[first]))
                ++first;
            std::rotate(parts.begin(), parts.begin() + (std::ptrdiff_t)first, parts.end());
            std::vector<std::vector<Part>> out;
            for (size_t k = 0; k < parts.size(); ++k) {
                const bool isJoined = k > 0 && !IsRealCorner(parts[k - 1], parts[k]) && parts[k - 1].second.order == 0 && parts[k].second.order == 0;
                if (!isJoined)
                    out.emplace_back();
                out.back().push_back(parts[k]);
            }
            return out;
        }

        // the whole boundary cut into four sides of equal length from the start of its first piece: the parameters found by
        // bisection until the interval holds no other double, a cut inside a piece splits that piece; a piece keeps its face in
        // its parts
        std::vector<std::vector<Part>> Quarters(const std::vector<Part> &parts) {
            std::vector<double> lengths;
            double total = 0.0;
            for (const Part &p : parts) {
                lengths.push_back(LengthBetween(p.first, p.first.First(), p.first.Last()));
                total += lengths.back();
            }
            std::vector<std::vector<Part>> out(1);
            double before = 0.0;
            for (size_t k = 0; k < parts.size(); ++k) {
                const Curve<double, Vector3> &c = parts[k].first;
                double from = c.First();
                for (size_t cut = out.size(); cut < 4 && total * (double)cut / 4.0 < before + lengths[k]; ++cut) {
                    const double target = total * (double)cut / 4.0 - before;
                    double lo = from, hi = c.Last();
                    while (0.5 * (lo + hi) != lo && 0.5 * (lo + hi) != hi) {
                        const double mid = 0.5 * (lo + hi);
                        (LengthBetween(c, c.First(), mid) < target ? lo : hi) = mid;
                    }
                    const double at = 0.5 * (lo + hi);
                    if (at > from)
                        out.back().push_back({Unit(c.Segment(from, at)), parts[k].second});
                    from = at;
                    out.emplace_back();
                }
                out.back().push_back({from == c.First() ? c : Unit(c.Segment(from, c.Last())), parts[k].second});
                before += lengths[k];
            }
            return out;
        }

        // each side cut where the face of its pieces changes, so a side holds one face or none
        std::vector<std::vector<Part>> ByFace(const std::vector<std::vector<Part>> &sides) {
            std::vector<std::vector<Part>> out;
            for (const std::vector<Part> &side : sides)
                for (size_t k = 0; k < side.size(); ++k) {
                    const bool isSame = k > 0 && side[k].second.order == side[k - 1].second.order && side[k].second.face == side[k - 1].second.face;
                    if (!isSame)
                        out.emplace_back();
                    out.back().push_back(side[k]);
                }
            return out;
        }

    }

    // pieces in order around, ends meeting, each with the face it is tangent to or none (supports). Its sides are the chains
    // of pieces between the real corners (`IsRealCorner`: a turn above item 19's bound): four sides a Hermite or Coons patch,
    // else three, five or more patches about a centre, the point or the mean of the corners (lifted by the faces' tangent
    // cones with supports); fewer than three real corners the boundary cut into four sides of equal length first and patches about the centre; a through curve from corner to corner splits the fill in two (item 25)
    Shape3d FilledBoundary(const std::vector<Curve<double, Vector3>> &pieces, const std::optional<Vector3> &through, const std::string &call,
                           const std::vector<LoftEnd> &supports, const std::vector<Curve<double, Vector3>> &curves) {
        std::vector<Part> parts;
        for (size_t k = 0; k < pieces.size(); ++k)
            parts.push_back({Unit(pieces[k]), k < supports.size() ? supports[k] : LoftEnd()});
        const size_t corners = pieces.size() < 3 ? 0 : RealCorners(parts);
        // two real corners with a face on some piece: the lens, one face lofted between the two sides
        if (corners == 2 && std::ranges::any_of(parts, [](const Part &p) { return p.second.order > 0; })) {
            if (std::ranges::any_of(parts, [](const Part &p) { return p.second.order > 1; }))
                throw std::invalid_argument(call + "(boundary): curvature continuity of a fill is built on four pieces with one smooth face only; give a tangent continuity");
            if (through || !curves.empty())
                throw std::invalid_argument(call + "(through=): a fill tangent to faces between two corners is lofted from one side to the other; leave out the passing point or curve");
            size_t first = 0;
            while (!IsRealCorner(parts[(first + parts.size() - 1) % parts.size()], parts[first]))
                ++first;
            std::rotate(parts.begin(), parts.begin() + (std::ptrdiff_t)first, parts.end());
            size_t second = 1;
            while (!IsRealCorner(parts[second - 1], parts[second]))
                ++second;
            std::vector<std::vector<Curve<double, Vector3>>> chains(2);
            std::array<std::vector<LoftEnd>, 2> each;
            for (size_t k = 0; k < parts.size(); ++k) {
                chains[k < second ? 0 : 1].push_back(parts[k].first);
                each[k < second ? 0 : 1].push_back(parts[k].second);
            }
            Ruling r(call);
            Filling f(chains, call, r);
            f.Lens(each);
            return std::move(r).Surface();
        }
        const bool isCentre = corners != 4;
        const std::vector<std::vector<Part>> sides = corners < 3 ? ByFace(Quarters(parts)) : SidesOf(parts);
        std::vector<std::vector<Curve<double, Vector3>>> chains;
        std::vector<LoftEnd> ends;
        for (const std::vector<Part> &side : sides) {
            chains.emplace_back();
            for (const Part &p : side)
                chains.back().push_back(p.first);
            ends.push_back(side.front().second);
        }
        Ruling r(call);
        Filling f(chains, call, r);
        f.Support(ends);
        if ((through || !curves.empty()) && f.IsSupported())
            throw std::invalid_argument(call + "(through=): a fill tangent to faces rises to a centre of its own; leave out the passing point or curve");
        if (through && !curves.empty())
            throw std::invalid_argument(call + "(through=): give a passing point or a passing curve, not both");
        if (curves.size() > 1)
            throw std::invalid_argument(call + "(through=): one passing curve is built; give one");
        if (f.IsSupported())
            isCentre ? f.SidedOnSupport() : f.OnSupports();
        else if (!curves.empty())
            f.Passing(curves[0]);
        else if (isCentre)
            f.Sided(through ? *through : f.Mean());
        else
            f.Fill(through);
        return std::move(r).Surface();
    }


    Shape3d SweptAlong(const Face &profile, const Curve<double, Vector3> &spine, const std::optional<Vector3> &keep, const SweepTurn &turn, const std::string &call) {
        const WireList loops = profile.Loops();
        // fixed: the profile moved unturned along the curve, as along a planar spine (each face a translation surface)
        if (turn.isFixed) {
            const AxisSystem plane = PlaneOf(profile.Axes(), spine, turn);
            Extrusion e = SpineMove(spine, plane, call).Extruded(plane, call);
            for (const Wire &loop : loops)
                e.Add(loop);
            return std::move(e).Solid(profile.Props());
        }
        const AxisSystem plane = PlaneOf(profile.Axes(), spine, turn);
        const SpineFrame frame = SweptFrame(loops, plane, spine, keep, turn, call);
        return HolesCut(loops, plane, [&](const Wire &loop) { return SweptGeneral(loop, profile.Props(), true, frame, call); });
    }

}
