// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/ssi/flatcut.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d::ssi {

    // pieces' start and end: junctions, none at a fold or round a loop
    struct PairCut {
        uint32_t a = 0, b = 0;
        FlatCut cut;
        std::vector<SeededPiece> pieces;
    };

    // junctions: each point once, those within the band one; isFork: where two faces' surfaces touch and their cut's
    // branches cross
    // an edge of one shape (isOfA: a's) lying from end to end on the surface of a face of the other: the cut there
    // from, to: on a surface with ends of its own (a B-spline's, an offset's, a side face's) the stretch of the edge that does, as fractions of it
    struct LyingEdge {
        uint32_t edge = 0, face = 0;
        bool isOfA = false;
        double from = 0.0, to = 1.0;
    };

    // an edge of one shape (isOfA: a's) through a fork, tangent there to the other shape's face; fork: the junction
    struct EdgeAtFork {
        uint32_t edge = 0;
        bool isOfA = false;
        size_t fork = 0;
    };

    // unit E4: a face pair's contact curves and isolated contact points
    struct PairContacts {
        uint32_t a = 0, b = 0;
        std::vector<ContactCurve> curves;
        std::vector<Vector3> points;
    };

    // a point where the shapes touch inside a face (isOfA: a's face): the face's inner vertex in Glue
    struct FaceTouch {
        uint32_t face = 0;
        bool isOfA = false;
        Vector3 point;
    };

    // a point's (u, v) on a face (isOfA: a's), known with the point itself: where it was computed at, else its one foot
    struct FaceUV {
        bool isOfA = false;
        uint32_t face = 0;
        Vertex uv;
    };

    // the (u, v) on the face among a point's uvs, where known
    std::optional<Vertex> UVOn(const std::vector<FaceUV> &uvs, bool isOfA, uint32_t face);

    // an edge of one shape through the inside of a face of the other. isCorner: the edge's two faces meet at an angle there (no
    // seam, no smooth joint), so the point is a vertex of whatever the two shapes are combined to
    struct Pierce {
        Vector3 point;
        bool isCorner = false;
    };

    // precision: what each junction is known to (a fitted edge's point to its fit, any other to rounding)
    // touches (with the contacts): an edge's graze inside a face off every contact curve
    struct Cuts {
        std::vector<Vector3> junctions;
        std::vector<bool> isFork;
        std::vector<double> precision;
        std::vector<PairCut> pairs;
        std::vector<std::pair<uint32_t, uint32_t>> onOneSurface;
        std::optional<std::string> refused;
        std::vector<LyingEdge> lying;
        std::vector<EdgeAtFork> atForks;
        std::vector<PairContacts> contacts;
        std::vector<FaceTouch> touches;
        std::vector<Pierce> pierces;
        // per junction the edges it was found on: (a's, the edge's index)
        std::vector<std::vector<std::pair<bool, uint32_t>>> foundOn;
        // per junction its (u, v)s on B-spline faces where its search gave them (a pierce's)
        std::vector<std::vector<FaceUV>> uvs;
    };

    // curve: the reference, mapped on the face that traced it (isOnA: a's face, else b's); start, end: points
    struct CutEdge {
        Curve3d curve;
        uint32_t a = 0, b = 0;
        bool isOnA = false;
        size_t start = 0, end = 0;
    };

    // a contact curve's piece between two points: its picture in a's face a and in b's face b
    struct ContactEdge {
        uint32_t a = 0, b = 0;
        std::array<Edge, 2> pictures;
        size_t start = 0, end = 0;
    };

    // points: the junctions first, then the folds' corners, the loops' starts and a halved loop's middles, each once;
    // isFork: the junctions' own
    struct CutEdges {
        std::vector<Vector3> points;
        std::vector<bool> isFork;
        std::vector<CutEdge> edges;
        std::vector<std::pair<uint32_t, uint32_t>> onOneSurface;
        std::optional<std::string> refused;
        std::vector<LyingEdge> lying;
        std::vector<EdgeAtFork> atForks;
        std::vector<ContactEdge> contacts;
        std::vector<FaceTouch> touches;
        std::vector<Pierce> pierces;
        // per point the edges it was found on: (a's, the edge's index)
        std::vector<std::vector<std::pair<bool, uint32_t>>> foundOn;
        // per point its (u, v) on each B-spline face of the pairs whose edges end there
        std::vector<std::vector<FaceUV>> uvs;
    };

    // where the edge crosses the B-spline surface, in order: the edge's parameter t and the surface's (U, V)
    std::vector<BSplineMap::Crossing> BSplinePiercesAlong(const Edge3d &e, const BSplineMap &map);
    // the fractions along the edge where it crosses the face's surface inside the face, in order
    std::vector<double> FaceCrossings(const Edge3d &e, const Face3d &face);
    // the contacts of two faces that become edges: none (a union: what touches from outside shares nothing), every one with
    // the touches at points (Glue), or those that leave the result's material no thickness: b's surface inside a's
    // material on both sides of the line, b's outward normal along a's where b is taken off (`thinTakenOff`), against it
    // where the two are intersected (`thinShared`)
    enum class Contacts { leftOut, every, thinShared, thinTakenOff };
    Cuts CutsOf(const Shape3d &a, const Shape3d &b, Contacts contacts = Contacts::leftOut);
    bool IsOnOneSurface(const Face3d &a, const Face3d &b);
    CutEdges Intersection(const Shape3d &a, const Shape3d &b, Contacts contacts = Contacts::leftOut);
    // none where a picture is not within the fit tolerance; the contacts' pictures after the cuts', of the kind Contact
    // and with the cut indices following the edges'
    std::optional<std::array<std::vector<FaceCurve>, 2>> FaceCurvesOf(const Shape3d &a, const Shape3d &b, const CutEdges &cuts);
    // guide: in guideMap's (u, v), parameter 0 at start, 1 at end
    std::optional<Edge> CutPicture(const SurfaceMap &map, const SurfaceMap &a, const SurfaceMap &b, const SurfaceMap &guideMap, const Edge &guide,
                                   const Vector3 &start, const Vector3 &end, const Vertex &near, double fit,
                                   const std::array<bool, 2> &isAtFork = {false, false});
    // the pictures in map's (u, v) of a 3D curve lying on the surface, an edge per span between its knots, from its start's
    // picture first; none where the curve lies off the surface by more than the fit or a picture misses its exact points by more
    std::optional<std::vector<Edge>> CurvePicture(const SurfaceMap &map, const Curve<double, Vector3> &curve, const Vertex &first);

}
