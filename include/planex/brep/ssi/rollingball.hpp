// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cmath>
#include <cstdint>
#include <array>
#include <optional>
#include <utility>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d::ssi {

    SurfaceMap MovedBy(const SurfaceMap &map, double d);
    // the length of a cut's septic piece between two of its points
    double PieceLength(const CutPoint &a, const CutPoint &b);
    bool IsGone(const SurfaceMap &map, double d);

    class RollingBall {
        private:
            SurfaceMap a, b, movedA, movedB;
            double da, db, radius;
            std::array<double, 2> signs;

        public:
            RollingBall(SurfaceMap a, double da, SurfaceMap b, double db);
            // signs: the sides of a's and b's normals the ball's contact directions point against, as a fillet ball's
            // are those of da and db (a tube about an edge: both moves 0, its fillet ball's signs)
            RollingBall(SurfaceMap a, double da, SurfaceMap b, double db, double radius, const std::array<double, 2> &signs);
            double Radius() const { return radius; }
            RollingBall Grown(double by) const;
            const SurfaceMap &A() const { return a; }
            const SurfaceMap &B() const { return b; }
            const SurfaceMap &MovedA() const { return movedA; }
            const SurfaceMap &MovedB() const { return movedB; }
            double TowardsA() const { return da; }
            double TowardsB() const { return db; }
            RollingBall &Translate(const Vector3 &v);
            RollingBall &Move(const RigidMotion &g);
            RollingBall &Mirror(const AxisSystem &plane);
            RollingBall &Scale(const Vector3 &p, double s);
            std::optional<CutPoint> CentreNear(const Vector3 &guess, const Vector3 &direction) const;
            std::optional<CutPoint> CentreOf(const Vector3 &x, const Vector3 &near) const;
            Vector3 OnA(const Vector3 &centre) const;
            Vector3 OnB(const Vector3 &centre) const;
            // uv: the centre's (u, v) on that moved face where known (no foot searched)
            Vector3 OnA(const Vector3 &centre, const std::optional<Vertex> &uv) const;
            Vector3 OnB(const Vector3 &centre, const std::optional<Vertex> &uv) const;
            double Opening(const Vector3 &centre) const;
            Vector3 PointAt(const Vector3 &centre, double angle) const;
            std::optional<Implicit> EquationAt(const Vector3 &x, const Vector3 &near) const;
            std::optional<double> ThirdAlong(const Vector3 &x, const Vector3 &t, const Vector3 &near) const;
            std::optional<TorusMap> TorusAt(const Vector3 &centre) const;
            std::optional<Vector3> CommonDirection() const;
            std::optional<Axis> CommonAxis() const;
    };

    struct EdgeBall {
        RollingBall ball;
        uint32_t a, b;
        bool isOuter;
    };

    // an edge between two faces: whether it is an outer one (the material inside the angle), and whether each face's map
    // normal points into the material
    struct EdgeSide {
        bool isOuter;
        bool isReversedA, isReversedB;
    };

    EdgeSide SideOfEdge(const Shape3d &s, uint32_t edge);
    // off: a flat or round B-spline face stays one in the ball (test hook: the searches of issues 0680 and 0683)
    bool &RecognisesPlainKinds();
    // a face's surface for the ball and its move d along that surface's normal: a B-spline face that is exactly a plane,
    // cylinder or cone as one; a thickened surface's side face and a fillet face as
    // their copies within `supportFit`
    // ends: where the ball's edge ends, each with how far past it a B-spline face's surface has to run on
    struct BallEnd {
        Vector3 point;
        double reach = 0.0;
    };
    std::pair<SurfaceMap, double> BallSupportOf(const SurfaceMap &map, double d, const std::vector<BallEnd> &ends = {});
    EdgeBall RollingBallAt(const Shape3d &s, uint32_t edge, double r);
    // a chamfer's: only the pair of faces and the edge's side count, so a ball no larger than half of what either surface can be moved by. reach: how far beyond
    // their borders B-spline faces are run on
    EdgeBall SmallBallAt(const Shape3d &s, uint32_t edge, double reach);

    class RollingBallSurface {
        private:
            // uv: the centre's (u, v) on the moved faces where its solve gave them
            struct Section {
                Vector3 centre, toA, toB;
                double opening = 0.0;
                std::array<std::optional<Vertex>, 2> uv{};
            };

            RollingBall ball;
            Curve<double, Vector3> guide;
            std::vector<Vector3> knots;
            // each knot's centre's (u, v) on both moved faces where the centre line was solved in them (a Newton's start
            // for the centres beside it); none after a mirror or a scale (their (u, v) change)
            std::vector<std::array<std::optional<Vertex>, 2>> knotUVs;
            double across = 0.0, slack = 0.0;
            bool isClosed = false, isAway = true;

            Section SectionAt(double u) const;
            // `CentreAt` with the centre's (u, v)s on the moved faces where its solve gave them
            CutPoint CentreOn(double u) const;
            size_t NearestKnot(const Vector3 &p) const;

        public:
            RollingBallSurface(RollingBall ball, const std::vector<CutPoint> &centres, bool isClosed);
            const RollingBall &Ball() const { return ball; }
            RollingBallSurface Grown(double by) const;
            double Length() const { return guide.Last(); }
            double Across() const { return across; }
            double Slack() const { return slack; }
            const Curve<double, Vector3> &Guide() const { return guide; }
            bool IsClosed() const { return isClosed; }
            bool IsAway() const { return isAway; }
            const Vector3 &StartCentre() const { return knots.front(); }
            Vector3 CentreAt(double u) const;
            // the box the centre line lies in (as `Box`, without the radius)
            BBox3 CentreBox() const;
            // per piece of the guide (u0 to u1) the box its stretch of the centre line lies in (as `CentreBox`)
            struct CentrePiece {
                BBox3 box;
                double u0 = 0.0, u1 = 0.0;
            };
            std::vector<CentrePiece> CentrePieces() const;
            // a point c on both moved faces: the u whose guide normal plane holds it (Newton from the nearest knot, as
            // `UVOf`); none beyond an open line's ends, or where c lies on another branch of the moved faces' cut (farther
            // from the centre at u than a millionth of the radius and its size: two branches that near are one touch)
            std::optional<double> AlongOf(const Vector3 &c) const;
            Vector3 PointAt(const Vertex &uv) const;
            Vector3 NormalAt(const Vertex &uv) const;
            SurfacePartials PartialsAt(const Vertex &uv) const;
            // with the second and third partials: across exact, along u by differences of the exact first ones (the second to about 1e-9 of
            // their size, the third to 1e-6): they steer a picture's pieces, whose points stay exact
            SurfacePartials AllPartialsAt(const Vertex &uv) const;
            Vertex UVOf(const Vector3 &p) const;
            Implicit EquationAt(const Vector3 &x) const;
            double ThirdAlong(const Vector3 &x, const Vector3 &t) const;
            BBox3 Box() const;
            RollingBallSurface &Translate(const Vector3 &v);
            RollingBallSurface &Move(const RigidMotion &g);
            RollingBallSurface &Mirror(const AxisSystem &plane);
            RollingBallSurface &Scale(const Vector3 &p, double s);
    };

    RollingBallSurface RollingBallSurfaceAlong(const Shape3d &s, uint32_t edge, double r, int pieces);
    // vertices: one more than edges, the last the first again on a closed chain; pieces: per edge
    RollingBallSurface RollingBallSurfaceAlong(const Shape3d &s, const EdgeBall &at, const std::vector<uint32_t> &edges, const std::vector<uint32_t> &vertices, int pieces);

    struct BallCentres {
        std::vector<Vector3> centres, unsettled;
        size_t boxes = 0;
        bool isComplete = true;
    };

    // the patch cut down to the rectangle of its (U, V) about its points within grow of the box; none where it has none
    std::optional<BSplineMap::Patch> PatchNear(const BSplineMap &map, BSplineMap::Patch patch, const BBox3 &box, double grow);

    BallCentres CommonBalls(const std::vector<SurfaceMap> &moved, const Vector3 &lo, const Vector3 &hi, size_t budget);

}
