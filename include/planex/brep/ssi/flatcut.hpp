// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

#include "planex/shape/measure.hpp"
#include "planex/brep/face3d.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/quadric.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d::ssi {

    // folds: the line coordinate where two roots meet; forks (saddles) and touches (extrema): where the normals are parallel;
    // forkBoxes: per fork the search's proven box across the lines about it, below and above (the quadratic lines': 0, 0);
    // foundFolds: against a B-spline surface each fold as its search found it (its box's stretch and its point's v), by u;
    // mayTouchAlong: false where the search proved every point with parallel normals alone in its box, so that the two surfaces touch
    // along no line
    struct SpecialPoints {
        std::vector<double> folds;
        std::vector<Vector3> forks, touches;
        std::vector<std::array<double, 2>> forkBoxes;
        std::vector<FoundEvent> foundFolds;
        bool mayTouchAlong = true;
    };

    // a fork of a pair's cut among its seeds: seed its index there, isSeed where it is one (else on neither face, its point
    // added for its event only); x its point, below and above its proven box across the lines
    struct SeedFork {
        size_t seed;
        bool isSeed;
        Vector3 x;
        double below, above;
    };

    // fold: the one it meets, by its index among the cut's folds; isOnBorder: its point a sample on a face's border; lo, hi:
    // the stretch of the lines' coordinate it leaves the faces in; junction: the edge's touch it is, by the cut's index
    struct ContactEnd {
        std::optional<size_t> fold;
        bool isOnBorder = false;
        double lo = 0.0, hi = 0.0;
        std::optional<size_t> junction;
    };

    // uv on the flat face; its runs joined at their folds and round a periodic face's seam
    // through: the junctions on it between its ends (Glue's, `CutsOf`), each (its point's index, the junction)
    // folds: the folds its runs were joined at, each its point's index and the stretch lo to hi of the lines' coordinate
    // of the box that found it
    struct ContactFoldMark {
        size_t at = 0;
        double lo = 0.0, hi = 0.0;
    };
    struct ContactCurve {
        std::vector<Vertex> uv;
        std::vector<Vector3> points;
        std::array<ContactEnd, 2> ends;
        bool isClosed = false;
        std::vector<std::pair<size_t, size_t>> through;
        std::vector<ContactFoldMark> folds;
        void Add(const Vertex &at, const Vector3 &p) {
            uv.push_back(at);
            points.push_back(p);
        }
    };

    // unplacedAt: the first point off the other surface by more than the band or with no place along the face (both slopes 0);
    // unresolvedAt: a point next to a fork whose place on its line is not resolved, outside the fork's proven box or with no
    // branch known; alongAt: a point of a cut that runs along the lines it is looked for on
    struct SeededCut {
        std::optional<std::vector<SeededPiece>> pieces;
        std::optional<Vector3> unplacedAt, unresolvedAt, alongAt;
    };

    // the angular (u, v): angles about the axis, heights, a sphere's latitude, a torus's tube angle, a cone's distance from its
    // tip along the ruling: the face's lines coordinate lines
    class FlatCut {
        public:
            enum class Kind { plane, cylinder, cone, sphere, torus, bspline, ball };

        private:
            // the face's lines for the polynomial line machines: the circles about its axis (lines along v, across them u), a
            // ruled face's rulings against a torus, a sphere's meridians (t = tan(v / 2)), a torus's tube circles (v = c + 4
            // atan(t)); along a line degree, across them acrossDegree (an angle through a quarter tangent where isAcrossAngle);
            // the window w0 to w1 of t; the lines from first over span (periodic where isPeriodic), n of them for the margin;
            // c the middle of the quarter angle along the lines
            // a B-spline face's lines: along V within its patch, across them U (isAlongU: along U, across V), the other's
            // equation times w^d a polynomial in both (`LinePointOf`)
            struct Lines {
                enum class Kind { none, circles, ruledTorus, sphere, torus, bspline };
                Kind kind = Kind::none;
                size_t degree = 0, acrossDegree = 0;
                bool isAcrossAngle = false, isAlongU = false;
                double w0 = 0.0, w1 = 0.0, c = 0.0, first = 0.0, span = 0.0;
                bool isPeriodic = false;
                size_t n = 0;
            };
            // a line's point and the lift its equation takes there
            struct LinePoint {
                Vector3 x;
                double lift = 1.0;
            };
            // at: its centre about the flat face's origin
            struct Torus {
                Vector3 at, axis;
                double major = 0.0, minor = 0.0;
            };

            Kind kind = Kind::plane;
            // the flat face's frame, its origin apart: its points come out about it
            Vector3 x, y, z, origin;
            // a cylinder's or sphere's radius; a cone's half-angle in r2 (its radius 0 at the tip); a torus's major and minor
            double r1 = 0.0, r2 = 0.0;
            Quadric cut, other;
            std::optional<Torus> torus;
            const Face3d *flatFace = nullptr, *otherFace = nullptr;
            // a sphere turned about the axis it shares with the other, a plane's x along its cut: the face's own (u, v) no longer
            bool isTurned = false;
            // the cut the difference of two quadrics of one kind (where the pencil may hold a pair of planes)
            bool isDifference = false;
            double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
            size_t nu = 0, nv = 0;
            // a B-spline face flattened: (u, v) its surface's own (U, V); the patch whose lines these are (none: the whole
            // face, its cut the patches' joined at their borders)
            const BSplineMap *spline = nullptr;
            std::optional<BSplineMap::Patch> patch;
            // the other face's surface where it is a B-spline surface too: no equation, its crossings by the box search
            const BSplineMap *otherSpline = nullptr;
            // the other face's surface where it is a moved B-spline surface (the offset kind): otherSpline its base, its
            // crossings by the box search with the normal's length an unknown more
            const OffsetMap *otherOffset = nullptr;
            // a plane, cylinder, cone, sphere or torus against an offset face: its exact B-spline form (`spline` points into
            // it), its (u, v) not the face's: points placed back on the face from 3D
            std::shared_ptr<const BSplineMap> ownSpline;
            // two offset faces: the flat one moved too (`spline` its base, (u, v) the base's (U, V)), every crossing with a
            // length more
            const OffsetMap *flatOffset = nullptr;
            // the other face a thickened surface's side face (otherSpline its base): its crossings in (t, x, w, mu)
            const NormalSweepMap *otherSweep = nullptr;
            // against another side face the flat one as well (`spline` its base): (u, v) = (x, w), x the base's own coordinate along the line, w
            // the distance along the normal; its patches the line's stretches between the base's knots, basePatch the base's there
            const NormalSweepMap *flatSwept = nullptr;
            std::optional<BSplineMap::Patch> basePatch;
            // the other face a fillet face on two faces of the five kinds: no equation of its own, its
            // crossings, folds and parallel-normal points by the box search in (t, c), c the ball's centre (`BallCrossingsOf`)
            const RollingBallMap *otherBall = nullptr;
            // a fillet face flattened against another fillet face: (u, v) its surface's own (not its face's where it has
            // ends), its cut marched between the seeds (`BallPieces`)
            const RollingBallMap *flatBall = nullptr;
            // the patch's lines along U: the other's equation along its middle V line a constant within its rounding (the
            // cut runs along those lines: a ruled patch against a plane along its rulings)
            bool isAlongU = false;
            bool IsCutAlongV() const;
            // the patch's borders the other's equation is 0 all along (u: U = at along V, v: V = at along U): a knot line inside the face, whose
            // piece it is by itself (`SplinePieces`), its seam, whose edge the cut runs on, or a pole row, one point. The patch's lines take
            // the equation divided by the distances from them
            struct ZeroBorders {
                std::vector<double> u, v;
                bool IsAny() const { return !u.empty() || !v.empty(); }
                const std::vector<double> &Of(bool isAlongV) const { return isAlongV ? u : v; }
                bool Has(bool isAlongV, double at) const { return std::find(Of(isAlongV).begin(), Of(isAlongV).end(), at) != Of(isAlongV).end(); }
            };
            ZeroBorders zero;
            // against a surface with no equation: the patch's borders inside the face the cut runs along (`IsKnotLying`); both patches beside such a
            // knot line find it on their lines, the one above it keeps its pieces
            ZeroBorders lying;
            bool IsKnotLying(bool isAlongV, double at, double from, double to) const;
            bool IsZeroAlong(const BSplineMap::Patch &p, bool isAlongV, double at) const;
            bool IsPoleRow(bool isAlongV, double at) const;
            ZeroBorders ZeroBordersOf(const BSplineMap::Patch &p) const;
            double DividedValue(double U, double V) const;
            std::vector<double> ZerosOnBorder(bool isAlongV, double border, double from, double to) const;
            // the bound of a polynomial's slope by its size over the patch (Markov), once per division: a rounding's size after them
            double DividedScale() const;
            // against a B-spline surface: the patch's lines along U where its V direction lies in the other's tangent planes all
            // over a patch pair (both directions there: the faces touch along a stretch, refused); the other's patches whose
            // hulls meet this patch's and the other face's box; the folds and the points of the cut where the normals are
            // parallel by the box search in (s, t, U, V)
            bool IsCutAlongVOfSpline() const;
            // against a fillet face: the patch's lines along U where its V direction at its middle lies within 45 degrees of
            // the nearest piece of the round's centre line (its chord): lines along the centre line fold all along it or
            // nowhere, and lines near it make the fold search spend its budget
            bool IsCutAlongVOfBall() const;
            std::vector<BSplineMap::Patch> OtherPatchesNear() const;
            std::optional<SpecialPoints> SplinePairPoints() const;
            std::optional<SpecialPoints> BallPairPoints() const;
            std::optional<SpecialPoints> TwoBallPairPoints() const;
            SeededCut BallPieces(const std::vector<Vertex> &seeds) const;

            Vector3 Local(double u, double v) const;
            // its first two derivatives; not a B-spline's or a fillet face's
            SurfacePartials SlopesAt(const Vertex &uv) const;
            Vertex ForkNear(const Vertex &uv) const;
            bool IsRuled() const { return !torus && (kind == Kind::plane || kind == Kind::cylinder || kind == Kind::cone); }
            Quadratic AcrossRulings(double u) const;
            double TorusEquation(const Vector3 &p) const;
            Vector3 TorusGradient(const Vector3 &p) const;
            double TorusRounding(const Vector3 &p) const;
            double QuadricRounding(const Vector3 &p) const;
            // the other's equation's degree d in a point's coordinates (against a B-spline surface 1: the line itself); its
            // rounding at a point of the B-spline surface, whose coordinates are known to their own rounding (through the
            // equation's slope, as a torus's)
            size_t EquationDegree() const { return otherSpline || otherBall ? 1 : torus ? 4 : cut.IsPlane() ? 1 : 2; }
            double SplineRounding(const Vector3 &p) const;
            FlatCut OnPatch(const BSplineMap::Patch &p) const;
            std::vector<BSplineMap::Patch> PatchesNearOther() const;
            SurfacePartials FlatPartials(const Vertex &uv) const;
            // the flat surface's own range along U or V, and whether it closes there
            std::array<double, 2> RangeOf(bool isU) const;
            bool IsClosedAlong(bool isU) const;
            // `SeededPieces`; isAnywhere: a B-spline patch's pieces outside the faces and on their borders as well
            SeededCut PiecesOn(const std::vector<Vertex> &seeds, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                               const std::vector<FoundEvent> &foundFolds, bool isAnywhere) const;
            SeededCut SplinePieces(const std::vector<Vertex> &seeds, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                                   const std::vector<FoundEvent> &foundFolds) const;
            std::vector<LineFork> LineForksOf(const Lines &l, const std::vector<SeedFork> &forks, const std::vector<Vertex> &placed,
                                              const std::vector<size_t> &sourceOf, bool isSwapped) const;
            Lines LinesOf() const;
            double LineV(const Lines &l, double t) const;
            // LineV's inverse
            double LineT(const Lines &l, double v) const;
            LinePoint LinePointOf(const Lines &l, double across, double t) const;
            double LineValue(const Lines &l, double across, double t) const;
            double LineRounding(const Lines &l, double across, double t) const;
            double LineTolerance(const Lines &l, double across, double t) const;
            double PlacedTo(double u, double v) const;
            Where IsOnBothFaces(const std::vector<Vertex> &curve) const;
            bool IsPeriodic() const { return kind != Kind::plane && kind != Kind::bspline && kind != Kind::ball && u1 - u0 >= 2.0 * std::numbers::pi - 1e-9; }
            // at: per sampled line its contacts in order along it; a fold between sample after and the next, where the pair
            // from first on the side with more meets, its box's stretch lo to hi of the lines' coordinate
            struct ContactSampling {
                struct Fold {
                    size_t after, first;
                    Vertex uv;
                    double lo, hi;
                };
                std::vector<std::vector<Vertex>> at;
                std::vector<Fold> folds;
                double spacing = 0.0;
                bool isPeriodic = false;
            };
            ContactSampling ContactSamples() const;
            std::vector<ContactCurve> ContactRuns(bool isInsideFacesOnly, bool isOffLeftOut = false) const;

        public:
            static std::optional<FlatCut> Of(const Face3d &flat, const Face3d &other, size_t cells);
            const Face3d &FlatFace() const { return *flatFace; }
            const Face3d &OtherFace() const { return *otherFace; }
            bool IsTurned() const { return isTurned; }
            Vector3 Point(double u, double v) const { return origin + Local(u, v); }
            double DistanceToOther(double u, double v) const;
            // round the surface the turn about the window's middle
            Vertex ParametersOf(const Vector3 &p) const;
            // near: a turned face's copy across its seams
            Vertex OwnUV(const Vertex &angular, const Vertex &near) const;
            double Gap(const Vector3 &p) const;
            std::optional<std::array<Quadric, 2>> PlanePair() const;
            FlatCut OnPlane(const Quadric &plane) const;
            std::vector<Vector3> Forks(const std::array<Quadric, 2> &planes) const;
            std::optional<SpecialPoints> SpecialPointsOf() const;
            // foundFolds: against a B-spline surface its folds as found (`SpecialPoints`)
            SeededCut SeededPieces(const std::vector<Vertex> &seeds, const std::vector<double> &folds, const std::vector<SeedFork> &forks,
                                   const std::vector<FoundEvent> &foundFolds = {}) const;
            std::vector<ContactCurve> Contacts() const { return ContactRuns(true); }
            // the Booleans': a sample off the other surface is no contact (a node of its equation, as on a spindle's axis)
            std::vector<ContactCurve> SurfaceContacts() const { return ContactRuns(true, true); }
            // none of a B-spline face or of two fillet faces yet
            bool HasContactLines() const { return kind != Kind::bspline && kind != Kind::ball; }
            bool IsAcrossCircles() const;
            // across the lines: u, or v where the lines are the circles about the face's axis
            double LineCoordinateOf(const Vertex &uv) const { return IsAcrossCircles() ? uv.y : uv.x; }
            // 0 where the lines do not go round
            double LinesPeriod() const;
            // along its line (the coordinate LineCoordinateOf leaves out), the breaks either side of the polynomial lines'
            // touch whose bracket holds the point; none on other lines or where no touch's bracket holds it
            std::optional<std::pair<double, double>> ContactBracketOf(const Vertex &uv) const;
            std::vector<Vector3> ContactPointsOf(const SpecialPoints &special) const;
    };

}
