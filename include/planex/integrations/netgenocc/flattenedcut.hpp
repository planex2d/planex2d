// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <numbers>
#include <optional>
#include <vector>

#include <BRepAdaptor_Surface.hxx>
#include <GeomAbs_SurfaceType.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Sphere.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Torus.hxx>
#include <gp_XYZ.hxx>

#include "planex/integrations/netgenocc/quadric.hpp"

namespace planex2d {

    std::optional<gp_Dir> CommonAxis(const gp_Sphere &a, const BRepAdaptor_Surface &b);

    // a cut from one seed to the next in the flat face's (u, v); none: a cut closed on itself. Its spans: degree + 1 points
    // each at the Chebyshev points (1 - cos(pi j / degree)) / 2 of their own parameter, the last of one the first of the
    // next; uv: all of them in order. Degree 16: within OCC's 25, and its Bernstein form from the Chebyshev one rounds within
    // 5e4 ulps
    struct SeededPiece {
        static constexpr size_t none = (size_t)-1;
        static constexpr size_t degree = 16;
        std::vector<gp_Pnt2d> uv;
        size_t start = none, end = none;
        std::vector<std::vector<gp_Pnt2d>> spans;
    };

    // the seeded cut's pieces, or none; where a point of it lies off the other surface by more than OCC's precision or has
    // no place along the face at all (both slopes 0), the first such point
    struct SeededCut {
        std::optional<std::vector<SeededPiece>> pieces;
        std::optional<gp_Pnt> unplacedAt;
    };

    // a pair's special points: the folds' line coordinate (where two roots meet on a line of the polynomial line machine),
    // and the points of the cut where the faces' normals are parallel: forks (saddles) and touches (extrema)
    struct SpecialPoints {
        std::vector<double> folds;
        std::vector<gp_Pnt> forks, touches;
    };

    class FlattenedCut {
        private:
            // the face's lines for the polynomial line machines: the circles about its axis (lines along v, across them u), a
            // ruled face's rulings against a torus, a sphere's meridians (t = tan(v / 2)), a torus's tube circles (v = c + 4
            // atan(t)); along a line degree, across them acrossDegree (an angle through a quarter tangent where
            // isAcrossAngle); the window w0 to w1 of t; the lines from first over span (periodic where isPeriodic), n of
            // them for the margin; c the middle of the quarter angle along the lines
            struct Lines {
                enum class Kind { none, circles, ruledTorus, sphere, torus };
                Kind kind = Kind::none;
                size_t degree = 0, acrossDegree = 0;
                bool isAcrossAngle = false;
                double w0 = 0.0, w1 = 0.0, c = 0.0, first = 0.0, span = 0.0;
                bool isPeriodic = false;
                size_t n = 0;
            };
            // a line's point and the lift its equation takes there
            struct LinePoint {
                gp_XYZ x;
                double lift = 1.0;
            };
            GeomAbs_SurfaceType kind;
            // the flat face's position moved to the origin: its points come out about its own location
            gp_Ax3 frame;
            gp_XYZ origin;
            double r1 = 0.0, r2 = 0.0;
            Quadric cut, other;
            // a torus has no quadric
            std::optional<gp_Torus> torus;
            gp_XYZ toTorus;
            Handle(BRepAdaptor_Surface) with, flatOwn;
            TopoDS_Face flatFace, withFace;
            // a sphere's frame about the axis it shares with the other: its (u, v) are not the face's own
            bool isTurned = false;
            // the cut the difference of two quadrics of one kind (where the pencil may hold a pair of planes)
            bool isDifference = false;
            double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
            size_t nu = 0, nv = 0;
            std::vector<double> values;

            size_t Node(size_t i, size_t j) const { return i + (nu + 1) * j; }
            gp_Pnt2d At(size_t node) const {
                return {u0 + (u1 - u0) * (double)(node % (nu + 1)) / (double)nu, v0 + (v1 - v0) * (double)(node / (nu + 1)) / (double)nv};
            }
            bool IsAbove(size_t node) const { return values[node] >= 0.0; }
            std::array<size_t, 2> Ends(size_t edge) const {
                const size_t n = edge / 2;
                return {n, edge % 2 == 0 ? n + 1 : n + nu + 1};
            }
            gp_XYZ Local(double u, double v) const;
            gp_Pnt2d Crossing(size_t edge) const;
            std::vector<std::array<size_t, 2>> Segments() const;
            std::vector<std::vector<gp_Pnt2d>> Traced() const;
            bool IsRuled() const;
            bool IsAcrossCircles() const;
            Quadratic AcrossRulings(double u) const;
            std::vector<std::vector<gp_Pnt2d>> RuledTraced(std::vector<gp_Pnt2d> &touches) const;
            bool IsTouch(const std::vector<gp_Pnt2d> &curve) const;
            double TorusEquation(const gp_XYZ &x) const;
            gp_XYZ TorusGradient(const gp_XYZ &x) const;
            double TorusRounding(const gp_XYZ &x) const;
            double QuadricRounding(const gp_XYZ &x) const;
            Lines LinesOf() const;
            double LineV(const Lines &l, double t) const;
            LinePoint LinePointOf(const Lines &l, double across, double t) const;
            std::vector<gp_Pnt2d> OnFace(const BRepAdaptor_Surface &s, const std::vector<gp_Pnt> &points) const;
            double LineValue(const Lines &l, double across, double t) const;
            double LineRounding(const Lines &l, double across, double t) const;
            double LineTolerance(const Lines &l, double across, double t) const;

        public:
            std::optional<std::array<Quadric, 2>> PlanePair() const;
            FlattenedCut OnPlane(const Quadric &plane) const;
            std::vector<gp_Pnt> Forks(const std::array<Quadric, 2> &planes) const;
            std::optional<SpecialPoints> SpecialPointsOf() const;
            static std::optional<FlattenedCut> Of(const TopoDS_Face &flat, const TopoDS_Face &with, size_t cells);
            double DistanceToOther(double u, double v) const;
            gp_XYZ Point(double u, double v) const { return origin + Local(u, v); }
            gp_XYZ PointOnOther(const gp_Pnt2d &st) const { return with->Value(st.X(), st.Y()).XYZ(); }
            const TopoDS_Face &FlatFace() const { return flatFace; }
            const TopoDS_Face &OtherFace() const { return withFace; }
            bool IsTurned() const { return isTurned; }
            // the flat face's u goes round once in this; a plane's does not
            double Turn() const { return kind == GeomAbs_Plane ? 0.0 : 2.0 * std::numbers::pi; }
            std::vector<std::vector<gp_Pnt2d>> Traces() const;
            std::vector<std::vector<gp_Pnt2d>> Curves() const;
            std::vector<std::vector<gp_Pnt2d>> Touches() const;
            SeededCut SeededPieces(const std::vector<gp_Pnt2d> &seeds, const std::vector<double> &folds) const;
            std::vector<gp_Pnt2d> OnOther(const std::vector<gp_Pnt> &points) const;
            std::vector<gp_Pnt2d> OnOther(const std::vector<gp_Pnt2d> &curve) const;
            std::vector<gp_Pnt2d> OnFlat(const std::vector<gp_Pnt> &points) const;
            std::vector<gp_Pnt2d> Refined(const std::vector<gp_Pnt2d> &curve) const;
            gp_Pnt2d FootBetween(gp_Pnt2d from, gp_Pnt2d to, const gp_Pnt &x) const;
            double PlacedTo(double u, double v) const;
            bool IsPlaced(double u, double v) const;
            bool IsOnOneSurface(double tol) const;
            gp_Pnt2d ParametersOf(const gp_Pnt &x) const;
            double Gap(const gp_Pnt &x) const;
            gp_Pnt2d ParametersNear(const gp_Pnt &x, const gp_Pnt2d &near) const;
            bool IsOnBothFaces(const std::vector<gp_Pnt2d> &curve) const;
            std::optional<gp_Circ> CircleOf(const std::vector<gp_Pnt2d> &curve) const;
    };

}
