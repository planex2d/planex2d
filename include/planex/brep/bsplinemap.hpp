// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <deque>
#include <limits>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/alignedallocator.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // a NURBS surface in its own (U, V): pole (i along U, j along V) at poles[i * VCount() + j], weights one per pole or
    // none; the picture's (u, v) = (uScale * U, vScale * V); a closed direction's first and last pole rows meet
    struct BSplineMap {
        size_t uDegree = 0;
        size_t vDegree = 0;
        std::vector<double> uKnots;
        std::vector<double> vKnots;
        std::vector<Vector3> poles;
        std::vector<double> weights;
        bool isUClosed = false;
        bool isVClosed = false;
        double uScale = 1.0;
        double vScale = 1.0;

        BSplineMap() = default;
        BSplineMap(size_t uDegree, size_t vDegree, std::vector<double> uKnots, std::vector<double> vKnots, std::vector<Vector3> poles,
                   std::vector<double> weights, bool isUClosed, bool isVClosed);

        size_t UCount() const { return uKnots.size() - uDegree - 1; }
        size_t VCount() const { return vKnots.size() - vDegree - 1; }
        Vector3 ToXYZ(const Vertex &uv) const;
        Vertex ToUV(const Vector3 &p) const;
        // `ToUV`'s foot where it lies within reach of p, only the patches within reach asked
        std::optional<Vertex> FootWithin(const Vector3 &p, double reach) const;
        // the foot of p by Newton from start (a picture (u, v)) where it settles inside the surface's range within reach of p,
        // as a picture (u, v); none where it does not (ToUV's global search then)
        std::optional<Vertex> FootNear(const Vector3 &p, const Vertex &start, double reach) const;
        Vector3 Normal(const Vertex &uv) const;
        SurfacePartials Partials(const Vertex &uv) const;
        // the partials of the patch that holds inside (a point on a knot line lies on two, the map there only as smooth as
        // the knot's multiplicity leaves it)
        SurfacePartials Partials(const Vertex &uv, const Vertex &inside) const;
        // the partials of the patch holding uv on the side towards toward (a point some spans away, as a picture's last point,
        // would read a far patch's polynomial at uv: the car's deck cut at a closed wall's seam)
        SurfacePartials PartialsOnSide(const Vertex &uv, const Vertex &toward) const;
        double AreaElement(const Vertex &uv) const;
        // ToXYZ, Normal and AreaElement from one evaluation of the derivatives
        std::tuple<Vector3, Vector3, double> PointNormalArea(const Vertex &uv) const;
        std::vector<Affine2> Seams() const;
        BBox3 Box() const;
        BSplineMap &Translate(const Vector3 &v);
        BSplineMap &Move(const RigidMotion &g);
        std::array<Vertex, 2> Mirror(const AxisSystem &plane);
        BSplineMap &Scale(const Vector3 &p, double s);
        // the surface made longer past a border by a length of the picture's (u, v): the border span's polynomial goes on
        // (its poles' blossoms at the longer knots), every old (u, v) stays the same point. side: 0 and 1 the low and the
        // high border along u (V fixed), 2 and 3 those along v. A closed direction, or weights not above 0 there, refused
        BSplineMap Extended(size_t side, double by) const;
        // one surface by knowing: the same degrees, knots, poles, weights and closed directions, each compared exactly
        bool IsSame(const BSplineMap &other) const;

        // a knot span of each direction, U0 to U1 and V0 to V1 of the surface's own (U, V): one polynomial piece; box: its
        // poles' hull
        // hull: the box of the span's own Bezier poles, grown by their rounding, within box; for culling only, box the
        // rounding scale. The fat plane: the Bezier poles' hull between low and high along normal (zero: none). corners:
        // the points at (U0, V0), (U0, V1), (U1, V0), (U1, V1)
        struct Patch {
            size_t uSpan = 0, vSpan = 0;
            double U0 = 0.0, U1 = 0.0, V0 = 0.0, V1 = 0.0;
            BBox3 box;
            BBox3 hull;
            // the border curves' hulls likewise: V0, V1 (along U), U0, U1 (along V)
            std::array<BBox3, 4> borders;
            Vector3 normal;
            double low = 0.0, high = 0.0;
            std::array<Vector3, 4> corners;
            // the fat plane apart from b grown by margin along each axis
            bool IsClearOf(const BBox3 &b, double margin) const;
        };
        // a curve's crossing: its parameter t and the surface's own (U, V); lo, hi: the box in (t, U, V) the search proved
        // it the only one in
        struct Crossing {
            double t = 0.0, U = 0.0, V = 0.0;
            std::array<double, 3> lo{}, hi{};
            bool Holds(size_t j, double x) const { return lo[j] <= x && x <= hi[j]; }
        };
        // isSettled: every patch's search came to an end with no box left that it could not settle (a curve tangent to the
        // surface or running in it)
        struct Crossings {
            std::vector<Crossing> at;
            bool isSettled = true;
        };
        // a solution the caller knows: the curve's parameter t and its point there on the surface
        struct KnownRoot {
            double t = 0.0;
            Vector3 point;
            // a fork of the cut on the curve: a double root
            bool isDouble = false;
        };
        // made once with the map and its moves (a map whose fields were set one by one makes them on each call)
        std::vector<Patch> Patches() const { return spans.empty() ? Spans() : spans; }
        // each span's Bezier net of the homogeneous poles, in `Patches`' order: (uDegree + 1) x (vDegree + 1), the U index
        // the slower; each pole (w P) known within error per coordinate and each weight within weightError (the knot
        // insertions' rounding, as `Spans` bounds it)
        struct BezierNet {
            std::vector<Vector3> p;
            std::vector<double> w;
            double error = 0.0, weightError = 0.0;
        };
        std::vector<BezierNet> BezierNets() const;
        size_t PatchCount() const { return spans.empty() ? Spans().size() : spans.size(); }
        // a border row of poles all at one point (a pole of the surface, as a sphere's): the point, whether the row runs
        // along u (v fixed) and the fixed coordinate in the picture's (u, v)
        struct PoleRow {
            Vector3 point;
            bool isAlongU = false;
            double at = 0.0;
        };
        std::vector<PoleRow> PoleRows() const;
        bool HasPoleRow() const { return !poleRows.empty(); }
        // the poles with every inner knot inserted to full multiplicity: [i][j], i along U, j along V; the Bezier patch of
        // U span s and V span r has the poles [s p .. s p + p][r q .. r q + q]. Unweighted, clamped and open only
        std::vector<std::vector<Vector3>> BezierGrid() const;
        // where the curve at(t), t0 <= t <= t1, of known degree in t (where it is no polynomial, the degree its
        // interpolant takes to rounding) within reach meets the surface: per patch the box search in (t, U, V) on
        // w(U, V) at(t) - P(U, V) = 0, P the weighted poles' sum and w the weight (the weights multiplied through), the
        // patches in order. A crossing on a border two patches share is
        // found from both: kept once (`IsOneCrossing`)
        // known: solutions the caller knows (an end of the curve on the surface) and takes as its own: where the search of a patch
        // does not settle, the foot of their point on the surface is a corner of the patch's domain (the curve tangent to the surface
        // there, a singular root) and the box about it holding no other solution beyond a rounding's ball is left out (`BoxSearch::ExcludeCorner`)
        template <class Curve>
        Crossings CrossingsOf(const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach, const std::vector<KnownRoot> &known = {}) const;
        // where the curve at(t) with the derivative slope(t) touches the surface: the point on it with the curve's tangent in
        // the surface's tangent plane (the foot's two equations and the tangent perpendicular to the normal, regular at a
        // touch where `CrossingsOf`'s are singular), kept only where the curve meets the surface there; each root proven by
        // the box search, within reach and in order of t as `CrossingsOf`. Where the face is tangent along a patch's border to
        // the plane the curve lies in (a G2 fillet to its side face) that system is singular too, and its search never ends
        // on the swath about the root: the roots on the borders (`BorderTouchSystem`) then stand for the touches, and the
        // interior's unsettled swath is taken as theirs (unproven: a second touch inside that swath would be missed)
        template <class Curve, class Slope>
        Crossings TouchesOf(const Curve &at, const Slope &slope, size_t degree, double t0, double t1, const BBox3 &reach, bool isRunning = false) const;
        // CrossingsOf on one patch's own polynomial over (U, V) from lo to hi (also past its span), in order of t
        template <class Curve>
        Crossings CrossingsOn(const Patch &patch, const Curve &at, size_t degree, double t0, double t1, const Vertex &lo, const Vertex &hi) const;
        // whether two crossings' boxes meet along unknown j (0 t, 1 U, 2 V); in a closed direction also where one holds its
        // start and the other its end
        bool Meet(size_t j, const Crossing &a, const Crossing &b) const;
        // two patches' crossings are one where both boxes hold one knot value of U or V (a closed direction's start its end)
        // and meet in the other unknowns
        bool IsOneCrossing(const Crossing &a, const Crossing &b) const;
        // on a patch's own polynomial (also just past its span, as the search's grown boxes ask): the weighted poles' sum
        // and the weight, [0] the value, [1] the slope along U, [2] along V where order is 1
        // atPole: the map and patch where the patch has a pole row, and the point there, for its normal
        struct Lifted {
            std::array<Vector3, 3> p{};
            std::array<double, 3> w{};
            const BSplineMap *atPole = nullptr;
            const Patch *patch = nullptr;
            Vertex uv;
            // where order is 1: (w P_U - w_U P) x (w P_V - w_V P), at a pole row `NormalOn`'s
            Vector3 Normal() const { return atPole ? atPole->NormalOn(*patch, uv.x, uv.y, 0)[0] : Cross(p[1] * w[0] - p[0] * w[1], p[2] * w[0] - p[0] * w[2]); }
        };
        Lifted LiftedAt(const Patch &patch, double U, double V, size_t order) const;
        // the sample points at its patch
        Lifted LiftedAt(Patch &&patch, double U, double V, size_t order) const = delete;
        // the homogeneous normal N = (w P_U - w_U P) x (w P_V - w_V P) = w^4 S_U x S_V on the patch's polynomial and, where order is
        // 1, its slopes along U and V. On a patch with a pole row S_U (S_V on a row along V) vanishes there: divided by the
        // distance from the row, which leaves a polynomial along the normal on the row too (`WeightedOn`)
        std::array<Vector3, 3> NormalOn(const Patch &patch, double U, double V, size_t order) const;
        // the patch holding (U, V), and the point turned into a closed direction's range
        std::pair<Patch, Vertex> PatchAt(double U, double V) const { return PatchAt(U, V, U, V); }
        // a pole row that borders a patch: the knot value it lies at, side 1 where the patch lies above it, -1 below
        struct PatchRow {
            PoleRow row;
            double at = 0.0, side = 1.0;
        };
        std::vector<PatchRow> RowsOf(const Patch &patch) const;
        // at (U, V) on the patch's polynomial its homogeneous point in Newton's form at the nodes atU (up to two values of U) and atV:
        // the sum of (U - atU[0]) .. (V - atV[0]) .. [k][l] over the first k of atU and l of atV, from the basis' derivatives at the first
        // node of each, no two points subtracted
        struct NewtonPoint {
            std::array<std::array<Vector3, 3>, 3> p{};
            std::array<std::array<double, 3>, 3> w{};
        };
        NewtonPoint NewtonAt(const Patch &patch, const std::vector<double> &atU, const std::vector<double> &atV, double U, double V) const;
        // the foot of p on the patch by Newton from near (`ToUV`'s polish of a foot its search did not settle)
        Vertex FootPolished(const Patch &patch, const Vector3 &p, Vertex near) const;
        // [k][l]: the partial derivative k times along U and l times along V, k + l up to the order asked (4 at most)
        using Derivatives = std::array<std::array<Vector3, 5>, 5>;
        // on the spans that hold (inU, inV) (a point on a knot line lies on two)
        Derivatives DerivativesAt(double U, double V, size_t order, double inU, double inV) const;
        Derivatives DerivativesAt(double U, double V, size_t order) const { return DerivativesAt(U, V, order, U, V); }
        // on the patch's own polynomial (also at and past its borders), with the weight there (1 without weights)
        std::pair<Derivatives, double> DerivativesOn(const Patch &patch, double U, double V, size_t order) const;
        // the derivatives of S_U and of S_V up to order (3 at most), each divided by the distance from the nearest pole row it
        // vanishes on where the patch has one: S_U x S_V's direction, on the row too
        std::pair<Derivatives, Derivatives> TangentsOn(const Patch &patch, double U, double V, size_t order) const;
        // `DerivativesOn`'s sizes and rounding there: size[k][l] bounds |S_kl|, weight the weight (1 without weights), and
        // every S_kl is known within relative times its size, the weight within relative times itself
        struct Rounding {
            std::array<std::array<double, 5>, 5> size{};
            double weight = 1.0, relative = 0.0;
        };
        Rounding RoundingOn(const Patch &patch, double U, double V, size_t order) const;
        // DerivativesOn at each point (U, V) of at, `lanes` at a time
        std::vector<std::pair<Derivatives, double>> DerivativesOn(const Patch &patch, const std::vector<Vertex> &at, size_t order) const;
        // LiftedAt at each point (U, V) of at, `lanes` at a time (SIMD lanes; a short last chunk's free lanes repeat its last
        // point)
        std::vector<Lifted> LiftedAt(const Patch &patch, const std::vector<Vertex> &at, size_t order) const;
        // the patch's line on its own polynomial at U = fixed (along V where isAlongV) or V = fixed: the point at x, and the
        // points at xs in lanes
        struct PatchLine {
            const BSplineMap &map;
            const Patch &patch;
            bool isAlongV;
            double fixed;
            Vector3 operator()(double x) const {
                const BSplineMap::Lifted l = map.LiftedAt(patch, isAlongV ? fixed : x, isAlongV ? x : fixed, 0);
                return l.p[0] / l.w[0];
            }
            // (w P, w): polynomials of the line's degree with weights as well
            std::pair<Vector3, double> Lifted(double x) const {
                const BSplineMap::Lifted l = map.LiftedAt(patch, isAlongV ? fixed : x, isAlongV ? x : fixed, 0);
                return {l.p[0], l.w[0]};
            }
            std::vector<Vector3> PointsAt(const std::vector<double> &xs) const {
                std::vector<Vertex> at;
                for (const double x : xs)
                    at.push_back(isAlongV ? Vertex{fixed, x} : Vertex{x, fixed});
                std::vector<Vector3> out;
                for (const BSplineMap::Lifted &l : map.LiftedAt(patch, at, 0))
                    out.push_back(l.p[0] / l.w[0]);
                return out;
            }
        };
        // PointNormalArea at each point of uv, `lanes` at a time where they lie on one patch
        std::vector<std::tuple<Vector3, Vector3, double>> PointNormalArea(const std::vector<Vertex> &uv) const;

        private:
            // the partials at (U, V) of the patch holding (insideU, insideV), own parameters
            SurfacePartials PartialsAt(double U, double V, double insideU, double insideV) const;
            template <class Make>
            Crossings SearchPatches(const Make &make, double t0, double t1, const BBox3 &reach, const std::vector<KnownRoot> &known = {}) const;
            std::vector<Patch> spans;
            std::vector<Patch> Spans() const;
            // the homogeneous poles (w P, w) refined to every knot at multiplicity p both ways (rows[i][j]), the refined knot
            // vectors, the largest coordinate and weight, and the error of each refined pole and weight
            struct Refined {
                std::vector<double> tU, tV;
                std::vector<std::vector<Vector3>> rows;
                std::vector<std::vector<double>> rowWeights;
                double error = 0.0, weightError = 0.0;
            };
            Refined RefinedPoles() const;
            // made with spans (a map whose fields were set one by one makes them on each call)
            std::vector<PoleRow> poleRows;
            // planex/core/lanes.hpp's width (ngcore's MultiSIMD<2, double>) by its rule: that header never beside netgen's own,
            // checked in bsplinemap.cpp
#if defined __AVX512F__
            static constexpr size_t lanes = 16;
#elif defined __AVX__
            static constexpr size_t lanes = 8;
#else
            static constexpr size_t lanes = 4;
#endif
            using LaneValues = std::array<double, lanes>;
            // the poles in homogeneous form: pole (i, j) at i * stride + j of wx, wy, wz (the weighted pole) and w (its weight,
            // 1 without weights); each row ends in lanes zeros
            struct PoleGrid {
                size_t stride = 0;
                std::vector<double, AlignedAllocator<double>> wx, wy, wz, w;
            };
            PoleGrid poleGrid;
            PoleGrid Homogeneous() const;
            // made once with the map and its moves (a map whose fields were set one by one makes it on each call)
            const PoleGrid &HomogeneousPoles() const;
            std::array<Lifted, lanes> LiftedOnLanes(const Patch &patch, const LaneValues &U, const LaneValues &V, size_t order) const;
            std::array<std::pair<Derivatives, double>, lanes> DerivativesOnLanes(const Patch &patch, const LaneValues &U, const LaneValues &V, size_t order) const;
            // the patch whose spans hold (inU, inV) and (U, V), both turned into a closed direction's range
            std::pair<Patch, Vertex> PatchAt(double U, double V, double inU, double inV) const;
            // the weighted poles' and the weights' derivatives on the patch's polynomial; row: the poles about the row's point,
            // Q = P - P0 w, over x - at (x along the row's distance): a polynomial, as Q's first line of poles is 0, its basis
            // the others' Taylor series at the row one power down
            using Weights = std::array<std::array<double, 5>, 5>;
            std::pair<Derivatives, Weights> WeightedOn(const Patch &patch, double U, double V, size_t order, const PatchRow *row) const;
            // the quotient rule (The NURBS Book, A4.4) on the weighted poles' derivatives a and the weight's w
            static Derivatives Quotient(const Derivatives &a, const std::array<std::array<double, 5>, 5> &w, size_t order);
            // the U basis rows of uSpan at U, d[k * (uDegree + 1) + i], in the calling thread's own buffer (until its next call)
            const std::vector<double> &URows(size_t uSpan, double U, size_t order) const;
            // the weighted poles' sums and weights at the tensor of the nodes u and v (u the fastest) on a patch
            struct LiftedGrid {
                std::vector<double> u, v;
                std::vector<Lifted> lifted;
            };
            // per patch (as spans) the lifted grid of the first box its curve searches ask (the patch grown by an eighth each
            // way at its degrees' nodes, as `BoxSearch` grows and samples a box: the same for every curve), made with spans
            // (read only in a search: searches on threads share it)
            std::vector<LiftedGrid> firstGrids;
            std::vector<LiftedGrid> FirstGrids() const;
            // first: the patch's first grid (none for a box other than the patch's); known: the grids this search made, a box
            // halved along t asking its parent's (U, V) nodes again
            template <class Curve>
            struct CurveSystem {
                const BSplineMap &map;
                const Patch &patch;
                const Curve &at;
                size_t degree;
                const LiftedGrid *first = nullptr;
                mutable std::deque<LiftedGrid> known;
                mutable LiftedGrid single;
                const std::vector<Lifted> &LiftedOn(const std::vector<double> &u, const std::vector<double> &v) const {
                    static const Timer kept("planex brep crossings surface values kept", false);
                    std::vector<Vertex> points;
                    if (u.size() == 1 && v.size() == 1) {
                        single = {u, v, map.LiftedAt(patch, std::vector<Vertex>{{u[0], v[0]}}, 0)};
                        return single.lifted;
                    }
                    if (first && first->u == u && first->v == v) {
                        Profiler::Get().Record(kept, Clock::now(), Clock::now());
                        return first->lifted;
                    }
                    for (const LiftedGrid &g : known)
                        if (g.u == u && g.v == v) {
                            Profiler::Get().Record(kept, Clock::now(), Clock::now());
                            return g.lifted;
                        }
                    for (const double y : v)
                        for (const double x : u)
                            points.push_back({x, y});
                    LiftedGrid made{u, v, map.LiftedAt(patch, points, 0)};
                    if (known.size() == 64)
                        known.pop_front();
                    known.push_back(std::move(made));
                    return known.back().lifted;
                }
                size_t Unknowns() const { return 3; }
                size_t Degree(size_t, size_t j) const { return j == 0 ? degree : j == 1 ? map.uDegree : map.vDegree; }
                double Value(size_t e, const std::vector<double> &x) const {
                    const Lifted l = map.LiftedAt(patch, x[1], x[2], 0);
                    const Vector3 c = at(x[0]) * l.w[0] - l.p[0];
                    return e == 0 ? c.x : e == 1 ? c.y : c.z;
                }
                // the curve once per node of t (all nodes at once where it has PointsAt), the patch once per node pair of (U, V),
                // a grid of (U, V) nodes asked before read again
                std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                    const size_t nt = nodes[0].size(), nu = nodes[1].size(), nv = nodes[2].size();
                    std::vector<Vector3> curve;
                    if constexpr (requires { at.PointsAt(nodes[0]); })
                        curve = at.PointsAt(nodes[0]);
                    else
                        for (const double t : nodes[0])
                            curve.push_back(at(t));
                    const std::vector<Lifted> &lifted = LiftedOn(nodes[1], nodes[2]);
                    std::vector<std::vector<double>> out(3, std::vector<double>(nt * nu * nv));
                    for (size_t b = 0; b < nv; ++b)
                        for (size_t a = 0; a < nu; ++a) {
                            const Lifted &l = lifted[a + nu * b];
                            for (size_t i = 0; i < nt; ++i) {
                                const Vector3 c = curve[i] * l.w[0] - l.p[0];
                                const size_t k = i + nt * (a + nu * b);
                                out[0][k] = c.x;
                                out[1][k] = c.y;
                                out[2][k] = c.z;
                            }
                        }
                    return out;
                }
            };
            // the touch of a curve and the surface, each equation times the weight's power that clears the quotients (c = w C - P,
            // Q_U = P_U w - P w_U and Q_V likewise, S_U = Q_U / w^2): c.Q_U = 0, c.Q_V = 0 (the curve's point is the foot of
            // the surface's point, as the surface's own point), slope.(Q_U x Q_V) = 0 (the tangent in the tangent plane); the
            // filters c = 0 keep only the points where the curve meets the surface
            template <class Curve, class Slope>
            struct TangencySystem {
                const BSplineMap &map;
                const Patch &patch;
                const Curve &at;
                const Slope &slope;
                size_t degree;
                size_t Unknowns() const { return 3; }
                size_t Filters() const { return 3; }
                size_t Degree(size_t e, size_t j) const {
                    const size_t u = map.uDegree, v = map.vDegree;
                    if (j == 0)
                        return degree;
                    const size_t d = j == 1 ? u : v;
                    if (e == 2)
                        return 4 * d - 1;
                    if (e < 2)
                        return 3 * d - (e + 1 == j ? 1 : 0);
                    return d;
                }
                double Value(size_t e, const std::vector<double> &x) const {
                    const Lifted l = map.LiftedAt(patch, x[1], x[2], 1);
                    const Vector3 c = at(x[0]) * l.w[0] - l.p[0];
                    if (e >= 3)
                        return e == 3 ? c.x : e == 4 ? c.y : c.z;
                    const Vector3 qU = l.p[1] * l.w[0] - l.p[0] * l.w[1], qV = l.p[2] * l.w[0] - l.p[0] * l.w[2];
                    return e == 0 ? Dot(c, qU) : e == 1 ? Dot(c, qV) : Dot(slope(x[0]), Cross(qU, qV));
                }
            };
            // the touch on one border of a patch, where `TangencySystem`'s root is singular (a face tangent along its border to
            // the plane the curve lies in, as a G2 fillet to its side face: the tangent's normal component grows as the square of
            // the distance): the curve's point and the border curve's the feet of each other, c.Q_along = 0 and c.slope = 0, the
            // filters c = 0 and the tangent in the tangent plane
            template <class Curve, class Slope>
            struct BorderTouchSystem {
                const BSplineMap &map;
                const Patch &patch;
                const Curve &at;
                const Slope &slope;
                size_t degree;
                size_t along;
                double fixed;
                size_t Unknowns() const { return 2; }
                size_t Filters() const { return 4; }
                size_t Degree(size_t e, size_t j) const {
                    const size_t d = along == 0 ? map.uDegree : map.vDegree;
                    if (j == 0)
                        return e == 1 ? 2 * degree : degree;
                    return e == 0 ? 3 * d - 1 : e == 5 ? 4 * d - 1 : d;
                }
                double Value(size_t e, const std::vector<double> &x) const {
                    const Lifted l = map.LiftedAt(patch, along == 0 ? x[1] : fixed, along == 0 ? fixed : x[1], 1);
                    const Vector3 c = at(x[0]) * l.w[0] - l.p[0];
                    const Vector3 qU = l.p[1] * l.w[0] - l.p[0] * l.w[1], qV = l.p[2] * l.w[0] - l.p[0] * l.w[2];
                    switch (e) {
                    case 0:
                        return Dot(c, along == 0 ? qU : qV);
                    case 1:
                        return Dot(c, slope(x[0]));
                    case 2:
                        return c.x;
                    case 3:
                        return c.y;
                    case 4:
                        return c.z;
                    default:
                        return Dot(slope(x[0]), Cross(qU, qV));
                    }
                }
            };
            // the foot of a point p: (S - p).S_U = (S - p).S_V = 0 with S = P / w, times w^3: (P - p w).(P_U w - P w_U) and
            // likewise along V (without weights (P - p).P_U)
            struct FootSystem {
                const BSplineMap &map;
                const Patch &patch;
                Vector3 p;
                size_t Unknowns() const { return 2; }
                size_t Degree(size_t e, size_t j) const;
                double Value(size_t e, const std::vector<double> &x) const;
                // the patch once per node pair, both equations from it
                std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const;
            };
            // the foot of p on a patch's border: the foot's equation along the border (0 along U, 1 along V), the other own
            // coordinate held at fixed
            struct BorderFootSystem {
                FootSystem foot;
                size_t along = 0;
                double fixed = 0.0;
                size_t Unknowns() const { return 1; }
                size_t Degree(size_t, size_t) const { return foot.Degree(along, along); }
                double Value(size_t, const std::vector<double> &x) const {
                    return foot.Value(along, along == 0 ? std::vector<double>{x[0], fixed} : std::vector<double>{fixed, x[0]});
                }
            };
            double SpeedBound(const std::vector<double> &t, size_t p, size_t n, size_t along, size_t q, size_t m, size_t across) const;
    };

    template <class Make>
    BSplineMap::Crossings BSplineMap::SearchPatches(const Make &make, double t0, double t1, const BBox3 &reach, const std::vector<KnownRoot> &known) const {
        constexpr size_t budget = 4096;
        const double eps = std::numeric_limits<double>::epsilon();
        const double margin = 1e3 * eps * (1.0 + std::max({std::abs(reach.lo.x), std::abs(reach.lo.y), std::abs(reach.lo.z), std::abs(reach.hi.x),
                                                            std::abs(reach.hi.y), std::abs(reach.hi.z)}));
        struct Found {
            Crossing c;
            size_t patch = 0;
        };
        Crossings out;
        static const Timer culling("planex brep crossings patch test", false);
        std::optional<Region> culled(std::in_place, culling);
        std::vector<Patch> made;
        const std::vector<Patch> &patches = spans.empty() ? (made = Spans()) : spans;
        std::vector<size_t> near;
        // a patch whose fat plane is clear of the reach holds no crossing: no search
        static const Timer clear("planex brep crossings patches clear", false);
        for (size_t k = 0; k < patches.size(); ++k)
            if (patches[k].hull.Overlaps(reach, margin)) {
                if (!patches[k].IsClearOf(reach, margin))
                    near.push_back(k);
                else
                    Profiler::Get().Record(clear, Clock::now(), Clock::now());
            }
        culled.reset();
        std::vector<Found> found;
        for (const size_t k : near) {
            static const Timer searching("planex brep crossings patch search", false);
            Region searched(searching);
            const Patch &patch = patches[k];
            const auto system = make(patch, k);
            ssi::BoxSearch<std::remove_cv_t<decltype(system)>> search(system, {t0, patch.U0, patch.V0}, {t1, patch.U1, patch.V1});
            for (const KnownRoot &k : known)
                if (k.isDouble) {
                    const Vertex uv = ToUV(k.point);
                    search.ExcludeDouble({k.t, uv.x / uScale, uv.y / vScale});
                }
            auto f = search.Solutions(budget);
            if (!known.empty() && (!f.isComplete || !f.unsettled.empty())) {
                bool isExcluded = false;
                for (const KnownRoot &k : known) {
                    if (k.isDouble)
                        continue;
                    const Vertex uv = ToUV(k.point);
                    isExcluded = search.ExcludeCorner({k.t, uv.x / uScale, uv.y / vScale}) || isExcluded;
                }
                if (isExcluded)
                    f = search.Solutions(budget);
            }
            out.isSettled = out.isSettled && f.isComplete && f.unsettled.empty();
            for (size_t i = 0; i < f.solutions.size(); ++i) {
                const std::vector<double> &x = f.solutions[i], &lo = f.bounds[i][0], &hi = f.bounds[i][1];
                found.push_back({{x[0], x[1], x[2], {lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}}, k});
            }
        }
        std::sort(found.begin(), found.end(), [](const Found &a, const Found &b) { return a.c.t < b.c.t; });
        std::vector<Found> kept;
        for (const Found &a : found)
            if (std::none_of(kept.begin(), kept.end(), [&](const Found &b) { return b.patch != a.patch && IsOneCrossing(a.c, b.c); }))
                kept.push_back(a);
        for (const Found &a : kept)
            out.at.push_back(a.c);
        return out;
    }

    template <class Curve>
    BSplineMap::Crossings BSplineMap::CrossingsOf(const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach, const std::vector<KnownRoot> &known) const {
        return SearchPatches(
            [&](const Patch &patch, size_t k) { return CurveSystem<Curve>{*this, patch, at, degree, !spans.empty() && firstGrids.size() == spans.size() ? &firstGrids[k] : nullptr}; }, t0, t1,
            reach, known);
    }

    template <class Curve, class Slope>
    BSplineMap::Crossings BSplineMap::TouchesOf(const Curve &at, const Slope &slope, size_t degree, double t0, double t1, const BBox3 &reach, bool isRunning) const {
        // a curve that runs in the surface for a stretch: no tangency inside is a single point
        Crossings out = isRunning ? Crossings{{}, false} : SearchPatches([&](const Patch &patch, size_t) { return TangencySystem<Curve, Slope>{*this, patch, at, slope, degree}; }, t0, t1, reach);
        const double eps = std::numeric_limits<double>::epsilon();
        const double margin = 1e3 * eps * (1.0 + std::max({std::abs(reach.lo.x), std::abs(reach.lo.y), std::abs(reach.lo.z), std::abs(reach.hi.x),
                                                            std::abs(reach.hi.y), std::abs(reach.hi.z)}));
        bool isOnBorder = false;
        for (const Patch &patch : Patches())
            for (size_t k = 0; k < 4; ++k) {
                if (!patch.borders[k].Overlaps(reach, margin))
                    continue;
                const size_t along = k < 2 ? 0 : 1;
                const double fixed = k == 0 ? patch.V0 : k == 1 ? patch.V1 : k == 2 ? patch.U0 : patch.U1;
                const BorderTouchSystem<Curve, Slope> system{*this, patch, at, slope, degree, along, fixed};
                const auto f = ssi::BoxSearch<BorderTouchSystem<Curve, Slope>>(system, {t0, along == 0 ? patch.U0 : patch.V0}, {t1, along == 0 ? patch.U1 : patch.V1}).Solutions(4096);
                isOnBorder = isOnBorder || (f.isComplete && f.unsettled.empty() && !f.solutions.empty());
                for (size_t i = 0; i < f.solutions.size(); ++i) {
                    const std::vector<double> &x = f.solutions[i], &lo = f.bounds[i][0], &hi = f.bounds[i][1];
                    out.at.push_back({x[0], along == 0 ? x[1] : fixed, along == 0 ? fixed : x[1], {lo[0], along == 0 ? lo[1] : fixed, along == 0 ? fixed : lo[1]}, {hi[0], along == 0 ? hi[1] : fixed, along == 0 ? fixed : hi[1]}});
                }
            }
        out.isSettled = out.isSettled || isOnBorder;
        std::sort(out.at.begin(), out.at.end(), [](const Crossing &a, const Crossing &b) { return a.t < b.t; });
        return out;
    }

    template <class Curve>
    BSplineMap::Crossings BSplineMap::CrossingsOn(const Patch &patch, const Curve &at, size_t degree, double t0, double t1, const Vertex &lo, const Vertex &hi) const {
        constexpr size_t budget = 4096;
        static const Timer searching("planex brep crossings one patch search", false);
        Region searched(searching);
        const CurveSystem<Curve> system{*this, patch, at, degree};
        const typename ssi::BoxSearch<CurveSystem<Curve>>::Found f = ssi::BoxSearch<CurveSystem<Curve>>(system, {t0, lo.x, lo.y}, {t1, hi.x, hi.y}).Solutions(budget);
        Crossings out;
        out.isSettled = f.isComplete && f.unsettled.empty();
        for (size_t i = 0; i < f.solutions.size(); ++i) {
            const std::vector<double> &x = f.solutions[i], &l = f.bounds[i][0], &h = f.bounds[i][1];
            out.at.push_back({x[0], x[1], x[2], {l[0], l[1], l[2]}, {h[0], h[1], h[2]}});
        }
        std::sort(out.at.begin(), out.at.end(), [](const Crossing &a, const Crossing &b) { return a.t < b.t; });
        return out;
    }

}
