// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <numbers>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/offsetmap.hpp"
#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    // a fillet face's surface as the other face of a cut: a
    // point x on it lies the radius from a centre c on both moved faces (F_a(c) = F_b(c) = 0), x - c across the centre
    // line (T = grad F_a x grad F_b), between the ball's two contact directions, c on the surface's own centre line between
    // its first and last centre (`RollingBallSurface::AlongOf`)
    // uvA, uvB: the centre's (u, v) on the moved faces where known (no foot searched)
    bool IsOnBallSurface(const RollingBallSurface &s, const Vector3 &x, const Vector3 &c, const std::optional<Vertex> &uvA = std::nullopt,
                         const std::optional<Vertex> &uvB = std::nullopt);

    // the centres' box (`RollingBallSurface::CentreBox`) where it meets the reach grown by the radius
    std::optional<BBox3> BallCentreBox(const RollingBallSurface &s, const BBox3 &reach);
    // the same, a box per piece of the centre line that comes near: a search over all of it at once spends its budget on the part of the box a
    // curved line leaves empty. Neighbours overlap, a point in both is found twice
    std::vector<BBox3> BallCentreBoxes(const RollingBallSurface &s, const BBox3 &reach);

    // one of the ball's two moved faces in its systems: one of the five kinds by its equation F(c), its gradient the
    // normal direction; or a moved B-spline face (an offset map) on one patch of its base by (U, V) and the normal's
    // length mu, three unknowns more: c w mu - P mu - d w N (three equations) and mu^2 - N . N, N = (w P_U - w_U P) x
    // (w P_V - w_V P) the normal direction
    struct BallSide {
        const SurfaceMap *map = nullptr;
        const OffsetMap *moved = nullptr;
        BSplineMap::Patch patch;

        struct At {
            std::array<double, 4> values{};
            Vector3 normal;
        };
        size_t Unknowns() const { return moved ? 3 : 0; }
        size_t Equations() const { return moved ? 4 : 1; }
        // equation e's degree in a coordinate of c (isC) or in its own unknown k (0 U, 1 V, 2 mu)
        size_t Degree(size_t e, bool isC, size_t k) const {
            if (!moved)
                return isC ? DegreeOf(*map) : 0;
            if (isC)
                return e < 3 ? 1 : 0;
            if (k == 2)
                return e < 3 ? 1 : 2;
            const size_t p = k == 0 ? moved->base.uDegree : moved->base.vDegree, n = NormalOf(p);
            return e < 3 ? std::max({p, Weighted(p) + n, Weighted(p)}) : 2 * n;
        }
        size_t NormalDegree(bool isC, size_t k) const {
            if (!moved)
                return isC ? DegreeOf(*map) - 1 : 0;
            return isC || k == 2 ? 0 : NormalOf(k == 0 ? moved->base.uDegree : moved->base.vDegree);
        }
        size_t Weighted(size_t p) const { return moved->base.weights.empty() ? 0 : p; }
        size_t NormalOf(size_t p) const { return moved->base.weights.empty() ? 2 * p - 1 : 4 * p - 1; }
        At Of(const Implicit &f) const { return {{f.value, 0.0, 0.0, 0.0}, f.gradient}; }
        At Of(const Vector3 &c, const BSplineMap::Lifted &l, double mu) const {
            const Vector3 n = l.Normal();
            const Vector3 gap = c * (l.w[0] * mu) - l.p[0] * mu - n * (moved->distance * l.w[0]);
            return {{gap.x, gap.y, gap.z, mu * mu - Dot(n, n)}, n};
        }
        At Of(const Vector3 &c, const double *own) const {
            return moved ? Of(c, moved->base.LiftedAt(patch, own[0], own[1], 1), own[2]) : Of(ImplicitOf(*map, c));
        }
        // the face's (u, v) at the side's own unknowns, none for one of the five kinds
        std::optional<Vertex> UV(const double *own) const {
            return moved ? std::optional(Vertex{own[0] * moved->uScale, own[1] * moved->vScale}) : std::nullopt;
        }
    };

    // the ball's two sides near the box of centres: a face of the five kinds once; a moved B-spline face once per patch of
    // its base whose hull, grown by the distance, meets the box
    std::array<std::vector<BallSide>, 2> BallSidesNear(const RollingBall &ball, const BBox3 &centres);

    // the values of each side's equations, then the shared ones, at one node: x - c across the centre line T = n_a x n_b,
    // |x - c|^2 - r^2 (x = P / w where lifted: (P - w c) . T and |P - w c|^2 - r^2 w^2)
    struct BallNode {
        BallSide::At a, b;
    };

    // a curve that gives its point as (P(t), w(t)), each a polynomial of the curve's degree (a circle's arc as a rational
    // quadratic), P / w its point
    template <class Curve>
    concept LiftedCurve = requires(const Curve &c) { c.Lifted(0.0); };

    template <class Curve>
    std::pair<Vector3, double> LiftedPointOf(const Curve &at, double t) {
        if constexpr (LiftedCurve<Curve>)
            return at.Lifted(t);
        else
            return {at(t), 1.0};
    }

    // a curve's crossings with the ball's tube in (t, c, the sides' own unknowns): each side's equations (`BallSide`),
    // (x(t) - c) . T and |x(t) - c|^2 - r^2; a curve of (P, w) as (P - w c) . T and |P - w c|^2 - r^2 w^2
    template <class Curve>
    struct BallCurveSystem {
        const RollingBall &ball;
        const BallSide &a, &b;
        const Curve &at;
        size_t degree;

        size_t Unknowns() const { return 4 + a.Unknowns() + b.Unknowns(); }
        size_t Degree(size_t e, size_t j) const {
            const size_t na = a.Equations(), nb = b.Equations(), oa = 4, ob = 4 + a.Unknowns();
            const bool isC = j >= 1 && j <= 3, isA = j >= oa && j < ob, isB = j >= ob;
            if (e < na + nb) {
                const BallSide &side = e < na ? a : b;
                const size_t own = e < na ? oa : ob;
                if (j == 0 || (e < na ? isB : isA))
                    return 0;
                return side.Degree(e < na ? e : e - na, isC, isC ? 0 : j - own);
            }
            if (e == na + nb) {
                if (j == 0)
                    return degree;
                if (isC)
                    return 1 + a.NormalDegree(true, 0) + b.NormalDegree(true, 0);
                return isA ? a.NormalDegree(false, j - oa) : b.NormalDegree(false, j - ob);
            }
            return j == 0 ? 2 * degree : isC ? 2 : 0;
        }
        void ValuesOf(const std::pair<Vector3, double> &x, const Vector3 &c, const BallNode &n, double *out) const {
            size_t k = 0;
            for (size_t e = 0; e < a.Equations(); ++e)
                out[k++] = n.a.values[e];
            for (size_t e = 0; e < b.Equations(); ++e)
                out[k++] = n.b.values[e];
            const Vector3 off = x.first - c * x.second;
            out[k++] = Dot(off, Cross(n.a.normal, n.b.normal));
            out[k] = Dot(off, off) - ball.Radius() * ball.Radius() * x.second * x.second;
        }
        BallNode NodeOf(const Vector3 &c, const std::vector<double> &x) const { return {a.Of(c, x.data() + 4), b.Of(c, x.data() + 4 + a.Unknowns())}; }
        double Value(size_t e, const std::vector<double> &x) const {
            const Vector3 c{x[1], x[2], x[3]};
            std::vector<double> out(a.Equations() + b.Equations() + 2);
            ValuesOf(LiftedPointOf(at, x[0]), c, NodeOf(c, x), out.data());
            return out[e];
        }
        // every equation on the grid of nodes (unknown 0 fastest): the curve once per t, a face of the five kinds once per
        // centre, a moved B-spline face once per node pair of its (U, V) in lanes
        std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
            const size_t count = a.Equations() + b.Equations() + 2, n = nodes.size();
            std::vector<std::pair<Vector3, double>> curve;
            if constexpr (!LiftedCurve<Curve> && requires { at.PointsAt(nodes[0]); })
                for (const Vector3 &p : at.PointsAt(nodes[0]))
                    curve.push_back({p, 1.0});
            else
                for (const double t : nodes[0])
                    curve.push_back(LiftedPointOf(at, t));
            const auto lifted = [&](const BallSide &side, size_t own) {
                std::vector<BSplineMap::Lifted> out;
                if (!side.moved)
                    return out;
                std::vector<Vertex> uv;
                for (const double V : nodes[own + 1])
                    for (const double U : nodes[own])
                        uv.push_back({U, V});
                return side.moved->base.LiftedAt(side.patch, uv, 1);
            };
            const size_t oa = 4, ob = 4 + a.Unknowns(), nc = nodes[1].size() * nodes[2].size() * nodes[3].size();
            const std::vector<BSplineMap::Lifted> la = lifted(a, oa), lb = lifted(b, ob);
            std::vector<std::optional<Implicit>> fa(a.moved ? 0 : nc), fb(b.moved ? 0 : nc);
            size_t total = 1;
            for (const std::vector<double> &x : nodes)
                total *= x.size();
            std::vector<std::vector<double>> out(count, std::vector<double>(total));
            std::vector<size_t> index(n, 0);
            std::vector<double> values(count);
            for (size_t q = 0; q < total; ++q) {
                const size_t ic = index[1] + nodes[1].size() * (index[2] + nodes[2].size() * index[3]);
                const Vector3 c{nodes[1][index[1]], nodes[2][index[2]], nodes[3][index[3]]};
                const auto side = [&](const BallSide &s, size_t own, const std::vector<BSplineMap::Lifted> &l, std::vector<std::optional<Implicit>> &f) {
                    if (s.moved)
                        return s.Of(c, l[index[own] + nodes[own].size() * index[own + 1]], nodes[own + 2][index[own + 2]]);
                    if (!f[ic])
                        f[ic] = ImplicitOf(*s.map, c);
                    return s.Of(*f[ic]);
                };
                ValuesOf(curve[index[0]], c, BallNode{side(a, oa, la, fa), side(b, ob, lb, fb)}, values.data());
                for (size_t e = 0; e < count; ++e)
                    out[e][q] = values[e];
                for (size_t j = 0; j < n && ++index[j] == nodes[j].size(); ++j)
                    index[j] = 0;
            }
            return out;
        }
    };

    // the box of unknowns: t's, the centre's, each moved B-spline side's patch (U, V) and mu from 0 to its normal bound
    std::pair<std::vector<double>, std::vector<double>> BallBoxOf(const BallSide &a, const BallSide &b, double t0, double t1, const BBox3 &centres);

    // a stretch of the centre line's guide by its Bezier poles: box the box of the centres on it (within twice the guide's slack), along
    // the box of its direction's poles; turn the bound of the direction's own error: the guide misses the line by a smooth curve of at most
    // the slack, whose slope over a guide piece is far below Markov's 2 n^2 / length of it (n = 8)
    struct CentreArc {
        std::vector<Vector3> poles;
        BBox3 box, along;
        double slack = 0.0, turn = 0.0;

        CentreArc(std::vector<Vector3> poles, double slack, double turn);
        std::array<CentreArc, 2> Halves() const;
        // without the slack
        double Size() const { return Norm(box.hi - box.lo) - 4.0 * std::numbers::sqrt3 * slack; }
        // no point of the box of points lies r from a centre here and across the centre line there
        bool IsClearOf(const BBox3 &points, double r) const;
    };
    std::vector<CentreArc> CentreArcsOf(const RollingBallSurface &s, const BBox3 &reach);
    // the box of the points P / w of a curve from its (P, w) at the Chebyshev points of its degree; whole where the weight's range reaches 0
    BBox3 LiftedHull(const std::array<std::vector<double>, 4> &values, const BBox3 &whole);

    // where a curve may cross a fillet face's surface: stretches of its parameter, each with the box of the centres there. The centre line is
    // known as a curve, so the curve's and the centres' stretches are halved side by side, a pair dropped by the distance and the angle
    // alone, down to a 256th of the radius (a curve that passes farther off is out before the exact search, whose four unknowns
    // cost it thousands of boxes); pairs left side by side are one stretch
    struct TubeStretch {
        double t0 = 0.0, t1 = 0.0;
        BBox3 centres;
    };
    void JoinStretches(std::vector<TubeStretch> &stretches);
    // x and c, each known to size, lie on the side of the ball that is no part of the face's surface
    bool IsClearOfWedge(const RollingBallSurface &s, const Vector3 &x, const Vector3 &c, double size);
    template <class Curve>
    std::vector<TubeStretch> TubeStretchesOf(const RollingBallSurface &s, const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach) {
        static const Timer timer("planex brep ball tube stretches");
        Region timed(timer);
        const double r = s.Ball().Radius(), small = r / 256.0;
        const auto hullOf = [&](double a, double b) {
            const size_t d = std::max<size_t>(1, degree);
            std::array<std::vector<double>, 4> values;
            for (size_t j = 0; j <= d; ++j) {
                const auto [p, w] = LiftedPointOf(at, Node(a, b, j, d));
                values[0].push_back(p.x);
                values[1].push_back(p.y);
                values[2].push_back(p.z);
                values[3].push_back(w);
            }
            return LiftedHull(values, reach);
        };
        struct Cell {
            double a, b;
            BBox3 hull;
            CentreArc arc;
        };
        std::vector<Cell> open;
        const BBox3 whole = hullOf(t0, t1);
        for (const CentreArc &arc : CentreArcsOf(s, reach))
            open.push_back({t0, t1, whole, arc});
        std::vector<TubeStretch> out;
        while (!open.empty()) {
            const Cell c = std::move(open.back());
            open.pop_back();
            if (c.arc.IsClearOf(c.hull, r))
                continue;
            const double width = Norm(c.hull.hi - c.hull.lo), size = c.arc.Size();
            if (std::max(width, size) <= small) {
                out.push_back({c.a, c.b, c.arc.box});
                continue;
            }
            if (width >= size) {
                const double m = 0.5 * (c.a + c.b);
                open.push_back({c.a, m, hullOf(c.a, m), c.arc});
                open.push_back({m, c.b, hullOf(m, c.b), c.arc});
            } else
                for (const CentreArc &half : c.arc.Halves())
                    open.push_back({c.a, c.b, c.hull, half});
        }
        JoinStretches(out);
        std::erase_if(out, [&](const TubeStretch &x) {
            const BBox3 hull = hullOf(x.t0, x.t1);
            return IsClearOfWedge(s, (hull.lo + hull.hi) * 0.5, (x.centres.lo + x.centres.hi) * 0.5, Norm(hull.hi - hull.lo) + Norm(x.centres.hi - x.centres.lo));
        });
        return out;
    }

    // a curve's crossings with a fillet face's surface (`BallCurveSystem` per pair of sides near the centres'
    // `BallCentreBox`), kept where on the surface (`IsOnBallSurface`, the sides' (u, v) where known), in order of t, one
    // crossing found from two sides' patches kept once (one t, the boxes meeting); each Crossing's U and V 0 (the
    // surface's (u, v) from its point). A box not settled on the surface (the curve tangent to it or running in it)
    // leaves the crossings unsettled; elsewhere on the tube about the centre line it is no crossing of the face's surface
    template <class Curve>
    BSplineMap::Crossings BallCrossingsOf(const RollingBallSurface &s, const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach) {
        constexpr size_t budget = 4096;
        BSplineMap::Crossings out;
        for (const auto &[from, to, box] : TubeStretchesOf(s, at, degree, t0, t1, reach)) {
            const std::array<std::vector<BallSide>, 2> sides = BallSidesNear(s.Ball(), box);
            for (const BallSide &a : sides[0])
                for (const BallSide &b : sides[1]) {
                    const BallCurveSystem<Curve> system{s.Ball(), a, b, at, degree};
                    const auto [lo, hi] = BallBoxOf(a, b, from, to, box);
                    const auto f = BoxSearch<BallCurveSystem<Curve>>(system, lo, hi).Solutions(budget);
                    out.isSettled = out.isSettled && f.isComplete && std::none_of(f.unsettled.begin(), f.unsettled.end(), [&](const std::vector<double> &x) {
                                        return IsOnBallSurface(s, at(x[0]), Vector3{x[1], x[2], x[3]});
                                    });
                    for (size_t i = 0; i < f.solutions.size(); ++i) {
                        const std::vector<double> &x = f.solutions[i];
                        const double tlo = f.bounds[i][0][0], thi = f.bounds[i][1][0];
                        if (IsOnBallSurface(s, at(x[0]), Vector3{x[1], x[2], x[3]}, a.UV(x.data() + 4), b.UV(x.data() + 4 + a.Unknowns())) &&
                            std::none_of(out.at.begin(), out.at.end(), [&](const BSplineMap::Crossing &o) { return o.lo[0] <= thi && tlo <= o.hi[0]; }))
                            out.at.push_back({x[0], 0.0, 0.0, {tlo, 0.0, 0.0}, {thi, 0.0, 0.0}});
                    }
                }
        }
        std::sort(out.at.begin(), out.at.end(), [](const BSplineMap::Crossing &a, const BSplineMap::Crossing &b) { return a.t < b.t; });
        return out;
    }

    // a line of an offset face's base moved by its distance: its crossings with a fillet face's surface (as the curve's)
    BSplineMap::Crossings BallCrossingsOf(const RollingBallSurface &s, const OffsetMap &moved, const BSplineMap::PatchLine &line, double t0, double t1,
                                          const BBox3 &reach);

    // boxes a search of a fillet face's cut points may take per piece of its centre line: a half cylinder's round (r 0.5 on r 3) needed more
    // than 4096, all of them complete below 65536
    inline constexpr size_t ballBudget = 65536;
    // the points of a fillet face's cut with a B-spline patch a box search finds in (s, t, c): (s, t) the patch's own (U, V)
    // as its lines read them ((t, s) where isAlongU), c the centre. Folds: the patch's slope along t across the tube's
    // normal; normals: both slopes across it (the faces' normals parallel); the contact lines on the ball's first and
    // second face: x - c along that face's gradient (the point opposite dropped); sections: x on the circle about the
    // first or the last centre (an open line's ends), (s, t) only. The centre over `BallCentreBox` of the reach (the patch's
    // points over the box lo to hi of (s, t)). Each kept where on the surface (a contact line's point: on its own side of
    // the centre); x its point, lo and hi its proven box (s, t first)
    struct BallPatchPoint {
        std::vector<double> x, lo, hi;
        Vector3 point, centre;
    };
    struct BallPatchPoints {
        std::vector<BallPatchPoint> found;
        // boxes not settled on the surface
        std::vector<std::vector<double>> unsettled;
        bool isComplete = true;
    };
    enum class BallPatchKind { fold, normals, contactA, contactB, sections };
    BallPatchPoints BallPatchPointsOf(const RollingBallSurface &s, BallPatchKind kind, const BSplineMap &flat, const BSplineMap::Patch &patch, bool isAlongU,
                                      const std::array<double, 2> &lo, const std::array<double, 2> &hi, const BBox3 &reach, size_t budget,
                                      const OffsetMap *flatMoved = nullptr);

    // the points of the cut of two fillet faces' surfaces a box search finds in (x, c1, c2, the four sides' own unknowns):
    // the flat one (its lines its section arcs) and the other. Folds: the flat one's arc tangent T1 x (x - c1) across the
    // other's normal x - c2; contacts: x on a contact line ((x - c) . (T x n), n that side's normal direction, the point
    // opposite dropped) of the flat one (first) or the other; sections: x on an end section of the flat one (first) or the
    // other (that centre fixed, the line's end); normals: the two centre lines' common perpendiculars (c1 - c2 across
    // T1 and T2) where the centres lie r1 + r2 or |r1 - r2| apart, x between them. Each kept where it lies on both
    // surfaces (a contact line's point: on its own side of its centre); u its place along the flat one's centre line
    enum class TwoBallKind { fold, contactA1, contactB1, contactA2, contactB2, sections1, sections2, normals };
    struct TwoBallPoint {
        Vector3 x, c1, c2;
        double u = 0.0;
    };
    struct TwoBallPoints {
        std::vector<TwoBallPoint> found;
        size_t unsettled = 0;
        bool isComplete = true;
    };
    TwoBallPoints TwoBallPointsOf(const RollingBallSurface &flat, const RollingBallSurface &other, TwoBallKind kind, const BBox3 &region, size_t budget);
    // where two fillet faces' surfaces can meet: their centre lines within r1 + r2 of each other. Per pair of guide pieces
    // whose centre boxes grown by their radii overlap, the box they share, merged where such boxes overlap; u0 to u1 the
    // flat one's stretch of its centre line there
    struct TwoBallReach {
        BBox3 region;
        double u0 = 0.0, u1 = 0.0;
    };
    std::vector<TwoBallReach> TwoBallReaches(const RollingBallSurface &flat, const RollingBallSurface &other);

    // at a point x of the surface (its centre c): the second form along the unit normal n in the orthonormal tangent frame
    // e1, e2 (entries 11, 12, 22), from the tube's equation's second derivatives (`RollingBall::EquationAt`)
    std::array<double, 3> BallSecondForm(const RollingBallSurface &s, const Vector3 &x, const Vector3 &c, const Vector3 &n, const Vector3 &e1, const Vector3 &e2);

}
