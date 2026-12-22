// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/offsetmap.hpp"
#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // a B-spline surface's iso line swept along its normal: P(s, w) = S(c) + side w n(c), c = (at, s / sScale) where the
    // line runs along the base's own V (isAlongV), else (s / sScale, at); n = S_U x S_V / |S_U x S_V|. The faces on it span
    // w0 <= w <= w1; sScale at least the base's speed along the line times the move's stretch there, so the map never
    // stretches (P_s is orthogonal to P_w = side n)
    struct NormalSweepMap {
        BSplineMap base;
        bool isAlongV = true;
        double at = 0.0;
        double side = 1.0;
        double sScale = 1.0;
        double w0 = 0.0;
        double w1 = 0.0;

        Vector3 ToXYZ(const Vertex &uv) const;
        Vertex ToUV(const Vector3 &p) const;
        Vector3 Normal(const Vertex &uv) const;
        SurfacePartials Partials(const Vertex &uv) const;
        double AreaElement(const Vertex &uv) const;
        std::vector<Affine2> Seams() const;
        BBox3 Box() const;
        NormalSweepMap &Translate(const Vector3 &v);
        NormalSweepMap &Rotate(const Axis &axis, double degrees);
        std::array<Vertex, 2> Mirror(const AxisSystem &plane);
        NormalSweepMap &Scale(const Vector3 &p, double s);
        // the base's patches the line runs on (its own U or V at `at` within their range), in order along it
        std::vector<BSplineMap::Patch> LinePatches() const;
        // a curve's crossings with the swept surface over w0 <= w <= w1, by the box search in (t, x, w, mu) per patch of the
        // line (x the base's own coordinate along it): (C W - P) mu - side w W N = 0, mu^2 - N.N = 0, N the homogeneous
        // normal (W P_U - W_U P) x (W P_V - W_V P) at the line's point; each Crossing's U the x, its V the w; crossings
        // found from two patches kept once (their x within each other's bounds); in order of t
        template <class Curve>
        BSplineMap::Crossings CrossingsOf(const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach) const;
        // a line of a patch of an offset face's base, moved by its distance, against the swept surface: unknowns (t, x, w,
        // mu, mu of the line's face), as `CrossingsOf` with the line's point moved (`OffsetMap::CrossingsOf` of a moved line)
        BSplineMap::Crossings CrossingsOf(const OffsetMap &moved, const BSplineMap::PatchLine &line, double t0, double t1, const BBox3 &reach) const {
            return CrossingsOfMoved(moved.distance, line, t0, t1, reach);
        }
        // a line of any B-spline surface moved by a distance along that surface's normal: another side face's line at one w too
        BSplineMap::Crossings CrossingsOfMoved(double distance, const BSplineMap::PatchLine &line, double t0, double t1, const BBox3 &reach) const;
        Vertex OwnAt(double s) const { return isAlongV ? Vertex{at, s / sScale} : Vertex{s / sScale, at}; }
    };

    template <class Curve>
    struct SweptCurveSystem {
        const BSplineMap &map;
        const BSplineMap::Patch &patch;
        const Curve &at;
        size_t degree;
        bool isAlongV;
        double fixed, side;

        size_t Unknowns() const { return 4; }
        size_t Degree(size_t e, size_t j) const {
            const bool isRational = !map.weights.empty();
            const size_t p = isAlongV ? map.vDegree : map.uDegree, w = isRational ? p : 0, n = isRational ? 4 * p - 1 : 2 * p - 1;
            if (e == 3)
                return j == 1 ? 2 * n : j == 3 ? 2 : 0;
            return j == 0 ? degree : j == 1 ? std::max(p, w + n) : 1;
        }
        BSplineMap::Lifted LineAt(double x) const { return map.LiftedAt(patch, isAlongV ? fixed : x, isAlongV ? x : fixed, 1); }
        std::array<double, 4> ValuesOf(const Vector3 &c, const BSplineMap::Lifted &l, double w, double mu) const {
            const Vector3 n = l.Normal();
            const Vector3 r = (c * l.w[0] - l.p[0]) * mu - n * (side * w * l.w[0]);
            return {r.x, r.y, r.z, mu * mu - Dot(n, n)};
        }
        double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(at(x[0]), LineAt(x[1]), x[2], x[3])[e]; }
        // every equation on the grid of nodes (t fastest, then x, w, mu): the curve once per t, the line once per x
        std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
            const size_t nt = nodes[0].size(), nx = nodes[1].size(), nw = nodes[2].size(), nm = nodes[3].size();
            std::vector<Vector3> curve;
            if constexpr (requires { at.PointsAt(nodes[0]); })
                curve = at.PointsAt(nodes[0]);
            else
                for (const double t : nodes[0])
                    curve.push_back(at(t));
            std::vector<Vertex> along;
            for (const double x : nodes[1])
                along.push_back(isAlongV ? Vertex{fixed, x} : Vertex{x, fixed});
            const std::vector<BSplineMap::Lifted> lifted = map.LiftedAt(patch, along, 1);
            std::vector<std::vector<double>> out(4, std::vector<double>(nt * nx * nw * nm));
            size_t k = 0;
            for (const double mu : nodes[3])
                for (const double w : nodes[2])
                    for (const BSplineMap::Lifted &l : lifted)
                        for (const Vector3 &c : curve) {
                            const std::array<double, 4> v = ValuesOf(c, l, w, mu);
                            for (size_t e = 0; e < 4; ++e)
                                out[e][k] = v[e];
                            ++k;
                        }
            return out;
        }
    };

    // mu's box from 0 to the patch's normal bound (`NormalBoundOf`); the patch near the reach grown by the larger |w|
    template <class Curve>
    BSplineMap::Crossings NormalSweepMap::CrossingsOf(const Curve &curve, size_t degree, double t0, double t1, const BBox3 &reach) const {
        constexpr size_t budget = 4096;
        BSplineMap::Crossings out;
        std::vector<BSplineMap::Crossing> found;
        const double grow = std::max(std::abs(w0), std::abs(w1));
        BBox3 near = reach;
        near.lo = near.lo - Vector3{grow, grow, grow};
        near.hi = near.hi + Vector3{grow, grow, grow};
        for (const BSplineMap::Patch &patch : LinePatches()) {
            if (!patch.hull.Overlaps(near, 0.0))
                continue;
            const double x0 = isAlongV ? patch.V0 : patch.U0, x1 = isAlongV ? patch.V1 : patch.U1;
            const SweptCurveSystem<Curve> system{base, patch, curve, degree, isAlongV, at, side};
            const auto f = ssi::BoxSearch<SweptCurveSystem<Curve>>(system, {t0, x0, w0, 0.0}, {t1, x1, w1, NormalBoundOf(base, patch)}).Solutions(budget);
            out.isSettled = out.isSettled && f.isComplete && f.unsettled.empty();
            for (size_t i = 0; i < f.solutions.size(); ++i) {
                const std::vector<double> &x = f.solutions[i], &lo = f.bounds[i][0], &hi = f.bounds[i][1];
                const BSplineMap::Crossing c{x[0], x[1], x[2], {lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}};
                if (std::none_of(found.begin(), found.end(), [&](const BSplineMap::Crossing &o) {
                        return o.lo[0] <= c.hi[0] && c.lo[0] <= o.hi[0] && o.lo[1] <= c.hi[1] && c.lo[1] <= o.hi[1] && o.lo[2] <= c.hi[2] && c.lo[2] <= o.hi[2];
                    }))
                    found.push_back(c);
            }
        }
        std::sort(found.begin(), found.end(), [](const BSplineMap::Crossing &a, const BSplineMap::Crossing &b) { return a.t < b.t; });
        out.at = std::move(found);
        return out;
    }

}
