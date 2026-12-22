// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <utility>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    // a B-spline surface moved by distance along its normal: S + distance n in the base's own (U, V); the picture's
    // (u, v) = (uScale U, vScale V), the scales the base's times a bound of the move's stretch, so the map never stretches
    struct OffsetMap {
        BSplineMap base;
        double distance = 0.0;
        double uScale = 1.0;
        double vScale = 1.0;

        OffsetMap() = default;
        OffsetMap(BSplineMap base, double distance);

        Vector3 ToXYZ(const Vertex &uv) const;
        Vertex ToUV(const Vector3 &p) const;
        Vector3 Normal(const Vertex &uv) const;
        SurfacePartials Partials(const Vertex &uv) const;
        double AreaElement(const Vertex &uv) const;
        std::vector<Affine2> Seams() const;
        // the base's, each at its moved point and in this map's (u, v)
        std::vector<BSplineMap::PoleRow> PoleRows() const;
        BBox3 Box() const;
        OffsetMap &Translate(const Vector3 &v);
        OffsetMap &Rotate(const Axis &axis, double degrees);
        std::array<Vertex, 2> Mirror(const AxisSystem &plane);
        OffsetMap &Scale(const Vector3 &p, double s);
        // a point of the face whose domain (in a picture of the base's (U, V) scaled by scale) the wire bounds where the move
        // reaches a curvature radius on the concave side (a cusp): none where the surface's patches under the domain are
        // proven free of one, or what is left unproven lies outside the domain
        std::optional<Vector3> CuspIn(const Wire &domain, const Vertex &scale) const;
        // a polynomial curve's crossings with the moved surface, as BSplineMap::CrossingsOf (t, the base's own U and V):
        // per patch of the base near reach the box search (`OffsetCurveSystem`)
        template <class Curve>
        BSplineMap::Crossings CrossingsOf(const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach) const;
        // a bound of |N| over a patch of the base, N = (w P_U - w_U P) x (w P_V - w_V P): each component's Chebyshev form
        // (exact for its degrees) its range's largest magnitude, widened by 1e-9 against the values' rounding
        double NormalBound(const BSplineMap::Patch &patch) const;
        // a line of a patch of the other offset face's base, moved by its distance, against this one: unknowns (t, U, V,
        // mu, mu of the line's face), in order of t; crossings found from two patches kept once
        BSplineMap::Crossings CrossingsOf(const OffsetMap &moved, const BSplineMap::PatchLine &line, double t0, double t1, const BBox3 &reach) const;
    };

    // a bound of |N| over a patch of the surface, N = (w P_U - w_U P) x (w P_V - w_V P) (`OffsetMap::NormalBound`)
    double NormalBoundOf(const BSplineMap &base, const BSplineMap::Patch &patch);

    // C(t) = S + d n on a patch of the base in its homogeneous form P, w: unknowns (t, U, V, mu), (C w - P) mu - d w N = 0
    // and mu^2 - N.N = 0, N = (w P_U - w_U P) x (w P_V - w_V P) (along S_U x S_V, w > 0), mu its length
    template <class Curve>
    struct OffsetCurveSystem {
        const BSplineMap &map;
        const BSplineMap::Patch &patch;
        const Curve &at;
        size_t degree;
        double distance;

        size_t Unknowns() const { return 4; }
        size_t Degree(size_t e, size_t j) const {
            const bool isRational = !map.weights.empty();
            const size_t p = map.uDegree, q = map.vDegree, nu = isRational ? 4 * p - 1 : 2 * p - 1, nv = isRational ? 4 * q - 1 : 2 * q - 1;
            const size_t wu = isRational ? p : 0, wv = isRational ? q : 0;
            if (e == 3)
                return j == 0 ? 0 : j == 1 ? 2 * nu : j == 2 ? 2 * nv : 2;
            return j == 0 ? degree : j == 1 ? std::max(p + wu, wu + nu) : j == 2 ? std::max(q + wv, wv + nv) : 1;
        }
        // every equation on the grid of nodes (t fastest, then U, V, mu): the curve once per t, the base once per (U, V) in lanes
        std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
            const size_t nt = nodes[0].size(), nu = nodes[1].size(), nv = nodes[2].size(), nm = nodes[3].size();
            std::vector<Vector3> curve;
            if constexpr (requires { at.PointsAt(nodes[0]); })
                curve = at.PointsAt(nodes[0]);
            else
                for (const double t : nodes[0])
                    curve.push_back(at(t));
            std::vector<Vertex> uv;
            for (const double v : nodes[2])
                for (const double u : nodes[1])
                    uv.push_back({u, v});
            const std::vector<BSplineMap::Lifted> lifted = map.LiftedAt(patch, uv, 1);
            std::vector<std::vector<double>> out(4, std::vector<double>(nt * nu * nv * nm));
            for (size_t c = 0; c < nu * nv; ++c) {
                const BSplineMap::Lifted &l = lifted[c];
                const Vector3 n = l.Normal(), moved = n * (distance * l.w[0]);
                const double length = Dot(n, n);
                for (size_t m = 0; m < nm; ++m) {
                    const double mu = nodes[3][m];
                    for (size_t i = 0; i < nt; ++i) {
                        const Vector3 r = (curve[i] * l.w[0] - l.p[0]) * mu - moved;
                        const size_t k = i + nt * (c + nu * nv * m);
                        out[0][k] = r.x;
                        out[1][k] = r.y;
                        out[2][k] = r.z;
                        out[3][k] = mu * mu - length;
                    }
                }
            }
            return out;
        }
        double Value(size_t e, const std::vector<double> &x) const {
            const BSplineMap::Lifted l = map.LiftedAt(patch, x[1], x[2], 1);
            const Vector3 n = l.Normal();
            if (e == 3)
                return x[3] * x[3] - Dot(n, n);
            const Vector3 r = (at(x[0]) * l.w[0] - l.p[0]) * x[3] - n * (distance * l.w[0]);
            return e == 0 ? r.x : e == 1 ? r.y : r.z;
        }
    };

    // mu's box from 0 to `NormalBound`; crossings found from two patches (a knot line) kept once
    template <class Curve>
    BSplineMap::Crossings OffsetMap::CrossingsOf(const Curve &at, size_t degree, double t0, double t1, const BBox3 &reach) const {
        constexpr size_t budget = 4096;
        BSplineMap::Crossings out;
        std::vector<BSplineMap::Crossing> found;
        std::vector<size_t> patchOf;
        const std::vector<BSplineMap::Patch> patches = base.Patches();
        const double grow = std::abs(distance);
        BBox3 near = reach;
        near.lo = near.lo - Vector3{grow, grow, grow};
        near.hi = near.hi + Vector3{grow, grow, grow};
        for (size_t k = 0; k < patches.size(); ++k) {
            const BSplineMap::Patch &patch = patches[k];
            if (!patch.hull.Overlaps(near, 0.0))
                continue;
            const OffsetCurveSystem<Curve> system{base, patch, at, degree, distance};
            ssi::BoxSearch<OffsetCurveSystem<Curve>> search(system, {t0, patch.U0, patch.V0, 0.0}, {t1, patch.U1, patch.V1, NormalBound(patch)});
            const auto f = search.Solutions(budget);
            out.isSettled = out.isSettled && f.isComplete && f.unsettled.empty();
            for (size_t i = 0; i < f.solutions.size(); ++i) {
                const std::vector<double> &x = f.solutions[i], &lo = f.bounds[i][0], &hi = f.bounds[i][1];
                const BSplineMap::Crossing c{x[0], x[1], x[2], {lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}};
                bool isKnown = false;
                for (size_t m = 0; m < found.size() && !isKnown; ++m)
                    isKnown = patchOf[m] != k && base.IsOneCrossing(found[m], c);
                if (!isKnown) {
                    found.push_back(c);
                    patchOf.push_back(k);
                }
            }
        }
        std::vector<size_t> order(found.size());
        for (size_t i = 0; i < order.size(); ++i)
            order[i] = i;
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return found[a].t < found[b].t; });
        for (const size_t i : order)
            out.at.push_back(found[i]);
        return out;
    }

    // bounds of the surface's normal curvatures beside a smooth pole (refused at a pointed one): [m] over the patches along the
    // row up to 2^-m of their size across it
    std::vector<double> PoleCurvatures(const BSplineMap &base, const BSplineMap::PoleRow &row, size_t depth);

    // the unit normal n = S_U x S_V / |S_U x S_V| and its partials in the base's own (U, V), from S's partials up to order 4
    std::pair<Vector3, SurfacePartials> NormalPartials(const BSplineMap::Derivatives &d);

}
