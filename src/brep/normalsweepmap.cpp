// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/normalsweepmap.hpp"

#include <algorithm>
#include <cmath>

#include "planex/brep/offsetmap.hpp"

namespace planex2d {

    namespace {

        size_t NormalDegree(size_t p, bool isRational) { return isRational ? 4 * p - 1 : 2 * p - 1; }

        // a's line moved by da against the side face's line point B(x) moved by side w, unknowns (t, x, w, mu_b, mu_a): the
        // gap mu_a mu_b (W P_a - w_a P_B) + da w_a W mu_b N_a - side w w_a W mu_a N_B, mu_b^2 = N_B.N_B, mu_a^2 = N_a.N_a
        struct MovedSweptLineSystem {
            const BSplineMap::PatchLine &line;
            const NormalSweepMap &sweep;
            const BSplineMap::Patch &patch;
            double da;

            size_t Unknowns() const { return 5; }
            size_t Degree(size_t e, size_t j) const {
                const BSplineMap &b = sweep.base;
                const bool ra = !line.map.weights.empty(), rb = !b.weights.empty();
                const size_t p = line.isAlongV ? line.map.vDegree : line.map.uDegree, na = NormalDegree(p, ra), wa = ra ? p : 0;
                const size_t q = sweep.isAlongV ? b.vDegree : b.uDegree, nb = NormalDegree(q, rb), wb = rb ? q : 0;
                if (e == 3)
                    return j == 1 ? 2 * nb : j == 3 ? 2 : 0;
                if (e == 4)
                    return j == 0 ? 2 * na : j == 4 ? 2 : 0;
                return j == 0 ? std::max(p, wa + na) : j == 1 ? std::max(q, wb + nb) : 1;
            }
            std::array<double, 5> ValuesOf(const BSplineMap::Lifted &a, const BSplineMap::Lifted &l, double w, double mub, double mua) const {
                const Vector3 na = a.Normal(), nb = l.Normal();
                const double wab = a.w[0] * l.w[0];
                const Vector3 r = (a.p[0] * l.w[0] - l.p[0] * a.w[0]) * (mua * mub) + na * (da * wab * mub) - nb * (sweep.side * w * wab * mua);
                return {r.x, r.y, r.z, mub * mub - Dot(nb, nb), mua * mua - Dot(na, na)};
            }
            BSplineMap::Lifted LineAt(double t) const { return line.map.LiftedAt(line.patch, line.isAlongV ? line.fixed : t, line.isAlongV ? t : line.fixed, 1); }
            BSplineMap::Lifted SideAt(double x) const { return sweep.base.LiftedAt(patch, sweep.isAlongV ? sweep.at : x, sweep.isAlongV ? x : sweep.at, 1); }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(LineAt(x[0]), SideAt(x[1]), x[2], x[3], x[4])[e]; }
            // every equation on the grid of nodes (t fastest, then x, w, mu_b, mu_a): the line once per t, the side's line once
            // per x
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                const size_t nt = nodes[0].size(), nx = nodes[1].size(), nw = nodes[2].size(), nb = nodes[3].size(), na = nodes[4].size();
                std::vector<Vertex> along, at;
                for (const double t : nodes[0])
                    along.push_back(line.isAlongV ? Vertex{line.fixed, t} : Vertex{t, line.fixed});
                for (const double x : nodes[1])
                    at.push_back(sweep.isAlongV ? Vertex{sweep.at, x} : Vertex{x, sweep.at});
                const std::vector<BSplineMap::Lifted> a = line.map.LiftedAt(line.patch, along, 1), l = sweep.base.LiftedAt(patch, at, 1);
                std::vector<std::vector<double>> out(5, std::vector<double>(nt * nx * nw * nb * na));
                size_t k = 0;
                for (const double mua : nodes[4])
                    for (const double mub : nodes[3])
                        for (const double w : nodes[2])
                            for (const BSplineMap::Lifted &side : l)
                                for (const BSplineMap::Lifted &point : a) {
                                    const std::array<double, 5> v = ValuesOf(point, side, w, mub, mua);
                                    for (size_t e = 0; e < 5; ++e)
                                        out[e][k] = v[e];
                                    ++k;
                                }
                return out;
            }
        };

    }

    // mu_b's box from 0 to the side patch's normal bound, mu_a's to the line's patch's; the patch near the reach grown by
    // the larger |w| and the line's move; crossings found from two patches kept once (as the unmoved line's)
    BSplineMap::Crossings NormalSweepMap::CrossingsOfMoved(double distance, const BSplineMap::PatchLine &line, double t0, double t1, const BBox3 &reach) const {
        constexpr size_t budget = 4096;
        BSplineMap::Crossings out;
        std::vector<BSplineMap::Crossing> found;
        const double grow = std::max(std::abs(w0), std::abs(w1)) + std::abs(distance), lineBound = NormalBoundOf(line.map, line.patch);
        BBox3 near = reach;
        near.lo = near.lo - Vector3{grow, grow, grow};
        near.hi = near.hi + Vector3{grow, grow, grow};
        for (const BSplineMap::Patch &patch : LinePatches()) {
            if (!patch.hull.Overlaps(near, 0.0))
                continue;
            const double x0 = isAlongV ? patch.V0 : patch.U0, x1 = isAlongV ? patch.V1 : patch.U1;
            const MovedSweptLineSystem system{line, *this, patch, distance};
            const auto f = ssi::BoxSearch<MovedSweptLineSystem>(system, {t0, x0, w0, 0.0, 0.0}, {t1, x1, w1, NormalBoundOf(base, patch), lineBound}).Solutions(budget);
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

    std::vector<BSplineMap::Patch> NormalSweepMap::LinePatches() const {
        std::vector<BSplineMap::Patch> out;
        for (const BSplineMap::Patch &p : base.Patches())
            if (isAlongV ? p.U0 <= at && at <= p.U1 : p.V0 <= at && at <= p.V1)
                out.push_back(p);
        return out;
    }

    Vector3 NormalSweepMap::ToXYZ(const Vertex &uv) const {
        const Vertex c = OwnAt(uv.x);
        const BSplineMap::Derivatives d = base.DerivativesAt(c.x, c.y, 1);
        return d[0][0] + Normalized(Cross(d[1][0], d[0][1])) * (side * uv.y);
    }

    // within the curvature radius the base's nearest point of a point on the normal at the line is the line's point
    Vertex NormalSweepMap::ToUV(const Vector3 &p) const {
        const Vertex foot = base.ToUV(p);
        const double s = sScale * (isAlongV ? foot.y / base.vScale : foot.x / base.uScale);
        const Vertex c = OwnAt(s);
        const BSplineMap::Derivatives d = base.DerivativesAt(c.x, c.y, 1);
        return {s, side * Dot(p - d[0][0], Normalized(Cross(d[1][0], d[0][1])))};
    }

    Vector3 NormalSweepMap::Normal(const Vertex &uv) const {
        const SurfacePartials p = Partials(uv);
        return Normalized(Cross(p.u, p.v));
    }

    SurfacePartials NormalSweepMap::Partials(const Vertex &uv) const {
        const Vertex c = OwnAt(uv.x);
        const BSplineMap::Derivatives d = base.DerivativesAt(c.x, c.y, 4);
        const auto [n, np] = NormalPartials(d);
        const double w = side * uv.y, k = 1.0 / sScale;
        const Vector3 s1 = isAlongV ? d[0][1] : d[1][0], s2 = isAlongV ? d[0][2] : d[2][0], s3 = isAlongV ? d[0][3] : d[3][0];
        const Vector3 n1 = isAlongV ? np.v : np.u, n2 = isAlongV ? np.vv : np.uu, n3 = isAlongV ? np.vvv : np.uuu;
        return {(s1 + n1 * w) * k, n * side, (s2 + n2 * w) * (k * k), n1 * (side * k), Vector3{}, (s3 + n3 * w) * (k * k * k), n2 * (side * k * k),
                Vector3{}, Vector3{}};
    }

    double NormalSweepMap::AreaElement(const Vertex &uv) const {
        const SurfacePartials p = Partials(uv);
        return Norm(Cross(p.u, p.v));
    }

    std::vector<Affine2> NormalSweepMap::Seams() const {
        std::vector<Affine2> out;
        for (const Affine2 &g : base.Seams()) {
            const double along = isAlongV ? g.t.y / base.vScale : g.t.x / base.uScale;
            if (along != 0.0)
                out.push_back(Affine2::Translation({sScale * along, 0.0}));
        }
        return out;
    }

    // the line's hull (a patch border's row of poles where the line is one, else the patch's) grown by the larger |w| (the
    // normal is a unit vector)
    BBox3 NormalSweepMap::Box() const {
        BBox3 box;
        for (const BSplineMap::Patch &p : LinePatches()) {
            const size_t border = isAlongV ? (at == p.U0 ? 2 : at == p.U1 ? 3 : 4) : (at == p.V0 ? 0 : at == p.V1 ? 1 : 4);
            const BBox3 &hull = border < 4 ? p.borders[border] : p.hull;
            box.Grow(hull.lo);
            box.Grow(hull.hi);
        }
        const double r = std::max(std::abs(w0), std::abs(w1));
        box.lo = box.lo - Vector3{r, r, r};
        box.hi = box.hi + Vector3{r, r, r};
        return box;
    }

    NormalSweepMap &NormalSweepMap::Translate(const Vector3 &v) {
        base.Translate(v);
        return *this;
    }

    NormalSweepMap &NormalSweepMap::Rotate(const Axis &axis, double degrees) {
        base.Rotate(axis, degrees);
        return *this;
    }

    // the base's U turns about its middle and its normal is mirrored with it: along U s turns; along V the line's U turns
    // and w with side, as s cannot
    std::array<Vertex, 2> NormalSweepMap::Mirror(const AxisSystem &plane) {
        const double turn = 2.0 * base.Mirror(plane)[0].x / base.uScale;
        if (!isAlongV)
            return {Vertex{0.5 * sScale * turn, 0.0}, Vertex{0.0, 1.0}};
        at = turn - at;
        side = -side;
        const double low = -w1;
        w1 = -w0;
        w0 = low;
        return {Vertex{0.0, 0.0}, Vertex{1.0, 0.0}};
    }

    NormalSweepMap &NormalSweepMap::Scale(const Vector3 &p, double s) {
        base.Scale(p, s);
        sScale *= s;
        w0 *= s;
        w1 *= s;
        return *this;
    }

}
