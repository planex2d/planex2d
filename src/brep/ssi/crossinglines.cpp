// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/crossinglines.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/core/timer.hpp"

namespace planex2d::ssi {

    namespace {


        // a border of a moved surface (its base's border B at x, moved by d along the normal) against a patch F of the flat
        // surface, unknowns (x, U, V, mu): (P_F w_B - B w_F) mu - d w_F w_B N = 0 and mu^2 - N.N = 0, N the base's
        // (w B_U - w_U B) x (w B_V - w_V B) at the border point, mu its length. The flat surface moved as well (by
        // flatDistance): unknowns (x, U, V, mu, mu_F), the gap mu_F mu (P_F w_B - B w_F) + flatDistance w_F w_B mu N_F -
        // d w_F w_B mu_F N, mu_F^2 = N_F.N_F
        struct MovedBorderSystem {
            const BSplineMap &flat, &base;
            const BSplineMap::Patch &flatPatch, &basePatch;
            bool isAlongV;
            double fixed, distance, flatDistance;
            bool isFlatMoved;

            size_t Unknowns() const { return isFlatMoved ? 5 : 4; }
            size_t Degree(size_t e, size_t j) const {
                const bool isRational = !base.weights.empty(), isFlatRational = !flat.weights.empty();
                const size_t p = isAlongV ? base.vDegree : base.uDegree, w = isRational ? p : 0, n = isRational ? 4 * p - 1 : 2 * p - 1;
                const size_t q = j == 1 ? flat.uDegree : flat.vDegree, wf = isFlatRational ? q : 0, nf = isFlatRational ? 4 * q - 1 : 2 * q - 1;
                if (e == 3)
                    return j == 0 ? 2 * n : j == 3 ? 2 : 0;
                if (e == 4)
                    return j == 1 || j == 2 ? 2 * nf : j == 4 ? 2 : 0;
                if (!isFlatMoved)
                    return j == 0 ? std::max(p, w + n) : j == 1 ? flat.uDegree : j == 2 ? flat.vDegree : 1;
                return j == 0 ? std::max(p, w + n) : j <= 2 ? std::max(q, wf + nf) : 1;
            }
            std::array<double, 5> ValuesOf(const BSplineMap::Lifted &b, const BSplineMap::Lifted &f, double mu, double muF) const {
                const Vector3 n = b.Normal();
                const Vector3 gap = f.p[0] * b.w[0] - b.p[0] * f.w[0];
                if (!isFlatMoved) {
                    const Vector3 r = gap * mu - n * (distance * f.w[0] * b.w[0]);
                    return {r.x, r.y, r.z, mu * mu - Dot(n, n), 0.0};
                }
                const Vector3 nf = f.Normal();
                const Vector3 r = gap * (mu * muF) + nf * (flatDistance * f.w[0] * b.w[0] * mu) - n * (distance * f.w[0] * b.w[0] * muF);
                return {r.x, r.y, r.z, mu * mu - Dot(n, n), muF * muF - Dot(nf, nf)};
            }
            // every equation on the grid of nodes (x fastest, then U, V, mu, mu_F): the base once per x, the flat patch once per
            // (U, V) in lanes
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                const size_t m = Unknowns(), nx = nodes[0].size(), nu = nodes[1].size(), nv = nodes[2].size(), nm = nodes[3].size(), nf = isFlatMoved ? nodes[4].size() : 1;
                std::vector<Vertex> along, uv;
                for (const double x : nodes[0])
                    along.push_back(isAlongV ? Vertex{fixed, x} : Vertex{x, fixed});
                for (const double v : nodes[2])
                    for (const double u : nodes[1])
                        uv.push_back({u, v});
                const std::vector<BSplineMap::Lifted> b = base.LiftedAt(basePatch, along, 1), f = flat.LiftedAt(flatPatch, uv, isFlatMoved ? 1 : 0);
                std::vector<std::vector<double>> out(m, std::vector<double>(nx * nu * nv * nm * nf));
                size_t k = 0;
                for (size_t g = 0; g < nf; ++g)
                    for (size_t h = 0; h < nm; ++h)
                        for (size_t c = 0; c < nu * nv; ++c)
                            for (size_t i = 0; i < nx; ++i, ++k) {
                                const std::array<double, 5> values = ValuesOf(b[i], f[c], nodes[3][h], isFlatMoved ? nodes[4][g] : 0.0);
                                for (size_t e = 0; e < m; ++e)
                                    out[e][k] = values[e];
                            }
                return out;
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const BSplineMap::Lifted b = base.LiftedAt(basePatch, isAlongV ? fixed : x[0], isAlongV ? x[0] : fixed, 1);
                const BSplineMap::Lifted f = flat.LiftedAt(flatPatch, x[1], x[2], isFlatMoved ? 1 : 0);
                return ValuesOf(b, f, x[3], isFlatMoved ? x[4] : 0.0)[e];
            }
        };

    }

    Touching Unsettled(bool isMoved) {
        if (isMoved)
            throw std::invalid_argument("a cut with a moved B-spline face or a thickened sheet's side is not settled (the faces may touch and cross as well): not built yet");
        return Touching("a contact of two B-spline faces");
    }

    TangentRounding::TangentRounding(const BSplineMap &flat, const BSplineMap::Patch &patch, size_t degree, double span, const BSplineMap &other,
                                     const BSplineMap::Patch &on, double spanU, double spanV) {
        const auto size = [](const BBox3 &b) {
            return Norm(Vector3{std::max(std::abs(b.lo.x), std::abs(b.hi.x)), std::max(std::abs(b.lo.y), std::abs(b.hi.y)), std::max(std::abs(b.lo.z), std::abs(b.hi.z))});
        };
        const auto heaviest = [](const BSplineMap &m) {
            double w = 1.0;
            for (const double x : m.weights)
                w = std::max(w, x * x);
            return w;
        };
        const double eps = 64.0 * std::numeric_limits<double>::epsilon();
        const double a = eps * size(patch.box) * heaviest(flat), b = eps * size(on.box) * heaviest(other);
        alongT = a * (double)degree / span;
        alongU = b * (double)other.uDegree / spanU;
        alongV = b * (double)other.vDegree / spanV;
    }

    CrossingLines::CrossingLines(const BSplineMap &flat, const BSplineMap::Patch &patch, bool isAlongU, const BSplineMap *other, const OffsetMap *moved,
                                 const OffsetMap *flatMoved, const NormalSweepMap *swept, const NormalSweepMap *flatSwept,
                                 const std::optional<BSplineMap::Patch> &basePatch, const RollingBallSurface *ball, const BBox3 &reach, double w0, double w1, double first,
                                 double span, size_t n, std::vector<FoundEvent> folds, std::vector<LineFork> forks)
        : flat(flat), other(other), moved(moved), flatMoved(flatMoved), swept(swept), flatSwept(flatSwept), basePatch(basePatch), ball(ball), patch(patch), isAlongU(isAlongU), degree(isAlongU ? flat.uDegree : flat.vDegree),
          acrossDegree(isAlongU ? flat.vDegree : flat.uDegree), w0(w0), w1(w1), reach(reach), folds(std::move(folds)), forks(std::move(forks)) {
        static const Timer timer("planex brep spline pair borders");
        Region timed(timer);
        const double h = span / (double)n;
        this->span = span;
        this->lo = first - h;
        this->hi = first + span + h;
        for (const double t : {w0, w1}) {
            const BSplineMap::Crossings c = CrossingsAt(t, lo, hi, false);
            if (!c.isSettled)
                throw Unsettled(moved || flatMoved || swept || flatSwept);
            for (const BSplineMap::Crossing &x : c.at)
                borders.push_back({x.t, x.lo[0], x.hi[0], t});
        }
        // where the cut leaves the other surface: each border of the other's range in an open direction, on its patches
        // near this one, against this patch's own polynomial over the lines' box; a search that does not settle gives no
        // event (the bisection finds it then). Near: the border's hull within two lines' widths (of n across the patch) of
        // the patch's hull, the lines running one past it; a border missed only leaves its event to the bisection
        static const Timer leavingSearch("planex Shearing B-spline leaving searches", false), leavingEvent("planex Shearing B-spline leaving events", false);
        const Vector3 size = patch.hull.hi - patch.hull.lo;
        const double near = 2.0 / (double)n * std::max({size.x, size.y, size.z});
        // a fillet face's borders: its contact lines on the ball's two faces and an open centre line's end sections, the
        // patch's points on each by the box search over the lines' box (the centre within the radius of the patch's hull
        // grown by two lines' widths); a search that does not settle gives no event
        if (ball) {
            BBox3 hull = patch.hull;
            const double grow = near + (flatMoved ? std::abs(flatMoved->distance) : 0.0);
            hull.lo = hull.lo - Vector3{grow, grow, grow};
            hull.hi = hull.hi + Vector3{grow, grow, grow};
            for (const BallPatchKind kind : {BallPatchKind::contactA, BallPatchKind::contactB, BallPatchKind::sections}) {
                Profiler::Get().Record(leavingSearch, Clock::now(), Clock::now());
                const BallPatchPoints found = BallPatchPointsOf(*ball, kind, flat, patch, isAlongU, {lo, w0}, {hi, w1}, hull, ballBudget, flatMoved);
                if (!found.isComplete || !found.unsettled.empty())
                    continue;
                // along the line (t): the cut's direction is S_t (S_s . n) - S_s (S_t . n), n the ball's normal; below a tenth across, the
                // turn lies so near past the border that v runs like a square root there
                const auto isAlong = [&](const BallPatchPoint &q) {
                    const BSplineMap::Lifted l = flat.LiftedAt(patch, isAlongU ? q.x[1] : q.x[0], isAlongU ? q.x[0] : q.x[1], 1);
                    const auto slope = [&](size_t i) { return Normalized(l.p[i] * l.w[0] - l.p[0] * l.w[i]); };
                    const Vector3 n = q.point - q.centre;
                    return std::abs(Dot(slope(isAlongU ? 1 : 2), n)) < 0.1 * std::abs(Dot(slope(isAlongU ? 2 : 1), n));
                };
                for (const BallPatchPoint &q : found.found)
                    if (q.x[0] > lo && q.x[0] < hi && q.x[1] >= w0 && q.x[1] <= w1) {
                        leaving.push_back({q.x[0], q.lo[0], q.hi[0], q.x[1], isAlong(q)});
                        Profiler::Get().Record(leavingEvent, Clock::now(), Clock::now());
                    }
            }
            // a fold on the border it leaves by is that one point, found by both searches: at one u, so that no line is asked between them
            const auto pointAt = [&](const FoundEvent &e) {
                const BSplineMap::Lifted l = flat.LiftedAt(patch, isAlongU ? e.v : e.u, isAlongU ? e.u : e.v, 0);
                return l.p[0] / l.w[0];
            };
            for (FoundEvent &e : leaving)
                for (const FoundEvent &f : this->folds)
                    if (Norm(pointAt(e) - pointAt(f)) <= fitTolerance) {
                        e.u = f.u;
                        e.isAlong = true;
                    }
            return;
        }
        const double uFirst = other->uKnots[other->uDegree], uLast = other->uKnots[other->UCount()], vFirst = other->vKnots[other->vDegree],
                     vLast = other->vKnots[other->VCount()];
        const Vertex boxLo = isAlongU ? Vertex{w0, lo} : Vertex{lo, w0}, boxHi = isAlongU ? Vertex{w1, hi} : Vertex{hi, w1};
        const auto leave = [&](const BSplineMap::Crossings &c) {
            for (const BSplineMap::Crossing &x : c.at) {
                const double u = isAlongU ? x.V : x.U, t = isAlongU ? x.U : x.V;
                if (u > lo && u < hi && t >= w0 && t <= w1) {
                    leaving.push_back({u, isAlongU ? x.lo[2] : x.lo[1], isAlongU ? x.hi[2] : x.hi[1], t});
                    Profiler::Get().Record(leavingEvent, Clock::now(), Clock::now());
                }
            }
        };
        // a side face's borders: its w0 and w1 lines (the base's line moved by side w), and its line's ends where the line
        // is open (straight in w); the patch's crossings of each by the box search
        if (swept) {
            const double grow = std::max(std::abs(swept->w0), std::abs(swept->w1)) + (flatMoved ? std::abs(flatMoved->distance) : 0.0);
            // the patch a side face's as well: those lines against it by its own searches, U and V its x and w
            const auto leaveFlat = [&](const BSplineMap::Crossings &c) {
                if (c.isSettled)
                    leave(c);
            };
            for (const BSplineMap::Patch &q : swept->LinePatches()) {
                BBox3 hull = q.hull;
                hull.lo = hull.lo - Vector3{grow, grow, grow};
                hull.hi = hull.hi + Vector3{grow, grow, grow};
                if (!hull.Overlaps(patch.hull, near))
                    continue;
                const double a = swept->isAlongV ? q.V0 : q.U0, b = swept->isAlongV ? q.V1 : q.U1;
                for (const double w : {swept->w0, swept->w1}) {
                    Profiler::Get().Record(leavingSearch, Clock::now(), Clock::now());
                    if (flatSwept) {
                        leaveFlat(flatSwept->CrossingsOfMoved(swept->side * w, {*other, q, swept->isAlongV, swept->at}, a, b, hull));
                        continue;
                    }
                    const MovedBorderSystem system{flat, *other, patch, q, swept->isAlongV, swept->at, swept->side * w, flatMoved ? flatMoved->distance : 0.0,
                                                   flatMoved != nullptr};
                    std::vector<double> from{a, boxLo.x, boxLo.y, 0.0}, to{b, boxHi.x, boxHi.y, NormalBoundOf(*other, q)};
                    if (flatMoved) {
                        from.push_back(0.0);
                        to.push_back(flatMoved->NormalBound(patch));
                    }
                    const auto f = BoxSearch<MovedBorderSystem>(system, from, to).Solutions(4096);
                    if (!f.isComplete || !f.unsettled.empty())
                        continue;
                    BSplineMap::Crossings c;
                    for (size_t i = 0; i < f.solutions.size(); ++i)
                        c.at.push_back({f.solutions[i][0], f.solutions[i][1], f.solutions[i][2], {f.bounds[i][0][0], f.bounds[i][0][1], f.bounds[i][0][2]},
                                        {f.bounds[i][1][0], f.bounds[i][1][1], f.bounds[i][1][2]}});
                    leave(c);
                }
                const bool isClosed = swept->isAlongV ? other->isVClosed : other->isUClosed;
                const double first = swept->isAlongV ? other->vKnots[other->vDegree] : other->uKnots[other->uDegree];
                const double last = swept->isAlongV ? other->vKnots[other->VCount()] : other->uKnots[other->UCount()];
                for (const double end : {a, b}) {
                    if (isClosed || (end != first && end != last))
                        continue;
                    const BSplineMap::Derivatives d = other->DerivativesAt(swept->isAlongV ? swept->at : end, swept->isAlongV ? end : swept->at, 1);
                    const Vector3 foot = d[0][0], normal = Normalized(Cross(d[1][0], d[0][1])) * swept->side;
                    const auto line = [&](double w) { return foot + normal * w; };
                    // a moved flat: the straight end against the moved surface, its crossings off this patch's box dropped
                    if (flatSwept)
                        leaveFlat(flatSwept->CrossingsOf(line, 1, swept->w0, swept->w1, hull));
                    else if (flatMoved) {
                        BSplineMap::Crossings c = flatMoved->CrossingsOf(line, 1, swept->w0, swept->w1, reach);
                        std::erase_if(c.at, [&](const BSplineMap::Crossing &x) { return x.U < boxLo.x || x.U > boxHi.x || x.V < boxLo.y || x.V > boxHi.y; });
                        leave(c);
                    } else
                        leave(flat.CrossingsOn(patch, line, 1, swept->w0, swept->w1, boxLo, boxHi));
                }
            }
            return;
        }
        for (const BSplineMap::Patch &q : other->Patches())
            for (size_t side = 0; side < 4; ++side) {
                const double fixed = side == 0 ? q.V0 : side == 1 ? q.V1 : side == 2 ? q.U0 : q.U1;
                const bool isEnd = side < 2 ? !other->isVClosed && fixed == (side == 0 ? vFirst : vLast) : !other->isUClosed && fixed == (side == 2 ? uFirst : uLast);
                if (!isEnd)
                    continue;
                // a moved surface's border: its base's moved along the normal, within the distance of the base's hull
                if (moved) {
                    BBox3 hull = q.borders[side];
                    const double d = std::abs(moved->distance) + (flatMoved ? std::abs(flatMoved->distance) : 0.0);
                    hull.lo = hull.lo - Vector3{d, d, d};
                    hull.hi = hull.hi + Vector3{d, d, d};
                    if (!hull.Overlaps(patch.hull, near))
                        continue;
                    Profiler::Get().Record(leavingSearch, Clock::now(), Clock::now());
                    const MovedBorderSystem system{flat, *other, patch, q, side >= 2, fixed, moved->distance, flatMoved ? flatMoved->distance : 0.0, flatMoved != nullptr};
                    const double a = side < 2 ? q.U0 : q.V0, b = side < 2 ? q.U1 : q.V1;
                    std::vector<double> from{a, boxLo.x, boxLo.y, 0.0}, to{b, boxHi.x, boxHi.y, moved->NormalBound(q)};
                    if (flatMoved) {
                        from.push_back(0.0);
                        to.push_back(flatMoved->NormalBound(patch));
                    }
                    const auto f = BoxSearch<MovedBorderSystem>(system, from, to).Solutions(4096);
                    if (!f.isComplete || !f.unsettled.empty())
                        continue;
                    for (size_t i = 0; i < f.solutions.size(); ++i) {
                        const std::vector<double> &x = f.solutions[i];
                        const double u = isAlongU ? x[2] : x[1], t = isAlongU ? x[1] : x[2];
                        if (u > lo && u < hi && t >= w0 && t <= w1) {
                            leaving.push_back({u, f.bounds[i][0][isAlongU ? 2 : 1], f.bounds[i][1][isAlongU ? 2 : 1], t});
                            Profiler::Get().Record(leavingEvent, Clock::now(), Clock::now());
                        }
                    }
                    continue;
                }
                if (!q.borders[side].Overlaps(patch.hull, near))
                    continue;
                Profiler::Get().Record(leavingSearch, Clock::now(), Clock::now());
                const BSplineMap::PatchLine border{*other, q, side >= 2, fixed};
                const BSplineMap::Crossings c =
                    flat.CrossingsOn(patch, border, side < 2 ? other->uDegree : other->vDegree, side < 2 ? q.U0 : q.V0, side < 2 ? q.U1 : q.V1, boxLo, boxHi);
                if (!c.isSettled)
                    continue;
                const TangentRounding rounding(flat, patch, degree, w1 - w0, *other, q, q.U1 - q.U0, q.V1 - q.V0);
                for (const BSplineMap::Crossing &x : c.at) {
                    const double u = isAlongU ? x.V : x.U, t = isAlongU ? x.U : x.V;
                    if (u > lo && u < hi && t >= w0 && t <= w1) {
                        FoundEvent e{u, isAlongU ? x.lo[2] : x.lo[1], isAlongU ? x.hi[2] : x.hi[1], t};
                        // a point of the cut that solves the fold's equation too, where a fold was proven alone, is that fold: one event, no line asked between
                        const BSplineMap::Lifted l = flat.LiftedAt(patch, x.U, x.V, 1), o = other->LiftedAt(q, side < 2 ? x.t : fixed, side < 2 ? fixed : x.t, 1);
                        const auto slope = [](const BSplineMap::Lifted &at, size_t k) { return at.p[k] * at.w[0] - at.p[0] * at.w[k]; };
                        if (rounding.IsZero(slope(l, isAlongU ? 1 : 2), slope(o, 1), slope(o, 2))) {
                            const FoundEvent *fold = nullptr;
                            for (const FoundEvent &f : this->folds)
                                if (f.lo <= u && u <= f.hi && (!fold || std::abs(f.v - t) < std::abs(fold->v - t)))
                                    fold = &f;
                            if (fold) {
                                e.u = fold->u;
                                e.isAlong = true;
                            }
                        }
                        leaving.push_back(e);
                        Profiler::Get().Record(leavingEvent, Clock::now(), Clock::now());
                    }
                }
            }
    }


    // from its values at the Chebyshev points of the line's degree (`LiftedHull`)
    BBox3 CrossingLines::HullOf(double fixed, double a, double b, bool isAlongT) const {
        const size_t d = std::max<size_t>(1, isAlongT ? degree : acrossDegree);
        std::array<std::vector<double>, 4> values;
        for (size_t j = 0; j <= d; ++j) {
            const double x = Node(a, b, j, d), s = isAlongT ? fixed : x, t = isAlongT ? x : fixed;
            const BSplineMap::Lifted l = flat.LiftedAt(patch, isAlongU ? t : s, isAlongU ? s : t, 0);
            values[0].push_back(l.p[0].x);
            values[1].push_back(l.p[0].y);
            values[2].push_back(l.p[0].z);
            values[3].push_back(l.w[0]);
        }
        return LiftedHull(values, reach);
    }

    BSplineMap::Crossings CrossingLines::CrossingsAt(double fixed, double a, double b, bool isAlongT) const {
        if (!flatSwept)
            return OtherCrossings(LineAt(fixed, isAlongT), isAlongT ? degree : acrossDegree, a, b, HullOf(fixed, a, b, isAlongT));
        // along x at w = fixed: the base's line moved, within its hull grown by the move
        if (isAlongT == isAlongU) {
            const BSplineMap::PatchLine line{flat, *basePatch, flatSwept->isAlongV, flatSwept->at};
            const size_t d = std::max<size_t>(1, flatSwept->isAlongV ? flat.vDegree : flat.uDegree);
            std::array<std::vector<double>, 4> values;
            for (size_t j = 0; j <= d; ++j) {
                const auto [p, w] = line.Lifted(Node(a, b, j, d));
                values[0].push_back(p.x);
                values[1].push_back(p.y);
                values[2].push_back(p.z);
                values[3].push_back(w);
            }
            BBox3 hull = LiftedHull(values, reach);
            const double grow = std::abs(fixed);
            hull.lo = hull.lo - Vector3{grow, grow, grow};
            hull.hi = hull.hi + Vector3{grow, grow, grow};
            return swept->CrossingsOfMoved(flatSwept->side * fixed, line, a, b, hull);
        }
        const BSplineMap::Lifted l = flat.LiftedAt(*basePatch, flatSwept->isAlongV ? flatSwept->at : fixed, flatSwept->isAlongV ? fixed : flatSwept->at, 1);
        const Vector3 foot = l.p[0] / l.w[0];
        const Vector3 along = Normalized(l.Normal()) * flatSwept->side;
        const auto line = [&](double w) { return foot + along * w; };
        BBox3 hull;
        hull.Grow(line(a));
        hull.Grow(line(b));
        return swept->CrossingsOf(line, 1, a, b, hull);
    }

    BSplineMap::Crossings CrossingLines::Along(double s) const {
        static const Timer timer("planex brep spline pair line"), again("planex Shearing B-spline lines asked again", false);
        if (const auto known = asked.find(s); known != asked.end()) {
            Profiler::Get().Record(again, Clock::now(), Clock::now());
            return known->second;
        }
        Region timed(timer);
        // a line through a fork: its two roots there are one, known, left out of the search and given twice
        std::vector<BSplineMap::KnownRoot> known;
        if (other && !moved && !flatMoved && !swept && !flatSwept && !ball)
            for (const LineFork &f : forks)
                if (std::abs(f.u - s) <= 1e3 * std::numeric_limits<double>::epsilon() * std::max({std::abs(f.u), std::abs(s), hi - lo})) {
                    const BSplineMap::Lifted l = flat.LiftedAt(patch, isAlongU ? f.v : f.u, isAlongU ? f.u : f.v, 0);
                    known.push_back({f.v, l.p[0] / l.w[0], true});
                }
        if (!known.empty()) {
            BSplineMap::Crossings found = other->CrossingsOf(LineAt(s, true), degree, w0, w1, HullOf(s, w0, w1, true), known);
            for (const BSplineMap::KnownRoot &k : known) {
                const Vertex uv = other->ToUV(k.point);
                const BSplineMap::Crossing c{k.t, uv.x / other->uScale, uv.y / other->vScale, {k.t, uv.x / other->uScale, uv.y / other->vScale}, {k.t, uv.x / other->uScale, uv.y / other->vScale}};
                found.at.push_back(c);
                found.at.push_back(c);
            }
            std::sort(found.at.begin(), found.at.end(), [](const BSplineMap::Crossing &a, const BSplineMap::Crossing &b) { return a.t < b.t; });
            return asked.emplace(s, std::move(found)).first->second;
        }
        return asked.emplace(s, CrossingsAt(s, w0, w1, true)).first->second;
    }

    // a line asked while the events are bisected may lie within rounding of a fold, where its two crossings are one and the
    // search cannot settle them: it counts those it settled
    std::vector<double> CrossingLines::Roots(double s) const {
        std::vector<double> out;
        for (const BSplineMap::Crossing &c : Along(s).at)
            out.push_back(c.t);
        return out;
    }

    std::optional<CrossingLines::Line> CrossingLines::CleanLine(double s) const {
        const BSplineMap::Crossings c = Along(s);
        if (!c.isSettled)
            throw Unsettled(moved || flatMoved || swept || flatSwept);
        Line line{s, {}, {}};
        for (const BSplineMap::Crossing &x : c.at)
            line.roots.push_back(x.t);
        return line;
    }

    std::vector<double> CrossingLines::EventUs() const {
        std::vector<double> out;
        for (const std::vector<FoundEvent> *events : {&folds, &borders, &leaving})
            for (const FoundEvent &e : *events)
                out.push_back(e.u);
        for (const LineFork &f : forks)
            if (f.u > lo && f.u < hi)
                out.push_back(f.u);
        std::sort(out.begin(), out.end());
        return out;
    }

    std::optional<FoundEvent> CrossingLines::Found(double ua, double ub) const {
        static const Timer none("planex Shearing B-spline found none", false), several("planex Shearing B-spline found several", false),
            atOne("planex Shearing B-spline found several at one u", false), folded("planex Shearing B-spline found several folds", false),
            asked("planex Shearing B-spline found asked", false);
        Profiler::Get().Record(asked, Clock::now(), Clock::now());
        std::optional<FoundEvent> out;
        size_t count = 0, foldCount = 0;
        bool isAtOne = true;
        for (const std::vector<FoundEvent> *events : {&folds, &borders, &leaving})
            for (const FoundEvent &e : *events)
                if (e.u > ua && e.u < ub) {
                    if (++count == 1)
                        out = e;
                    else
                        isAtOne = isAtOne && e.u == out->u;
                    foldCount += events == &folds ? 1 : 0;
                }
        const Clock::time_point now = Clock::now();
        if (count == 0)
            Profiler::Get().Record(none, now, now);
        if (count > 1) {
            Profiler::Get().Record(several, now, now);
            if (isAtOne)
                Profiler::Get().Record(atOne, now, now);
            if (foldCount == count)
                Profiler::Get().Record(folded, now, now);
        }
        return count > 0 && isAtOne ? out : std::nullopt;
    }

    std::vector<FoundEvent> CrossingLines::Leaving(double ua, double ub) const {
        std::vector<FoundEvent> out;
        for (const std::vector<FoundEvent> *events : {&borders, &leaving})
            for (const FoundEvent &e : *events)
                if (e.u > ua && e.u < ub)
                    out.push_back(e);
        return out;
    }

    bool CrossingLines::IsBetweenForks(double ua, double ub) const {
        const auto isFork = [&](double u) { return std::any_of(forks.begin(), forks.end(), [&](const LineFork &f) { return f.u == u; }); };
        return ub - ua <= 1e3 * std::numeric_limits<double>::epsilon() * std::max({std::abs(ua), std::abs(ub), hi - lo}) && isFork(ua) && isFork(ub);
    }

    bool CrossingLines::ForkEvents(const std::vector<Line> &lines, std::vector<EventLines<CrossingLines>::Event> &events) const {
        const size_t found = events.size();
        for (size_t q = 0; q < forks.size(); ++q) {
            const LineFork &f = forks[q];
            if (!(f.u > lo && f.u < hi))
                continue;
            size_t j = 0;
            while (j + 1 < lines.size() && lines[j + 1].u < f.u)
                ++j;
            if (!f.branches || j + 1 >= lines.size() || lines[j].roots.size() != lines[j + 1].roots.size())
                return false;
            std::array<std::optional<size_t>, 2> labels;
            for (const size_t side : {0, 1}) {
                const double gap = side == 0 ? f.u - lines[j].u : lines[j + 1].u - f.u;
                for (int power = -10; power <= 0 && !labels[side]; power += 2) {
                    const double d = (side == 0 ? -1.0 : 1.0) * std::ldexp(gap, power);
                    const std::vector<double> roots = power == 0 ? (side == 0 ? lines[j] : lines[j + 1]).roots : Roots(f.u + d);
                    if (roots.size() != lines[j].roots.size() || roots.size() < 2)
                        continue;
                    const double a = f.v + d * (*f.branches)[0][0], b = f.v + d * (*f.branches)[1][0], low = std::min(a, b), high = std::max(a, b);
                    double nearest = std::numeric_limits<double>::infinity();
                    for (size_t i = 0; i + 1 < roots.size(); ++i)
                        if (const double off = std::max(std::abs(roots[i] - low), std::abs(roots[i + 1] - high)); off < nearest) {
                            nearest = off;
                            labels[side] = i;
                        }
                }
            }
            if (!labels[0] || labels[0] != labels[1])
                return false;
            const size_t label = *labels[0], count = lines[j].roots.size();
            size_t e = found;
            while (e < events.size() && events[e].u != f.u)
                ++e;
            if (e == events.size())
                events.push_back({f.u, count, count});
            for (const size_t other : events[e].labels)
                if (label + 1 >= other && other + 1 >= label)
                    return false;
            events[e].forks.push_back(q);
            events[e].labels.push_back(label);
            events[e].vs.push_back(f.v);
        }
        return true;
    }

    double CrossingLines::CriticalNear(double u, double t) const {
        for (const FoundEvent &f : folds)
            if (f.u == u)
                return f.v;
        return t;
    }

    std::optional<double> CrossingLines::AcrossRoot(double t, double s0, double s1) const {
        static const Timer timer("planex brep spline pair across");
        Region timed(timer);
        const double a = std::min(s0, s1), b = std::max(s0, s1);
        const BSplineMap::Crossings c = CrossingsAt(t, a, b, false);
        if (!c.isSettled || c.at.size() != 1)
            return std::nullopt;
        return c.at.front().t;
    }

}
