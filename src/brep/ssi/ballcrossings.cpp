// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/ballcrossings.hpp"

#include <algorithm>
#include <stdexcept>
#include <tuple>

namespace planex2d::ssi {

    namespace {

        // x - c = alpha toA + beta toB in the plane across the centre line, both shares at least 0 (the opening below a half
        // turn)
        bool IsInWedge(const RollingBall &ball, const Vector3 &x, const Vector3 &c, const std::optional<Vertex> &uvA = std::nullopt,
                       const std::optional<Vertex> &uvB = std::nullopt) {
            const Vector3 toA = ball.OnA(c, uvA) - c, toB = ball.OnB(c, uvB) - c, off = x - c;
            const double aa = Dot(toA, toA), ab = Dot(toA, toB), bb = Dot(toB, toB), det = aa * bb - ab * ab;
            const double oa = Dot(off, toA), ob = Dot(off, toB);
            return oa * bb - ob * ab >= 0.0 && ob * aa - oa * ab >= 0.0 && det > 0.0;
        }

        // `BallPatchPointsOf`'s systems but the sections: x = (s, t, c, the sides' own unknowns), the patch's point P / w;
        // each side's equations (`BallSide`), (P - w c) . T (T = n_a x n_b), then by kind: a fold (P - w c) . P_t' and
        // |P - w c|^2 - r^2 w^2 (the normals: `BallNormalsSystem`); a
        // contact line (P - w c) . (T x n) (n its side's normal direction) and |P - w c|^2 - r^2 w^2 (P_k' = P_k w - P w_k,
        // the slope times w^2)
        struct BallPatchSystem {
            const RollingBall &ball;
            const BallSide &a, &b;
            const BSplineMap &flat;
            const BSplineMap::Patch &patch;
            bool isAlongU;
            BallPatchKind kind;
            // the flat face moved by its distance (an offset face's base): its point (P mu + d w N, w mu), N the base's
            // homogeneous normal, mu its length one unknown more (the last) with mu^2 - N.N; a fold's slope the moved line's
            // tangent, P_t' mu^3 + d w^2 (N_t mu^2 - N (N.N_t)) (as `TwoMovedFoldSystem`'s)
            const OffsetMap *moved = nullptr;

            size_t OwnA() const { return 5; }
            size_t OwnB() const { return 5 + a.Unknowns(); }
            size_t Mu() const { return 5 + a.Unknowns() + b.Unknowns(); }
            size_t Unknowns() const { return Mu() + (moved ? 1 : 0); }
            size_t Shared() const { return a.Equations() + b.Equations(); }
            bool IsRational() const { return !flat.weights.empty(); }
            // the patch's degree along s (0) or t (1)
            size_t Q(size_t j) const { return (j == 0) != isAlongU ? flat.uDegree : flat.vDegree; }
            size_t SlopeDegree(size_t k, size_t j) const {
                if (IsRational())
                    return j == k ? 2 * Q(j) - 1 : 2 * Q(j);
                return j == k ? Q(j) - 1 : Q(j);
            }
            size_t N(size_t j) const { return IsRational() ? 4 * Q(j) - 1 : 2 * Q(j) - 1; }
            size_t W(size_t j) const { return IsRational() ? Q(j) : 0; }
            // the point's degree along s or t: P's, moved P mu + d w N's
            size_t D(size_t j) const { return moved ? std::max(Q(j), W(j) + N(j)) : Q(j); }
            bool IsSloped() const { return kind == BallPatchKind::fold; }
            // the degree of T's (or, times = 2 and of: the side, T x n's) terms in unknown j
            size_t NormalsDegree(size_t j, const BallSide *twice) const {
                const bool isC = j >= 2 && j < 5, isA = j >= OwnA() && j < OwnB(), isB = j >= OwnB() && j < Mu();
                if (isC)
                    return a.NormalDegree(true, 0) + b.NormalDegree(true, 0) + (twice ? twice->NormalDegree(true, 0) : 0);
                if (isA)
                    return a.NormalDegree(false, j - OwnA()) * (twice == &a ? 2 : 1);
                if (isB)
                    return b.NormalDegree(false, j - OwnB()) * (twice == &b ? 2 : 1);
                return 0;
            }
            size_t Degree(size_t e, size_t j) const {
                const bool isPoint = j < 2, isC = j >= 2 && j < 5, isA = j >= OwnA() && j < OwnB(), isB = j >= OwnB() && j < Mu(), isMu = moved && j == Mu();
                const size_t na = a.Equations(), nb = b.Equations();
                if (e < na + nb) {
                    const BallSide &side = e < na ? a : b;
                    if (isPoint || isMu || (e < na ? isB : isA))
                        return 0;
                    return side.Degree(e < na ? e : e - na, isC, isC ? 0 : j - (e < na ? OwnA() : OwnB()));
                }
                const size_t k = e - na - nb;
                if (k == 3)
                    return isPoint ? 2 * N(j) : isMu ? 2 : 0;
                if (k == 2)
                    return isPoint ? 2 * D(j) : isC || isMu ? 2 : 0;
                if (k == 0)
                    return isPoint ? D(j) : isMu ? 1 : (isC ? 1 : 0) + NormalsDegree(j, nullptr);
                if (IsSloped()) {
                    const size_t tangent = moved ? std::max(SlopeDegree(1, j), 2 * W(j) + 3 * N(j)) : SlopeDegree(1, j);
                    return isPoint ? D(j) + tangent : isC ? 1 : isMu ? 4 : 0;
                }
                return isPoint ? D(j) : isMu ? 1 : (isC ? 1 : 0) + NormalsDegree(j, kind == BallPatchKind::contactA ? &a : &b);
            }
            Vertex UVOf(double s, double t) const { return isAlongU ? Vertex{t, s} : Vertex{s, t}; }
            // the base's homogeneous normal N and its derivative along t (from the second partials on the patch's own
            // polynomial: N = w^4 S_U x S_V)
            std::pair<Vector3, Vector3> NormalAndAlongT(const BSplineMap::Lifted &l, const Vertex &uv) const {
                return {l.Normal(), IsSloped() ? flat.NormalOn(patch, uv.x, uv.y, 1)[isAlongU ? 1 : 2] : Vector3{}};
            }
            void ValuesOf(const BSplineMap::Lifted &l, const BallNode &n, const Vector3 &c, double mu, const std::pair<Vector3, Vector3> &normal, double *out) const {
                const double w = l.w[0], r = ball.Radius();
                const Vector3 point = moved ? l.p[0] * mu + normal.first * (moved->distance * w) : l.p[0];
                const double weight = moved ? w * mu : w;
                const Vector3 off = point - c * weight, along = Cross(n.a.normal, n.b.normal);
                const auto slope = [&](size_t k) {
                    const size_t i = (k == 0) != isAlongU ? 1 : 2;
                    return l.p[i] * w - l.p[0] * l.w[i];
                };
                size_t k = 0;
                for (size_t e = 0; e < a.Equations(); ++e)
                    out[k++] = n.a.values[e];
                for (size_t e = 0; e < b.Equations(); ++e)
                    out[k++] = n.b.values[e];
                const double size = Dot(off, off) - r * r * weight * weight;
                out[k++] = Dot(off, along);
                switch (kind) {
                case BallPatchKind::fold: {
                    const Vector3 tangent = moved ? slope(1) * (mu * mu * mu) + (normal.second * (mu * mu) - normal.first * Dot(normal.first, normal.second)) *
                                                                                     (moved->distance * w * w)
                                                  : slope(1);
                    out[k++] = Dot(off, tangent);
                    out[k++] = size;
                    break;
                }
                default:
                    out[k++] = Dot(off, Cross(along, kind == BallPatchKind::contactA ? n.a.normal : n.b.normal));
                    out[k++] = size;
                }
                if (moved)
                    out[k] = mu * mu - Dot(normal.first, normal.first);
            }
            size_t Count() const { return Shared() + 3 + (moved ? 1 : 0); }
            size_t Order() const { return IsSloped() || moved ? 1 : 0; }
            double Value(size_t e, const std::vector<double> &x) const {
                const Vertex uv = UVOf(x[0], x[1]);
                const Vector3 c{x[2], x[3], x[4]};
                std::vector<double> out(Count());
                const BSplineMap::Lifted l = flat.LiftedAt(patch, uv.x, uv.y, Order());
                ValuesOf(l, {a.Of(c, x.data() + OwnA()), b.Of(c, x.data() + OwnB())}, c, moved ? x[Mu()] : 1.0,
                         moved ? NormalAndAlongT(l, uv) : std::pair<Vector3, Vector3>{}, out.data());
                return out[e];
            }
            // every equation on the grid of nodes (unknown 0 fastest): the patch once per (s, t) in lanes, a face of the five
            // kinds once per centre, a moved B-spline face once per node pair of its (U, V) in lanes
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                std::vector<Vertex> at;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        at.push_back(UVOf(s, t));
                const std::vector<BSplineMap::Lifted> lifted = flat.LiftedAt(patch, at, Order());
                std::vector<std::pair<Vector3, Vector3>> normals(moved ? lifted.size() : 0);
                for (size_t q = 0; q < normals.size(); ++q)
                    normals[q] = NormalAndAlongT(lifted[q], at[q]);
                const auto sideLifted = [&](const BallSide &side, size_t own) {
                    std::vector<BSplineMap::Lifted> out;
                    if (!side.moved)
                        return out;
                    std::vector<Vertex> uv;
                    for (const double V : nodes[own + 1])
                        for (const double U : nodes[own])
                            uv.push_back({U, V});
                    return side.moved->base.LiftedAt(side.patch, uv, 1);
                };
                const std::vector<BSplineMap::Lifted> la = sideLifted(a, OwnA()), lb = sideLifted(b, OwnB());
                const size_t count = Count(), n = nodes.size(), nc = nodes[2].size() * nodes[3].size() * nodes[4].size();
                std::vector<std::optional<Implicit>> fa(a.moved ? 0 : nc), fb(b.moved ? 0 : nc);
                size_t total = 1;
                for (const std::vector<double> &x : nodes)
                    total *= x.size();
                std::vector<std::vector<double>> out(count, std::vector<double>(total));
                std::vector<size_t> index(n, 0);
                std::vector<double> values(count);
                for (size_t q = 0; q < total; ++q) {
                    const size_t ic = index[2] + nodes[2].size() * (index[3] + nodes[3].size() * index[4]);
                    const Vector3 c{nodes[2][index[2]], nodes[3][index[3]], nodes[4][index[4]]};
                    const auto side = [&](const BallSide &s, size_t own, const std::vector<BSplineMap::Lifted> &l, std::vector<std::optional<Implicit>> &f) {
                        if (s.moved)
                            return s.Of(c, l[index[own] + nodes[own].size() * index[own + 1]], nodes[own + 2][index[own + 2]]);
                        if (!f[ic])
                            f[ic] = ImplicitOf(*s.map, c);
                        return s.Of(*f[ic]);
                    };
                    const size_t ip = index[0] + nodes[0].size() * index[1];
                    ValuesOf(lifted[ip], BallNode{side(a, OwnA(), la, fa), side(b, OwnB(), lb, fb)}, c, moved ? nodes[Mu()][index[Mu()]] : 1.0,
                             moved ? normals[ip] : std::pair<Vector3, Vector3>{}, values.data());
                    for (size_t e = 0; e < count; ++e)
                        out[e][q] = values[e];
                    for (size_t j = 0; j < n && ++index[j] == nodes[j].size(); ++j)
                        index[j] = 0;
                }
                return out;
            }
        };

        // the parallel-normal points as the flat patch's points whose offset by sign r along its own normal lies on the
        // centre line: x = (s, t, mu, the sides' own unknowns), C = P mu + sign r w N and S = w mu (the centre C / S, N =
        // (w P_s - w_s P) x (w P_t - w_t P), mu its length); a face of the five kinds F(C / S) S^k, a moved B-spline face
        // C (w_b mu_b) - (P_b mu_b + d w_b N_b) S and mu_b^2 - N_b . N_b; mu^2 - N . N. With the centre no unknown of its own
        // a flat face across the centre line's plane is no curve of points (the found points then kept where x - c lies
        // across the line and in the wedge)
        struct BallNormalsSystem {
            const RollingBall &ball;
            const BallSide &a, &b;
            const BSplineMap &flat;
            const BSplineMap::Patch &patch;
            bool isAlongU;
            double sign;
            // the flat face moved by shift (an offset face's base): the moved point's centre lies sign r + shift along the
            // base's normal
            double shift = 0.0;

            size_t OwnA() const { return 3; }
            size_t OwnB() const { return 3 + a.Unknowns(); }
            size_t Unknowns() const { return 3 + a.Unknowns() + b.Unknowns(); }
            bool IsRational() const { return !flat.weights.empty(); }
            size_t Q(size_t j) const { return (j == 0) != isAlongU ? flat.uDegree : flat.vDegree; }
            size_t NormalDegree(size_t j) const { return IsRational() ? 4 * Q(j) - 1 : 2 * Q(j) - 1; }
            size_t CDegree(size_t j) const { return IsRational() ? Q(j) + NormalDegree(j) : std::max(Q(j), NormalDegree(j)); }
            size_t SideDegree(const BallSide &side, size_t e, size_t j, size_t own) const {
                const bool isPoint = j < 2;
                if (!side.moved) {
                    const size_t k = DegreeOf(*side.map);
                    return isPoint ? k * CDegree(j) : j == 2 ? k : 0;
                }
                if (isPoint)
                    return e < 3 ? CDegree(j) : 0;
                if (j == 2)
                    return e < 3 ? 1 : 0;
                if (j < own || j >= own + 3)
                    return 0;
                return side.Degree(e, false, j - own);
            }
            size_t Degree(size_t e, size_t j) const {
                const size_t na = a.Equations(), nb = b.Equations();
                if (e < na)
                    return SideDegree(a, e, j, OwnA());
                if (e < na + nb)
                    return SideDegree(b, e - na, j, OwnB());
                return j < 2 ? 2 * NormalDegree(j) : j == 2 ? 2 : 0;
            }
            Vertex UVOf(double s, double t) const { return isAlongU ? Vertex{t, s} : Vertex{s, t}; }
            // the side's values at the centre C / S, each times S to clear the quotient
            std::array<double, 4> SideValues(const BallSide &side, const Vector3 &C, double S, const double *own) const {
                if (!side.moved) {
                    double f = ImplicitOf(*side.map, C * (1.0 / S)).value;
                    for (size_t i = 0; i < DegreeOf(*side.map); ++i)
                        f *= S;
                    return {f, 0.0, 0.0, 0.0};
                }
                const BSplineMap::Lifted l = side.moved->base.LiftedAt(side.patch, own[0], own[1], 1);
                const Vector3 nb = l.Normal(), gap = C * (l.w[0] * own[2]) - (l.p[0] * own[2] + nb * (side.moved->distance * l.w[0])) * S;
                return {gap.x, gap.y, gap.z, own[2] * own[2] - Dot(nb, nb)};
            }
            void ValuesOf(const BSplineMap::Lifted &l, double mu, const double *ownA, const double *ownB, double *out) const {
                const Vector3 n = l.Normal(), C = l.p[0] * mu + n * ((sign * ball.Radius() + shift) * l.w[0]);
                const double S = l.w[0] * mu;
                size_t k = 0;
                const std::array<double, 4> va = SideValues(a, C, S, ownA), vb = SideValues(b, C, S, ownB);
                for (size_t e = 0; e < a.Equations(); ++e)
                    out[k++] = va[e];
                for (size_t e = 0; e < b.Equations(); ++e)
                    out[k++] = vb[e];
                out[k] = mu * mu - Dot(n, n);
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const Vertex uv = UVOf(x[0], x[1]);
                std::vector<double> out(a.Equations() + b.Equations() + 1);
                ValuesOf(flat.LiftedAt(patch, uv.x, uv.y, 1), x[2], x.data() + OwnA(), x.data() + OwnB(), out.data());
                return out[e];
            }
            // the centre and point of a solution
            std::pair<Vector3, Vector3> PointAndCentre(const std::vector<double> &x) const {
                const Vertex uv = UVOf(x[0], x[1]);
                const BSplineMap::Lifted l = flat.LiftedAt(patch, uv.x, uv.y, 1);
                const Vector3 n = l.Normal();
                return {(l.p[0] * x[2] + n * (shift * l.w[0])) / (l.w[0] * x[2]), (l.p[0] * x[2] + n * ((sign * ball.Radius() + shift) * l.w[0])) / (l.w[0] * x[2])};
            }
        };

        // the patch's points on the circle about a fixed centre c across T, in (s, t): |P - w c|^2 - r^2 w^2, (P - w c) . T
        struct BallSectionSystem {
            const BSplineMap &flat;
            const BSplineMap::Patch &patch;
            bool isAlongU;
            Vector3 c, along;
            double radius;
            // the flat face moved by its distance: its point (P mu + d w N, w mu), mu the third unknown with mu^2 - N.N
            const OffsetMap *moved = nullptr;

            size_t Unknowns() const { return moved ? 3 : 2; }
            size_t Q(size_t j) const { return (j == 0) != isAlongU ? flat.uDegree : flat.vDegree; }
            size_t N(size_t j) const { return flat.weights.empty() ? 2 * Q(j) - 1 : 4 * Q(j) - 1; }
            size_t Degree(size_t e, size_t j) const {
                if (!moved)
                    return e == 0 ? 2 * Q(j) : Q(j);
                if (j == 2)
                    return e == 1 ? 1 : 2;
                const size_t point = std::max(Q(j), (flat.weights.empty() ? 0 : Q(j)) + N(j));
                return e == 0 ? 2 * point : e == 1 ? point : 2 * N(j);
            }
            std::array<double, 3> ValuesOf(const BSplineMap::Lifted &l, double mu) const {
                if (!moved) {
                    const Vector3 off = l.p[0] - c * l.w[0];
                    return {Dot(off, off) - radius * radius * l.w[0] * l.w[0], Dot(off, along), 0.0};
                }
                const Vector3 n = l.Normal();
                const double weight = l.w[0] * mu;
                const Vector3 off = l.p[0] * mu + n * (moved->distance * l.w[0]) - c * weight;
                return {Dot(off, off) - radius * radius * weight * weight, Dot(off, along), mu * mu - Dot(n, n)};
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const BSplineMap::Lifted l = isAlongU ? flat.LiftedAt(patch, x[1], x[0], moved ? 1 : 0) : flat.LiftedAt(patch, x[0], x[1], moved ? 1 : 0);
                return ValuesOf(l, moved ? x[2] : 1.0)[e];
            }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                std::vector<Vertex> at;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        at.push_back(isAlongU ? Vertex{t, s} : Vertex{s, t});
                const std::vector<BSplineMap::Lifted> lifted = flat.LiftedAt(patch, at, moved ? 1 : 0);
                const std::vector<double> mus = moved ? nodes[2] : std::vector<double>{1.0};
                const size_t count = Unknowns();
                std::vector<std::vector<double>> out(count, std::vector<double>(lifted.size() * mus.size()));
                size_t q = 0;
                for (const double mu : mus)
                    for (const BSplineMap::Lifted &l : lifted) {
                        const std::array<double, 3> v = ValuesOf(l, mu);
                        for (size_t e = 0; e < count; ++e)
                            out[e][q] = v[e];
                        ++q;
                    }
                return out;
            }
        };

        // `TwoBallPointsOf`'s systems: x (none for the normals), c1 and c2 (each fixed at an end section where asked), then
        // the present sides' own unknowns (a1, b1, a2, b2); equations: each present side's (`BallSide`), each ball's
        // |x - c|^2 - r^2 and (x - c) . T, then the kind's own
        struct TwoBallSystem {
            struct Ball {
                const RollingBall *ball = nullptr;
                const BallSide *a = nullptr, *b = nullptr;
                std::optional<std::pair<Vector3, Vector3>> fixed;
            };
            std::array<Ball, 2> balls;
            TwoBallKind kind;

            bool HasX() const { return kind != TwoBallKind::normals; }
            size_t XAt() const { return 0; }
            size_t CAt(size_t i) const {
                size_t at = HasX() ? 3 : 0;
                if (i == 1 && !balls[0].fixed)
                    at += 3;
                return at;
            }
            size_t CEnd() const { return (HasX() ? 3 : 0) + (balls[0].fixed ? 0 : 3) + (balls[1].fixed ? 0 : 3); }
            std::vector<const BallSide *> Sides() const {
                std::vector<const BallSide *> out;
                for (const Ball &b : balls)
                    if (!b.fixed) {
                        out.push_back(b.a);
                        out.push_back(b.b);
                    }
                return out;
            }
            size_t OwnAt(const BallSide *side) const {
                size_t at = CEnd();
                for (const BallSide *s : Sides()) {
                    if (s == side)
                        return at;
                    at += s->Unknowns();
                }
                return at;
            }
            size_t Unknowns() const {
                size_t n = CEnd();
                for (const BallSide *s : Sides())
                    n += s->Unknowns();
                return n;
            }
            // the kind's own equations after the sides' and the balls' spheres and acrosses
            size_t Own() const { return kind == TwoBallKind::normals || kind == TwoBallKind::sections1 || kind == TwoBallKind::sections2 ? 0 : 1; }
            size_t SideEquations() const {
                size_t n = 0;
                for (const BallSide *s : Sides())
                    n += s->Equations();
                return n;
            }
            size_t Equations() const { return SideEquations() + (HasX() ? 4 : 2) + Own(); }
            // where unknown j belongs: 0 x, 1 c1, 2 c2, 3 a side's own (side, k)
            std::pair<int, std::pair<const BallSide *, size_t>> Of(size_t j) const {
                if (HasX() && j < 3)
                    return {0, {}};
                for (size_t i = 0; i < 2; ++i)
                    if (!balls[i].fixed && j >= CAt(i) && j < CAt(i) + 3)
                        return {(int)i + 1, {}};
                for (const BallSide *s : Sides())
                    if (j >= OwnAt(s) && j < OwnAt(s) + s->Unknowns())
                        return {3, {s, j - OwnAt(s)}};
                return {4, {}};
            }
            // the degree of ball i's normal direction T = n_a x n_b (times n where given) in unknown j
            size_t NormalDegree(size_t i, size_t j, const BallSide *times) const {
                const Ball &b = balls[i];
                if (b.fixed)
                    return 0;
                const auto [group, own] = Of(j);
                if (group == (int)i + 1)
                    return b.a->NormalDegree(true, 0) + b.b->NormalDegree(true, 0) + (times ? times->NormalDegree(true, 0) : 0);
                if (group == 3 && (own.first == b.a || own.first == b.b))
                    return own.first->NormalDegree(false, own.second) * (own.first == times ? 2 : 1);
                return 0;
            }
            size_t Degree(size_t e, size_t j) const {
                const auto [group, own] = Of(j);
                size_t k = 0;
                for (size_t i = 0; i < 2; ++i) {
                    if (balls[i].fixed)
                        continue;
                    for (const BallSide *s : {balls[i].a, balls[i].b}) {
                        if (e < k + s->Equations()) {
                            if (group == (int)i + 1)
                                return s->Degree(e - k, true, 0);
                            return group == 3 && own.first == s ? s->Degree(e - k, false, own.second) : 0;
                        }
                        k += s->Equations();
                    }
                }
                const size_t rest = e - k;
                if (!HasX()) {
                    const size_t i = rest;
                    if (group == 1 || group == 2)
                        return 1 + ((size_t)group == i + 1 ? NormalDegree(i, j, nullptr) : 0);
                    return NormalDegree(i, j, nullptr);
                }
                if (rest < 4) {
                    const size_t i = rest / 2;
                    const bool isSphere = rest % 2 == 0;
                    if (isSphere)
                        return group == 0 || group == (int)i + 1 ? 2 : 0;
                    if (group == 0)
                        return 1;
                    return (group == (int)i + 1 ? 1 : 0) + NormalDegree(i, j, nullptr);
                }
                if (kind == TwoBallKind::fold) {
                    if (group == 0)
                        return 2;
                    if (group == 2)
                        return 1;
                    return (group == 1 ? 1 : 0) + NormalDegree(0, j, nullptr);
                }
                const size_t i = kind == TwoBallKind::contactA1 || kind == TwoBallKind::contactB1 ? 0 : 1;
                const BallSide *side = kind == TwoBallKind::contactA1 || kind == TwoBallKind::contactA2 ? balls[i].a : balls[i].b;
                if (group == 0)
                    return 1;
                return (group == (int)i + 1 ? 1 : 0) + NormalDegree(i, j, side);
            }
            std::vector<double> ValuesAt(const std::vector<double> &x) const {
                std::vector<double> out;
                std::array<Vector3, 2> c, along;
                std::array<std::array<BallSide::At, 2>, 2> at;
                for (size_t i = 0; i < 2; ++i) {
                    const Ball &b = balls[i];
                    if (b.fixed) {
                        c[i] = b.fixed->first;
                        along[i] = b.fixed->second;
                        continue;
                    }
                    c[i] = Vector3{x[CAt(i)], x[CAt(i) + 1], x[CAt(i) + 2]};
                    at[i][0] = b.a->Of(c[i], x.data() + OwnAt(b.a));
                    at[i][1] = b.b->Of(c[i], x.data() + OwnAt(b.b));
                    for (const BallSide::At &side : at[i])
                        for (size_t e = 0; e < (&side == &at[i][0] ? b.a : b.b)->Equations(); ++e)
                            out.push_back(side.values[e]);
                    along[i] = Cross(at[i][0].normal, at[i][1].normal);
                }
                if (!HasX()) {
                    out.push_back(Dot(c[0] - c[1], along[0]));
                    out.push_back(Dot(c[0] - c[1], along[1]));
                    return out;
                }
                const Vector3 p{x[0], x[1], x[2]};
                for (size_t i = 0; i < 2; ++i) {
                    const double r = balls[i].ball->Radius();
                    out.push_back(Dot(p - c[i], p - c[i]) - r * r);
                    out.push_back(Dot(p - c[i], along[i]));
                }
                switch (kind) {
                case TwoBallKind::fold:
                    out.push_back(Dot(Cross(along[0], p - c[0]), p - c[1]));
                    break;
                case TwoBallKind::contactA1:
                case TwoBallKind::contactB1:
                    out.push_back(Dot(p - c[0], Cross(along[0], at[0][kind == TwoBallKind::contactA1 ? 0 : 1].normal)));
                    break;
                case TwoBallKind::contactA2:
                case TwoBallKind::contactB2:
                    out.push_back(Dot(p - c[1], Cross(along[1], at[1][kind == TwoBallKind::contactA2 ? 0 : 1].normal)));
                    break;
                default:
                    break;
                }
                return out;
            }
            size_t Count() const { return Equations(); }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesAt(x)[e]; }
        };

        Vector3 PointOf(const BSplineMap &flat, const BSplineMap::Patch &patch, bool isAlongU, double s, double t) {
            const BSplineMap::Lifted l = isAlongU ? flat.LiftedAt(patch, t, s, 0) : flat.LiftedAt(patch, s, t, 0);
            return l.p[0] / l.w[0];
        }

    }

    bool IsOnBallSurface(const RollingBallSurface &s, const Vector3 &x, const Vector3 &c, const std::optional<Vertex> &uvA, const std::optional<Vertex> &uvB) {
        return s.AlongOf(c) && IsInWedge(s.Ball(), x, c, uvA, uvB);
    }

    std::array<std::vector<BallSide>, 2> BallSidesNear(const RollingBall &ball, const BBox3 &centres) {
        std::array<std::vector<BallSide>, 2> out;
        for (size_t k = 0; k < 2; ++k) {
            const SurfaceMap &map = k == 0 ? ball.MovedA() : ball.MovedB();
            const OffsetMap *moved = std::get_if<OffsetMap>(&map);
            if (!moved) {
                out[k].push_back({&map, nullptr, {}});
                continue;
            }
            const double d = std::abs(moved->distance);
            for (const BSplineMap::Patch &q : moved->base.Patches()) {
                BBox3 hull = q.hull;
                hull.lo = hull.lo - Vector3{d, d, d};
                hull.hi = hull.hi + Vector3{d, d, d};
                if (hull.Overlaps(centres, 0.0))
                    out[k].push_back({&map, moved, q});
            }
        }
        return out;
    }

    std::pair<std::vector<double>, std::vector<double>> BallBoxOf(const BallSide &a, const BallSide &b, double t0, double t1, const BBox3 &centres) {
        std::vector<double> lo{t0, centres.lo.x, centres.lo.y, centres.lo.z}, hi{t1, centres.hi.x, centres.hi.y, centres.hi.z};
        for (const BallSide *side : {&a, &b})
            if (side->moved) {
                lo.insert(lo.end(), {side->patch.U0, side->patch.V0, 0.0});
                hi.insert(hi.end(), {side->patch.U1, side->patch.V1, NormalBoundOf(side->moved->base, side->patch)});
            }
        return {lo, hi};
    }

    namespace {

        // the part of centres within r of reach in each direction
        std::optional<BBox3> CentresNear(const BBox3 &centres, double r, const BBox3 &reach) {
            BBox3 out;
            out.lo = Vector3{std::max(centres.lo.x, reach.lo.x - r), std::max(centres.lo.y, reach.lo.y - r), std::max(centres.lo.z, reach.lo.z - r)};
            out.hi = Vector3{std::min(centres.hi.x, reach.hi.x + r), std::min(centres.hi.y, reach.hi.y + r), std::min(centres.hi.z, reach.hi.z + r)};
            if (!(out.lo.x <= out.hi.x && out.lo.y <= out.hi.y && out.lo.z <= out.hi.z))
                return std::nullopt;
            return out;
        }

    }

    std::optional<BBox3> BallCentreBox(const RollingBallSurface &s, const BBox3 &reach) {
        return CentresNear(s.CentreBox(), s.Ball().Radius(), reach);
    }

    CentreArc::CentreArc(std::vector<Vector3> own, double slack, double turn) : poles(std::move(own)), slack(slack), turn(turn) {
        for (const Vector3 &p : poles)
            box.Grow(p);
        const Vector3 reach{2.0 * slack, 2.0 * slack, 2.0 * slack};
        box.lo = box.lo - reach;
        box.hi = box.hi + reach;
        for (size_t k = 0; k + 1 < poles.size(); ++k)
            along.Grow(poles[k + 1] - poles[k]);
    }

    std::array<CentreArc, 2> CentreArc::Halves() const {
        std::vector<Vector3> low{poles.front()}, high{poles.back()}, b = poles;
        for (size_t r = 1; r < poles.size(); ++r) {
            for (size_t i = 0; i + r < poles.size(); ++i)
                b[i] = (b[i] + b[i + 1]) * 0.5;
            low.push_back(b.front());
            high.push_back(b[poles.size() - 1 - r]);
        }
        std::reverse(high.begin(), high.end());
        return {CentreArc(std::move(low), slack, turn), CentreArc(std::move(high), slack, turn)};
    }

    bool CentreArc::IsClearOf(const BBox3 &points, double r) const {
        const Vector3 lo = points.lo - box.hi, hi = points.hi - box.lo;
        const std::array<std::array<double, 2>, 3> off{{{lo.x, hi.x}, {lo.y, hi.y}, {lo.z, hi.z}}};
        const std::array<std::array<double, 2>, 3> slope{{{along.lo.x, along.hi.x}, {along.lo.y, along.hi.y}, {along.lo.z, along.hi.z}}};
        double least = 0.0, most = 0.0, low = 0.0, high = 0.0, steepest = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            const auto &[a, b] = off[k];
            const auto &[c, d] = slope[k];
            const double gap = std::max({0.0, a, -b}), far = std::max(std::abs(a), std::abs(b)), steep = std::max(std::abs(c), std::abs(d));
            least += gap * gap;
            most += far * far;
            steepest += steep * steep;
            const std::array<double, 4> q{a * c, a * d, b * c, b * d};
            low += *std::min_element(q.begin(), q.end());
            high += *std::max_element(q.begin(), q.end());
        }
        const double error = std::sqrt(most * steepest) * turn;
        return least > r * r || most < r * r || low > error || high < -error;
    }

    std::vector<CentreArc> CentreArcsOf(const RollingBallSurface &s, const BBox3 &reach) {
        const Curve<double, Vector3> &guide = s.Guide();
        const double r = s.Ball().Radius();
        std::vector<CentreArc> out;
        for (size_t j = guide.degree; j < guide.poles.size(); ++j) {
            const double u0 = guide.knots[j], u1 = guide.knots[j + 1];
            if (!(u0 < u1))
                continue;
            CentreArc arc(guide.Segment(u0, u1).poles, s.Slack(), 2.0 * 128.0 * s.Slack() / (u1 - u0));
            if (CentresNear(arc.box, r, reach))
                out.push_back(std::move(arc));
        }
        return out;
    }

    // each coordinate of the weighted points' sum and the weight in Chebyshev form, exact for their degree, within its constant term give or
    // take the other terms and the transform's rounding (as the box search's); the point within the ratio's ranges
    BBox3 LiftedHull(const std::array<std::vector<double>, 4> &values, const BBox3 &whole) {
        std::array<Range, 4> r{};
        for (size_t k = 0; k < 4; ++k) {
            const std::vector<double> c = ChebyshevOf(values[k]);
            double mass = 0.0;
            for (const double x : c)
                mass += std::abs(x);
            const double spread = mass - std::abs(c[0]) + 2.0 * 16.0 * std::numeric_limits<double>::epsilon() * mass;
            r[k] = {c[0] - spread, c[0] + spread};
        }
        if (!(r[3].lo > 0.0))
            return whole;
        std::array<double, 3> low{}, high{};
        for (size_t k = 0; k < 3; ++k) {
            const double q[4] = {r[k].lo / r[3].lo, r[k].lo / r[3].hi, r[k].hi / r[3].lo, r[k].hi / r[3].hi};
            low[k] = std::min({q[0], q[1], q[2], q[3]});
            high[k] = std::max({q[0], q[1], q[2], q[3]});
        }
        BBox3 box;
        box.Grow(Vector3{low[0], low[1], low[2]});
        box.Grow(Vector3{high[0], high[1], high[2]});
        return box;
    }

    // with x - c = alpha toA + beta toB as `IsInWedge`'s: alpha |toA| sin(opening) is how far x lies inside of the line along toB (beta's
    // of the line along toA). x, c and with it each of the two directions, on faces no more curved than the ball, move by at most size
    bool IsClearOfWedge(const RollingBallSurface &s, const Vector3 &x, const Vector3 &c, double size) {
        const Vector3 toA = s.Ball().OnA(c) - c, toB = s.Ball().OnB(c) - c, off = x - c;
        const double aa = Dot(toA, toA), ab = Dot(toA, toB), bb = Dot(toB, toB), det = aa * bb - ab * ab;
        if (!(det > 0.0))
            return false;
        const double oa = Dot(off, toA), ob = Dot(off, toB), root = std::sqrt(det);
        return (oa * bb - ob * ab) / (root * std::sqrt(bb)) < -4.0 * size || (ob * aa - oa * ab) / (root * std::sqrt(aa)) < -4.0 * size;
    }

    void JoinStretches(std::vector<TubeStretch> &stretches) {
        std::sort(stretches.begin(), stretches.end(), [](const TubeStretch &a, const TubeStretch &b) { return a.t0 < b.t0; });
        for (bool isChanged = true; isChanged;) {
            isChanged = false;
            std::vector<TubeStretch> joined;
            for (const TubeStretch &x : stretches) {
                size_t k = 0;
                while (k < joined.size() && !(joined[k].t1 >= x.t0 && joined[k].t0 <= x.t1 && joined[k].centres.Overlaps(x.centres, 0.0)))
                    ++k;
                if (k == joined.size()) {
                    joined.push_back(x);
                    continue;
                }
                joined[k].t0 = std::min(joined[k].t0, x.t0);
                joined[k].t1 = std::max(joined[k].t1, x.t1);
                joined[k].centres.Grow(x.centres);
                isChanged = true;
            }
            stretches = std::move(joined);
        }
    }

    std::vector<BBox3> BallCentreBoxes(const RollingBallSurface &s, const BBox3 &reach) {
        std::vector<BBox3> out;
        for (const RollingBallSurface::CentrePiece &piece : s.CentrePieces())
            if (const std::optional<BBox3> box = CentresNear(piece.box, s.Ball().Radius(), reach))
                out.push_back(*box);
        return out;
    }

    namespace {

        // a line of an offset face's base, moved by its distance, against the ball's tube: x = (t, c, the sides' own
        // unknowns, mu), the line's point (P mu + d w N, w mu) (N the base's homogeneous normal there, mu its length) as
        // `BallCurveSystem`'s curve point, mu^2 - N.N last
        struct MovedBallLineSystem {
            const RollingBall &ball;
            const BallSide &a, &b;
            const OffsetMap &moved;
            const BSplineMap::PatchLine &line;

            size_t Mu() const { return 4 + a.Unknowns() + b.Unknowns(); }
            size_t Unknowns() const { return Mu() + 1; }
            size_t P() const { return line.isAlongV ? line.map.vDegree : line.map.uDegree; }
            size_t N() const { return line.map.weights.empty() ? 2 * P() - 1 : 4 * P() - 1; }
            size_t D() const { return std::max(P(), (line.map.weights.empty() ? 0 : P()) + N()); }
            size_t Degree(size_t e, size_t j) const {
                const size_t na = a.Equations(), nb = b.Equations(), oa = 4, ob = 4 + a.Unknowns();
                const bool isC = j >= 1 && j <= 3, isA = j >= oa && j < ob, isB = j >= ob && j < Mu(), isMu = j == Mu();
                if (e < na + nb) {
                    const BallSide &side = e < na ? a : b;
                    const size_t own = e < na ? oa : ob;
                    if (j == 0 || isMu || (e < na ? isB : isA))
                        return 0;
                    return side.Degree(e < na ? e : e - na, isC, isC ? 0 : j - own);
                }
                if (e == na + nb + 2)
                    return j == 0 ? 2 * N() : isMu ? 2 : 0;
                if (e == na + nb) {
                    if (j == 0)
                        return D();
                    if (isMu)
                        return 1;
                    if (isC)
                        return 1 + a.NormalDegree(true, 0) + b.NormalDegree(true, 0);
                    return isA ? a.NormalDegree(false, j - oa) : b.NormalDegree(false, j - ob);
                }
                return j == 0 ? 2 * D() : isC || isMu ? 2 : 0;
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const Vector3 c{x[1], x[2], x[3]};
                const double mu = x[Mu()];
                const BSplineMap::Lifted l = line.map.LiftedAt(line.patch, line.isAlongV ? line.fixed : x[0], line.isAlongV ? x[0] : line.fixed, 1);
                const Vector3 n = l.Normal();
                const BallNode node{a.Of(c, x.data() + 4), b.Of(c, x.data() + 4 + a.Unknowns())};
                const size_t na = a.Equations(), nb = b.Equations();
                if (e < na)
                    return node.a.values[e];
                if (e < na + nb)
                    return node.b.values[e - na];
                const double weight = l.w[0] * mu;
                const Vector3 off = l.p[0] * mu + n * (moved.distance * l.w[0]) - c * weight;
                if (e == na + nb)
                    return Dot(off, Cross(node.a.normal, node.b.normal));
                if (e == na + nb + 1)
                    return Dot(off, off) - ball.Radius() * ball.Radius() * weight * weight;
                return mu * mu - Dot(n, n);
            }
        };

    }

    // a moved line's crossings with a fillet face's surface, as `BallCrossingsOf` (the line's moved point on the surface;
    // the line's normal length from 0 to its patch's bound)
    BSplineMap::Crossings BallCrossingsOf(const RollingBallSurface &s, const OffsetMap &moved, const BSplineMap::PatchLine &line, double t0, double t1,
                                          const BBox3 &reach) {
        // a line that passes near the round took 4096 boxes and more
        constexpr size_t budget = 65536;
        BSplineMap::Crossings out;
        BBox3 grown = reach;
        const double d = std::abs(moved.distance);
        grown.lo = grown.lo - Vector3{d, d, d};
        grown.hi = grown.hi + Vector3{d, d, d};
        const auto pointAt = [&](double t) {
            const Vertex uv = line.isAlongV ? Vertex{line.fixed, t} : Vertex{t, line.fixed};
            return moved.ToXYZ({uv.x * moved.uScale, uv.y * moved.vScale});
        };
        const double bound = NormalBoundOf(line.map, line.patch);
        for (const BBox3 &box : BallCentreBoxes(s, grown)) {
            const std::array<std::vector<BallSide>, 2> sides = BallSidesNear(s.Ball(), box);
            for (const BallSide &a : sides[0])
                for (const BallSide &b : sides[1]) {
                    const MovedBallLineSystem system{s.Ball(), a, b, moved, line};
                    auto [lo, hi] = BallBoxOf(a, b, t0, t1, box);
                    lo.push_back(0.0);
                    hi.push_back(bound);
                    const auto f = BoxSearch<MovedBallLineSystem>(system, lo, hi).Solutions(budget);
                    out.isSettled = out.isSettled && f.isComplete && std::none_of(f.unsettled.begin(), f.unsettled.end(), [&](const std::vector<double> &x) {
                                        return IsOnBallSurface(s, pointAt(x[0]), Vector3{x[1], x[2], x[3]});
                                    });
                    for (size_t i = 0; i < f.solutions.size(); ++i) {
                        const std::vector<double> &x = f.solutions[i];
                        const double tlo = f.bounds[i][0][0], thi = f.bounds[i][1][0];
                        if (IsOnBallSurface(s, pointAt(x[0]), Vector3{x[1], x[2], x[3]}, a.UV(x.data() + 4), b.UV(x.data() + 4 + a.Unknowns())) &&
                            std::none_of(out.at.begin(), out.at.end(), [&](const BSplineMap::Crossing &o) { return o.lo[0] <= thi && tlo <= o.hi[0]; }))
                            out.at.push_back({x[0], 0.0, 0.0, {tlo, 0.0, 0.0}, {thi, 0.0, 0.0}});
                    }
                }
        }
        std::sort(out.at.begin(), out.at.end(), [](const BSplineMap::Crossing &a, const BSplineMap::Crossing &b) { return a.t < b.t; });
        return out;
    }


    namespace {

        // the folds with the centre on the centre line's guide (one piece of it, u its parameter) in place of the two moved faces: x = (s, t, u),
        // (P - w g) . g', |P - w g|^2 - r^2 w^2 and (P - w g) . P_t' polynomials in all three. Its solutions lie as near the cut's folds as the guide
        // lies to the centre line
        struct GuideFoldSystem {
            const BSplineMap &flat;
            const BSplineMap::Patch &patch;
            bool isAlongU;
            const Curve<double, Vector3> &guide;
            double r;

            size_t Unknowns() const { return 3; }
            size_t Q(size_t j) const { return (j == 0) != isAlongU ? flat.uDegree : flat.vDegree; }
            size_t SlopeDegree(size_t j) const { return flat.weights.empty() ? (j == 1 ? Q(j) - 1 : Q(j)) : j == 1 ? 2 * Q(j) - 1 : 2 * Q(j); }
            size_t Degree(size_t e, size_t j) const {
                if (j == 2)
                    return e == 0 ? 2 * guide.degree - 1 : e == 1 ? 2 * guide.degree : guide.degree;
                return e == 0 ? Q(j) : e == 1 ? 2 * Q(j) : Q(j) + SlopeDegree(j);
            }
            std::array<double, 3> ValuesOf(const BSplineMap::Lifted &l, const Vector3 &g, const Vector3 &along) const {
                const size_t t = isAlongU ? 1 : 2;
                const Vector3 off = l.p[0] - g * l.w[0], slope = l.p[t] * l.w[0] - l.p[0] * l.w[t];
                return {Dot(off, along), Dot(off, off) - r * r * l.w[0] * l.w[0], Dot(off, slope)};
            }
            double Value(size_t e, const std::vector<double> &x) const {
                return ValuesOf(flat.LiftedAt(patch, isAlongU ? x[1] : x[0], isAlongU ? x[0] : x[1], 1), guide.At(x[2]), guide.At(x[2], 1))[e];
            }
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                std::vector<Vertex> uv;
                for (const double t : nodes[1])
                    for (const double s : nodes[0])
                        uv.push_back(isAlongU ? Vertex{t, s} : Vertex{s, t});
                const std::vector<BSplineMap::Lifted> l = flat.LiftedAt(patch, uv, 1);
                std::vector<std::vector<double>> out(3, std::vector<double>(uv.size() * nodes[2].size()));
                size_t k = 0;
                for (const double u : nodes[2]) {
                    const Vector3 g = guide.At(u), along = guide.At(u, 1);
                    for (const BSplineMap::Lifted &x : l) {
                        const std::array<double, 3> values = ValuesOf(x, g, along);
                        for (size_t e = 0; e < 3; ++e)
                            out[e][k] = values[e];
                        ++k;
                    }
                }
                return out;
            }
        };

        // a stretch of the centre line and the box of (s, t) its feet on the patch lie in
        struct NormalStretch {
            BBox3 centres;
            std::array<double, 2> lo, hi;
        };

        // where a flat's normal may pass through the centre a radius away: the centre's distance from the flat (from its base where the flat is moved
        // by d) is then r (|d + r| or |d - r|). A distance changes by no more than the centre moves, so a stretch whose middle is farther from
        // that than half its length holds none; halved down to a 64th of the radius, its feet's box grown by their own spread
        std::vector<NormalStretch> NormalStretchesOf(const RollingBallSurface &s, const BSplineMap &flat, double d, const std::array<double, 2> &lo, const std::array<double, 2> &hi,
                                                     bool isAlongU, const BBox3 &reach) {
            static const Timer timer("planex brep ball normal stretches");
            Region timed(timer);
            const double r = s.Ball().Radius();
            const std::array<double, 2> levels{std::abs(d + r), std::abs(d - r)};
            struct Foot {
                Vertex st;
                double miss;
            };
            const auto footOf = [&](const Vector3 &c) {
                const Vertex uv = flat.ToUV(c);
                const double off = Norm(c - flat.ToXYZ(uv));
                const Vertex own{uv.x / flat.uScale, uv.y / flat.vScale};
                return Foot{isAlongU ? Vertex{own.y, own.x} : own, std::min(std::abs(off - levels[0]), std::abs(off - levels[1]))};
            };
            std::vector<NormalStretch> out;
            std::vector<CentreArc> open = CentreArcsOf(s, reach);
            while (!open.empty()) {
                const CentreArc arc = std::move(open.back());
                open.pop_back();
                const Vector3 middle = (arc.box.lo + arc.box.hi) * 0.5;
                const double size = Norm(arc.box.hi - arc.box.lo);
                const Foot at = footOf(middle);
                if (at.miss > 0.5 * size)
                    continue;
                if (arc.Size() > r / 64.0) {
                    for (CentreArc &half : arc.Halves())
                        open.push_back(std::move(half));
                    continue;
                }
                const Foot a = footOf(arc.poles.front()), b = footOf(arc.poles.back());
                NormalStretch x{arc.box, {}, {}};
                bool isOut = false;
                for (size_t k = 0; k < 2; ++k) {
                    const auto own = [&](const Foot &f) { return k == 0 ? f.st.x : f.st.y; };
                    const double low = std::min({own(at), own(a), own(b)}), high = std::max({own(at), own(a), own(b)}), grow = 2.0 * (high - low) + (hi[k] - lo[k]) / 256.0;
                    x.lo[k] = std::max(lo[k], low - grow);
                    x.hi[k] = std::min(hi[k], high + grow);
                    isOut = isOut || !(x.lo[k] < x.hi[k]);
                }
                if (!isOut)
                    out.push_back(x);
            }
            // neighbours are one stretch: a centre line that runs at that distance (the faces touching along it) is asked once, not in every part
            for (size_t i = 0; i < out.size(); ++i)
                for (size_t j = i + 1; j < out.size();) {
                    const auto meet = [&](size_t k) { return out[i].lo[k] <= out[j].hi[k] && out[j].lo[k] <= out[i].hi[k]; };
                    if (!out[i].centres.Overlaps(out[j].centres, 0.0) || !meet(0) || !meet(1)) {
                        ++j;
                        continue;
                    }
                    out[i].centres.Grow(out[j].centres);
                    for (size_t k = 0; k < 2; ++k) {
                        out[i].lo[k] = std::min(out[i].lo[k], out[j].lo[k]);
                        out[i].hi[k] = std::max(out[i].hi[k], out[j].hi[k]);
                    }
                    out.erase(out.begin() + (std::ptrdiff_t)j);
                    j = i + 1;
                }
            return out;
        }

    }

    // the centre over `BallCentreBox` of the reach; the sections about an open line's first and last centre, T there; a
    // moved flat (flatMoved, its base flat) by its moved point, its normal's length a last unknown from 0 to its bound
    BallPatchPoints BallPatchPointsOf(const RollingBallSurface &s, BallPatchKind kind, const BSplineMap &flat, const BSplineMap::Patch &patch, bool isAlongU,
                                      const std::array<double, 2> &lo, const std::array<double, 2> &hi, const BBox3 &reach, size_t budget,
                                      const OffsetMap *flatMoved) {
        BallPatchPoints out;
        const RollingBall &ball = s.Ball();
        const auto pointAt = [&](double s0, double t0) {
            if (!flatMoved)
                return PointOf(flat, patch, isAlongU, s0, t0);
            const Vertex uv = isAlongU ? Vertex{t0, s0} : Vertex{s0, t0};
            return flatMoved->ToXYZ({uv.x * flatMoved->uScale, uv.y * flatMoved->vScale});
        };
        const double muBound = flatMoved ? NormalBoundOf(flat, patch) : 0.0;
        if (kind == BallPatchKind::sections) {
            if (s.IsClosed())
                return out;
            for (const double u : {0.0, s.Length()}) {
                const Vector3 c = s.CentreAt(u);
                const BallSectionSystem system{flat, patch, isAlongU, c, Cross(Normal(ball.MovedA(), ToUV(ball.MovedA(), c)), Normal(ball.MovedB(), ToUV(ball.MovedB(), c))),
                                               ball.Radius(), flatMoved};
                std::vector<double> from{lo[0], lo[1]}, to{hi[0], hi[1]};
                if (flatMoved) {
                    from.push_back(0.0);
                    to.push_back(muBound);
                }
                const auto f = BoxSearch<BallSectionSystem>(system, from, to).Solutions(budget);
                out.isComplete = out.isComplete && f.isComplete;
                for (const std::vector<double> &x : f.unsettled)
                    if (IsInWedge(ball, pointAt(x[0], x[1]), c))
                        out.unsettled.push_back(x);
                for (size_t i = 0; i < f.solutions.size(); ++i) {
                    const std::vector<double> &x = f.solutions[i];
                    if (const Vector3 p = pointAt(x[0], x[1]); IsInWedge(ball, p, c))
                        out.found.push_back({x, f.bounds[i][0], f.bounds[i][1], p, c});
                }
            }
            return out;
        }
        const bool isContact = kind == BallPatchKind::contactA || kind == BallPatchKind::contactB;
        // the parallel-normal points by the flat patch's offset points (`BallNormalsSystem`), either side of it: no centre among its unknowns
        if (kind == BallPatchKind::normals) {
            for (const auto &[box, from2, to2] : NormalStretchesOf(s, flat, flatMoved ? flatMoved->distance : 0.0, lo, hi, isAlongU, reach)) {
                const std::array<std::vector<BallSide>, 2> sides = BallSidesNear(ball, box);
                for (const BallSide &a : sides[0])
                    for (const BallSide &b : sides[1])
                        for (const double sign : {1.0, -1.0}) {
                            const BallNormalsSystem system{ball, a, b, flat, patch, isAlongU, sign, flatMoved ? flatMoved->distance : 0.0};
                            auto [from, to] = BallBoxOf(a, b, 0.0, 0.0, box);
                            from.erase(from.begin(), from.begin() + 4);
                            to.erase(to.begin(), to.begin() + 4);
                            from.insert(from.begin(), {from2[0], from2[1], 0.0});
                            to.insert(to.begin(), {to2[0], to2[1], NormalBoundOf(flat, patch)});
                            const auto f = BoxSearch<BallNormalsSystem>(system, from, to).Solutions(budget);
                            out.isComplete = out.isComplete && f.isComplete;
                            const auto isKept = [&](const std::vector<double> &x, Vector3 &p, Vector3 &c) {
                                std::tie(p, c) = system.PointAndCentre(x);
                                const std::optional<Vertex> uvA = a.UV(x.data() + system.OwnA()), uvB = b.UV(x.data() + system.OwnB());
                                const Vector3 along = Cross(ball.OnA(c, uvA) - c, ball.OnB(c, uvB) - c);
                                const double across = Norm(along) > 0.0 ? std::abs(Dot(p - c, Normalized(along))) : 0.0;
                                return across <= PointRounding(Norm(p) + ball.Radius()) && IsOnBallSurface(s, p, c, uvA, uvB);
                            };
                            Vector3 p, c;
                            for (const std::vector<double> &x : f.unsettled)
                                if (isKept(x, p, c))
                                    out.unsettled.push_back(x);
                            for (size_t i = 0; i < f.solutions.size(); ++i)
                                if (isKept(f.solutions[i], p, c) && std::none_of(out.found.begin(), out.found.end(), [&](const BallPatchPoint &o) {
                                        return o.lo[0] <= f.bounds[i][1][0] && f.bounds[i][0][0] <= o.hi[0] && o.lo[1] <= f.bounds[i][1][1] && f.bounds[i][0][1] <= o.hi[1];
                                    }))
                                    out.found.push_back({f.solutions[i], f.bounds[i][0], f.bounds[i][1], p, c});
                        }
            }
            return out;
        }
        // the points with the centre in the box and (s, t) from low to high; whether there is any, kept or not
        const auto searchIn = [&](const BBox3 &box, const std::array<double, 2> &low, const std::array<double, 2> &high) {
            bool isAny = false;
            const std::array<std::vector<BallSide>, 2> sides = BallSidesNear(ball, box);
            for (const BallSide &a : sides[0])
                for (const BallSide &b : sides[1]) {
                    const BallPatchSystem system{ball, a, b, flat, patch, isAlongU, kind, flatMoved};
                    auto [from, to] = BallBoxOf(a, b, 0.0, 0.0, box);
                    from[0] = low[1];
                    to[0] = high[1];
                    from.insert(from.begin(), low[0]);
                    to.insert(to.begin(), high[0]);
                    if (flatMoved) {
                        from.push_back(0.0);
                        to.push_back(muBound);
                    }
                    const auto f = BoxSearch<BallPatchSystem>(system, from, to).Solutions(budget);
                    out.isComplete = out.isComplete && f.isComplete;
                    isAny = isAny || !f.solutions.empty() || !f.unsettled.empty();
                    const auto isKept = [&](const std::vector<double> &x) {
                        const Vector3 p = pointAt(x[0], x[1]), c{x[2], x[3], x[4]};
                        const std::optional<Vertex> uvA = a.UV(x.data() + system.OwnA()), uvB = b.UV(x.data() + system.OwnB());
                        if (!isContact)
                            return IsOnBallSurface(s, p, c, uvA, uvB);
                        const Vector3 on = kind == BallPatchKind::contactA ? ball.OnA(c, uvA) : ball.OnB(c, uvB);
                        return s.AlongOf(c).has_value() && Dot(p - c, on - c) > 0.0;
                    };
                    for (const std::vector<double> &x : f.unsettled)
                        if (isKept(x))
                            out.unsettled.push_back(x);
                    for (size_t i = 0; i < f.solutions.size(); ++i) {
                        const std::vector<double> &x = f.solutions[i];
                        const Vector3 p = pointAt(x[0], x[1]), c{x[2], x[3], x[4]};
                        if (isKept(x) && std::none_of(out.found.begin(), out.found.end(), [&](const BallPatchPoint &o) {
                                return o.lo[0] <= f.bounds[i][1][0] && f.bounds[i][0][0] <= o.hi[0] && o.lo[1] <= f.bounds[i][1][1] && f.bounds[i][0][1] <= o.hi[1];
                            }))
                            out.found.push_back({x, f.bounds[i][0], f.bounds[i][1], p, c});
                    }
                }
            return isAny;
        };
        // a fold on the centre line's guide first (three unknowns), then the exact one about it: in a box of 64 times the guide's slack, sixteen times larger where it
        // is not in that, up to an eighth of the radius (none there: the guide's fold is none of the cut's, two branches passing within the slack)
        if (kind == BallPatchKind::fold && !flatMoved) {
            const Curve<double, Vector3> &guide = s.Guide();
            const double r = ball.Radius();
            for (size_t j = guide.degree; j < guide.poles.size(); ++j) {
                if (!(guide.knots[j] < guide.knots[j + 1]))
                    continue;
                const Curve<double, Vector3> piece = guide.Segment(guide.knots[j], guide.knots[j + 1]);
                const CentreArc arc(piece.poles, s.Slack(), 0.0);
                if (!CentresNear(arc.box, r, reach))
                    continue;
                const GuideFoldSystem system{flat, patch, isAlongU, piece, r};
                const auto f = BoxSearch<GuideFoldSystem>(system, {lo[0], lo[1], piece.First()}, {hi[0], hi[1], piece.Last()}).Solutions(4096);
                out.isComplete = out.isComplete && f.isComplete;
                for (const std::vector<double> &x : f.unsettled)
                    if (const Vector3 c = piece.At(x[2]), p = pointAt(x[0], x[1]); !IsClearOfWedge(s, p, c, 2.0 * s.Slack()))
                        out.unsettled.push_back({x[0], x[1], c.x, c.y, c.z});
                for (const std::vector<double> &x : f.solutions) {
                    const Vector3 c = piece.At(x[2]), p = pointAt(x[0], x[1]);
                    const BSplineMap::Lifted l = flat.LiftedAt(patch, isAlongU ? x[1] : x[0], isAlongU ? x[0] : x[1], 1);
                    std::array<double, 2> speed{};
                    for (size_t k = 0; k < 2; ++k) {
                        const size_t i = (k == 0) != isAlongU ? 1 : 2;
                        speed[k] = Norm(l.p[i] * l.w[0] - l.p[0] * l.w[i]) / (l.w[0] * l.w[0]);
                    }
                    for (double grow = std::max(64.0 * s.Slack(), std::ldexp(r, -30)); grow <= 0.125 * r; grow *= 16.0) {
                        if (IsClearOfWedge(s, p, c, grow))
                            break;
                        BBox3 box;
                        box.lo = c - Vector3{grow, grow, grow};
                        box.hi = c + Vector3{grow, grow, grow};
                        std::array<double, 2> low, high;
                        for (size_t k = 0; k < 2; ++k) {
                            const double by = speed[k] > 0.0 ? grow / speed[k] : hi[k] - lo[k];
                            low[k] = std::max(lo[k], x[k] - by);
                            high[k] = std::min(hi[k], x[k] + by);
                        }
                        if (searchIn(box, low, high))
                            break;
                    }
                }
            }
            return out;
        }
        for (const BBox3 &box : BallCentreBoxes(s, reach))
            searchIn(box, lo, hi);
        return out;
    }

    // the centres over each surface's `BallCentreBox` of the region, x over the region; an end section's centre fixed at
    // the line's first or last centre (a closed line has none), T there the two faces' normals' cross product
    TwoBallPoints TwoBallPointsOf(const RollingBallSurface &flat, const RollingBallSurface &other, TwoBallKind kind, const BBox3 &region, size_t budget) {
        TwoBallPoints out;
        const std::array<const RollingBallSurface *, 2> surfaces{&flat, &other};
        const std::array<std::optional<BBox3>, 2> boxes{BallCentreBox(flat, region), BallCentreBox(other, region)};
        if (!boxes[0] || !boxes[1])
            return out;
        using Fixed = std::optional<std::pair<Vector3, Vector3>>;
        std::vector<std::array<Fixed, 2>> fixings;
        const auto endsOf = [&](size_t i) {
            std::vector<Fixed> ends;
            const RollingBallSurface &s = *surfaces[i];
            if (s.IsClosed())
                return ends;
            for (const double u : {0.0, s.Length()}) {
                const Vector3 c = s.CentreAt(u);
                const RollingBall &b = s.Ball();
                ends.push_back(std::pair{c, Cross(Normal(b.MovedA(), ToUV(b.MovedA(), c)), Normal(b.MovedB(), ToUV(b.MovedB(), c)))});
            }
            return ends;
        };
        if (kind == TwoBallKind::sections1)
            for (const Fixed &f : endsOf(0))
                fixings.push_back({f, std::nullopt});
        else if (kind == TwoBallKind::sections2)
            for (const Fixed &f : endsOf(1))
                fixings.push_back({std::nullopt, f});
        else
            fixings.push_back({std::nullopt, std::nullopt});
        const std::array<std::array<std::vector<BallSide>, 2>, 2> sides{BallSidesNear(flat.Ball(), *boxes[0]), BallSidesNear(other.Ball(), *boxes[1])};
        const BallSide none;
        const auto listOf = [&](size_t i, size_t k, const Fixed &f) { return f ? std::vector<BallSide>{none} : sides[i][k]; };
        const double r1 = flat.Ball().Radius(), r2 = other.Ball().Radius();
        for (const std::array<Fixed, 2> &fixed : fixings)
            for (const BallSide &a1 : listOf(0, 0, fixed[0]))
                for (const BallSide &b1 : listOf(0, 1, fixed[0]))
                    for (const BallSide &a2 : listOf(1, 0, fixed[1]))
                        for (const BallSide &b2 : listOf(1, 1, fixed[1])) {
                            const TwoBallSystem system{{TwoBallSystem::Ball{&flat.Ball(), &a1, &b1, fixed[0]}, TwoBallSystem::Ball{&other.Ball(), &a2, &b2, fixed[1]}}, kind};
                            std::vector<double> from, to;
                            if (system.HasX()) {
                                from.insert(from.end(), {region.lo.x, region.lo.y, region.lo.z});
                                to.insert(to.end(), {region.hi.x, region.hi.y, region.hi.z});
                            }
                            for (size_t i = 0; i < 2; ++i)
                                if (!fixed[i]) {
                                    from.insert(from.end(), {boxes[i]->lo.x, boxes[i]->lo.y, boxes[i]->lo.z});
                                    to.insert(to.end(), {boxes[i]->hi.x, boxes[i]->hi.y, boxes[i]->hi.z});
                                }
                            for (const BallSide *side : system.Sides())
                                if (side->moved) {
                                    from.insert(from.end(), {side->patch.U0, side->patch.V0, 0.0});
                                    to.insert(to.end(), {side->patch.U1, side->patch.V1, NormalBoundOf(side->moved->base, side->patch)});
                                }
                            const auto f = BoxSearch<TwoBallSystem>(system, from, to).Solutions(budget);
                            out.isComplete = out.isComplete && f.isComplete;
                            out.unsettled += f.unsettled.size();
                            for (const std::vector<double> &x : f.solutions) {
                                const auto uvOf = [&](const BallSide &side) { return fixed[0] && (&side == &a1 || &side == &b1) ? std::nullopt : side.UV(x.data() + system.OwnAt(&side)); };
                                const Vector3 c1 = fixed[0] ? fixed[0]->first : Vector3{x[system.CAt(0)], x[system.CAt(0) + 1], x[system.CAt(0) + 2]};
                                const Vector3 c2 = fixed[1] ? fixed[1]->first : Vector3{x[system.CAt(1)], x[system.CAt(1) + 1], x[system.CAt(1) + 2]};
                                Vector3 p;
                                if (system.HasX())
                                    p = Vector3{x[0], x[1], x[2]};
                                else {
                                    const double d = Norm(c2 - c1), near = PointRounding(Norm(c1) + r1 + r2);
                                    if (std::abs(d - (r1 + r2)) <= near || (r1 >= r2 && std::abs(d - (r1 - r2)) <= near))
                                        p = c1 + (c2 - c1) * (r1 / d);
                                    else if (r2 > r1 && std::abs(d - (r2 - r1)) <= near)
                                        p = c2 + (c1 - c2) * (r2 / d);
                                    else
                                        continue;
                                }
                                const std::optional<Vertex> uvA1 = uvOf(a1), uvB1 = uvOf(b1), uvA2 = fixed[1] ? std::nullopt : uvOf(a2), uvB2 = fixed[1] ? std::nullopt : uvOf(b2);
                                const auto onSide = [&](const RollingBallSurface &s, const Vector3 &c, const Vector3 &on) { return s.AlongOf(c).has_value() && Dot(p - c, on - c) > 0.0; };
                                bool isKept = false;
                                switch (kind) {
                                case TwoBallKind::contactA1:
                                case TwoBallKind::contactB1:
                                    isKept = onSide(flat, c1, kind == TwoBallKind::contactA1 ? flat.Ball().OnA(c1, uvA1) : flat.Ball().OnB(c1, uvB1)) &&
                                             IsOnBallSurface(other, p, c2, uvA2, uvB2);
                                    break;
                                case TwoBallKind::contactA2:
                                case TwoBallKind::contactB2:
                                    isKept = onSide(other, c2, kind == TwoBallKind::contactA2 ? other.Ball().OnA(c2, uvA2) : other.Ball().OnB(c2, uvB2)) &&
                                             IsOnBallSurface(flat, p, c1, uvA1, uvB1);
                                    break;
                                case TwoBallKind::sections1:
                                    isKept = IsInWedge(flat.Ball(), p, c1) && IsOnBallSurface(other, p, c2, uvA2, uvB2);
                                    break;
                                case TwoBallKind::sections2:
                                    isKept = IsOnBallSurface(flat, p, c1, uvA1, uvB1) && IsInWedge(other.Ball(), p, c2);
                                    break;
                                default:
                                    isKept = IsOnBallSurface(flat, p, c1, uvA1, uvB1) && IsOnBallSurface(other, p, c2, uvA2, uvB2);
                                }
                                if (!isKept || std::any_of(out.found.begin(), out.found.end(), [&](const TwoBallPoint &o) { return Norm(o.x - p) <= PointRounding(Norm(p)); }))
                                    continue;
                                const double u = kind == TwoBallKind::sections1 ? (Norm(c1 - flat.CentreAt(0.0)) <= Norm(c1 - flat.CentreAt(flat.Length())) ? 0.0 : flat.Length())
                                                                                : flat.AlongOf(c1).value_or(0.0);
                                out.found.push_back({p, c1, c2, u});
                            }
                        }
        return out;
    }

    // the equation F = |x - c|^2 - r^2 has the gradient G = 2 (x - c) and the surface the second form -e_i . H e_j / (G . n)
    std::array<double, 3> BallSecondForm(const RollingBallSurface &s, const Vector3 &x, const Vector3 &c, const Vector3 &n, const Vector3 &e1, const Vector3 &e2) {
        const std::optional<Implicit> f = s.Ball().EquationAt(x, c);
        if (!f)
            throw std::invalid_argument("Fillet: no centre of the ball found for the point " + PointText(x));
        const double g = Dot(f->gradient, n);
        const auto form = [&](const Vector3 &a, const Vector3 &b) { return -Dot(a, f->hessian.Times(b)) / g; };
        return {form(e1, e1), form(e1, e2), form(e2, e2)};
    }


    std::vector<TwoBallReach> TwoBallReaches(const RollingBallSurface &flat, const RollingBallSurface &other) {
        const auto grown = [](BBox3 box, double by) {
            box.lo = box.lo - Vector3{by, by, by};
            box.hi = box.hi + Vector3{by, by, by};
            return box;
        };
        const double r1 = flat.Ball().Radius(), r2 = other.Ball().Radius();
        const std::vector<RollingBallSurface::CentrePiece> others = other.CentrePieces();
        std::vector<TwoBallReach> out;
        for (const RollingBallSurface::CentrePiece &p : flat.CentrePieces())
            for (const RollingBallSurface::CentrePiece &q : others) {
                const BBox3 a = grown(p.box, r1), b = grown(q.box, r2);
                if (!a.Overlaps(b, 0.0))
                    continue;
                TwoBallReach reach{a.Common(b), p.u0, p.u1};
                for (size_t k = 0; k < out.size();)
                    if (out[k].region.Overlaps(reach.region, 0.0) || (out[k].u0 <= reach.u1 && reach.u0 <= out[k].u1)) {
                        reach.region.Grow(out[k].region);
                        reach.u0 = std::min(reach.u0, out[k].u0);
                        reach.u1 = std::max(reach.u1, out[k].u1);
                        out.erase(out.begin() + (std::ptrdiff_t)k);
                        k = 0;
                    } else
                        ++k;
                out.push_back(reach);
            }
        return out;
    }

}
