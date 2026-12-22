// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/ballcut.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <variant>

#include "planex/brep/exactsplines.hpp"
#include "planex/brep/offsetmap.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/core/timer.hpp"

namespace planex2d::ssi {

    namespace {

        // a rolling-ball face's cut with a face of the five kinds, in the point p (unknowns 0 to 2) and the ball's centre c
        // (3 to 5), every equation a polynomial: the centre on both moved surfaces; p the radius from it; p - c across the
        // centre line (T = the two moved gradients' cross product, not made a unit); p on the other surface. The sixth
        // names an end: p - c along the gradient of the first or second moved surface (across T x gradient: the contact
        // point, or the ball's point opposite it; "p on that face" would be a double root, the ball touches it there), or
        // p on a further surface
        struct BallCutEquations {
            const RollingBall &ball;
            const SurfaceMap &other, &border;
            BallCutEnd end;

            size_t Unknowns() const { return 6; }
            size_t Degree(size_t e, size_t j) const {
                const size_t a = DegreeOf(ball.MovedA()), b = DegreeOf(ball.MovedB());
                const bool isPoint = j < 3;
                switch (e) {
                case 0:
                    return isPoint ? 0 : a;
                case 1:
                    return isPoint ? 0 : b;
                case 2:
                    return 2;
                case 3:
                    return isPoint ? 1 : a + b - 1;
                case 4:
                    return isPoint ? DegreeOf(other) : 0;
                default:
                    if (end == BallCutEnd::OnSurface)
                        return isPoint ? DegreeOf(border) : 0;
                    return isPoint ? 1 : a + b - 1 + (end == BallCutEnd::OnFirst ? a : b) - 1;
                }
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const Vector3 p{x[0], x[1], x[2]}, c{x[3], x[4], x[5]};
                switch (e) {
                case 0:
                    return ImplicitOf(ball.MovedA(), c).value;
                case 1:
                    return ImplicitOf(ball.MovedB(), c).value;
                case 2:
                    return Dot(p - c, p - c) - ball.Radius() * ball.Radius();
                case 4:
                    return ImplicitOf(other, p).value;
                default:
                    break;
                }
                if (e == 5 && end == BallCutEnd::OnSurface)
                    return ImplicitOf(border, p).value;
                const Vector3 ga = ImplicitOf(ball.MovedA(), c).gradient, gb = ImplicitOf(ball.MovedB(), c).gradient, along = Cross(ga, gb);
                return e == 3 ? Dot(p - c, along) : Dot(p - c, Cross(along, end == BallCutEnd::OnFirst ? ga : gb));
            }
        };

    }

    // the ends of the cut of a rolling-ball face with another face, each an isolated solution of the six equations, with
    // the point in the box lo to hi and the centre within the radius of it
    BallCutEvents BallCutEventsOf(const RollingBall &ball, const SurfaceMap &other, BallCutEnd end, const SurfaceMap &border, const Vector3 &lo,
                                  const Vector3 &hi, size_t budget) {
        const BallCutEquations equations{ball, other, border, end};
        const double r = ball.Radius();
        const BoxSearch<BallCutEquations>::Found found =
            BoxSearch<BallCutEquations>(equations, {lo.x, lo.y, lo.z, lo.x - r, lo.y - r, lo.z - r}, {hi.x, hi.y, hi.z, hi.x + r, hi.y + r, hi.z + r}).Solutions(budget);
        BallCutEvents out;
        for (const std::vector<double> &x : found.solutions)
            out.events.push_back({{x[0], x[1], x[2]}, {x[3], x[4], x[5]}});
        for (const std::vector<double> &x : found.unsettled)
            out.unsettled.push_back({{x[0], x[1], x[2]}, {x[3], x[4], x[5]}});
        out.boxes = found.boxes;
        out.isComplete = found.isComplete;
        out.emptyBy = found.emptyBy;
        out.excluded = found.excluded;
        out.halved = found.halved;
        return out;
    }

    namespace {

        // the ball's contact point p on one of its faces where it lies on a further surface, in p's three coordinates: p on
        // the face, its centre p + d n(p) on the other face moved by the radius, p on the further surface. n is the face's
        // unit normal as a polynomial: a plane's its normal, a cylinder's (y - a (y . a)) / R and a sphere's y / R about
        // their frames (exact on the surface, which the first equation holds p to); so the centre is linear in p
        struct ContactEndEquations {
            const SurfaceMap &face, &movedOther, &ending;
            double d;

            Vector3 NormalAt(const Vector3 &p) const {
                if (const PlaneMap *m = std::get_if<PlaneMap>(&face))
                    return m->frame.Normal();
                if (const CylinderMap *m = std::get_if<CylinderMap>(&face)) {
                    const Vector3 y = p - m->frame.Origin();
                    return (y - m->frame.Normal() * Dot(y, m->frame.Normal())) * (1.0 / m->radius);
                }
                const SphereMap &m = std::get<SphereMap>(face);
                return (p - m.frame.Origin()) * (1.0 / m.radius);
            }
            size_t Unknowns() const { return 3; }
            size_t Degree(size_t e, size_t) const { return DegreeOf(e == 0 ? face : e == 1 ? movedOther : ending); }
            double Value(size_t e, const std::vector<double> &x) const {
                const Vector3 p{x[0], x[1], x[2]};
                if (e == 0)
                    return ImplicitOf(face, p).value;
                if (e == 1)
                    return ImplicitOf(movedOther, p + NormalAt(p) * d).value;
                return ImplicitOf(ending, p).value;
            }
        };

        // the direction at the angle a0 + 2 atan s in a frame's plane: (cos, sin) of it as fractions over 1 + s^2
        Vector3 TurnedBy(const AxisSystem &frame, double a0, double s) {
            const double c = std::cos(a0), n = std::sin(a0), w = 1.0 / (1.0 + s * s);
            return frame.XDirection() * ((c * (1.0 - s * s) - 2.0 * n * s) * w) + frame.YDirection() * ((n * (1.0 - s * s) + 2.0 * c * s) * w);
        }

        double TimesDenominator(double value, double denominator, size_t degree) {
            for (size_t k = 0; k < degree; ++k)
                value *= denominator;
            return value;
        }

        // the contact point on a torus by its own two turns, as the tangents s and t of half their angles from u0 and v0
        // (about the axis and about the tube, radians): the point and its normal are fractions over (1 + s^2)(1 + t^2),
        // so each equation times that to its degree is a polynomial of twice its degree in s and in t. The equations: the
        // centre p + d n on the other face moved by the radius, p on the further surface
        struct TorusContactEquations {
            const TorusMap &torus;
            const SurfaceMap &movedOther, &ending;
            double d, u0, v0;

            Vector3 PointAt(double s, double t, Vector3 &normal) const {
                const Vector3 out = TurnedBy(torus.frame, u0, s);
                const double w = 1.0 / (1.0 + t * t), c = std::cos(v0), n = std::sin(v0);
                const double cosine = (c * (1.0 - t * t) - 2.0 * n * t) * w, sine = (n * (1.0 - t * t) + 2.0 * c * t) * w;
                normal = out * cosine + torus.frame.Normal() * sine;
                return torus.frame.Origin() + out * torus.majorRadius + normal * torus.minorRadius;
            }
            size_t Unknowns() const { return 2; }
            size_t Degree(size_t e, size_t) const { return 2 * DegreeOf(e == 0 ? movedOther : ending); }
            double Value(size_t e, const std::vector<double> &x) const {
                Vector3 normal;
                const Vector3 p = PointAt(x[0], x[1], normal);
                const double denominator = (1.0 + x[0] * x[0]) * (1.0 + x[1] * x[1]);
                if (e == 0)
                    return TimesDenominator(ImplicitOf(movedOther, p + normal * d).value, denominator, DegreeOf(movedOther));
                return TimesDenominator(ImplicitOf(ending, p).value, denominator, DegreeOf(ending));
            }
        };

        // the contact point on a cone by its distance l from the tip along its generating line and the tangent s of half
        // its turn from u0 about the axis: the point and its normal are fractions over 1 + s^2, linear in l
        struct ConeContactEquations {
            const ConeMap &cone;
            const SurfaceMap &movedOther, &ending;
            double d, u0;

            Vector3 PointAt(double l, double s, Vector3 &normal) const {
                const Vector3 out = TurnedBy(cone.frame, u0, s);
                const double sine = std::sin(cone.halfAngle), cosine = std::cos(cone.halfAngle);
                normal = out * cosine - cone.frame.Normal() * sine;
                return cone.frame.Origin() + (out * sine + cone.frame.Normal() * cosine) * l;
            }
            size_t Unknowns() const { return 2; }
            size_t Degree(size_t e, size_t j) const { return (j == 0 ? 1 : 2) * DegreeOf(e == 0 ? movedOther : ending); }
            double Value(size_t e, const std::vector<double> &x) const {
                Vector3 normal;
                const Vector3 p = PointAt(x[0], x[1], normal);
                const double denominator = 1.0 + x[1] * x[1];
                if (e == 0)
                    return TimesDenominator(ImplicitOf(movedOther, p + normal * d).value, denominator, DegreeOf(movedOther));
                return TimesDenominator(ImplicitOf(ending, p).value, denominator, DegreeOf(ending));
            }
        };

        // a surface known by its points and partials: a B-spline patch, its points moved by
        // dist along the normal (an offset face's base and distance; 0 for a B-spline face)
        struct ParametricSide {
            const BSplineMap *map = nullptr;
            BSplineMap::Patch patch;
            double dist = 0.0;

            bool IsRational() const { return !map->weights.empty(); }
            size_t P(size_t j) const { return j == 0 ? map->uDegree : map->vDegree; }
            size_t W(size_t j) const { return IsRational() ? P(j) : 0; }
            size_t N(size_t j) const { return IsRational() ? 4 * P(j) - 1 : 2 * P(j) - 1; }
            // the degree of P mu + c w N (or of P alone where c is 0) along U (0) or V (1)
            size_t Moved(size_t j, double c) const { return c == 0.0 ? P(j) : std::max(P(j), W(j) + N(j)); }
            BSplineMap::Lifted At(double U, double V) const { return map->LiftedAt(patch, U, V, 1); }
        };

        // the ball's contact point p on a B-spline (or offset) face where it meets a further surface, in the face's own
        // (U, V) and its normal's length mu (x[0..2]): p mu w = P mu + dist w N, the centre c = P mu + (dist + d) w N over
        // w mu. The other face moved: an equation G (G(c) (w mu)^k) or a moved B-spline face (x[3..5]: c from both sides the
        // same, c_A w_B mu_B - c_B w_A mu_A = 0, mu_B^2 = N_B . N_B); the further surface: an equation E (E(p) (w mu)^k,
        // (w)^k where p takes no move), a B-spline face (x[last two]: p w_E - P_E (w mu) = 0) or an offset face (x[last three]:
        // p w_E mu_E - (P_E mu_E + dist_E w_E N_E) (w mu) = 0, mu_E^2 = N_E . N_E); mu^2 = N . N
        struct ParametricContactEquations {
            ParametricSide a;
            double d = 0.0;
            const SurfaceMap *movedOther = nullptr;
            std::optional<ParametricSide> b;
            const SurfaceMap *ending = nullptr;
            std::optional<ParametricSide> e;

            size_t OtherAt() const { return 3; }
            size_t EndAt() const { return b ? 6 : 3; }
            bool IsEndMoved() const { return e && e->dist != 0.0; }
            size_t Unknowns() const { return EndAt() + (e ? IsEndMoved() ? 3 : 2 : 0); }
            size_t Degree(size_t eq, size_t j) const {
                const auto onA = [&](double c) { return j < 2 ? a.Moved(j, c) : j == 2 ? (c == 0.0 ? 0 : 1) : 0; };
                if (eq == 0)
                    return j < 2 ? 2 * a.N(j) : j == 2 ? 2 : 0;
                size_t at = 1;
                if (!b) {
                    if (eq == at) {
                        const size_t k = DegreeOf(*movedOther);
                        return j <= 2 ? k * onA(a.dist + d) : 0;
                    }
                    at += 1;
                } else {
                    if (eq < at + 3) {
                        if (j <= 2)
                            return j < 2 ? std::max(a.Moved(j, a.dist + d), a.W(j)) : 1;
                        if (j < 6)
                            return j < 5 ? std::max(b->Moved(j - 3, b->dist), b->W(j - 3)) : 1;
                        return 0;
                    }
                    if (eq == at + 3)
                        return j == 3 || j == 4 ? 2 * b->N(j - 3) : j == 5 ? 2 : 0;
                    at += 4;
                }
                if (!e) {
                    const size_t k = DegreeOf(*ending);
                    return j <= 2 ? k * onA(a.dist) : 0;
                }
                if (eq == at + 3)
                    return j == EndAt() || j == EndAt() + 1 ? 2 * e->N(j - EndAt()) : j == EndAt() + 2 ? 2 : 0;
                if (j <= 2)
                    return j < 2 ? std::max(a.Moved(j, a.dist), a.W(j)) : (a.dist == 0.0 ? 0 : 1);
                if (j == EndAt() + 2)
                    return 1;
                if (j >= EndAt())
                    return std::max(e->Moved(j - EndAt(), e->dist), e->W(j - EndAt()));
                return 0;
            }
            Vector3 PointOf(const std::vector<double> &x) const {
                const BSplineMap::Lifted l = a.At(x[0], x[1]);
                if (a.dist == 0.0)
                    return l.p[0] / l.w[0];
                return (l.p[0] * x[2] + l.Normal() * (a.dist * l.w[0])) / (l.w[0] * x[2]);
            }
            double Value(size_t eq, const std::vector<double> &x) const {
                const BSplineMap::Lifted none{};
                const BSplineMap::Lifted la = a.At(x[0], x[1]), lb = b ? b->At(x[3], x[4]) : none, le = e ? e->At(x[EndAt()], x[EndAt() + 1]) : none;
                return ValueOf(eq, la, x[2], lb, b ? x[5] : 0.0, le, IsEndMoved() ? x[EndAt() + 2] : 1.0);
            }
            // every equation on the grid of nodes (unknown 0 fastest): each surface once per node pair of its (U, V), in lanes
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                const auto lifted = [&](const ParametricSide &side, const std::vector<double> &us, const std::vector<double> &vs) {
                    std::vector<Vertex> at;
                    for (const double v : vs)
                        for (const double u : us)
                            at.push_back({u, v});
                    return side.map->LiftedAt(side.patch, at, 1);
                };
                const std::vector<BSplineMap::Lifted> la = lifted(a, nodes[0], nodes[1]);
                const std::vector<BSplineMap::Lifted> lb = b ? lifted(*b, nodes[3], nodes[4]) : std::vector<BSplineMap::Lifted>(1);
                const std::vector<BSplineMap::Lifted> le = e ? lifted(*e, nodes[EndAt()], nodes[EndAt() + 1]) : std::vector<BSplineMap::Lifted>(1);
                const size_t n = Unknowns(), count = Equations();
                size_t total = 1;
                for (const std::vector<double> &x : nodes)
                    total *= x.size();
                std::vector<std::vector<double>> out(count, std::vector<double>(total));
                std::vector<size_t> index(n, 0);
                for (size_t k = 0; k < total; ++k) {
                    const size_t ia = index[0] + nodes[0].size() * index[1];
                    const size_t ib = b ? index[3] + nodes[3].size() * index[4] : 0, ie = e ? index[EndAt()] + nodes[EndAt()].size() * index[EndAt() + 1] : 0;
                    for (size_t q = 0; q < count; ++q)
                        out[q][k] = ValueOf(q, la[ia], nodes[2][index[2]], lb[ib], b ? nodes[5][index[5]] : 0.0, le[ie], IsEndMoved() ? nodes[EndAt() + 2][index[EndAt() + 2]] : 1.0);
                    for (size_t j = 0; j < n && ++index[j] == nodes[j].size(); ++j)
                        index[j] = 0;
                }
                return out;
            }
            size_t Equations() const { return 1 + (b ? 4 : 1) + (e ? IsEndMoved() ? 4 : 3 : 1); }
            double ValueOf(size_t eq, const BSplineMap::Lifted &l, double mu, const BSplineMap::Lifted &m, double muB, const BSplineMap::Lifted &q, double muE) const {
                const Vector3 n = l.Normal();
                const double w = l.w[0];
                if (eq == 0)
                    return mu * mu - Dot(n, n);
                const Vector3 centre = l.p[0] * mu + n * ((a.dist + d) * w), point = a.dist == 0.0 ? l.p[0] : l.p[0] * mu + n * (a.dist * w);
                const double scale = w * mu, pointScale = a.dist == 0.0 ? w : w * mu;
                size_t at = 1;
                if (!b) {
                    if (eq == at) {
                        const size_t k = DegreeOf(*movedOther);
                        double f = ImplicitOf(*movedOther, centre * (1.0 / scale)).value;
                        for (size_t i = 0; i < k; ++i)
                            f *= scale;
                        return f;
                    }
                    at += 1;
                } else {
                    const Vector3 nb = m.Normal();
                    if (eq < at + 3) {
                        const Vector3 r = centre * (m.w[0] * muB) - (m.p[0] * muB + nb * (b->dist * m.w[0])) * scale;
                        return eq == at ? r.x : eq == at + 1 ? r.y : r.z;
                    }
                    if (eq == at + 3)
                        return muB * muB - Dot(nb, nb);
                    at += 4;
                }
                if (!e) {
                    const size_t k = DegreeOf(*ending);
                    double f = ImplicitOf(*ending, point * (1.0 / pointScale)).value;
                    for (size_t i = 0; i < k; ++i)
                        f *= pointScale;
                    return f;
                }
                const Vector3 ne = IsEndMoved() ? q.Normal() : Vector3{};
                if (eq == at + 3)
                    return muE * muE - Dot(ne, ne);
                const Vector3 r = IsEndMoved() ? point * (q.w[0] * muE) - (q.p[0] * muE + ne * (e->dist * q.w[0])) * pointScale : point * q.w[0] - q.p[0] * pointScale;
                return eq == at ? r.x : eq == at + 1 ? r.y : r.z;
            }
        };

        bool IsInBox(const Vector3 &p, const Vector3 &lo, const Vector3 &hi) {
            return lo.x <= p.x && p.x <= hi.x && lo.y <= p.y && p.y <= hi.y && lo.z <= p.z && p.z <= hi.z;
        }

    }

    // where the ball's contact line on its first face (isFirst) or its second meets a further surface, every such point in
    // the box: on a plane, a cylinder or a sphere the contact point alone is the unknown (`ContactEndEquations`); on a
    // torus or a cone, whose normal is no polynomial in the point, the face's own two parameters (`TorusContactEquations`,
    // `ConeContactEquations`), searched over a quarter turn either way of the box's middle (on the cone along its
    // generating line as far as the box reaches)
    ContactEnds ContactLineEnds(const RollingBall &ball, bool isFirst, const SurfaceMap &ending, const Vector3 &lo, const Vector3 &hi, size_t budget) {
        const SurfaceMap &face = isFirst ? ball.A() : ball.B(), &movedOther = isFirst ? ball.MovedB() : ball.MovedA();
        const double d = isFirst ? ball.TowardsA() : ball.TowardsB();
        const Vector3 middle = (lo + hi) * 0.5;
        ContactEnds out;
        // a B-spline or offset face among the three: the parametric equations per patch of
        // each B-spline surface near the box (the contact face's and the end's holding the box, the other's within the
        // radius of it); an analytic contact face there as its exact B-spline form over the box's window
        if (IsParametric(face) || IsParametric(movedOther) || IsParametric(ending)) {
            if (std::holds_alternative<NormalSweepMap>(ending) || std::holds_alternative<NormalSweepMap>(face))
                throw std::invalid_argument("Fillet: a fillet ending on a side face is not built yet");
            std::shared_ptr<const BSplineMap> converted;
            const BSplineMap *own = std::get_if<BSplineMap>(&face);
            double ownDist = 0.0;
            if (const OffsetMap *m = std::get_if<OffsetMap>(&face)) {
                own = &m->base;
                ownDist = m->distance;
            }
            if (!own) {
                const Vertex at = ToUV(face, middle);
                BBox window;
                for (int k = 0; k < 8; ++k) {
                    const Vector3 corner{k & 1 ? hi.x : lo.x, k & 2 ? hi.y : lo.y, k & 4 ? hi.z : lo.z};
                    window.Grow(NearestCopy(face, ToUV(face, corner), at));
                }
                converted = std::make_shared<const BSplineMap>(ExactBSplineOf(face, window));
                own = converted.get();
            }
            const auto near = [](const BSplineMap &m, double grow, const Vector3 &l, const Vector3 &h) {
                std::vector<BSplineMap::Patch> out;
                for (const BSplineMap::Patch &q : m.Patches()) {
                    BBox3 hull = q.hull;
                    hull.lo = hull.lo - Vector3{grow, grow, grow};
                    hull.hi = hull.hi + Vector3{grow, grow, grow};
                    BBox3 box;
                    box.Grow(l);
                    box.Grow(h);
                    if (hull.Overlaps(box, 0.0))
                        out.push_back(q);
                }
                return out;
            };
            BBox3 region;
            region.Grow(lo);
            region.Grow(hi);
            // the faces may meet in further points outside the box, tangent there too, on which a search would spend itself
            const auto allCutDown = [&](const BSplineMap *m, std::vector<BSplineMap::Patch> patches, double grow) {
                std::vector<BSplineMap::Patch> out;
                for (const BSplineMap::Patch &q : patches)
                    if (const std::optional<BSplineMap::Patch> cut = m ? PatchNear(*m, q, region, grow) : std::optional(q))
                        out.push_back(*cut);
                return out;
            };
            const OffsetMap *other = std::get_if<OffsetMap>(&movedOther);
            const OffsetMap *endMoved = std::get_if<OffsetMap>(&ending);
            const BSplineMap *end = endMoved ? &endMoved->base : std::get_if<BSplineMap>(&ending);
            const double endDist = endMoved ? endMoved->distance : 0.0, r = ball.Radius();
            const std::vector<BSplineMap::Patch> single{BSplineMap::Patch{}}, ownPatches = allCutDown(own, near(*own, std::abs(ownDist), lo, hi), std::abs(ownDist)),
                                                 otherPatches = other ? allCutDown(&other->base, near(other->base, std::abs(other->distance), lo - Vector3{r, r, r}, hi + Vector3{r, r, r}),
                                                                                   std::abs(other->distance) + 2.0 * r)
                                                                      : single,
                                                 endPatches = end ? allCutDown(end, near(*end, std::abs(endDist), lo, hi), std::abs(endDist)) : single;
            static const Timer timing("planex brep fillet contact ends parametric");
            Region timed(timing);
            out.isComplete = true;
            for (const BSplineMap::Patch &pa : ownPatches)
                for (const BSplineMap::Patch &pb : otherPatches)
                    for (const BSplineMap::Patch &pe : endPatches) {
                        ParametricContactEquations equations{{own, pa, ownDist}, d, other ? nullptr : &movedOther, std::nullopt, end ? nullptr : &ending, std::nullopt};
                        std::vector<double> from{pa.U0, pa.V0, 0.0}, to{pa.U1, pa.V1, NormalBoundOf(*own, pa)};
                        if (other) {
                            equations.b = ParametricSide{&other->base, pb, other->distance};
                            from.insert(from.end(), {pb.U0, pb.V0, 0.0});
                            to.insert(to.end(), {pb.U1, pb.V1, NormalBoundOf(other->base, pb)});
                        }
                        if (end) {
                            equations.e = ParametricSide{end, pe, endDist};
                            from.insert(from.end(), {pe.U0, pe.V0});
                            to.insert(to.end(), {pe.U1, pe.V1});
                            if (endDist != 0.0) {
                                from.push_back(0.0);
                                to.push_back(NormalBoundOf(*end, pe));
                            }
                        }
                        const BoxSearch<ParametricContactEquations>::Found found = BoxSearch<ParametricContactEquations>(equations, from, to).Solutions(budget);
                        for (const std::vector<double> &x : found.solutions)
                            if (const Vector3 p = equations.PointOf(x); IsInBox(p, lo, hi))
                                out.points.push_back(p);
                        out.boxes += found.boxes;
                        out.isComplete = out.isComplete && found.isComplete && found.unsettled.empty();
                    }
            return out;
        }
        const auto take = [&](const auto &found, const auto &pointOf) {
            for (const std::vector<double> &x : found.solutions)
                if (const Vector3 p = pointOf(x); IsInBox(p, lo, hi))
                    out.points.push_back(p);
            out.boxes = found.boxes;
            out.isComplete = found.isComplete && found.unsettled.empty();
        };
        if (const TorusMap *torus = std::get_if<TorusMap>(&face)) {
            const Vertex at = torus->ToUV(middle);
            const TorusContactEquations equations{*torus, movedOther, ending, d, at.x / (torus->majorRadius + torus->minorRadius), at.y / torus->minorRadius};
            take(BoxSearch<TorusContactEquations>(equations, {-1.0, -1.0}, {1.0, 1.0}).Solutions(budget), [&](const std::vector<double> &x) {
                Vector3 normal;
                return equations.PointAt(x[0], x[1], normal);
            });
            return out;
        }
        if (const ConeMap *cone = std::get_if<ConeMap>(&face)) {
            const double reach = Norm(hi - lo), along = Norm(middle - cone->frame.Origin());
            const ConeContactEquations equations{*cone, movedOther, ending, d, PositiveAngleOf(cone->frame.ToHV(middle))};
            take(BoxSearch<ConeContactEquations>(equations, {std::max(0.0, along - reach), -1.0}, {along + reach, 1.0}).Solutions(budget),
                 [&](const std::vector<double> &x) {
                     Vector3 normal;
                     return equations.PointAt(x[0], x[1], normal);
                 });
            return out;
        }
        const ContactEndEquations equations{face, movedOther, ending, d};
        take(BoxSearch<ContactEndEquations>(equations, {lo.x, lo.y, lo.z}, {hi.x, hi.y, hi.z}).Solutions(budget),
             [](const std::vector<double> &x) { return Vector3{x[0], x[1], x[2]}; });
        return out;
    }

    namespace {

        using Six = std::array<double, 6>;

        // the five equations' values and gradients at (p, c): the centre's rows from the moved surfaces' equations, the
        // row of (p - c) . T by T's derivative (the second derivatives across the other gradient)
        struct CutRows {
            std::array<double, 5> value;
            std::array<Six, 5> slope;
        };

        CutRows RowsAt(const RollingBall &ball, const SurfaceMap &other, const Vector3 &p, const Vector3 &c) {
            const Implicit fa = ImplicitOf(ball.MovedA(), c), fb = ImplicitOf(ball.MovedB(), c), fc = ImplicitOf(other, p);
            const Vector3 w = p - c, along = Cross(fa.gradient, fb.gradient);
            const Vector3 turned = fa.hessian.Times(Cross(fb.gradient, w)) + fb.hessian.Times(Cross(w, fa.gradient)) - along;
            const auto row = [](const Vector3 &point, const Vector3 &centre) { return Six{point.x, point.y, point.z, centre.x, centre.y, centre.z}; };
            return {{fa.value, fb.value, Dot(w, w) - ball.Radius() * ball.Radius(), Dot(w, along), fc.value},
                    {row({}, fa.gradient), row({}, fb.gradient), row(w * 2.0, w * -2.0), row(along, turned), row(fc.gradient, {})}};
        }

        // six rows' system by elimination with pivoting; none where a pivot vanishes
        std::optional<Six> Solved(std::array<Six, 6> a, Six b) {
            for (size_t col = 0; col < 6; ++col) {
                size_t pivot = col;
                for (size_t row = col + 1; row < 6; ++row)
                    if (std::abs(a[row][col]) > std::abs(a[pivot][col]))
                        pivot = row;
                if (!(std::abs(a[pivot][col]) > 0.0))
                    return std::nullopt;
                std::swap(a[pivot], a[col]);
                std::swap(b[pivot], b[col]);
                for (size_t row = 0; row < 6; ++row) {
                    if (row == col)
                        continue;
                    const double factor = a[row][col] / a[col][col];
                    for (size_t k = 0; k < 6; ++k)
                        a[row][k] -= factor * a[col][k];
                    b[row] -= factor * b[col];
                }
            }
            Six x;
            for (size_t k = 0; k < 6; ++k)
                x[k] = b[k] / a[k][k];
            return x;
        }

        // the cut's direction at (p, c): across all five gradients, a unit, turned to go along `towards`
        std::optional<Six> AlongCut(const CutRows &rows, const Six &towards) {
            std::array<Six, 6> a;
            for (size_t e = 0; e < 5; ++e)
                a[e] = rows.slope[e];
            a[5] = towards;
            const std::optional<Six> t = Solved(a, {0.0, 0.0, 0.0, 0.0, 0.0, 1.0});
            if (!t)
                return std::nullopt;
            double length = 0.0;
            for (const double x : *t)
                length += x * x;
            Six unit = *t;
            for (double &x : unit)
                x /= std::sqrt(length);
            return unit;
        }

    }

    // the cut's points from one end to another, each solved on the five equations: a step along the cut's direction, then
    // Newton back onto it within the plane across that direction; the step halved where Newton does not settle. The last
    // step lands on the end itself
    std::vector<BallCutEvents::Event> BallCutBetween(const RollingBall &ball, const SurfaceMap &other, const BallCutEvents::Event &from,
                                                     const BallCutEvents::Event &to, double step) {
        const auto six = [](const BallCutEvents::Event &e) { return Six{e.point.x, e.point.y, e.point.z, e.centre.x, e.centre.y, e.centre.z}; };
        const auto event = [](const Six &z) { return BallCutEvents::Event{{z[0], z[1], z[2]}, {z[3], z[4], z[5]}}; };
        const Six end = six(to);
        std::vector<BallCutEvents::Event> out{from};
        Six z = six(from), heading;
        for (size_t k = 0; k < 6; ++k)
            heading[k] = end[k] - z[k];
        for (int count = 0; count < 100000; ++count) {
            const std::optional<Six> along = AlongCut(RowsAt(ball, other, {z[0], z[1], z[2]}, {z[3], z[4], z[5]}), heading);
            if (!along)
                throw std::invalid_argument("a fillet face's cut has no direction at " + PointText(Vector3{z[0], z[1], z[2]}));
            double left = 0.0;
            for (size_t k = 0; k < 6; ++k)
                left += (end[k] - z[k]) * (*along)[k];
            if (left <= step) {
                out.push_back(to);
                return out;
            }
            double h = step;
            for (;; h *= 0.5) {
                if (h < 1e-6 * step)
                    throw std::invalid_argument("a fillet face's cut could not be followed past " + PointText(Vector3{z[0], z[1], z[2]}));
                Six ahead, x;
                for (size_t k = 0; k < 6; ++k)
                    x[k] = ahead[k] = z[k] + h * (*along)[k];
                bool isSettled = false;
                double previous = std::numeric_limits<double>::infinity();
                for (int round = 0; round < 12 && !isSettled; ++round) {
                    const CutRows rows = RowsAt(ball, other, {x[0], x[1], x[2]}, {x[3], x[4], x[5]});
                    std::array<Six, 6> a;
                    Six b;
                    for (size_t e = 0; e < 5; ++e) {
                        a[e] = rows.slope[e];
                        b[e] = rows.value[e];
                    }
                    a[5] = *along;
                    b[5] = 0.0;
                    for (size_t k = 0; k < 6; ++k)
                        b[5] += (x[k] - ahead[k]) * (*along)[k];
                    const std::optional<Six> move = Solved(a, b);
                    if (!move)
                        break;
                    double length = 0.0;
                    for (size_t k = 0; k < 6; ++k) {
                        x[k] -= (*move)[k];
                        length = std::max(length, std::abs((*move)[k]));
                    }
                    if (length <= 8.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(Vector3{x[0], x[1], x[2]})))
                        isSettled = true;
                    else if (length >= 0.5 * previous && round > 0)
                        break;
                    previous = length;
                }
                if (isSettled) {
                    z = x;
                    heading = *along;
                    break;
                }
            }
            out.push_back(event(z));
        }
        throw std::invalid_argument("a fillet face's cut did not reach its end");
    }

}
