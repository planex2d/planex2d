// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/timer.hpp"

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <algorithm>
#include <array>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/fittedmaps.hpp"
#include "planex/brep/plainkind.hpp"
#include "planex/brep/ssi/boxsearch.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/properties.hpp"
#include "planex/curves/edge.hpp"
#include "planex/curves/interpolate.hpp"

namespace planex2d::ssi {

    namespace {

        // a 3 x 3 system by its rows a, b, c: the x with a.x = p, b.x = q, c.x = w; none where they lie in one plane
        std::optional<Vector3> Solved(const Vector3 &a, const Vector3 &b, const Vector3 &c, double p, double q, double w) {
            const Vector3 bc = Cross(b, c), ca = Cross(c, a), ab = Cross(a, b);
            const double det = Dot(a, bc);
            if (!(det != 0.0))
                return std::nullopt;
            return (bc * p + ca * q + ab * w) * (1.0 / det);
        }

        Vector3 OnEdge(const Curve3d &curve, double t) {
            return std::visit([&](const auto &c) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, curve);
        }

    }

    // the septic piece between two points of the centre line over its own length (as the cut's fit takes its pieces'
    // lengths): the parameter's span set to the piece's length until they agree to rounding
    double PieceLength(const CutPoint &a, const CutPoint &b) {
        static constexpr std::array<double, 5> node{0.14887433898163121, 0.43339539412924719, 0.67940956829902441, 0.86506336668898451,
                                                    0.97390652851717172};
        static constexpr std::array<double, 5> weight{0.29552422471475287, 0.26926671930999636, 0.21908636251598204, 0.14945134915058059,
                                                      0.066671344308688138};
        double h = Norm(b.x - a.x);
        for (int k = 0; k < 6; ++k) {
            const Curve<double, Vector3> c = SepticHermite({a.x, b.x}, {0.0, h}, {a.tangent, b.tangent}, {a.curvature, b.curvature}, {a.third, b.third});
            double length = 0.0;
            for (size_t i = 0; i < node.size(); ++i)
                for (const double x : {-node[i], node[i]})
                    length += weight[i] * Norm(c.At(0.5 * h * (1.0 + x), 1));
            length *= 0.5 * h;
            const bool isSettled = std::abs(length - h) <= 4.0 * std::numeric_limits<double>::epsilon() * h;
            h = length;
            if (isSettled)
                break;
        }
        return h;
    }

    // the surface a point of map's reaches moved by d along the map's normal there: one of the five kinds again. A cone
    // keeps its axis and angle, its tip moves back along the axis by d over the sine of the half angle. A B-spline face
    // becomes the offset kind, an offset face the offset kind of its base by the sum
    SurfaceMap MovedBy(const SurfaceMap &map, double d) {
        return std::visit([&](auto m) -> SurfaceMap {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, BSplineMap>)
                return OffsetMap(std::move(m), d);
            else if constexpr (std::is_same_v<M, OffsetMap>)
                return OffsetMap(std::move(m.base), m.distance + d);
            else if constexpr (std::is_same_v<M, NormalSweepMap>)
                throw std::invalid_argument("a thickened surface's side face is not moved yet");
            else if constexpr (std::is_same_v<M, RollingBallMap>)
                m.surface = std::make_shared<const RollingBallSurface>(m.surface->Grown(m.surface->IsAway() ? d : -d));
            else if constexpr (std::is_same_v<M, PlaneMap>)
                m.frame.Offset(d);
            else if constexpr (std::is_same_v<M, ConeMap>)
                m.frame.Offset(-d / std::sin(m.halfAngle));
            else if constexpr (std::is_same_v<M, TorusMap>) {
                m.minorRadius += d;
                if (!(m.minorRadius > 0.0 && m.minorRadius < m.majorRadius))
                    throw std::invalid_argument("a torus moved by " + NumberText(d) + ": its tube's radius has to stay between 0 and its ring's");
            } else {
                m.radius += d;
                if (!(m.radius > 0.0))
                    throw std::invalid_argument("a surface of radius " + NumberText(m.radius - d) + " moved by " + NumberText(d) + ": nothing is left of it");
            }
            return m;
        }, map);
    }

    // nothing is left of map moved by d: its radius (a torus's tube, a fillet face's ball) down to 0 or below. Every
    // other refusal of MovedBy (a spindle torus) is no vanishing
    bool IsGone(const SurfaceMap &map, double d) {
        return std::visit([&](const auto &m) {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, RollingBallMap>)
                return !(m.surface->Ball().Radius() + (m.surface->IsAway() ? d : -d) > 0.0);
            else if constexpr (std::is_same_v<M, PlaneMap> || std::is_same_v<M, ConeMap> || std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap> ||
                               std::is_same_v<M, NormalSweepMap>)
                return false;
            else if constexpr (std::is_same_v<M, TorusMap>)
                return !(m.minorRadius + d > 0.0);
            else
                return !(m.radius + d > 0.0);
        }, map);
    }

    // the ball of radius |da| = |db| touching a and b: its centre is its contact point on a moved by da along a's normal
    // there, and on b likewise, so the centre line is the cut of the two moved surfaces
    RollingBall::RollingBall(SurfaceMap a, double da, SurfaceMap b, double db)
        : RollingBall(std::move(a), da, std::move(b), db, std::abs(da), {da < 0.0 ? -1.0 : 1.0, db < 0.0 ? -1.0 : 1.0}) {}

    RollingBall::RollingBall(SurfaceMap a, double da, SurfaceMap b, double db, double radius, const std::array<double, 2> &signs)
        : a(std::move(a)), b(std::move(b)), movedA(MovedBy(this->a, da)), movedB(MovedBy(this->b, db)), da(da), db(db), radius(radius), signs(signs) {
        if (!(radius > 0.0))
            throw std::invalid_argument("a ball of radius " + NumberText(radius) + ": nothing is left of it");
    }

    // the same centre line
    RollingBall RollingBall::Grown(double by) const {
        if (!(radius + by > 0.0))
            throw std::invalid_argument("a fillet face of radius " + NumberText(radius) + " moved by " + NumberText(by) + " towards its outside: nothing is left of it");
        RollingBall grown = *this;
        grown.radius += by;
        return grown;
    }

    std::optional<CutPoint> RollingBall::CentreNear(const Vector3 &guess, const Vector3 &direction) const {
        // a moved surface with no equation: its Newton in (u, v) stalls from a guess as far as the radius off (an edge's
        // corner); it starts from the guess moved into both faces' tangent planes moved by their moves, c = x + a n_a + b n_b
        // with (c - x_a) . n_a = da and (c - x_b) . n_b = db (x_a, x_b the guess's feet, n the unit map normals there). Two with an equation: only where the
        // search from the guess itself fails, a moved surface bent more sharply than the ball is large
        const auto fromTangentPlanes = [&]() -> std::optional<CutPoint> {
            const Vertex ua = ToUV(a, guess), ub = ToUV(b, guess);
            const Vector3 na = Normalized(Normal(a, ua)), nb = Normalized(Normal(b, ub));
            const double ra = da - Dot(guess - ToXYZ(a, ua), na), rb = db - Dot(guess - ToXYZ(b, ub), nb), c = Dot(na, nb), det = 1.0 - c * c;
            return det > 0.0 ? CutPointNear(movedA, movedB, guess + na * ((ra - c * rb) / det) + nb * ((rb - c * ra) / det), direction) : std::nullopt;
        };
        const bool isTangentFirst = IsParametric(movedA) || IsParametric(movedB);
        if (isTangentFirst)
            if (const std::optional<CutPoint> found = fromTangentPlanes())
                return found;
        const std::optional<CutPoint> found = CutPointNear(movedA, movedB, guess, direction);
        return found || isTangentFirst ? found : fromTangentPlanes();
    }

    // the centre line's point nearest x: on both moved surfaces, x - c across the line there (T = grad F_a x grad F_b, not
    // made a unit). Newton from near; the third row of its matrix is the derivative of (x - c) . T(c). Settled as
    // `CutPointNear` settles
    std::optional<CutPoint> RollingBall::CentreOf(const Vector3 &x, const Vector3 &near) const {
        static const Timer timing("planex brep rolling ball centre of");
        Region timed(timing);
        // a moved surface with no equation: along the centre line by Newton on (x - c) . t = 0,
        // whose derivative along the line's arc length is -(1 - (x - c) . k); each step's point put back on the line by
        // `CutPointNear` from its second-order guess, settled as there
        if (IsParametric(movedA) || IsParametric(movedB)) {
            std::optional<CutPoint> at = CutPointNear(movedA, movedB, near, x - near);
            double previous = std::numeric_limits<double>::infinity();
            for (int k = 0; at && k < 16; ++k) {
                const Vector3 w = x - at->x;
                const double step = Dot(w, at->tangent) / (1.0 - Dot(w, at->curvature)), length = std::abs(step);
                if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(at->x)) || length >= 0.5 * previous)
                    break;
                previous = length;
                at = CutPointNear(movedA, movedB, at->x + at->tangent * step + at->curvature * (0.5 * step * step), at->tangent);
            }
            return at;
        }
        Vector3 c = near;
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0;; ++k) {
            const Implicit fa = ImplicitOf(movedA, c), fb = ImplicitOf(movedB, c);
            const Vector3 w = x - c, along = Cross(fa.gradient, fb.gradient);
            const Vector3 third = fa.hessian.Times(Cross(fb.gradient, w)) + fb.hessian.Times(Cross(w, fa.gradient)) - along;
            const Vector3 bc = Cross(fb.gradient, third), ca = Cross(third, fa.gradient), ab = Cross(fa.gradient, fb.gradient);
            const double det = Dot(fa.gradient, bc);
            if (!(det != 0.0) || k == 16)
                return std::nullopt;
            const Vector3 step = (bc * fa.value + ca * fb.value + ab * Dot(w, along)) * (1.0 / det);
            c = c - step;
            const double length = Norm(step);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(c)) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        return CutPointNear(movedA, movedB, c, Cross(ImplicitOf(movedA, c).gradient, ImplicitOf(movedB, c).gradient));
    }

    Vector3 RollingBall::OnA(const Vector3 &centre) const { return centre - Normal(movedA, ToUV(movedA, centre)) * (signs[0] * radius); }

    Vector3 RollingBall::OnB(const Vector3 &centre) const { return centre - Normal(movedB, ToUV(movedB, centre)) * (signs[1] * radius); }

    Vector3 RollingBall::OnA(const Vector3 &centre, const std::optional<Vertex> &uv) const {
        return uv ? centre - Normal(movedA, *uv) * (signs[0] * radius) : OnA(centre);
    }

    Vector3 RollingBall::OnB(const Vector3 &centre, const std::optional<Vertex> &uv) const {
        return uv ? centre - Normal(movedB, *uv) * (signs[1] * radius) : OnB(centre);
    }

    // the angle between the directions from the centre to its two contact points
    double RollingBall::Opening(const Vector3 &centre) const {
        const Vector3 toA = OnA(centre) - centre, toB = OnB(centre) - centre;
        return std::atan2(Norm(Cross(toA, toB)), Dot(toA, toB));
    }

    // on the ball at the centre, the angle from its contact point on a (0) towards the one on b (`Opening`)
    Vector3 RollingBall::PointAt(const Vector3 &centre, double angle) const {
        const Vector3 toA = OnA(centre) - centre, toB = OnB(centre) - centre;
        const Vector3 across = Normalized(toB - toA * (Dot(toA, toB) / Dot(toA, toA))) * Radius();
        return centre + toA * std::cos(angle) + across * std::sin(angle);
    }

    // the ball's surface as an equation: |x - c|^2 - r^2 at x's nearest centre c. x - c is across the line, so the
    // gradient is 2 (x - c); the centre moves along the line's tangent t as x does, by t t^T / (1 - (x - c) . k) with k the
    // line's curvature, which gives the second derivatives
    std::optional<Implicit> RollingBall::EquationAt(const Vector3 &x, const Vector3 &near) const {
        const std::optional<CutPoint> c = CentreOf(x, near);
        if (!c)
            return std::nullopt;
        const Vector3 w = x - c->x;
        return Implicit{Dot(w, w) - radius * radius, w * 2.0,
                        Matrix3::Identity().Minus(Matrix3::Outer(c->tangent).Scaled(1.0 / (1.0 - Dot(w, c->curvature)))).Scaled(2.0)};
    }

    // the equation's third derivative along t. Its second there is 2 (t . t - a^2 / D) with a = t . T and D = 1 - (x - c) . k
    // (T, k, k' the line's tangent, curvature and third derivative at the centre c). As x moves along t the centre moves
    // along the line at the rate a / D, so a changes at (a / D) (t . k) and D at -(t . k + (a / D) (x - c) . k')
    std::optional<double> RollingBall::ThirdAlong(const Vector3 &x, const Vector3 &t, const Vector3 &near) const {
        const std::optional<CutPoint> c = CentreOf(x, near);
        if (!c)
            return std::nullopt;
        const Vector3 w = x - c->x;
        const double a = Dot(t, c->tangent), d = 1.0 - Dot(w, c->curvature), rate = a / d;
        const double da = rate * Dot(t, c->curvature), dd = -(Dot(t, c->curvature) + rate * Dot(w, c->third));
        return -2.0 * (2.0 * a * da * d - a * a * dd) / (d * d);
    }

    namespace {

        // the lines a surface can be turned about and stay as it is: its axis; a plane any line along its normal (no
        // point), a sphere any line through its centre (no direction). A ball's faces are of the five kinds: `MovedBy`
        // raises on a fillet face
        struct TurningAxis {
            std::optional<Vector3> through, along;
        };

        TurningAxis TurningAxisOf(const SurfaceMap &map) {
            return std::visit([](const auto &m) -> TurningAxis {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, RollingBallMap> || std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap> ||
                              std::is_same_v<M, NormalSweepMap>)
                    return {};
                else if constexpr (std::is_same_v<M, PlaneMap>)
                    return {std::nullopt, m.frame.Normal()};
                else if constexpr (std::is_same_v<M, SphereMap>)
                    return {m.frame.Origin(), std::nullopt};
                else
                    return {m.frame.Origin(), m.frame.Normal()};
            }, map);
        }

    }

    namespace {

        // the directions a surface can be moved along and stay as it is: a plane any across its normal, a cylinder its
        // axis; the other kinds none
        struct SlideOf {
            std::optional<Vector3> across, along;
        };

        SlideOf SlideOfMap(const SurfaceMap &map) {
            if (const PlaneMap *m = std::get_if<PlaneMap>(&map))
                return {m->frame.Normal(), std::nullopt};
            if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
                return {std::nullopt, m->frame.Normal()};
            return {};
        }

    }

    // the one direction both faces can be moved along, equal to rounding: the centre line is a straight line along it.
    // Two planes: across both normals (in the order of the ball's faces, as the centre line's tangent is); a plane and a
    // cylinder: the cylinder's axis across the plane's normal; two cylinders: parallel axes. None for any other pair
    std::optional<Vector3> RollingBall::CommonDirection() const {
        const SlideOf p = SlideOfMap(a), q = SlideOfMap(b);
        if (p.across && q.across) {
            const Vector3 both = Cross(*p.across, *q.across);
            return Norm(both) > 0.0 ? std::optional<Vector3>(Normalized(both)) : std::nullopt;
        }
        for (const auto &[x, y] : {std::pair{&p, &q}, std::pair{&q, &p}})
            if (x->along && y->across && std::abs(Dot(*x->along, *y->across)) <= PointRounding(0.0))
                return *x->along;
        if (p.along && q.along && Norm(Cross(*p.along, *q.along)) <= PointRounding(0.0))
            return *p.along;
        return std::nullopt;
    }

    // the one line both faces can be turned about, equal to rounding: no tolerance decides a face's kind. Two spheres:
    // the line through their centres; two planes: none
    std::optional<Axis> RollingBall::CommonAxis() const {
        // a B-spline or offset face is known to turn about no line (`TurningAxisOf`'s none would read as any line)
        if (IsParametric(a) || IsParametric(b))
            return std::nullopt;
        const TurningAxis p = TurningAxisOf(a), q = TurningAxisOf(b);
        const std::optional<Vector3> through = p.through ? p.through : q.through;
        std::optional<Vector3> along = p.along ? p.along : q.along;
        if (!through)
            return std::nullopt;
        if (!along) {
            if (*q.through == *p.through)
                return std::nullopt;
            along = Normalized(*q.through - *p.through);
        }
        for (const TurningAxis *t : {&p, &q}) {
            if (t->along && Norm(Cross(*t->along, *along)) > PointRounding(0.0))
                return std::nullopt;
            if (t->through && Norm(Cross(*t->through - *through, *along)) > PointRounding(Norm(*t->through) + Norm(*through)))
                return std::nullopt;
        }
        return Axis{*through, *along};
    }

    // the ball's surface as a torus: where both faces can be turned about one line the centre line is a circle about it.
    // u = 0 lies on the centre's side of that line. None where the faces share no such line or the centre lies on it (a
    // sphere); a circle no larger than the ball's is a spindle, of which a fillet uses one part
    std::optional<TorusMap> RollingBall::TorusAt(const Vector3 &centre) const {
        const std::optional<Axis> axis = CommonAxis();
        if (!axis)
            return std::nullopt;
        const Vector3 foot = axis->origin + axis->direction * Dot(centre - axis->origin, axis->direction);
        const double ring = Norm(centre - foot);
        if (!(ring > PointRounding(Norm(centre))))
            return std::nullopt;
        return TorusMap{AxisSystem(foot, axis->direction, centre - foot), ring, Radius()};
    }

    // the ball of radius r at an edge of a closed shell, between its two faces. A face lies on the left of its loops as
    // `Face::Loops` walks them in its own (u, v) (its edges as stored run either way), so from the picture's middle the
    // face runs on along the map's partials there; where that direction leaves the other face's outward side the edge is
    // an outer one (the material inside the angle) and the ball rolls in the material, else an inner one and it rolls in
    // the open
    EdgeSide SideOfEdge(const Shape3d &s, uint32_t edge) {
        const Edge3d &e = s.Edges()[edge];
        if (e.faces.size() != 2 || e.faces[0] == e.faces[1])
            throw std::invalid_argument("Fillet: edge " + std::to_string(edge) + " does not lie between two faces");
        const bool isReversedA = s.IsTurned(e.faces[0]), isReversedB = s.IsTurned(e.faces[1]);
        const Face3d &a = s.Faces()[e.faces[0]], &b = s.Faces()[e.faces[1]];
        for (const Wire &loop : a.Domain().Loops())
            for (const Edge &picture : loop.Edges()) {
                const Properties &p = PropsOf(picture);
                if (!p || !p->edge3d || *p->edge3d != edge)
                    continue;
                const Vertex uv = ExactPointAtFraction(picture, 0.5), along = TangentAtFraction(picture, 0.5);
                const SurfacePartials partials = Partials(a.Map(), uv);
                const Vector3 intoA = partials.u * -along.y + partials.v * along.x, at = a.PointAt(uv);
                const Vector3 outOfB = b.NormalAt(b.UVOf(at)) * (isReversedB ? -1.0 : 1.0);
                return {Dot(intoA, outOfB) < 0.0, isReversedA, isReversedB};
            }
        throw std::invalid_argument("Fillet: edge " + std::to_string(edge) + " has no picture on its first face");
    }

    bool &RecognisesPlainKinds() {
        static bool recognises = true;
        return recognises;
    }

    namespace {

        // the ball touches a face past its own border where the edge ends on a slanted face: each open border (none a row of poles) nearer to an
        // end than that end's reach put off by the rest of it, two of the border's knot spans at most, its polynomial going on. The old
        // surface stays the same, so a border put off without need changes no result
        BSplineMap PastBorders(const BSplineMap &map, const std::vector<BallEnd> &ends) {
            const double U0 = map.uKnots[map.uDegree], U1 = map.uKnots[map.UCount()], V0 = map.vKnots[map.vDegree], V1 = map.vKnots[map.VCount()];
            const std::vector<BSplineMap::PoleRow> rows = map.PoleRows();
            BSplineMap out = map;
            for (size_t side = 0; side < 4; ++side) {
                const bool isAlongU = side < 2, isHigh = side % 2 == 1;
                const double at = isAlongU ? map.vScale * (isHigh ? V1 : V0) : map.uScale * (isHigh ? U1 : U0);
                if ((isAlongU ? map.isVClosed : map.isUClosed) ||
                    std::any_of(rows.begin(), rows.end(), [&](const BSplineMap::PoleRow &r) { return r.isAlongU == isAlongU && r.at == at; }))
                    continue;
                double by = 0.0, needed = 0.0;
                Vertex from;
                for (const BallEnd &end : ends) {
                    const Vertex uv = map.ToUV(end.point);
                    const SurfacePartials p = map.Partials(uv);
                    if (const double x = end.reach / Norm(isAlongU ? p.v : p.u) - std::abs((isAlongU ? uv.y : uv.x) - at); x > by) {
                        by = x;
                        needed = end.reach;
                        from = uv;
                    }
                }
                if (by == 0.0)
                    continue;
                const std::vector<double> &t = isAlongU ? map.vKnots : map.uKnots;
                const size_t degree = isAlongU ? map.vDegree : map.uDegree, count = isAlongU ? map.VCount() : map.UCount();
                const double span = (isHigh ? t[count] - t[count - 1] : t[degree + 1] - t[degree]) * (isAlongU ? map.vScale : map.uScale);
                // the polynomial may slow down past the border: further, up to the two spans, until the reach is there or it turns back. Weights that
                // would fall to 0: the border stays, or where it was put last
                std::optional<BSplineMap> longer;
                double got = 0.0;
                for (double way = std::min(by, 2.0 * span);; way = std::min(1.25 * way, 2.0 * span)) {
                    try {
                        BSplineMap next = out.Extended(side, way);
                        const double end = at + (isHigh ? way : -way), reached = Norm(next.ToXYZ(isAlongU ? Vertex{from.x, end} : Vertex{end, from.y}) - map.ToXYZ(from));
                        if (!(reached > got))
                            break;
                        got = reached;
                        longer = std::move(next);
                    } catch (const std::invalid_argument &) {
                        break;
                    }
                    if (got >= needed * (1.0 - 1e-9) || way >= 2.0 * span)
                        break;
                }
                if (longer)
                    out = *longer;
            }
            return out;
        }

        // where the edges between the two faces end, with how far past it the ball may roll to end both contact lines: about its radius times
        // the cotangent of the sharpest angle the edge makes with the faces' next edges there, half as much again; at an angle under 60 degrees
        // the cotangent of half of it and a tenth more, where the ball of a mitre with that edge lies; a tenth of the radius besides
        std::vector<BallEnd> EndsOf(const Shape3d &s, uint32_t edge, double r) {
            const Edge3d &given = s.Edges()[edge];
            const auto leaving = [&](const Edge3d &e, uint32_t v) { return Normalized(e.TangentAtFraction(v == e.start ? 0.0 : 1.0)) * (v == e.start ? 1.0 : -1.0); };
            std::vector<BallEnd> out;
            for (uint32_t k = 0; k < (uint32_t)s.Edges().size(); ++k) {
                const Edge3d &e = s.Edges()[k];
                if (e.start == e.end || e.faces.size() != 2 || !std::is_permutation(e.faces.begin(), e.faces.end(), given.faces.begin()))
                    continue;
                for (const uint32_t v : {e.start, e.end}) {
                    double most = 0.0;
                    for (uint32_t j = 0; j < (uint32_t)s.Edges().size(); ++j) {
                        const Edge3d &x = s.Edges()[j];
                        if (j == k || (x.start != v && x.end != v) || std::none_of(x.faces.begin(), x.faces.end(), [&](uint32_t f) { return f == e.faces[0] || f == e.faces[1]; }))
                            continue;
                        // near -1 the edge runs on into the next, near 1 back along it (a cusp)
                        const double cosine = Dot(leaving(e, v), leaving(x, v)), sine = std::sqrt(std::max(0.0, 1.0 - cosine * cosine));
                        if (cosine > -0.97 && cosine < 0.999)
                            most = std::max(most, cosine > 0.5 ? 1.1 * (1.0 + cosine) / sine : 1.5 * std::abs(cosine) / sine);
                    }
                    out.push_back({s.Vertices()[v].point, r * (0.1 + most)});
                }
            }
            return out;
        }

    }

    std::pair<SurfaceMap, double> BallSupportOf(const SurfaceMap &map, double d, const std::vector<BallEnd> &ends) {
        if (RecognisesPlainKinds())
            if (const std::optional<PlainKind> kind = PlainKindOf(map))
                return {kind->map, kind->isTurned ? -d : d};
        if (const NormalSweepMap *m = std::get_if<NormalSweepMap>(&map)) {
            double beyond = 0.0;
            for (const BallEnd &end : ends)
                beyond = std::max(beyond, end.reach);
            return {SupportOf(*m, supportFit, beyond), d};
        }
        if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map)) {
            const BSplineMap copy = SupportOf(*m, supportFit);
            const std::optional<PlainKind> kind = RecognisesPlainKinds() ? PlainKindOf(copy) : std::nullopt;
            return kind ? std::pair{kind->map, kind->isTurned ? -d : d} : std::pair{SurfaceMap(PastBorders(copy, ends)), d};
        }
        if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
            return {PastBorders(*m, ends), d};
        if (const OffsetMap *m = std::get_if<OffsetMap>(&map))
            return {OffsetMap(PastBorders(m->base, ends), m->distance), d};
        return {map, d};
    }

    EdgeBall SmallBallAt(const Shape3d &s, uint32_t edge, double reach) {
        const Edge3d &e = s.Edges()[edge];
        const EdgeSide side = SideOfEdge(s, edge);
        const double towards = side.isOuter ? -reach : reach;
        const std::vector<BallEnd> ends = EndsOf(s, edge, reach);
        const auto [a, da] = BallSupportOf(s.Faces()[e.faces[0]].Map(), towards * (side.isReversedA ? -1.0 : 1.0), ends);
        const auto [b, db] = BallSupportOf(s.Faces()[e.faces[1]].Map(), towards * (side.isReversedB ? -1.0 : 1.0), ends);
        double share = 1.0;
        for (const SurfaceMap *map : {&a, &b})
            std::visit([&](const auto &m) {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, CylinderMap> || std::is_same_v<M, SphereMap>)
                    share = std::min(share, 0.5 * m.radius / reach);
                else if constexpr (std::is_same_v<M, TorusMap>)
                    share = std::min(share, 0.5 * std::min(m.minorRadius, m.majorRadius - m.minorRadius) / reach);
            }, *map);
        return {RollingBall(a, da * share, b, db * share), e.faces[0], e.faces[1], side.isOuter};
    }
    EdgeBall RollingBallAt(const Shape3d &s, uint32_t edge, double r) {
        const Edge3d &e = s.Edges()[edge];
        const EdgeSide side = SideOfEdge(s, edge);
        const double towards = side.isOuter ? -r : r;
        const std::vector<BallEnd> ends = EndsOf(s, edge, r);
        const auto [a, da] = BallSupportOf(s.Faces()[e.faces[0]].Map(), towards * (side.isReversedA ? -1.0 : 1.0), ends);
        const auto [b, db] = BallSupportOf(s.Faces()[e.faces[1]].Map(), towards * (side.isReversedB ? -1.0 : 1.0), ends);
        return {RollingBall(a, da, b, db), e.faces[0], e.faces[1], side.isOuter};
    }

    RollingBall &RollingBall::Translate(const Vector3 &v) {
        for (SurfaceMap *map : {&a, &b, &movedA, &movedB})
            planex2d::Translate(*map, v);
        return *this;
    }

    RollingBall &RollingBall::Move(const RigidMotion &g) {
        for (SurfaceMap *m : {&a, &b, &movedA, &movedB})
            planex2d::Move(*m, g);
        return *this;
    }

    // its two faces swapped, so that the surface's v turns
    RollingBall &RollingBall::Mirror(const AxisSystem &plane) {
        std::swap(a, b);
        std::swap(movedA, movedB);
        std::swap(da, db);
        std::swap(signs[0], signs[1]);
        for (SurfaceMap *map : {&a, &b, &movedA, &movedB})
            planex2d::Mirror(*map, plane);
        return *this;
    }

    RollingBall &RollingBall::Scale(const Vector3 &p, double s) {
        for (SurfaceMap *map : {&a, &b, &movedA, &movedB})
            planex2d::Scale(*map, p, s);
        da *= s;
        db *= s;
        radius *= s;
        return *this;
    }

    // the ball's surface between its two contact lines, as a surface with its own (u, v). centres: points of the centre
    // line in order with their derivatives along it (a closed line's last its first again). The guide through them,
    // septic pieces over the line's length, only names a place: u is the guide's parameter, and the ball there is the one
    // whose centre is the centre line's own point in the guide's normal plane at u, solved on the two faces' equations.
    // v runs across from the contact line on a (0) to the one on b (`Across`), a fixed share of the ball's opening
    // angle wherever that changes, so both contact lines are straight in (u, v)
    RollingBallSurface::RollingBallSurface(RollingBall ball, const std::vector<CutPoint> &centres, bool isClosed) : ball(std::move(ball)), isClosed(isClosed) {
        std::vector<Vector3> d1, d2, d3;
        std::vector<double> params{0.0};
        for (size_t k = 0; k < centres.size(); ++k) {
            knots.push_back(centres[k].x);
            knotUVs.push_back(centres[k].uv);
            d1.push_back(centres[k].tangent);
            d2.push_back(centres[k].curvature);
            d3.push_back(centres[k].third);
            if (k > 0)
                params.push_back(params.back() + PieceLength(centres[k - 1], centres[k]));
        }
        guide = SepticHermite(knots, params, d1, d2, d3);
        for (size_t k = 0; k + 1 < params.size(); ++k) {
            const double u = 0.5 * (params[k] + params[k + 1]);
            slack = std::max(slack, Norm(CentreAt(u) - guide.At(u)));
        }
        across = this->ball.Radius() * this->ball.Opening(knots.front());
        const Vertex middle{0.5 * params[1], 0.5 * across};
        const SurfacePartials p = PartialsAt(middle);
        isAway = Dot(Cross(p.u, p.v), PointAt(middle) - CentreAt(middle.x)) > 0.0;
    }

    // v stretched with the radius
    RollingBallSurface RollingBallSurface::Grown(double by) const {
        RollingBallSurface grown = *this;
        grown.ball = ball.Grown(by);
        grown.across = across * grown.ball.Radius() / ball.Radius();
        return grown;
    }

    // the centre line's point in the guide's normal plane at u: on both moved surfaces, its offset from the guide across
    // the guide's direction. Newton from the guide's point, settled as `CutPointNear` settles
    Vector3 RollingBallSurface::CentreAt(double u) const { return CentreOn(u).x; }

    CutPoint RollingBallSurface::CentreOn(double u) const {
        static const Timer timing("planex brep rolling ball centre at");
        Region timed(timing);
        const Vector3 g = guide.At(u), along = guide.At(u, 1);
        // a moved surface with no equation: Newton in its own (u, v), in the same plane
        if (IsParametric(ball.MovedA()) || IsParametric(ball.MovedB())) {
            // from the nearest knot's (u, v)s where known, else (or where that Newton fails) from the feet
            std::optional<CutPoint> c;
            if (!knotUVs.empty()) {
                const size_t after = (size_t)(std::lower_bound(guide.params.begin(), guide.params.end(), u) - guide.params.begin());
                const size_t k = after == 0 ? 0 : after >= guide.params.size() || u - guide.params[after - 1] < guide.params[after] - u ? after - 1 : after;
                if (knotUVs[k][0] || knotUVs[k][1])
                    c = CutPointInPlane(ball.MovedA(), ball.MovedB(), g, along, along, knotUVs[k]);
            }
            if (!c)
                c = CutPointInPlane(ball.MovedA(), ball.MovedB(), g, along, along);
            if (!c)
                throw std::invalid_argument("Fillet: the ball's two faces touch along its centre line near " + PointText(g));
            return *c;
        }
        Vector3 c = g;
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0; k < 16; ++k) {
            const Implicit fa = ImplicitOf(ball.MovedA(), c), fb = ImplicitOf(ball.MovedB(), c);
            const std::optional<Vector3> step = Solved(fa.gradient, fb.gradient, along, fa.value, fb.value, Dot(c - g, along));
            if (!step)
                throw std::invalid_argument("Fillet: the ball's two faces touch along its centre line near " + PointText(g));
            c = c - *step;
            const double length = Norm(*step);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(c)) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        return CutPoint{c};
    }

    RollingBallSurface::Section RollingBallSurface::SectionAt(double u) const {
        static const Timer timing("planex brep rolling ball section");
        Region timed(timing);
        const CutPoint at = CentreOn(u);
        const Vector3 c = at.x, toA = ball.OnA(c, at.uv[0]) - c, toB = ball.OnB(c, at.uv[1]) - c;
        return {c, toA, toB, std::atan2(Norm(Cross(toA, toB)), Dot(toA, toB)), at.uv};
    }

    // between the two contact directions by their angle's share (v over `Across`): sin((1 - f) w) / sin w of the one to a
    // and sin(f w) / sin w of the one to b, w the opening
    Vector3 RollingBallSurface::PointAt(const Vertex &uv) const {
        const Section s = SectionAt(uv.x);
        const double f = uv.y / across, sine = std::sin(s.opening);
        return s.centre + s.toA * (std::sin((1.0 - f) * s.opening) / sine) + s.toB * (std::sin(f * s.opening) / sine);
    }

    // along the partials' cross product, as every map's: away from the centre where `IsAway`, else towards it
    Vector3 RollingBallSurface::NormalAt(const Vertex &uv) const {
        const Section s = SectionAt(uv.x);
        const double f = uv.y / across, sine = std::sin(s.opening);
        return (s.toA * (std::sin((1.0 - f) * s.opening) / sine) + s.toB * (std::sin(f * s.opening) / sine)) * ((isAway ? 1.0 : -1.0) / ball.Radius());
    }

    // the first partials, exact: along u the centre moves along its line at the rate the guide's normal plane sweeps it,
    // each contact direction turns as its face's normal does along that move (the equation's second derivatives across
    // its gradient), and the opening follows from their product. The second and third partials are not worked out: not
    // finite, so that nothing takes them for numbers (a cut's picture on this surface needs them)
    SurfacePartials RollingBallSurface::PartialsAt(const Vertex &uv) const {
        static const Timer timing("planex brep rolling ball partials");
        Region timed(timing);
        const Section s = SectionAt(uv.x);
        const Vector3 g = guide.At(uv.x), g1 = guide.At(uv.x, 1), g2 = guide.At(uv.x, 2);
        Vector3 toA1, toB1, moved;
        if (IsParametric(ball.MovedA()) || IsParametric(ball.MovedB())) {
            // a surface with no equation: its unit normal at the contact's (u, v) and the normal's turn along a direction d
            // in the tangent plane (d = S_u a + S_v b): (N_d - n (n . N_d)) / |N|, N_d = S_ud x S_v + S_u x S_vd
            const auto normalOf = [&](const SurfaceMap &map, const std::optional<Vertex> &uv) {
                const SurfacePartials p = Partials(map, uv ? *uv : ToUV(map, s.centre));
                return std::pair{Normalized(Cross(p.u, p.v)), p};
            };
            const auto [na, pa] = normalOf(ball.MovedA(), s.uv[0]);
            const auto [nb, pb] = normalOf(ball.MovedB(), s.uv[1]);
            Vector3 along = Normalized(Cross(na, nb));
            if (Dot(along, g1) < 0.0)
                along = -along;
            moved = along * ((Dot(g1, g1) - Dot(s.centre - g, g2)) / Dot(along, g1));
            const auto turned = [&](const Vector3 &n, const SurfacePartials &p, const Vector3 &to) {
                const double e = Dot(p.u, p.u), f = Dot(p.u, p.v), h = Dot(p.v, p.v), det = e * h - f * f;
                const double a = (h * Dot(p.u, moved) - f * Dot(p.v, moved)) / det, b = (e * Dot(p.v, moved) - f * Dot(p.u, moved)) / det;
                const Vector3 big = Cross(p.u, p.v), bent = Cross(p.uu * a + p.uv * b, p.v) + Cross(p.u, p.uv * a + p.vv * b);
                return (bent - n * Dot(n, bent)) * ((Dot(to, n) < 0.0 ? -Norm(to) : Norm(to)) / Norm(big));
            };
            toA1 = turned(na, pa, s.toA);
            toB1 = turned(nb, pb, s.toB);
        } else {
            const Implicit fa = ImplicitOf(ball.MovedA(), s.centre), fb = ImplicitOf(ball.MovedB(), s.centre);
            Vector3 along = Normalized(Cross(fa.gradient, fb.gradient));
            if (Dot(along, g1) < 0.0)
                along = -along;
            moved = along * ((Dot(g1, g1) - Dot(s.centre - g, g2)) / Dot(along, g1));
            const auto turned = [&](const Implicit &f, const Vector3 &to) {
                const Vector3 unit = f.gradient * (1.0 / Norm(f.gradient)), bent = f.hessian.Times(moved) * (1.0 / Norm(f.gradient));
                return (bent - unit * Dot(unit, bent)) * (Dot(to, unit) < 0.0 ? -Norm(to) : Norm(to));
            };
            toA1 = turned(fa, s.toA);
            toB1 = turned(fb, s.toB);
        }
        const double r2 = ball.Radius() * ball.Radius(), w = s.opening, sine = std::sin(w), cosine = std::cos(w), f = uv.y / across;
        const double w1 = -(Dot(toA1, s.toB) + Dot(s.toA, toB1)) / (r2 * sine);
        const double shareA = std::sin((1.0 - f) * w) / sine, shareB = std::sin(f * w) / sine;
        const double shareAw = ((1.0 - f) * std::cos((1.0 - f) * w) * sine - std::sin((1.0 - f) * w) * cosine) / (sine * sine);
        const double shareBw = (f * std::cos(f * w) * sine - std::sin(f * w) * cosine) / (sine * sine);
        const Vector3 none{std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
        return {moved + toA1 * shareA + toB1 * shareB + (s.toA * shareAw + s.toB * shareBw) * w1,
                (s.toB * std::cos(f * w) - s.toA * std::cos((1.0 - f) * w)) * (w / (sine * across)), none, none, none, none, none, none, none};
    }

    // S - c turns with v at the rate opening / across, k: S_vv = -k^2 (S - c), S_vvv = -k^2 S_v. Along u by differences of five places h apart,
    // beside an open line's ends moved inwards
    SurfacePartials RollingBallSurface::AllPartialsAt(const Vertex &uv) const {
        SurfacePartials p = PartialsAt(uv);
        const double h = 1e-3 * ball.Radius(), last = guide.Last(), c = isClosed ? uv.x : std::clamp(uv.x, 2.0 * h, last - 2.0 * h);
        struct Place {
            Vector3 u, v, vv;
        };
        const auto at = [&](double u) {
            const Vertex x{isClosed ? u - last * std::floor(u / last) : u, uv.y};
            const SurfacePartials q = PartialsAt(x);
            const double k = SectionAt(x.x).opening / across;
            return Place{q.u, q.v, (PointAt(x) - CentreAt(x.x)) * (-k * k)};
        };
        const std::array<Place, 5> near{at(c - 2.0 * h), at(c - h), at(c), at(c + h), at(c + 2.0 * h)};
        const auto once = [&](Vector3 Place::*x) { return ((near[3].*x - near[1].*x) * 8.0 - (near[4].*x - near[0].*x)) * (1.0 / (12.0 * h)); };
        const auto twice = [&](Vector3 Place::*x) { return ((near[3].*x + near[1].*x) * 16.0 - near[4].*x - near[0].*x - near[2].*x * 30.0) * (1.0 / (12.0 * h * h)); };
        const double k = SectionAt(uv.x).opening / across;
        p.uu = once(&Place::u);
        p.uv = once(&Place::v);
        p.vv = (PointAt(uv) - CentreAt(uv.x)) * (-k * k);
        p.uuu = twice(&Place::u);
        p.uuv = twice(&Place::v);
        p.uvv = once(&Place::vv);
        p.vvv = p.v * (-k * k);
        return p;
    }

    size_t RollingBallSurface::NearestKnot(const Vector3 &p) const {
        size_t nearest = 0;
        for (size_t k = 1; k < knots.size(); ++k)
            if (Norm(knots[k] - p) < Norm(knots[nearest] - p))
                nearest = k;
        return nearest;
    }

    // p on the surface: its centre from the nearest of the guide's knots, the u whose normal plane holds that centre
    // (Newton on (c - g(u)) . g'(u), a closed guide's u within its turn: its first knot is its last), its angle from the contact direction on a as the opening's share
    Vertex RollingBallSurface::UVOf(const Vector3 &p) const {
        static const Timer timing("planex brep rolling ball uv of");
        Region timed(timing);
        const size_t nearest = NearestKnot(p);
        const std::optional<CutPoint> c = ball.CentreOf(p, knots[nearest]);
        if (!c)
            throw std::invalid_argument("Fillet: no centre of the ball found for the point " + PointText(p));
        double u = guide.params[nearest];
        for (int k = 0; k < 30; ++k) {
            const Vector3 off = c->x - guide.At(u), g1 = guide.At(u, 1);
            const double step = Dot(off, g1) / (Dot(g1, g1) - Dot(off, guide.At(u, 2)));
            u = isClosed ? u + step - guide.Last() * std::floor((u + step) / guide.Last()) : std::clamp(u + step, 0.0, guide.Last());
            if (std::abs(step) <= 4.0 * std::numeric_limits<double>::epsilon() * guide.Last())
                break;
        }
        const Section s = SectionAt(u);
        const Vector3 to = p - s.centre, acrossA = s.toB - s.toA * (Dot(s.toA, s.toB) / Dot(s.toA, s.toA));
        return {u, across * std::atan2(Dot(to, acrossA) / Norm(acrossA), Dot(to, s.toA) / Norm(s.toA)) / s.opening};
    }

    // the ball's equation at x, its centre searched from the nearest of the guide's knots
    Implicit RollingBallSurface::EquationAt(const Vector3 &x) const {
        const std::optional<Implicit> f = ball.EquationAt(x, knots[NearestKnot(x)]);
        if (!f)
            throw std::invalid_argument("Fillet: no centre of the ball found for the point " + PointText(x));
        return *f;
    }

    double RollingBallSurface::ThirdAlong(const Vector3 &x, const Vector3 &t) const {
        const std::optional<double> third = ball.ThirdAlong(x, t, knots[NearestKnot(x)]);
        if (!third)
            throw std::invalid_argument("Fillet: no centre of the ball found for the point " + PointText(x));
        return *third;
    }

    // holds the surface: every point of it lies the radius from the centre line, the centre line within `slack` of the
    // guide (measured half way between its knots), and the guide within its pieces' Bezier points
    BBox3 RollingBallSurface::Box() const {
        BBox3 box = CentreBox();
        const double reach = ball.Radius();
        box.lo = box.lo - Vector3{reach, reach, reach};
        box.hi = box.hi + Vector3{reach, reach, reach};
        return box;
    }

    BBox3 RollingBallSurface::CentreBox() const {
        BBox3 box;
        for (const Vector3 &p : guide.poles)
            box.Grow(p);
        const double reach = 2.0 * slack;
        box.lo = box.lo - Vector3{reach, reach, reach};
        box.hi = box.hi + Vector3{reach, reach, reach};
        return box;
    }

    // a piece's poles those of its knot span
    std::vector<RollingBallSurface::CentrePiece> RollingBallSurface::CentrePieces() const {
        std::vector<CentrePiece> out;
        const double reach = 2.0 * slack;
        for (size_t j = guide.degree; j < guide.poles.size(); ++j) {
            if (!(guide.knots[j] < guide.knots[j + 1]))
                continue;
            CentrePiece piece{{}, guide.knots[j], guide.knots[j + 1]};
            for (size_t k = j - guide.degree; k <= j; ++k)
                piece.box.Grow(guide.poles[k]);
            piece.box.lo = piece.box.lo - Vector3{reach, reach, reach};
            piece.box.hi = piece.box.hi + Vector3{reach, reach, reach};
            out.push_back(piece);
        }
        return out;
    }

    // an open line's Newton held to its ends: c beyond one where the step still points out there
    std::optional<double> RollingBallSurface::AlongOf(const Vector3 &c) const {
        const size_t nearest = NearestKnot(c);
        const double last = guide.Last();
        double u = guide.params[nearest];
        for (int k = 0; k < 30; ++k) {
            const Vector3 off = c - guide.At(u), g1 = guide.At(u, 1);
            const double step = Dot(off, g1) / (Dot(g1, g1) - Dot(off, guide.At(u, 2)));
            u = isClosed ? u + step - last * std::floor((u + step) / last) : std::clamp(u + step, 0.0, last);
            if (std::abs(step) <= 4.0 * std::numeric_limits<double>::epsilon() * last)
                break;
        }
        if (!isClosed && (u == 0.0 || u == last) && Dot(c - guide.At(u), guide.At(u, 1)) * (u == 0.0 ? -1.0 : 1.0) > 0.0)
            return std::nullopt;
        if (!(Norm(c - CentreAt(u)) <= 1e-6 * (ball.Radius() + Norm(c))))
            return std::nullopt;
        return u;
    }

    RollingBallSurface &RollingBallSurface::Translate(const Vector3 &v) {
        ball.Translate(v);
        for (Vector3 &p : guide.poles)
            p = p + v;
        for (Vector3 &p : knots)
            p = p + v;
        return *this;
    }

    // the centres' (u, v) on the moved faces stay
    RollingBallSurface &RollingBallSurface::Move(const RigidMotion &g) {
        ball.Move(g);
        for (Vector3 &p : guide.poles)
            p = g.Point(p);
        for (Vector3 &p : knots)
            p = g.Point(p);
        return *this;
    }

    // u along the same centre line; v from the other face (`RollingBall::Mirror`), so the normal stays along the partials'
    // product and on the same side of the centre
    RollingBallSurface &RollingBallSurface::Mirror(const AxisSystem &plane) {
        ball.Mirror(plane);
        knotUVs.clear();
        for (Vector3 &p : guide.poles)
            p = plane.Origin() + Mirrored(p - plane.Origin(), plane.Normal());
        for (Vector3 &p : knots)
            p = plane.Origin() + Mirrored(p - plane.Origin(), plane.Normal());
        return *this;
    }

    // u is a length along the guide: its knots and parameters scale with it
    RollingBallSurface &RollingBallSurface::Scale(const Vector3 &p, double s) {
        ball.Scale(p, s);
        knotUVs.clear();
        for (Vector3 &q : guide.poles)
            q = p + (q - p) * s;
        for (double &k : guide.knots)
            k *= s;
        for (double &k : guide.params)
            k *= s;
        for (Vector3 &q : knots)
            q = p + (q - p) * s;
        across *= s;
        slack *= s;
        return *this;
    }

    RollingBallSurface RollingBallSurfaceAlong(const Shape3d &s, uint32_t edge, double r, int pieces) {
        const Edge3d &e = s.Edges()[edge];
        return RollingBallSurfaceAlong(s, RollingBallAt(s, edge, r), {edge}, {e.start, e.end}, pieces);
    }

    // the centre line's points opposite the edges' at even fractions, each solved from its edge point; a closed chain's line
    // closed
    RollingBallSurface RollingBallSurfaceAlong(const Shape3d &s, const EdgeBall &at, const std::vector<uint32_t> &edges, const std::vector<uint32_t> &vertices, int pieces) {
        const bool isClosed = vertices.front() == vertices.back();
        std::vector<CutPoint> centres;
        for (size_t i = 0; i < edges.size(); ++i) {
            const Edge3d &e = s.Edges()[edges[i]];
            const bool isForward = e.start == vertices[i];
            for (int k = i == 0 ? 0 : 1; k <= pieces; ++k) {
                if (isClosed && i + 1 == edges.size() && k == pieces) {
                    centres.push_back(centres.front());
                    break;
                }
                const auto pointAt = [&](double t) { return OnEdge(e.curve, isForward ? t : 1.0 - t); };
                const double t = (double)k / (double)pieces;
                const Vector3 p = pointAt(t), ahead = pointAt(t + (k == pieces ? -0.25 : 0.25) / (double)pieces);
                const std::optional<CutPoint> c = at.ball.CentreNear(p, (ahead - p) * (k == pieces ? -1.0 : 1.0));
                if (!c)
                    throw std::invalid_argument("Fillet: no ball of radius " + NumberText(at.ball.Radius()) + " touches both faces of edge " + std::to_string(edges[i]) +
                                                " near " + PointText(p));
                centres.push_back(*c);
            }
        }
        return RollingBallSurface(at.ball, centres, isClosed);
    }

    namespace {

        // the surfaces' equations in a point's three coordinates: a plane's of degree 1, a torus's 4, the others' 2
        struct SurfaceEquations {
            const std::vector<SurfaceMap> &maps;

            size_t Unknowns() const { return 3; }
            size_t Degree(size_t e, size_t) const { return DegreeOf(maps[e]); }
            double Value(size_t e, const std::vector<double> &x) const { return ImplicitOf(maps[e], Vector3{x[0], x[1], x[2]}).value; }
        };

        // the centre c (x[0..2]) on three moved surfaces: one of the five kinds by its equation F(c); a moved B-spline face
        // (an offset map) by its base patch's (U, V) and the normal's length mu, three unknowns more: c w mu = P mu + d w N
        // (N the homogeneous normal (w P_U - w_U P) x (w P_V - w_V P)) and mu^2 = N . N
        struct ParametricBallEquations {
            struct Side {
                const SurfaceMap *map = nullptr;
                const OffsetMap *moved = nullptr;
                BSplineMap::Patch patch;
                size_t equation = 0, unknown = 0;
            };
            std::vector<Side> sides;
            size_t n = 3;

            size_t Unknowns() const { return n; }
            const Side &SideOf(size_t e) const {
                size_t k = 0;
                while (k + 1 < sides.size() && sides[k + 1].equation <= e)
                    ++k;
                return sides[k];
            }
            size_t Degree(size_t e, size_t j) const {
                const Side &side = SideOf(e);
                if (!side.moved)
                    return j < 3 ? DegreeOf(*side.map) : 0;
                const BSplineMap &b = side.moved->base;
                if (j < 3)
                    return e - side.equation < 3 ? 1 : 0;
                if (j < side.unknown || j >= side.unknown + 3)
                    return 0;
                const bool isRational = !b.weights.empty();
                const size_t p = j == side.unknown ? b.uDegree : b.vDegree, w = isRational ? p : 0, normal = isRational ? 4 * p - 1 : 2 * p - 1;
                if (e - side.equation == 3)
                    return j == side.unknown + 2 ? 2 : 2 * normal;
                return j == side.unknown + 2 ? 1 : std::max({p, w + normal, w});
            }
            double Value(size_t e, const std::vector<double> &x) const {
                const Side &side = SideOf(e);
                const Vector3 c{x[0], x[1], x[2]};
                if (!side.moved)
                    return ImplicitOf(*side.map, c).value;
                const double U = x[side.unknown], V = x[side.unknown + 1], mu = x[side.unknown + 2];
                const BSplineMap::Lifted l = side.moved->base.LiftedAt(side.patch, U, V, 1);
                const Vector3 normal = l.Normal();
                if (e - side.equation == 3)
                    return mu * mu - Dot(normal, normal);
                const Vector3 gap = c * (l.w[0] * mu) - l.p[0] * mu - normal * (side.moved->distance * l.w[0]);
                const size_t i = e - side.equation;
                return i == 0 ? gap.x : i == 1 ? gap.y : gap.z;
            }
            // every equation on the grid of nodes (unknown 0 fastest): each face's equation once per centre, each moved
            // B-spline face once per node pair of its (U, V), in lanes
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                const size_t count = sides.back().equation + (sides.back().moved ? 4 : 1);
                size_t total = 1;
                for (const std::vector<double> &x : nodes)
                    total *= x.size();
                const size_t nc = nodes[0].size() * nodes[1].size() * nodes[2].size();
                std::vector<std::vector<double>> implicit(sides.size());
                std::vector<std::vector<BSplineMap::Lifted>> at(sides.size());
                for (size_t k = 0; k < sides.size(); ++k) {
                    const Side &side = sides[k];
                    if (!side.moved) {
                        for (size_t i = 0; i < nc; ++i) {
                            const size_t ix = i % nodes[0].size(), iy = i / nodes[0].size() % nodes[1].size(), iz = i / (nodes[0].size() * nodes[1].size());
                            implicit[k].push_back(ImplicitOf(*side.map, Vector3{nodes[0][ix], nodes[1][iy], nodes[2][iz]}).value);
                        }
                        continue;
                    }
                    std::vector<Vertex> uv;
                    for (const double V : nodes[side.unknown + 1])
                        for (const double U : nodes[side.unknown])
                            uv.push_back({U, V});
                    at[k] = side.moved->base.LiftedAt(side.patch, uv, 1);
                }
                std::vector<std::vector<double>> out(count, std::vector<double>(total));
                std::vector<size_t> index(nodes.size(), 0);
                for (size_t q = 0; q < total; ++q) {
                    const size_t ic = index[0] + nodes[0].size() * (index[1] + nodes[1].size() * index[2]);
                    const Vector3 c{nodes[0][index[0]], nodes[1][index[1]], nodes[2][index[2]]};
                    for (size_t k = 0; k < sides.size(); ++k) {
                        const Side &side = sides[k];
                        if (!side.moved) {
                            out[side.equation][q] = implicit[k][ic];
                            continue;
                        }
                        const BSplineMap::Lifted &l = at[k][index[side.unknown] + nodes[side.unknown].size() * index[side.unknown + 1]];
                        const double mu = nodes[side.unknown + 2][index[side.unknown + 2]];
                        const Vector3 normal = l.Normal();
                        const Vector3 gap = c * (l.w[0] * mu) - l.p[0] * mu - normal * (side.moved->distance * l.w[0]);
                        out[side.equation][q] = gap.x;
                        out[side.equation + 1][q] = gap.y;
                        out[side.equation + 2][q] = gap.z;
                        out[side.equation + 3][q] = mu * mu - Dot(normal, normal);
                    }
                    for (size_t j = 0; j < nodes.size() && ++index[j] == nodes[j].size(); ++j)
                        index[j] = 0;
                }
                return out;
            }
        };

    }

    // by halving: a rectangle's points lie within half its diagonal of its middle's (the picture's scales let nothing stretch; twice that, for
    // the part of a longer surface past its old border)
    std::optional<BSplineMap::Patch> PatchNear(const BSplineMap &map, BSplineMap::Patch patch, const BBox3 &box, double grow) {
        std::vector<std::array<double, 4>> open{{patch.U0, patch.U1, patch.V0, patch.V1}};
        for (int depth = 0; depth < 10; ++depth) {
            std::vector<std::array<double, 4>> kept;
            for (const auto &[u0, u1, v0, v1] : open) {
                const double um = 0.5 * (u0 + u1), vm = 0.5 * (v0 + v1), du = map.uScale * (u1 - u0), dv = map.vScale * (v1 - v0);
                const Vector3 x = map.ToXYZ({map.uScale * um, map.vScale * vm});
                const Vector3 off{std::max({box.lo.x - x.x, x.x - box.hi.x, 0.0}), std::max({box.lo.y - x.y, x.y - box.hi.y, 0.0}), std::max({box.lo.z - x.z, x.z - box.hi.z, 0.0})};
                if (Norm(off) > grow + std::sqrt(du * du + dv * dv))
                    continue;
                if (du >= dv) {
                    kept.push_back({u0, um, v0, v1});
                    kept.push_back({um, u1, v0, v1});
                } else {
                    kept.push_back({u0, u1, v0, vm});
                    kept.push_back({u0, u1, vm, v1});
                }
            }
            open = std::move(kept);
        }
        if (open.empty())
            return std::nullopt;
        std::tie(patch.U0, patch.U1, patch.V0, patch.V1) = std::tuple(open[0][0], open[0][1], open[0][2], open[0][3]);
        for (const auto &[u0, u1, v0, v1] : open) {
            patch.U0 = std::min(patch.U0, u0);
            patch.U1 = std::max(patch.U1, u1);
            patch.V0 = std::min(patch.V0, v0);
            patch.V1 = std::max(patch.V1, v1);
        }
        return patch;
    }

    // every point of a box on all three surfaces: with each a face's surface moved by the radius, the centres of the
    // balls touching the three faces (the one-radius corner's ball among them)
    BallCentres CommonBalls(const std::vector<SurfaceMap> &moved, const Vector3 &lo, const Vector3 &hi, size_t budget) {
        if (moved.size() != 3)
            throw std::invalid_argument("three surfaces fix a ball's centre, not " + std::to_string(moved.size()));
        BallCentres out;
        // a moved B-spline face among them: per combination of its base's patches
        // whose hulls, grown by the distance, meet the box; each centre found once
        if (std::ranges::any_of(moved, [](const SurfaceMap &m) { return std::holds_alternative<OffsetMap>(m); })) {
            if (std::ranges::any_of(moved, [](const SurfaceMap &m) { return IsParametric(m) && !std::holds_alternative<OffsetMap>(m); }))
                throw std::invalid_argument("Fillet: a corner on a thickened surface's side face is not built yet");
            BBox3 box;
            box.Grow(lo);
            box.Grow(hi);
            std::vector<std::vector<BSplineMap::Patch>> near(3);
            for (size_t k = 0; k < 3; ++k)
                if (const OffsetMap *m = std::get_if<OffsetMap>(&moved[k]))
                    for (const BSplineMap::Patch &q : m->base.Patches()) {
                        BBox3 hull = q.hull;
                        const double d = std::abs(m->distance);
                        hull.lo = hull.lo - Vector3{d, d, d};
                        hull.hi = hull.hi + Vector3{d, d, d};
                        if (hull.Overlaps(box, 0.0))
                            if (const std::optional<BSplineMap::Patch> cut = PatchNear(m->base, q, box, d))
                                near[k].push_back(*cut);
                    }
                else
                    near[k].push_back(BSplineMap::Patch{});
            out.isComplete = true;
            for (const BSplineMap::Patch &p0 : near[0])
                for (const BSplineMap::Patch &p1 : near[1])
                    for (const BSplineMap::Patch &p2 : near[2]) {
                        ParametricBallEquations equations;
                        std::vector<double> from{lo.x, lo.y, lo.z}, to{hi.x, hi.y, hi.z};
                        size_t e = 0;
                        for (const auto &[map, patch] : {std::pair{&moved[0], &p0}, std::pair{&moved[1], &p1}, std::pair{&moved[2], &p2}}) {
                            const OffsetMap *m = std::get_if<OffsetMap>(map);
                            equations.sides.push_back({map, m, *patch, e, equations.n});
                            if (m) {
                                from.insert(from.end(), {patch->U0, patch->V0, 0.0});
                                to.insert(to.end(), {patch->U1, patch->V1, NormalBoundOf(m->base, *patch)});
                                equations.n += 3;
                            }
                            e += m ? 4 : 1;
                        }
                        const BoxSearch<ParametricBallEquations>::Found found = BoxSearch<ParametricBallEquations>(equations, from, to).Solutions(budget);
                        for (const std::vector<double> &x : found.solutions) {
                            const Vector3 c{x[0], x[1], x[2]};
                            if (std::ranges::none_of(out.centres, [&](const Vector3 &o) { return Norm(o - c) <= PointRounding(Norm(c)); }))
                                out.centres.push_back(c);
                        }
                        for (const std::vector<double> &x : found.unsettled)
                            out.unsettled.push_back({x[0], x[1], x[2]});
                        out.boxes += found.boxes;
                        out.isComplete = out.isComplete && found.isComplete;
                    }
            return out;
        }
        const SurfaceEquations equations{moved};
        const BoxSearch<SurfaceEquations>::Found found = BoxSearch<SurfaceEquations>(equations, {lo.x, lo.y, lo.z}, {hi.x, hi.y, hi.z}).Solutions(budget);
        for (const std::vector<double> &x : found.solutions)
            out.centres.push_back({x[0], x[1], x[2]});
        for (const std::vector<double> &x : found.unsettled)
            out.unsettled.push_back({x[0], x[1], x[2]});
        out.boxes = found.boxes;
        out.isComplete = found.isComplete;
        return out;
    }

}
