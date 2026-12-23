// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/face3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <variant>
#include <vector>

#include "planex/brep/edge3d.hpp"
#include "planex/brep/freespline3d.hpp"
#include "planex/brep/ssi/ballcrossings.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vector3.hpp"
#include "planex/shape/hull.hpp"
#include "planex/shape/measure.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        const std::array<Vector3, 3> axes{Vector3{1.0, 0.0, 0.0}, Vector3{0.0, 1.0, 0.0}, Vector3{0.0, 0.0, 1.0}};

        // a plane's arc from the arc itself: the farthest point along a direction of the plane, where its sweep holds it
        BBox3 PlaneArcBox(const AxisSystem &frame, const Arc &arc) {
            BBox3 box;
            box.Grow(frame.ToXYZ(arc.Start()));
            box.Grow(frame.ToXYZ(arc.End()));
            for (const Vector3 &axis : axes)
                for (const double side : {-1.0, 1.0}) {
                    const Vertex d{side * Dot(axis, frame.XDirection()), side * Dot(axis, frame.YDirection())};
                    if (const double length = Norm(d); length > 0.0)
                        if (const Vertex far = arc.Center() + d * (arc.Radius() / length); arc.IsInSweep(far))
                            box.Grow(frame.ToXYZ(arc.NearestPoint(far)));
                }
            return box;
        }

        // where a ray over [0, far] runs in a box, from and to; the box wider by a hundredth of itself: it only leaves out what is far off
        std::optional<std::array<double, 2>> StretchIn(const BBox3 &box, const Vector3 &origin, const Vector3 &direction, double far) {
            const double margin = 0.01 * Norm(box.hi - box.lo) + Tol(Norm(origin));
            std::array<double, 2> out{0.0, far};
            for (const Vector3 &axis : axes) {
                const double d = Dot(axis, direction), below = Dot(axis, box.lo - origin) - margin, above = Dot(axis, box.hi - origin) + margin;
                if (d == 0.0) {
                    if (below > 0.0 || above < 0.0)
                        return std::nullopt;
                    continue;
                }
                out = {std::max(out[0], std::min(below / d, above / d)), std::min(out[1], std::max(below / d, above / d))};
            }
            return out[0] < out[1] ? std::optional(out) : std::nullopt;
        }

        // the picture's box where it is a line or a circle's arc in space, as the 2D curves find theirs: a plane's lines,
        // arcs and circles; a cylinder's and a cone's rulings and circles about the axis; a sphere's parallels and
        // meridians; a torus's two families of circles. None for any other picture
        std::optional<BBox3> BoxInSpace(const SurfaceMap &map, const Edge &picture) {
            const auto ends = [&](const Vertex &a, const Vertex &b) {
                BBox3 box;
                box.Grow(ToXYZ(map, a));
                box.Grow(ToXYZ(map, b));
                return box;
            };
            const Line *line = std::get_if<Line>(&picture);
            if (const PlaneMap *m = std::get_if<PlaneMap>(&map)) {
                if (line)
                    return ends(line->Start(), line->End());
                if (const Arc *arc = std::get_if<Arc>(&picture))
                    return PlaneArcBox(m->frame, *arc);
                if (const Circle *c = std::get_if<Circle>(&picture))
                    return ArcInSpace{m->frame.ToXYZ(c->Center()), m->frame.XDirection() * c->Radius(), m->frame.YDirection() * c->Radius(), 0.0,
                                      2.0 * std::numbers::pi}.Box();
                return std::nullopt;
            }
            if (const ConeMap *m = std::get_if<ConeMap>(&map)) {
                const AxisSystem &f = m->frame;
                if (line)
                    return std::abs(Cross(line->Start(), line->End())) <= Tol(1.0) * Norm(line->Start()) * Norm(line->End())
                               ? std::optional(ends(line->Start(), line->End()))
                               : std::nullopt;
                const Arc *arc = std::get_if<Arc>(&picture);
                if (!arc || Norm(arc->Center()) > Tol(arc->Radius()))
                    return std::nullopt;
                // (u, v) is the sector mirrored: counterclockwise in the picture is clockwise about the axis
                const double sine = std::sin(m->halfAngle), reach = arc->Radius() * sine;
                return ArcInSpace{f.Origin() + f.Normal() * (arc->Radius() * std::cos(m->halfAngle)), f.XDirection() * reach, f.YDirection() * reach,
                                  m->AngleAboutAxis(arc->Start()), (arc->CCW() ? -arc->Sweep() : arc->Sweep()) / sine}.Box();
            }
            if (!line || std::holds_alternative<RollingBallMap>(map) || std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map) ||
                std::holds_alternative<NormalSweepMap>(map))
                return std::nullopt;
            const Vertex a = line->Start(), b = line->End();
            const double tol = Tol(NormInf(a) + NormInf(b));
            const bool isAlongU = std::abs(b.y - a.y) <= tol, isAlongV = std::abs(b.x - a.x) <= tol;
            if (const CylinderMap *m = std::get_if<CylinderMap>(&map)) {
                const AxisSystem &f = m->frame;
                if (isAlongV)
                    return ends(a, b);
                if (isAlongU)
                    return ArcInSpace{f.Origin() + f.Normal() * a.y, f.XDirection() * m->radius, f.YDirection() * m->radius, a.x / m->radius, (b.x - a.x) / m->radius}.Box();
                return std::nullopt;
            }
            if (const SphereMap *m = std::get_if<SphereMap>(&map)) {
                const AxisSystem &f = m->frame;
                const double r = m->radius;
                if (isAlongU) {
                    const double reach = r * std::cos(a.y / r);
                    return ArcInSpace{f.Origin() + f.Normal() * (r * std::sin(a.y / r)), f.XDirection() * reach, f.YDirection() * reach, a.x / r, (b.x - a.x) / r}.Box();
                }
                if (isAlongV)
                    return ArcInSpace{f.Origin(), f.InPlaneDirection(a.x / r) * r, f.Normal() * r, a.y / r, (b.y - a.y) / r}.Box();
                return std::nullopt;
            }
            const TorusMap &m = std::get<TorusMap>(map);
            const AxisSystem &f = m.frame;
            const double scale = m.majorRadius + m.minorRadius, tube = m.minorRadius;
            if (isAlongU) {
                const double reach = m.majorRadius + tube * std::cos(a.y / tube);
                return ArcInSpace{f.Origin() + f.Normal() * (tube * std::sin(a.y / tube)), f.XDirection() * reach, f.YDirection() * reach, a.x / scale, (b.x - a.x) / scale}.Box();
            }
            if (isAlongV) {
                const Vector3 out = f.InPlaneDirection(a.x / scale);
                return ArcInSpace{f.Origin() + out * m.majorRadius, out * tube, f.Normal() * tube, a.y / tube, (b.y - a.y) / tube}.Box();
            }
            return std::nullopt;
        }

        // the first copy of x, whole periods on, that is not below lo
        double FirstFrom(double x, double lo, double period) { return x + period * std::ceil((lo - x) / period); }

        // the box of the surface over a rectangle of its (u, v): a face drawn in the rectangle lies in it. A plane by the
        // rectangle's corners; the others by the circles along the rectangle's sides, a sphere and a torus with their
        // farthest point along each axis where the rectangle holds it. A cone's rectangle lies in its unrolled plane: the
        // slant lengths it reaches and the angle it spans about the tip, the full turn where it holds the tip
        BBox3 PatchBox(const SurfaceMap &map, const BBox &uv) {
            BBox3 box;
            const auto ring = [&](const Vector3 &center, const Vector3 &across, const Vector3 &along, double from, double span) {
                box.Grow(ArcInSpace{center, across, along, from, span}.Box());
            };
            if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map))
                return m->Box();
            if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
                return m->Box();
            if (const OffsetMap *m = std::get_if<OffsetMap>(&map))
                return m->Box();
            if (const NormalSweepMap *m = std::get_if<NormalSweepMap>(&map))
                return m->Box();
            if (const PlaneMap *m = std::get_if<PlaneMap>(&map)) {
                for (const Vertex &corner : {Vertex{uv.x0, uv.y0}, Vertex{uv.x1, uv.y0}, Vertex{uv.x0, uv.y1}, Vertex{uv.x1, uv.y1}})
                    box.Grow(m->frame.ToXYZ(corner));
            } else if (const CylinderMap *m = std::get_if<CylinderMap>(&map)) {
                const AxisSystem &f = m->frame;
                for (const double v : {uv.y0, uv.y1})
                    ring(f.Origin() + f.Normal() * v, f.XDirection() * m->radius, f.YDirection() * m->radius, uv.x0 / m->radius, (uv.x1 - uv.x0) / m->radius);
            } else if (const ConeMap *m = std::get_if<ConeMap>(&map)) {
                const AxisSystem &f = m->frame;
                const double sine = std::sin(m->halfAngle), cosine = std::cos(m->halfAngle);
                const Vertex nearest{std::clamp(0.0, uv.x0, uv.x1), std::clamp(0.0, uv.y0, uv.y1)}, middle = uv.Center();
                double farthest = 0.0, least = 0.0, most = 0.0;
                for (const Vertex &corner : {Vertex{uv.x0, uv.y0}, Vertex{uv.x1, uv.y0}, Vertex{uv.x0, uv.y1}, Vertex{uv.x1, uv.y1}}) {
                    const double turned = std::atan2(Cross(middle, corner), Dot(middle, corner));
                    farthest = std::max(farthest, Norm(corner));
                    least = std::min(least, turned);
                    most = std::max(most, turned);
                }
                const bool holdsTip = Norm(nearest) == 0.0;
                // (u, v) is the sector mirrored: counterclockwise in the picture is clockwise about the axis
                const double from = holdsTip ? 0.0 : m->AngleAboutAxis(middle) - most / sine, span = holdsTip ? 2.0 * std::numbers::pi : (most - least) / sine;
                for (const double slant : {Norm(nearest), farthest})
                    ring(f.Origin() + f.Normal() * (slant * cosine), f.XDirection() * (slant * sine), f.YDirection() * (slant * sine), from, span);
            } else if (const SphereMap *m = std::get_if<SphereMap>(&map)) {
                const AxisSystem &f = m->frame;
                const double r = m->radius, turn = 2.0 * std::numbers::pi * r;
                for (const double v : {uv.y0, uv.y1})
                    ring(f.Origin() + f.Normal() * (r * std::sin(v / r)), f.XDirection() * (r * std::cos(v / r)), f.YDirection() * (r * std::cos(v / r)), uv.x0 / r,
                         (uv.x1 - uv.x0) / r);
                for (const double u : {uv.x0, uv.x1})
                    ring(f.Origin(), f.InPlaneDirection(u / r) * r, f.Normal() * r, uv.y0 / r, (uv.y1 - uv.y0) / r);
                for (const Vector3 &axis : axes)
                    for (const double side : {-1.0, 1.0}) {
                        const Vector3 far = f.Origin() + axis * (side * r);
                        if (const Vertex at = m->ToUV(far); FirstFrom(at.x, uv.x0, turn) <= uv.x1 && uv.y0 <= at.y && at.y <= uv.y1)
                            box.Grow(far);
                    }
            } else {
                const TorusMap &torus = std::get<TorusMap>(map);
                const AxisSystem &f = torus.frame;
                const double scale = torus.majorRadius + torus.minorRadius, tube = torus.minorRadius, turn = 2.0 * std::numbers::pi;
                for (const double v : {uv.y0, uv.y1}) {
                    const double reach = torus.majorRadius + tube * std::cos(v / tube);
                    ring(f.Origin() + f.Normal() * (tube * std::sin(v / tube)), f.XDirection() * reach, f.YDirection() * reach, uv.x0 / scale, (uv.x1 - uv.x0) / scale);
                }
                for (const double u : {uv.x0, uv.x1}) {
                    const Vector3 out = f.InPlaneDirection(u / scale);
                    ring(f.Origin() + out * torus.majorRadius, out * tube, f.Normal() * tube, uv.y0 / tube, (uv.y1 - uv.y0) / tube);
                }
                for (const Vector3 &axis : axes)
                    for (const double side : {-1.0, 1.0}) {
                        const Vector3 e = axis * side, n = f.Normal(), across = e - n * Dot(e, n);
                        // on a spindle only where the circle's point there is on this part
                        if (const double length = Norm(across); length > 0.0 && torus.majorRadius + tube * length >= 0.0) {
                            const Vector3 far = f.Origin() + across * ((torus.majorRadius + tube * length) / length) + n * (tube * Dot(e, n));
                            if (const Vertex at = torus.ToUV(far); FirstFrom(at.x, uv.x0, turn * scale) <= uv.x1 && FirstFrom(at.y, uv.y0, turn * tube) <= uv.y1)
                                box.Grow(far);
                        }
                    }
            }
            return box;
        }

    }

    namespace {

        // 64 points on the course, the best of each axis and side then narrowed by parabolic steps
        template <class At>
        BBox3 SampledBox(const At &at) {
            static const Timer sampling("planex brep course box samples"), narrowing("planex brep course box extremes");
            std::optional<Region> phase(std::in_place, sampling);
            constexpr int n = 64;
            std::array<Vector3, n + 1> p;
            BBox3 box;
            for (int k = 0; k <= n; ++k) {
                p[(size_t)k] = at((double)k / n);
                box.Grow(p[(size_t)k]);
            }
            phase.emplace(narrowing);
            for (const Vector3 &axis : axes)
                for (const double side : {-1.0, 1.0}) {
                    const Vector3 e = axis * side;
                    int best = 0;
                    for (int k = 1; k <= n; ++k)
                        if (Dot(p[(size_t)k], e) > Dot(p[(size_t)best], e))
                            best = k;
                    const auto extreme = [&](int k) {
                        return at(LeastByParabolas((double)std::max(k - 1, 0) / n, (double)std::min(k + 1, n) / n, [&](double t) { return -Dot(at(t), e); }));
                    };
                    box.Grow(extreme(best));
                    // a closed course ends where it starts: with its extreme sample at one end it may reach further just past
                    // the other
                    if (best == 0 || best == n)
                        box.Grow(extreme(n - best));
                }
            return box;
        }

    }

    BBox3 CourseBox(const SurfaceMap &map, const Edge &picture) {
        if (const std::optional<BBox3> known = BoxInSpace(map, picture))
            return *known;
        static const Timer timer("planex brep course box sampled");
        Region timed(timer);
        if (const Spline *s = std::get_if<Spline>(&picture)) {
            const Curve<double, Vertex> segment = s->Segment();
            const double first = segment.First(), span = segment.Last() - segment.First();
            return SampledBox([&](double t) { return ToXYZ(map, segment.At(first + t * span)); });
        }
        return SampledBox([&](double t) { return ToXYZ(map, PointAtFraction(picture, t)); });
    }

    BBox3 CourseBox(const FreeSpline3d &curve) {
        return SampledBox([&](double t) { return curve.PointAtFraction(t); });
    }

    // the copy across the seams nearest the domain's middle. A cone's sector over half a turn has its box middle anywhere,
    // even at the tip: its copy is the turn nearest the window's middle
    Vertex Face3d::UVOf(const Vector3 &p) const {
        if (std::holds_alternative<ConeMap>(map))
            return ToUV(map, p);
        const BBox box = domain.Box();
        return UVOf(NearestCopy(map, p, {0.5 * (box.x0 + box.x1), 0.5 * (box.y0 + box.y1)}));
    }

    Vertex Face3d::UVOf(const Vertex &uv) const {
        if (std::holds_alternative<ConeMap>(map))
            return uv;
        const BBox box = domain.Box();
        const Vertex near = NearestCopy(map, uv, {0.5 * (box.x0 + box.x1), 0.5 * (box.y0 + box.y1)});
        // a picture longer than one turn (a face wound round a torus or a cylinder) may have several of the point's copies in its box: the one it holds
        std::vector<Vertex> copies{near};
        for (const Affine2 &seam : Seams(map)) {
            const double turn = Norm(seam.t);
            const Vertex d = seam.t * (1.0 / turn);
            const double from = Dot(d, Vertex{box.x0, box.y0}), to = Dot(d, Vertex{box.x1, box.y1}), lo = std::min(from, to), hi = std::max(from, to);
            if (hi - lo <= turn)
                continue;
            for (size_t k = 0, n = copies.size(); k < n; ++k)
                for (const double side : {-1.0, 1.0})
                    for (Vertex q = copies[k] + seam.t * side; Dot(d, q) >= lo && Dot(d, q) <= hi; q = q + seam.t * side)
                        copies.push_back(q);
        }
        if (copies.size() > 1)
            for (const Vertex &q : copies)
                if (LocateAt(q) != Where::Outside)
                    return q;
        return near;
    }

    // exact in 3D (a spline picture's own distance is its arcs' approximation, about 1e-6): 64 samples, then golden section to
    // 1e-15: the foot of a point on the course is a kink of the distance, which parabolic steps narrow only to sqrt(eps)
    double CourseFoot(const SurfaceMap &map, const Edge &picture, const Vector3 &p) {
        static const Timer timing("planex brep course foot", false);
        Region timed(timing);
        const auto off = [&](double t) { return Norm(ToXYZ(map, ExactPointAtFraction(picture, t)) - p); };
        int best = 0;
        double nearest = off(0.0);
        for (int j = 1; j <= 64; ++j)
            if (const double d = off(j / 64.0); d < nearest) {
                nearest = d;
                best = j;
            }
        const auto least = [&](int j) { return LeastAt(std::max(j - 1, 0) / 64.0, std::min(j + 1, 64) / 64.0, off); };
        // a closed course (a circle's picture across the whole turn) ends where it starts: with its nearest sample at one
        // end the point may lie just past the other
        if (best == 0 || best == 64) {
            const double first = least(0), last = least(64);
            return off(first) <= off(last) ? first : last;
        }
        return least(best);
    }

    double OffCourse(const SurfaceMap &map, const Edge &picture, const Vector3 &p) {
        static const Timer timing("planex brep off course", false);
        Region timed(timing);
        return Norm(ToXYZ(map, ExactPointAtFraction(picture, CourseFoot(map, picture, p))) - p);
    }

    bool Face3d::IsOnBorder(const Vector3 &p, double within) const {
        for (const Edge &e : domain.Edges().Edges())
            if (OffCourse(map, e, p) <= within)
                return true;
        return false;
    }

    Where Face3d::Locate(const Vector3 &p) const {
        static Timer timing("planex brep face locate");
        Region timed(timing);
        // a spindle's equation holds both its parts: a point of the other one is on no face of this
        if (const TorusMap *t = std::get_if<TorusMap>(&map); t && t->IsSpindle() && !t->IsOnPart(p))
            return Where::Outside;
        return LocateAt(UVOf(p));
    }

    // a seam bounds nothing, the face runs on across it: a point on a seam's picture and on no other inside
    Where Face3d::LocateAt(const Vertex &uv) const {
        static Timer timing("planex brep face locate at");
        Region timed(timing);
        static const std::array<Timer, 4> byEdges{Timer("planex brep face locate at, edges < 16", false), Timer("planex brep face locate at, edges 16-63", false),
                                                   Timer("planex brep face locate at, edges 64-255", false), Timer("planex brep face locate at, edges >= 256", false)};
        const size_t count = domain.Edges().Edges().size();
        Region bucket(byEdges[count < 16 ? 0 : count < 64 ? 1 : count < 256 ? 2 : 3]);
        static const Timer building("planex brep face locate at region", false), locating("planex brep face locate at point", false),
            seaming("planex brep face locate at seams", false);
        std::optional<Region> step(std::in_place, building);
        static std::mutex making;
        std::shared_ptr<Locator> own;
        {
            const std::lock_guard lock(making);
            if (!locator)
                locator = std::make_shared<Locator>(domain.Edges(), Planar{domain.Edges(), Wire()}.Tolerance());
            own = locator;
        }
        step.emplace(locating);
        Where where;
        {
            const std::lock_guard lock(own->querying);
            where = own->index.Locate(uv);
        }
        if (where != Where::Boundary)
            return where;
        step.emplace(seaming);
        const double tol = std::max(own->tol, Tol(NormInf(uv)));
        std::map<uint32_t, int> uses;
        for (const Edge &e : domain.Edges().Edges())
            if (const Properties &q = PropsOf(e); q && q->edge3d)
                ++uses[*q->edge3d];
        for (const Edge &e : domain.Edges().Edges())
            if (planex2d::Distance(uv, e) <= tol)
                if (const Properties &q = PropsOf(e); !q || !q->edge3d || uses[*q->edge3d] < 2)
                    return Where::Boundary;
        return Where::Inside;
    }

    // the surface's equation along the ray over [0, far] is a polynomial of degree four at most (a torus; a quadric's
    // two), so its values at five Chebyshev points give it exactly. A hit counts where the face holds it, on a cone only
    // on the face's own nappe (the equation holds both: the other lies far off, a hit's own error near rounding). A ray
    // within 1e-6 of the tangent plane at a hit, or running in the surface (within the exact cut points' thousandfold
    // rounding), is flagged: its crossings are ill-conditioned there
    // a B-spline face has no equation: the ray's crossings by the box search per patch (`BSplineMap::CrossingsOf`); one
    // the search cannot settle (the ray tangent to the surface or running in it) flags the ray
    std::vector<RayHit> Face3d::Hits(const Vector3 &origin, const Vector3 &direction, double far) const {
        static Timer timing("planex brep ray hits");
        Region timed(timing);
        const std::optional<std::array<double, 2>> stretch = StretchIn(Box(), origin, direction, far);
        if (!stretch)
            return {};
        const double from = (*stretch)[0], to = (*stretch)[1];
        // an offset face's crossings by its own search (the normal's length an unknown more)
        const auto searched = [&](const auto &m, double uScale, double vScale) {
            const auto ray = [&](double t) { return origin + direction * t; };
            BBox3 reach;
            reach.Grow(ray(from));
            reach.Grow(ray(to));
            const BSplineMap::Crossings found = m.CrossingsOf(ray, 1, from, to, reach);
            if (!found.isSettled)
                return std::vector<RayHit>{RayHit{far, Where::Boundary, true}};
            std::vector<RayHit> out;
            for (const BSplineMap::Crossing &c : found.at) {
                const Vertex uv{c.U * uScale, c.V * vScale};
                if (const Where where = LocateAt(UVOf(uv)); where != Where::Outside)
                    out.push_back({c.t, where, std::abs(Dot(m.Normal(uv), direction)) <= 1e-6 * Norm(direction)});
            }
            return out;
        };
        if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
            return searched(*m, m->uScale, m->vScale);
        if (const OffsetMap *m = std::get_if<OffsetMap>(&map))
            return searched(*m, m->uScale, m->vScale);
        if (const NormalSweepMap *m = std::get_if<NormalSweepMap>(&map))
            return searched(*m, m->sScale, 1.0);
        // a fillet face's by its own search in (t, c), c the ball's centre (`ssi::BallCrossingsOf`)
        if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map)) {
            const auto ray = [&](double t) { return origin + direction * t; };
            BBox3 reach;
            reach.Grow(ray(from));
            reach.Grow(ray(to));
            const BSplineMap::Crossings found = ssi::BallCrossingsOf(*m->surface, ray, 1, from, to, reach);
            if (!found.isSettled)
                return {RayHit{far, Where::Boundary, true}};
            std::vector<RayHit> out;
            for (const BSplineMap::Crossing &c : found.at)
                if (const Where where = Locate(ray(c.t)); where != Where::Outside) {
                    const Vector3 n = m->Normal(m->ToUV(ray(c.t)));
                    out.push_back({c.t, where, std::abs(Dot(n, direction)) <= 1e-6 * Norm(direction)});
                }
            return out;
        }
        constexpr int degree = 4;
        const auto at = [&](double x) { return origin + direction * (0.5 * far * (1.0 - x)); };
        std::vector<double> values;
        bool isInSurface = true;
        for (int j = 0; j <= degree; ++j) {
            const Vector3 x = at(std::cos(std::numbers::pi * (double)j / (double)degree));
            const ssi::Implicit f = ssi::ImplicitOf(map, x);
            values.push_back(f.value);
            isInSurface = isInSurface && std::abs(f.value) <= 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(x)) * Norm(f.gradient);
        }
        if (isInSurface)
            return {RayHit{far, Where::Boundary, true}};
        std::vector<RayHit> out;
        for (const double r : ssi::ChebyshevRoots(ssi::ChebyshevOf(values))) {
            const Vector3 x = at(r);
            if (Norm(PointAt(UVOf(x)) - x) > 1e-6 * (1.0 + Norm(x)))
                continue;
            if (const Where where = Locate(x); where != Where::Outside) {
                const Vector3 g = ssi::ImplicitOf(map, x).gradient;
                out.push_back({0.5 * far * (1.0 - r), where, std::abs(Dot(g, direction)) <= 1e-6 * Norm(g) * Norm(direction)});
            }
        }
        return out;
    }

    // the surface's nearest point where the face holds it, else the border's nearest in (u, v): not the exact 3D distance
    // there, enough to rank faces
    double Face3d::Distance(const Vector3 &p) const {
        static Timer timing("planex brep face distance");
        Region timed(timing);
        const Vertex uv = UVOf(p);
        if (Locate(p) != Where::Outside)
            return Norm(p - PointAt(uv));
        return Norm(p - PointAt(NearestTo(domain.Edges(), uv).a));
    }

    BBox3 Face3d::OrderBox() const {
        static const Timer timer("planex brep face order box");
        Region timed(timer);
        if (!std::holds_alternative<RollingBallMap>(map) && !std::holds_alternative<BSplineMap>(map) && !std::holds_alternative<OffsetMap>(map) &&
            !std::holds_alternative<NormalSweepMap>(map))
            return TightBox();
        BBox3 box;
        for (const Edge &e : domain.Edges().Edges())
            box.Grow(CourseBox(map, e));
        return box;
    }

    // planes, cylinders and cones are ruled, each coordinate linear along a ruling: their extremes lie on the boundary. A
    // sphere or torus adds its farthest point along each axis where it falls inside the domain; a torus whose axis is that
    // axis is farthest along a whole circle, which the boundary meets wherever the domain reaches it
    BBox3 Face3d::TightBox() const {
        static Timer timing("planex brep face tight box");
        Region timed(timing);
        BBox3 box;
        // a fillet face, a B-spline face: the box that holds its whole surface, not the least one
        if (const RollingBallMap *m = std::get_if<RollingBallMap>(&map))
            return m->Box();
        if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
            return m->Box();
        if (const OffsetMap *m = std::get_if<OffsetMap>(&map))
            return m->Box();
        if (const NormalSweepMap *m = std::get_if<NormalSweepMap>(&map))
            return m->Box();
        for (const Edge &e : domain.Edges().Edges())
            box.Grow(CourseBox(map, e));
        for (const Vector3 &axis : axes)
            for (const double side : {-1.0, 1.0}) {
                const Vector3 e = axis * side;
                std::optional<Vector3> far;
                if (const SphereMap *s = std::get_if<SphereMap>(&map))
                    far = s->frame.Origin() + e * s->radius;
                else if (const TorusMap *t = std::get_if<TorusMap>(&map)) {
                    const Vector3 n = t->frame.Normal();
                    const Vector3 across = e - n * Dot(e, n);
                    if (const double m = Norm(across); m > 0.0 && t->majorRadius + t->minorRadius * m >= 0.0)
                        far = t->frame.Origin() + across * ((t->majorRadius + t->minorRadius * m) / m) + n * (t->minorRadius * Dot(e, n));
                }
                if (far && domain.Edges().Contains(UVOf(*far)))
                    box.Grow(*far);
            }
        return box;
    }

    void Face3d::ForgetCuts() {
        const auto isCut = [](const Edge &e) { return PropsOf(e) && PropsOf(e)->cut; };
        const auto forget = [](Edge &e) { planex2d::SetProps(e, ChangedProperties(PropsOf(e), [](ShapeProperties &q) { q.cut.reset(); })); };
        for (Edge &e : inner)
            if (isCut(e))
                forget(e);
        if (std::none_of(domain.Edges().Edges().begin(), domain.Edges().Edges().end(), isCut))
            return;
        Wire w;
        for (Edge e : domain.Edges().Edges()) {
            if (isCut(e))
                forget(e);
            w.Add(std::move(e));
        }
        Face own(std::move(w));
        own.SetProps(domain.Props());
        domain = std::move(own);
    }

    void Face3d::UpdateBox() {
        static Timer timing("planex brep face box");
        Region timed(timing);
        box = PatchBox(map, domain.Box());
    }

}
