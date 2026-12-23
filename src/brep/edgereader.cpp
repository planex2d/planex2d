// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/edgereader.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <variant>

#include "planex/brep/freecurves.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/curves/interpolate.hpp"

namespace planex2d {

    namespace {

        bool IsParallel(const Vector3 &a, const Vector3 &b) { return Norm(Cross(a, b)) <= Tol(1.0); }

        bool IsOnLine(const Vector3 &p, const std::pair<Vector3, Vector3> &line) {
            return Norm(Cross(p - line.first, line.second)) <= Tol(Norm(p) + Norm(line.first));
        }

        // half of a file's 1e-7, so two fitted pictures of one edge stay within 1e-7 of each other
        constexpr double fit = 5e-8;

        Vertex CopyBeside(const SurfaceMap &map, const Vector3 &p, const Vertex &near) {
            if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
                if (const std::optional<Vertex> foot = m->FootNear(p, near, fit))
                    return NearestCopy(map, *foot, near);
            return NearestCopy(map, p, near);
        }

        // the two surfaces touch at p (their normals along one line, the fillet's bound): a cut ending there has no
        // direction of its own, and its curvature, solved across the normals' angle, is rounding over that angle's sine squared
        bool IsTouchAt(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &p) {
            const auto across = [&](const SurfaceMap &m) { return ssi::IsParametric(m) ? Normal(m, ToUV(m, p)) : ssi::ImplicitOf(m, p).gradient; };
            const Vector3 ga = across(a), gb = across(b);
            return Norm(Cross(ga, gb)) <= 1e-6 * Norm(ga) * Norm(gb);
        }

    }

    EdgeReader::EdgeReader(const ReadCurve &curve, const Vector3 &start, const Vector3 &end, std::vector<const SurfaceMap *> maps, double tolerance)
        : curve(curve), start(start), end(end), maps(std::move(maps)), tolerance(tolerance) {
        isLine = curve.kind == ReadCurve::Kind::Line;
        isCircle = curve.kind == ReadCurve::Kind::Circle;
        if (!isCircle)
            return;
        // the circle's parameter turns about its axis, from the edge's start
        const Vector3 turning = curve.frame.normal;
        sweep = curve.last - curve.first;
        if (const std::optional<std::pair<Vector3, Vector3>> axis = CommonAxis()) {
            const auto &[o, a] = *axis;
            centre = o + a * Dot(start - o, a);
            normal = Dot(a, turning) > 0.0 ? a : a * -1.0;
        } else {
            centre = curve.frame.origin;
            normal = turning;
        }
        radius = Norm(start - centre);
        x = (start - centre) * (1.0 / radius);
    }

    // none where only one surface has an axis or a centre: its circle need not turn about it (a torus's meridian, beside a B-spline
    // face as well)
    std::optional<std::pair<Vector3, Vector3>> EdgeReader::CommonAxis() const {
        std::vector<std::pair<Vector3, Vector3>> axes;
        std::vector<Vector3> centres, normals;
        for (const SurfaceMap *m : maps)
            std::visit([&](const auto &s) {
                using S = std::decay_t<decltype(s)>;
                if constexpr (std::is_same_v<S, PlaneMap>)
                    normals.push_back(s.frame.Normal());
                else if constexpr (std::is_same_v<S, SphereMap>)
                    centres.push_back(s.frame.Origin());
                else if constexpr (!std::is_same_v<S, RollingBallMap> && !std::is_same_v<S, BSplineMap> && !std::is_same_v<S, OffsetMap> &&
                                   !std::is_same_v<S, NormalSweepMap>)
                    axes.emplace_back(s.frame.Origin(), s.frame.Normal());
            }, *m);
        if (axes.size() + centres.size() + normals.size() < 2)
            return std::nullopt;
        std::optional<std::pair<Vector3, Vector3>> line;
        if (!axes.empty())
            line = axes.front();
        else if (!centres.empty())
            for (const Vector3 &c : centres)
                if (Norm(c - centres.front()) > Tol(Norm(c)))
                    line = {centres.front(), (c - centres.front()) * (1.0 / Norm(c - centres.front()))};
        if (!line && !centres.empty() && !normals.empty())
            line = {centres.front(), normals.front()};
        if (!line)
            return std::nullopt;
        const bool isCommon =
            std::all_of(axes.begin(), axes.end(), [&](const auto &a) { return IsParallel(a.second, line->second) && IsOnLine(a.first, *line); }) &&
            std::all_of(centres.begin(), centres.end(), [&](const Vector3 &c) { return IsOnLine(c, *line); }) &&
            std::all_of(normals.begin(), normals.end(), [&](const Vector3 &n) { return IsParallel(n, line->second); });
        return isCommon ? line : std::nullopt;
    }

    Vector3 EdgeReader::StoredAt(double t) const {
        return isLine ? start + (end - start) * t
               : isCircle ? centre + (x * std::cos(t * sweep) + Cross(normal, x) * std::sin(t * sweep)) * radius
                          : curve.At(curve.first + t * (curve.last - curve.first));
    }

    std::optional<Vector3> EdgeReader::CutAt(double t) const {
        const Vector3 p = StoredAt(t), q = Snapped(maps, p);
        return Norm(q - p) <= tolerance ? std::optional(q) : std::nullopt;
    }

    // on the edge's surfaces, where that is no farther than the file's curve may lie from them: two surfaces that touch along
    // the edge, a rounding or a tube apart, cross somewhere else. One such point tells it of the whole edge
    void EdgeReader::Refine(Course &course, size_t n) const {
        if (course.at.size() > n)
            return;
        const std::vector<Vector3> known = std::move(course.at);
        const size_t stride = known.empty() ? n : n / (known.size() - 1);
        course.at.assign(n + 1, start);
        for (size_t k = 1; k < n && !course.isStored; ++k) {
            const std::optional<Vector3> p = k % stride == 0 ? known[k / stride] : CutAt((double)k / (double)n);
            course.isStored = !p;
            if (p)
                course.at[k] = *p;
        }
        for (size_t k = 1; k < n && course.isStored; ++k)
            course.at[k] = StoredAt((double)k / (double)n);
    }

    // on a cone a circle about the axis is an arc about (0, 0); on a sphere or a torus both families of circles are lines
    std::optional<Edge> EdgeReader::ClosedForm(const Use &u) const {
        const Vertex &a = u.start, &b = u.end;
        const double tol = Tol(Norm(centre) + radius);
        return std::visit([&](const auto &m) -> std::optional<Edge> {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, RollingBallMap> || std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap> || std::is_same_v<M, NormalSweepMap>)
                return std::nullopt;
            else {
            const AxisSystem &f = m.frame;
            const bool isAbout = isCircle && IsParallel(normal, f.Normal()) && Norm(f.ToHV(centre)) <= tol;
            if constexpr (std::is_same_v<M, PlaneMap>) {
                if (isLine)
                    return Line(a, b);
                if (isCircle && IsParallel(normal, f.Normal()) && std::abs(f.Height(centre)) <= tol) {
                    const Vertex c = m.ToUV(centre);
                    const bool ccw = Dot(normal, f.Normal()) > 0.0;
                    return a == b ? Edge(Circle(c, a, ccw)) : Edge(Arc(a, b, c, ccw));
                }
            } else if constexpr (std::is_same_v<M, CylinderMap>) {
                if (isLine || (isAbout && std::abs(radius - m.radius) <= tol))
                    return Line(a, b);
            } else if constexpr (std::is_same_v<M, ConeMap>) {
                if (isLine)
                    return Line(a, b);
                if (isAbout)
                    return Arc(a, b, {0.0, 0.0}, Dot(normal, f.Normal()) < 0.0);
            } else if constexpr (std::is_same_v<M, SphereMap>) {
                if (isAbout || (isCircle && std::abs(Dot(normal, f.Normal())) <= Tol(1.0) && Norm(centre - f.Origin()) <= tol))
                    return Line(a, b);
            } else {
                const Vector3 out = centre - f.Origin();
                const bool isRound = isCircle && std::abs(f.Height(centre)) <= tol && std::abs(Norm(out) - std::abs(m.majorRadius)) <= tol &&
                                     std::abs(radius - m.minorRadius) <= tol && IsParallel(normal, Cross(f.Normal(), out) * (1.0 / Norm(out)));
                if (isAbout || isRound)
                    return Line(a, b);
            }
            return std::nullopt;
            }
        }, *u.map);
    }

    // a cubic through the ends of the chords, exact points of the edge, and its largest miss at the chords' middles. The points are
    // walked copy by copy from one end; a cone's tip is every turn about its axis, so on a cone the walk starts at the
    // end farther from the tip
    std::pair<Spline, double> EdgeReader::Through(const Use &u, size_t chords, Course &course) const {
        const size_t n = 2 * chords;
        Refine(course, n);
        const size_t every = (course.at.size() - 1) / n;
        const bool isFromEnd = std::holds_alternative<ConeMap>(*u.map) && Norm(u.end) > Norm(u.start);
        std::vector<Vertex> uv(n + 1);
        uv.front() = u.start;
        uv.back() = u.end;
        for (size_t k = 1; k < n; ++k) {
            const size_t at = isFromEnd ? n - k : k;
            uv[at] = CopyBeside(*u.map, course.at[at * every], uv[isFromEnd ? at + 1 : at - 1]);
        }
        std::vector<Vertex> ends, middles;
        for (size_t k = 0; k <= n; ++k)
            (k % 2 == 0 ? ends : middles).push_back(uv[k]);
        Spline out = Spline::FromCurve(InterpolatedCurve<Vertex>(ends, {}, false, 0.0, SplineStyle::Averaged, {})).front();
        out.Trim<true>(u.start, u.end);
        double miss = 0.0;
        for (const Vertex &m : middles)
            miss = std::max(miss, Norm(out.ExactNearestPoint(m) - m));
        return {std::move(out), miss};
    }

    // per end, whether the two surfaces touch there instead of crossing
    std::array<bool, 2> EdgeReader::TouchingEnds() const { return {IsTouchAt(*maps[0], *maps[1], start), IsTouchAt(*maps[0], *maps[1], end)}; }

    // the kernel's own fit of the two surfaces' cut, guided by a rough picture of the stored curve (exact cut points, their
    // slopes at the ends); none where the two surfaces are tangent along the edge: there is no cut to solve. An end where
    // they touch (a mitre's, where two cuts cross) is the picture's own there, as at the cut's forks. Touching at both ends and
    // in the middle they touch all along: a ball corner's sphere on a fillet's cylinder, two pieces of one surface
    std::optional<Edge> EdgeReader::CutBetween(const Use &u, Course &course) const {
        if (maps.size() != 2)
            return std::nullopt;
        const std::array<bool, 2> isTouch = TouchingEnds();
        if (isTouch[0] && isTouch[1] && IsTouchAt(*maps[0], *maps[1], CutAt(0.5).value_or(StoredAt(0.5))))
            return std::nullopt;
        const Edge guide = Through(u, 16, course).first;
        std::optional<Edge> own = ssi::CutPicture(*u.map, *maps[0], *maps[1], *u.map, guide, start, end, u.start, fit, isTouch);
        if (Spline *s = own ? std::get_if<Spline>(&*own) : nullptr)
            s->Trim<true>(u.start, u.end);
        return own;
    }

    // the file's picture on one of the edge's two surfaces leaves the other, one with a foot in closed form, by more than the tube
    bool EdgeReader::IsStoredLoose(const std::vector<Use> &uses) const {
        if (maps.size() != 2)
            return false;
        for (const Use &u : uses) {
            const SurfaceMap &other = u.map == maps[0] ? *maps[1] : *maps[0];
            if (!u.stored || ssi::IsParametric(other))
                continue;
            for (int k = 1; k < 16; ++k) {
                const Vector3 p = ToXYZ(*u.map, ExactPointAtFraction(*u.stored, (double)k / 16.0));
                if (Norm(p - ToXYZ(other, ToUV(other, p))) > fileTube)
                    return true;
            }
        }
        return false;
    }

    // in this order: the closed form; the cut of the edge's two surfaces where the file's picture is loose; on a B-spline or an offset face, and on a plane beside one, the file's own picture,
    // within its tube; the cut of the edge's two surfaces; a curve through the edge's own points
    std::vector<Edge> EdgeReader::Pictures(const std::vector<Use> &uses, const std::string &name) const {
        std::vector<Edge> out;
        Course course;
        const bool isLoose = IsStoredLoose(uses);
        for (size_t at = 0; at < uses.size(); ++at) {
            const Use &u = uses[at];
            const bool wasStored = course.isStored;
            std::optional<Edge> picture = ClosedForm(u);
            if (!picture && isLoose)
                picture = CutBetween(u, course);
            if (!picture)
                picture = u.stored ? u.stored : CutBetween(u, course);
            // 16 chords to start; 4096 is far past any curve a file stores
            for (size_t n = 16; !picture; n *= 2) {
                if (n > 4096)
                    throw std::invalid_argument(name + ": no spline within " + NumberText(fit) + " of its course");
                if (auto [curve, miss] = Through(u, n, course); miss <= fit)
                    picture = std::move(curve);
            }
            out.push_back(std::move(*picture));
            // the edge's course left its surfaces' cut only now: the faces before were drawn along the cut, and are drawn again
            if (course.isStored && !wasStored && at > 0) {
                out.clear();
                at = (size_t)-1;
            }
        }
        return out;
    }

    // as stored: no surface to snap it onto
    Curve3d EdgeReader::FreeCurve() const {
        if (isLine)
            return FreeLine(start, end);
        if (isCircle) {
            const PlaneMap plane{AxisSystem(centre, normal, x)};
            if (start == end)
                return Circle3d{plane, Circle({0.0, 0.0}, radius)};
            return Arc3d{plane, Arc({radius, 0.0}, Vertex{std::cos(sweep), std::sin(sweep)} * radius, {0.0, 0.0}, true)};
        }
        return FreeSpline3d{curve.spline};
    }

}
