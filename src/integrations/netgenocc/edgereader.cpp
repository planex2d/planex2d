// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/edgereader.hpp"

#include <BRep_Tool.hxx>
#include <Geom2dAPI_ProjectPointOnCurve.hxx>
#include <GeomConvert.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <gp_Circ.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <variant>

#include "planex/brep/freecurves.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"
#include "planex/integrations/netgenocc/splinefit.hpp"

namespace planex2d {

    namespace {

        bool IsParallel(const Vector3 &a, const Vector3 &b) { return Norm(Cross(a, b)) <= Tol(1.0); }

        bool IsOnLine(const Vector3 &p, const std::pair<Vector3, Vector3> &line) {
            return Norm(Cross(p - line.first, line.second)) <= Tol(Norm(p) + Norm(line.first));
        }

        // the two surfaces touch at p (their normals along one line, the fillet's bound): a cut ending there has no
        // direction of its own, and its curvature, solved across the normals' angle, is rounding over that angle's sine squared
        bool IsTouchAt(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &p) {
            const Vector3 ga = ssi::ImplicitOf(a, p).gradient, gb = ssi::ImplicitOf(b, p).gradient;
            return Norm(Cross(ga, gb)) <= 1e-6 * Norm(ga) * Norm(gb);
        }

    }

    EdgeReader::EdgeReader(const TopoDS_Edge &e, const Vector3 &start, const Vector3 &end, std::vector<const SurfaceMap *> maps)
        : curve(e), start(start), end(end), maps(std::move(maps)) {
        isLine = curve.GetType() == GeomAbs_Line;
        isCircle = curve.GetType() == GeomAbs_Circle;
        if (!isCircle)
            return;
        // the circle's parameter turns about its axis, from the edge's start
        const gp_Circ c = curve.Circle();
        const Vector3 turning = Vector3Of(c.Axis().Direction().XYZ());
        sweep = curve.LastParameter() - curve.FirstParameter();
        if (const std::optional<std::pair<Vector3, Vector3>> axis = CommonAxis()) {
            const auto &[o, a] = *axis;
            centre = o + a * Dot(start - o, a);
            normal = Dot(a, turning) > 0.0 ? a : a * -1.0;
        } else {
            centre = Vector3Of(c.Location().XYZ());
            normal = turning;
        }
        radius = Norm(start - centre);
        x = (start - centre) * (1.0 / radius);
    }

    // none for a single surface: its circle need not turn about its axis (a torus's meridian)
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
        if (maps.size() < 2)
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

    Vector3 EdgeReader::PointAtFraction(double t) const {
        if (isLine)
            return Snapped(maps, start + (end - start) * t);
        if (isCircle)
            return Snapped(maps, centre + (x * std::cos(t * sweep) + Cross(normal, x) * std::sin(t * sweep)) * radius);
        return Snapped(maps, Vector3Of(curve.Value(curve.FirstParameter() + t * (curve.LastParameter() - curve.FirstParameter())).XYZ()));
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

    // the chords' points are walked copy by copy from one end; a cone's tip is every turn about its axis, so on a cone
    // the walk starts at the end farther from the tip
    std::vector<Edge> EdgeReader::Pictures(const std::vector<Use> &uses, const std::string &name) const {
        std::vector<std::optional<Edge>> pictures;
        for (const Use &u : uses) {
            std::optional<Edge> closed = ClosedForm(u);
            pictures.push_back(closed ? std::move(closed) : u.stored);
        }
        // half of OCC's 1e-7, so two fitted pictures of one edge stay within 1e-7 of each other
        constexpr double fit = 5e-8;
        // 16 chords to start, doubled until every fit holds at the chords' middles; 4096 is far past any curve OCC stores
        for (size_t n = 16; std::any_of(pictures.begin(), pictures.end(), [](const auto &p) { return !p; }); n *= 2) {
            if (n > 4096)
                throw std::invalid_argument(name + ": no spline within " + NumberText(fit) + " of its course");
            std::vector<Vector3> points{start}, middles;
            for (size_t k = 1; k < n; ++k)
                points.push_back(PointAtFraction((double)k / (double)n));
            points.push_back(end);
            for (size_t k = 0; k < n; ++k)
                middles.push_back(PointAtFraction(((double)k + 0.5) / (double)n));
            for (size_t i = 0; i < uses.size(); ++i) {
                if (pictures[i])
                    continue;
                const bool isFromEnd = std::holds_alternative<ConeMap>(*uses[i].map) && Norm(uses[i].end) > Norm(uses[i].start);
                std::vector<Vertex> uv(n + 1);
                uv.front() = uses[i].start;
                uv.back() = uses[i].end;
                for (size_t k = 1; k < n; ++k) {
                    const size_t at = isFromEnd ? n - k : k;
                    uv[at] = NearestCopy(*uses[i].map, points[at], uv[isFromEnd ? at + 1 : at - 1]);
                }
                const Handle(Geom2d_BSplineCurve) s = Approximate(uv, fit, std::nullopt, std::nullopt);
                if (s.IsNull())
                    continue;
                bool isWithin = true;
                for (size_t k = 0; k < n && isWithin; ++k) {
                    const Vertex m = NearestCopy(*uses[i].map, middles[k], uv[isFromEnd ? k + 1 : k]);
                    const Geom2dAPI_ProjectPointOnCurve onCurve(gp_Pnt2d(m.x, m.y), s);
                    isWithin = onCurve.NbPoints() > 0 && onCurve.LowerDistance() <= fit;
                }
                if (!isWithin)
                    continue;
                Spline picture = Spline::FromCurve(CurveOf(s)).front();
                picture.Trim(uses[i].start, uses[i].end);
                pictures[i] = picture;
            }
        }
        // the kernel's own fit of the two surfaces' cut, guided by that picture (exact cut points, their slopes at the ends);
        // where the two surfaces are tangent along the edge there is no cut to solve and the picture stays; an end where
        // they touch (a mitre's, where two cuts cross) is the picture's own there, as at the cut's forks. A circle about an
        // axis both surfaces turn about has their normals turned along with it: touching at its ends, they touch all along
        // (a ball corner's sphere on a fillet's cylinder). A B-spline face has no equation for the fit: its
        // edges keep OCC's pictures, within OCC's tube
        const bool isCut = maps.size() == 2 && std::none_of(maps.begin(), maps.end(), [](const SurfaceMap *m) {
                               return std::holds_alternative<BSplineMap>(*m) || std::holds_alternative<OffsetMap>(*m) || std::holds_alternative<NormalSweepMap>(*m);
                           });
        const std::array<bool, 2> isTouch{isCut && IsTouchAt(*maps[0], *maps[1], start), isCut && IsTouchAt(*maps[0], *maps[1], end)};
        const bool isTouchAlong = isCircle && isTouch[0] && isTouch[1] && CommonAxis();
        for (size_t i = 0; isCut && !isTouchAlong && i < uses.size(); ++i) {
            if (!std::holds_alternative<Spline>(*pictures[i]))
                continue;
            std::optional<Edge> own = ssi::CutPicture(*uses[i].map, *maps[0], *maps[1], *uses[i].map, *pictures[i], start, end, uses[i].start, fit, isTouch);
            if (!own)
                continue;
            if (Spline *s = std::get_if<Spline>(&*own))
                s->Trim(uses[i].start, uses[i].end);
            pictures[i] = std::move(own);
        }
        std::vector<Edge> out;
        for (std::optional<Edge> &p : pictures)
            out.push_back(std::move(*p));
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
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(curve.Edge(), f, l);
        Handle(Geom_BSplineCurve) s = Handle(Geom_BSplineCurve)::DownCast(c);
        if (s.IsNull() || f != s->FirstParameter() || l != s->LastParameter())
            s = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(c, f, l));
        return FreeSpline3d{CurveOf(s)};
    }

}
