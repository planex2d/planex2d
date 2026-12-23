// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/brepexport.hpp"

#include <BRepLib.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAPI.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Geom_Surface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Precision.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_HArray1OfReal.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax22d.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include "planex/brep/face3d.hpp"
#include "planex/brep/fittedmaps.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/timer.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occbsplinesurface.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"
#include "planex/shape/hull.hpp"

namespace planex2d {

    namespace {

        // half of OCC's 1e-7, as the import's fits
        constexpr double fit = 5e-8;

        template <class C>
        struct Ranged {
            Handle(C) curve;
            double first = 0.0, last = 0.0;
        };

        // OCC's (u, v) on a surface built on our frame: a plane's are ours, the others' angles and lengths along a
        // cylinder's axis or from a cone's tip (its OCC frame at the tip, reference radius 0)
        gp_Pnt2d OccUV(const SurfaceMap &map, const Vertex &uv) {
            return std::visit([&](const auto &m) -> gp_Pnt2d {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, RollingBallMap>) {
                    const Vertex at = FittedUV(m, uv);
                    return {at.x, at.y};
                } else if constexpr (std::is_same_v<M, NormalSweepMap>)
                    return {uv.x, uv.y};
                else if constexpr (std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap>)
                    return {uv.x / m.uScale, uv.y / m.vScale};
                else if constexpr (std::is_same_v<M, PlaneMap>)
                    return {uv.x, uv.y};
                else if constexpr (std::is_same_v<M, CylinderMap>)
                    return {uv.x / m.radius, uv.y};
                else if constexpr (std::is_same_v<M, ConeMap>)
                    return {m.AngleAboutAxis(uv), Norm(uv)};
                else if constexpr (std::is_same_v<M, SphereMap>)
                    return {uv.x / m.radius, uv.y / m.radius};
                else
                    // a spindle's circle starts on the side away from the face (`SurfaceOf`)
                    return {uv.x / (m.majorRadius + m.minorRadius), uv.y / m.minorRadius + (m.IsSpindle() ? std::numbers::pi : 0.0)};
            }, map);
        }

        // an offset face as OCC's offset surface of its base (STEP offset_surface); the base kept as it is (OCC would replace a
        // base with knots of full multiplicity, C0 in its parameters though smooth in space, by an approximation)
        // a fillet face and a thickened surface's side face fitted within half OCC's tolerance (5e-8), exact across
        // (`FittedOf`); a side face over its domain's s
        Handle(Geom_Surface) SurfaceOf(const Face3d &face) {
            return std::visit([&](const auto &m) -> Handle(Geom_Surface) {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, RollingBallMap>) {
                    const BBox domain = face.Domain().Edges().Box();
                    return OccSurfaceOf(FittedOf(m, domain.x0, domain.x1, 5e-8));
                } else if constexpr (std::is_same_v<M, NormalSweepMap>) {
                    const BBox domain = face.Domain().Edges().Box();
                    return OccSurfaceOf(FittedOf(m, domain.x0, domain.x1, 5e-8));
                } else if constexpr (std::is_same_v<M, BSplineMap>) {
                    const Handle(Geom_BSplineSurface) surface = OccSurfaceOf(m);
                    // OCC goes on past a clamped surface's ends by its last span, the kernel round a closed one by whole turns: an outline over the seam needs the periodic form
                    const BBox domain = face.Domain().Edges().Box();
                    double u0, u1, v0, v1;
                    surface->Bounds(u0, u1, v0, v1);
                    if (m.isUClosed && !surface->IsUPeriodic() && (domain.x0 < u0 * m.uScale - Tol(domain.x0) || domain.x1 > u1 * m.uScale + Tol(domain.x1)))
                        surface->SetUPeriodic();
                    if (m.isVClosed && !surface->IsVPeriodic() && (domain.y0 < v0 * m.vScale - Tol(domain.y0) || domain.y1 > v1 * m.vScale + Tol(domain.y1)))
                        surface->SetVPeriodic();
                    return surface;
                } else if constexpr (std::is_same_v<M, OffsetMap>)
                    return new Geom_OffsetSurface(OccSurfaceOf(m.base), m.distance, Standard_True);
                else {
                    const gp_Ax3 frame = ToOCC(m.frame);
                    if constexpr (std::is_same_v<M, PlaneMap>)
                        return new Geom_Plane(frame);
                    else if constexpr (std::is_same_v<M, CylinderMap>)
                        return new Geom_CylindricalSurface(frame, m.radius);
                    else if constexpr (std::is_same_v<M, ConeMap>)
                        return new Geom_ConicalSurface(frame, m.halfAngle, 0.0);
                    else if constexpr (std::is_same_v<M, SphereMap>)
                        return new Geom_SphericalSurface(frame, m.radius);
                    else if (m.IsSpindle()) {
                        // its tube's arc turned about the axis (the inner part's centre lies across it), its angle from the side away from the face, so
                        // that the face's range lies within one turn: netgen's projections jump a turn where it runs over the circle's start
                        const Vector3 out = m.frame.XDirection(), n = m.frame.Normal();
                        const gp_Ax2 tube(gp_Pnt(ToOCC(m.frame.Origin() + out * m.majorRadius)), gp_Dir(ToOCC(Cross(out, n))), gp_Dir(ToOCC(out * -1.0)));
                        const double pi = std::numbers::pi, end = m.TubeEnd() / m.minorRadius;
                        Handle(Geom_Curve) arc = new Geom_Circle(tube, m.minorRadius);
                        if (end < pi)
                            arc = new Geom_TrimmedCurve(arc, pi - end, pi + end);
                        return new Geom_SurfaceOfRevolution(arc, gp_Ax1(gp_Pnt(ToOCC(m.frame.Origin())), gp_Dir(ToOCC(n))));
                    } else
                        return new Geom_ToroidalSurface(frame, m.majorRadius, m.minorRadius);
                }
            }, face.Map());
        }

        // a cone's tip at the line's angle
        std::optional<std::array<gp_Pnt2d, 2>> OccSegment(const SurfaceMap &map, const Edge &picture) {
            if (std::holds_alternative<RollingBallMap>(map))
                return std::nullopt;
            const Vertex a = StartOf(picture), b = EndOf(picture);
            const ConeMap *cone = std::get_if<ConeMap>(&map);
            if (!cone) {
                if (!std::holds_alternative<Line>(picture))
                    return std::nullopt;
                return std::array{OccUV(map, a), OccUV(map, b)};
            }
            if (const Arc *arc = std::get_if<Arc>(&picture))
                return Norm(arc->Center()) <= Tol(Norm(a)) ? std::optional{std::array{OccUV(map, a), OccUV(map, b)}} : std::nullopt;
            if (!std::holds_alternative<Line>(picture) || std::abs(Cross(a, b)) > Tol(1.0) * Norm(a) * Norm(b))
                return std::nullopt;
            const double angle = cone->AngleAboutAxis(Norm(a) > Norm(b) ? a : b);
            return std::array{gp_Pnt2d(angle, Norm(a)), gp_Pnt2d(angle, Norm(b))};
        }

        // a cone's tip at the angle the picture leaves it along
        gp_Pnt2d OccUVAt(const SurfaceMap &map, const Edge &picture, double t) {
            const Vertex uv = ExactPointAtFraction(picture, t);
            const ConeMap *cone = std::get_if<ConeMap>(&map);
            if (!cone || Norm(uv) > Tol(LengthScaleOf(picture)))
                return OccUV(map, uv);
            return {cone->AngleAboutAxis(TangentAtFraction(picture, t) * (t < 0.5 ? 1.0 : -1.0)), 0.0};
        }

        Ranged<Geom_Curve> Circle3dOf(const Vector3 &start, const Vector3 &centre, const Vector3 &axis, double sweep) {
            return {new Geom_Circle(gp_Ax2(gp_Pnt(ToOCC(centre)), gp_Dir(ToOCC(axis)), gp_Dir(ToOCC(start - centre))), Norm(start - centre)), 0.0, sweep};
        }

        // parameter: 0 at the start, unit speed in OCC's (u, v) of every face, as the pcurves'
        std::optional<Ranged<Geom_Curve>> ExactCurveOf(const SurfaceMap &map, const Edge &picture) {
            if (std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map) || std::holds_alternative<NormalSweepMap>(map))
                return std::nullopt;
            const Vector3 start = ToXYZ(map, StartOf(picture)), end = ToXYZ(map, EndOf(picture));
            if (const PlaneMap *plane = std::get_if<PlaneMap>(&map))
                return std::visit([&](const auto &c) -> Ranged<Geom_Curve> {
                    using E = std::decay_t<decltype(c)>;
                    if constexpr (std::is_same_v<E, Line>)
                        return {new Geom_Line(gp_Pnt(ToOCC(start)), gp_Dir(ToOCC(end - start))), 0.0, Norm(end - start)};
                    else if constexpr (std::is_same_v<E, Spline>) {
                        const Handle(Geom2d_BSplineCurve) s = OccCurveOf(c.Segment());
                        return {GeomAPI::To3d(s, gp_Pln(ToOCC(plane->frame))), s->FirstParameter(), s->LastParameter()};
                    } else {
                        const Vector3 axis = plane->frame.Normal() * (c.CCW() ? 1.0 : -1.0);
                        if constexpr (IsCircle<E>)
                            return Circle3dOf(start, ToXYZ(map, c.Center()), axis, 2.0 * std::numbers::pi);
                        else
                            return Circle3dOf(start, ToXYZ(map, c.Center()), axis, c.Sweep());
                    }
                }, picture);
            const std::optional<std::array<gp_Pnt2d, 2>> q = OccSegment(map, picture);
            if (!q)
                return std::nullopt;
            const auto &[a, b] = *q;
            const bool isAlongV = std::abs(b.X() - a.X()) <= Tol(std::abs(a.X()) + std::abs(b.X()));
            const bool isAlongU = std::abs(b.Y() - a.Y()) <= Tol(std::abs(a.Y()) + std::abs(b.Y()));
            if (isAlongV && (std::holds_alternative<CylinderMap>(map) || std::holds_alternative<ConeMap>(map)))
                return Ranged<Geom_Curve>{new Geom_Line(gp_Pnt(ToOCC(start)), gp_Dir(ToOCC(end - start))), 0.0, Norm(end - start)};
            if (!isAlongU && !isAlongV)
                return std::nullopt;
            // the points at thirds lie in turning order for any sweep up to a full turn, so the axis turns with the edge
            const Vector3 p = ToXYZ(map, ExactPointAtFraction(picture, 1.0 / 3.0)), r = ToXYZ(map, ExactPointAtFraction(picture, 2.0 / 3.0));
            const Vector3 s = start - r, t = p - r, st = Cross(s, t);
            const Vector3 centre = r + Cross(t * Dot(s, s) - s * Dot(t, t), st) * (1.0 / (2.0 * Dot(st, st)));
            return Circle3dOf(start, centre, Normalized(Cross(p - start, r - start)), isAlongU ? std::abs(b.X() - a.X()) : std::abs(b.Y() - a.Y()));
        }

        // a cubic through the picture's points at its own parameter fractions; a chord whose middle lands farther than
        // fit from the picture in 3D (OCC's angles weigh by the radius) is halved, down to 1/4096 of the picture; the
        // edge's measured tolerance carries what is left
        Ranged<Geom2d_Curve> FittedPcurve(const SurfaceMap &map, const Handle(Geom_Surface) &surface, const Edge &picture) {
            std::vector<double> fractions;
            for (size_t k = 0; k <= 16; ++k)
                fractions.push_back((double)k / 16.0);
            for (;;) {
                const Handle(TColgp_HArray1OfPnt2d) points = new TColgp_HArray1OfPnt2d(1, (int)fractions.size());
                const Handle(TColStd_HArray1OfReal) at = new TColStd_HArray1OfReal(1, (int)fractions.size());
                for (size_t k = 0; k < fractions.size(); ++k) {
                    points->SetValue((int)k + 1, OccUVAt(map, picture, fractions[k]));
                    at->SetValue((int)k + 1, fractions[k]);
                }
                // OCC's tolerance only refuses points closer than it: the parameters tell even equal points apart
                Geom2dAPI_Interpolate through(points, at, false, 0.0);
                through.Perform();
                const Handle(Geom2d_BSplineCurve) s = through.Curve();
                std::vector<double> refined{0.0};
                for (size_t k = 1; k < fractions.size(); ++k) {
                    const double middle = 0.5 * (fractions[k - 1] + fractions[k]);
                    const gp_Pnt2d exact = OccUV(map, ExactPointAtFraction(picture, middle)), fitted = s->Value(middle);
                    if (fractions[k] - fractions[k - 1] > 1.0 / 4096.0 &&
                        surface->Value(exact.X(), exact.Y()).SquareDistance(surface->Value(fitted.X(), fitted.Y())) > fit * fit)
                        refined.push_back(middle);
                    refined.push_back(fractions[k]);
                }
                if (refined.size() == fractions.size())
                    return {s, 0.0, 1.0};
                fractions = std::move(refined);
            }
        }

        // a segment at unit speed from 0, a plane's circle on the angle from its start
        Ranged<Geom2d_Curve> PcurveOf(const SurfaceMap &map, const Handle(Geom_Surface) &surface, const Edge &picture) {
            if (const std::optional<std::array<gp_Pnt2d, 2>> q = OccSegment(map, picture)) {
                const auto &[a, b] = *q;
                return {new Geom2d_Line(a, gp_Dir2d(b.XY() - a.XY())), 0.0, a.Distance(b)};
            }
            const bool isPlane = std::holds_alternative<PlaneMap>(map), isCone = std::holds_alternative<ConeMap>(map);
            if (const Arc *c = std::get_if<Arc>(&picture); c && isPlane)
                return {new Geom2d_Circle(gp_Ax22d(gp_Pnt2d(c->Center().x, c->Center().y), gp_Dir2d(c->Start().x - c->Center().x, c->Start().y - c->Center().y), c->CCW()),
                                          Norm(c->Start() - c->Center())),
                        0.0, c->Sweep()};
            if (const Circle *c = std::get_if<Circle>(&picture); c && isPlane)
                return {new Geom2d_Circle(gp_Ax22d(gp_Pnt2d(c->Center().x, c->Center().y), gp_Dir2d(c->Start().x - c->Center().x, c->Start().y - c->Center().y), c->CCW()),
                                          c->Radius()),
                        0.0, 2.0 * std::numbers::pi};
            if (const Spline *c = std::get_if<Spline>(&picture); c && !isCone && !std::holds_alternative<RollingBallMap>(map)) {
                Curve<double, Vertex> s = c->Segment();
                for (Vertex &p : s.poles) {
                    const gp_Pnt2d o = OccUV(map, p);
                    p = {o.X(), o.Y()};
                }
                const Handle(Geom2d_BSplineCurve) occ = OccCurveOf(s);
                return {occ, occ->FirstParameter(), occ->LastParameter()};
            }
            return FittedPcurve(map, surface, picture);
        }

        // how far apart the picture and the edge's curve run at the same share of their ranges, in space: in each span of either, and in each 16th, four places and from the
        // worst of them on to the largest. Not in the middle of quarters: a circle's angle and a B-spline surface's own parameter agree there and nowhere else
        // counted: what of a distance counts at a share
        template <class F>
        double ApartAlong(const Handle(Geom_Surface) &surface, const Ranged<Geom2d_Curve> &picture, const Ranged<Geom_Curve> &curve, const F &counted) {
            std::vector<double> shares;
            for (int k = 0; k <= 16; ++k)
                shares.push_back(k / 16.0);
            const auto add = [&](const auto &c, double first, double last) {
                if (!c.IsNull())
                    for (int k = 1; k <= c->NbKnots(); ++k)
                        if (const double t = (c->Knot(k) - first) / (last - first); t > 0.0 && t < 1.0)
                            shares.push_back(t);
            };
            add(Handle(Geom2d_BSplineCurve)::DownCast(picture.curve), picture.first, picture.last);
            add(Handle(Geom_BSplineCurve)::DownCast(curve.curve), curve.first, curve.last);
            std::sort(shares.begin(), shares.end());
            const auto apart = [&](double t) {
                const gp_Pnt2d q = picture.curve->Value(std::lerp(picture.first, picture.last, t));
                return counted(t, surface->Value(q.X(), q.Y()).Distance(curve.curve->Value(std::lerp(curve.first, curve.last, t))));
            };
            double worst = 0.0, lo = 0.0, hi = 0.0;
            for (size_t k = 0; k + 1 < shares.size(); ++k)
                for (int i = 0; i < 4; ++i)
                    if (const double d = apart(std::lerp(shares[k], shares[k + 1], (i + 0.4) / 4.0)); d > worst) {
                        worst = d;
                        lo = std::lerp(shares[k], shares[k + 1], std::max(i - 0.6, 0.0) / 4.0);
                        hi = std::lerp(shares[k], shares[k + 1], std::min(i + 1.4, 4.0) / 4.0);
                    }
            return std::max({worst, apart(0.0), apart(1.0), apart(LeastByParabolas(lo, hi, [&](double t) { return -apart(t); }))});
        }

        double ApartAlong(const Handle(Geom_Surface) &surface, const Ranged<Geom2d_Curve> &picture, const Ranged<Geom_Curve> &curve) {
            return ApartAlong(surface, picture, curve, [](double, double d) { return d; });
        }

        // the same less what the body's own picture lies off the edge there, where that is above OCC's tolerance
        double WorseThanOwn(const SurfaceMap &map, const Handle(Geom_Surface) &surface, const Edge &picture, const Ranged<Geom2d_Curve> &made, const Ranged<Geom_Curve> &curve) {
            return ApartAlong(surface, made, curve, [&](double t, double d) {
                return d <= Precision::Confusion() ? 0.0 : d - OffCourse(map, picture, Vector3Of(curve.curve->Value(std::lerp(curve.first, curve.last, t)).XYZ()));
            });
        }

        // a picture on the edge's own parameter: a cubic through the places of the curve's points on the picture, where it crosses the plane square to the curve (isOnFeet: from
        // there on to the points' feet on the face). Its chords are halved until it lies within half the fit of the places at a quarter, the middle and three quarters, which
        // need not be the worst; its ends the picture's
        Ranged<Geom2d_Curve> PcurveAlong(const SurfaceMap &map, const Handle(Geom_Surface) &surface, const Edge &picture, const Ranged<Geom_Curve> &curve, bool isOnFeet) {
            const auto onPicture = [&](double x) {
                const gp_Pnt2d q = OccUVAt(map, picture, x);
                return surface->Value(q.X(), q.Y());
            };
            const auto onCurve = [&](double t) { return curve.curve->Value(std::lerp(curve.first, curve.last, t)); };
            // both are one course in space: a place on the one is looked for where the other has come the same length along it
            constexpr int chords = 128;
            std::array<double, chords + 1> along{}, asked{};
            for (int k = 1; k <= chords; ++k) {
                along[k] = along[k - 1] + onPicture((double)k / chords).Distance(onPicture((k - 1.0) / chords));
                asked[k] = asked[k - 1] + onCurve((double)k / chords).Distance(onCurve((k - 1.0) / chords));
            }
            const auto placeAt = [&](double t) -> gp_Pnt2d {
                if (t <= 0.0 || t >= 1.0)
                    return OccUVAt(map, picture, t);
                const int i = std::min((int)(t * chords), chords - 1);
                const double length = std::lerp(asked[i], asked[i + 1], t * chords - i) * along[chords] / asked[chords];
                const int j = std::clamp((int)(std::upper_bound(along.begin(), along.end(), length) - along.begin()) - 1, 0, chords - 1);
                const double start = (j + (length - along[j]) / (along[j + 1] - along[j])) / chords, lo = std::max(0.0, start - 2.0 / chords), hi = std::min(1.0, start + 2.0 / chords);
                gp_Pnt p;
                gp_Vec d;
                curve.curve->D1(std::lerp(curve.first, curve.last, t), p, d);
                const double speed = d.Magnitude() * (curve.last - curve.first);
                const auto past = [&](double x) { return gp_Vec(p, onPicture(x)).Dot(d) / d.Magnitude(); };
                double x0 = start, f0 = past(x0), x1 = std::clamp(start - f0 / speed, lo, hi);
                for (int step = 0; step < 50 && x1 != x0; ++step) {
                    const double f1 = past(x1), x2 = f1 == f0 ? x1 : std::clamp(x1 - f1 * (x1 - x0) / (f1 - f0), lo, hi);
                    x0 = x1;
                    f0 = f1;
                    x1 = std::abs(x2 - x1) <= 4.0 * std::numeric_limits<double>::epsilon() ? x0 : x2;
                }
                if (std::abs(past(x1)) > fit && past(lo) < 0.0 && past(hi) > 0.0)
                    x1 = ssi::Bisected(past, lo, hi);
                const gp_Pnt2d q = OccUVAt(map, picture, x1);
                if (!isOnFeet)
                    return q;
                gp_Pnt on;
                gp_Vec u, v;
                surface->D1(q.X(), q.Y(), on, u, v);
                const gp_Vec to(on, p);
                const double uu = u.Dot(u), uv = u.Dot(v), vv = v.Dot(v), det = uu * vv - uv * uv;
                if (det <= std::numeric_limits<double>::epsilon() * uu * vv)
                    return q;
                return {q.X() + (vv * to.Dot(u) - uv * to.Dot(v)) / det, q.Y() + (uu * to.Dot(v) - uv * to.Dot(u)) / det};
            };
            std::vector<double> shares;
            for (size_t k = 0; k <= 16; ++k)
                shares.push_back((double)k / 16.0);
            for (;;) {
                const Handle(TColgp_HArray1OfPnt2d) points = new TColgp_HArray1OfPnt2d(1, (int)shares.size());
                const Handle(TColStd_HArray1OfReal) at = new TColStd_HArray1OfReal(1, (int)shares.size());
                for (size_t k = 0; k < shares.size(); ++k) {
                    points->SetValue((int)k + 1, placeAt(shares[k]));
                    at->SetValue((int)k + 1, std::lerp(curve.first, curve.last, shares[k]));
                }
                Geom2dAPI_Interpolate through(points, at, false, 0.0);
                through.Perform();
                const Handle(Geom2d_BSplineCurve) s = through.Curve();
                std::vector<double> refined{0.0};
                for (size_t k = 1; k < shares.size(); ++k) {
                    const bool isWithin = std::ranges::all_of(std::array{0.25, 0.5, 0.75}, [&](double x) {
                        const double t = std::lerp(shares[k - 1], shares[k], x);
                        const gp_Pnt2d exact = placeAt(t), fitted = s->Value(std::lerp(curve.first, curve.last, t));
                        return surface->Value(exact.X(), exact.Y()).Distance(surface->Value(fitted.X(), fitted.Y())) <= 0.5 * fit;
                    });
                    if (!isWithin && shares[k] - shares[k - 1] > 1e-9)
                        refined.push_back(0.5 * (shares[k - 1] + shares[k]));
                    refined.push_back(shares[k]);
                }
                // far past any edge's need: places that do not lie on one curve are not halved for ever, what is left is measured
                if (refined.size() == shares.size() || refined.size() > 16384)
                    return {s, curve.first, curve.last};
                shares = std::move(refined);
            }
        }

        // a picture that runs with the edge's curve at the same shares of their ranges, its parameter stretched onto the edge's range: OCC takes the two ranges for one and
        // refuses an edge that runs past the end of its curve on a face by 1e-9
        Ranged<Geom2d_Curve> OnRange(const Ranged<Geom2d_Curve> &own, double first, double last) {
            Handle(Geom2d_BSplineCurve) s = Handle(Geom2d_BSplineCurve)::DownCast(own.curve);
            if (s.IsNull())
                s = Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(own.curve, own.first, own.last));
            if (s->IsPeriodic() && s->FirstParameter() == first && s->LastParameter() == last)
                return own;
            const Handle(Geom2d_BSplineCurve) out = Handle(Geom2d_BSplineCurve)::DownCast(s->Copy());
            TColStd_Array1OfReal knots(1, out->NbKnots());
            for (int k = 1; k <= out->NbKnots(); ++k)
                knots(k) = std::lerp(first, last, (out->Knot(k) - own.first) / (own.last - own.first));
            knots(1) = first;
            knots(out->NbKnots()) = last;
            out->SetKnots(knots);
            return {out, first, last};
        }

        bool IsSameRange(const Ranged<Geom2d_Curve> &a, double first, double last) {
            return std::abs(a.first - first) <= Tol(std::abs(first)) && std::abs(a.last - last) <= Tol(std::abs(last));
        }

        // picture: run in its edge's direction
        struct Use {
            uint32_t face = 0;
            Edge picture;
            bool isAlong = true;
        };

        class ShapeWriter {
            private:
                const Shape3d &s;
                BRep_Builder builder;
                std::vector<Handle(Geom_Surface)> surfaces;
                std::vector<TopoDS_Vertex> vertices;
                std::vector<TopoDS_Edge> edges;
                std::vector<TopoDS_Face> faces;
                std::vector<std::vector<Use>> uses;

                void Pcurve(const TopoDS_Edge &e, uint32_t face, const Ranged<Geom2d_Curve> &along, const std::optional<Ranged<Geom2d_Curve>> &against,
                            double first, double last);
                TopoDS_Edge EdgeOf(uint32_t edge);
                TopoDS_Edge FreeEdgeOf(const Edge3d &edge);
                TopoDS_Edge DegeneratedEdge(uint32_t face, const gp_Pnt2d &a, const gp_Pnt2d &b, uint32_t vertex);
                TopoDS_Wire WireOf(uint32_t face, const Wire &loop);
                void MeasureVertices();

            public:
                explicit ShapeWriter(const Shape3d &s);
                TopoDS_Shape Shape() const;
                Shape3 Tagged() const;
        };

        ShapeWriter::ShapeWriter(const Shape3d &s) : s(s), uses(s.Edges().size()) {
            for (const Face3d &f : s.Faces())
                surfaces.push_back(SurfaceOf(f));
            for (const Vertex3d &v : s.Vertices()) {
                vertices.emplace_back();
                builder.MakeVertex(vertices.back(), gp_Pnt(ToOCC(v.point)), Precision::Confusion());
            }
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                for (const Wire &loop : s.Faces()[f].Domain().Loops())
                    for (const Edge &e : loop.Edges())
                        if (const Properties &p = PropsOf(e); p && p->edge3d) {
                            const bool isAlong = s.RunsAlong(f, e);
                            if (*p->edge3d >= uses.size()) {
                                std::cerr << "export: face " << f << " has a picture of edge " << *p->edge3d << " of only " << uses.size() << std::endl;
                                continue;
                            }
                            uses[*p->edge3d].push_back({f, isAlong ? e : ReversedOf(e), isAlong});
                        }
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f)
                for (const Edge &e : s.Faces()[f].Inner())
                    uses[*PropsOf(e)->edge3d].push_back({f, e, true});
            for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                edges.push_back(uses[e].empty() ? FreeEdgeOf(s.Edges()[e]) : EdgeOf(e));
            for (uint32_t f = 0; f < (uint32_t)s.Faces().size(); ++f) {
                faces.emplace_back();
                builder.MakeFace(faces.back(), surfaces[f], TopLoc_Location(), Precision::Confusion());
                for (const Wire &loop : s.Faces()[f].Domain().Loops())
                    builder.Add(faces.back(), WireOf(f, loop));
                // OCC's internal edges and vertices: a face's inner ones (Glue's contacts)
                if (!s.Faces()[f].Inner().empty()) {
                    TopoDS_Wire w;
                    builder.MakeWire(w);
                    for (const uint32_t e : s.Faces()[f].InnerEdges3d())
                        builder.Add(w, edges[e].Oriented(TopAbs_INTERNAL));
                    builder.Add(faces.back(), w);
                }
                for (const uint32_t v : s.Faces()[f].InnerVertices())
                    builder.Add(faces.back(), vertices[v].Oriented(TopAbs_INTERNAL));
            }
            MeasureVertices();
        }

        // a seam's use against it gets OCC's reversed pcurve; one on parameters other than the 3D curve's keeps its own
        // range, for SameParameter to bring onto the 3D curve's
        void ShapeWriter::Pcurve(const TopoDS_Edge &e, uint32_t face, const Ranged<Geom2d_Curve> &along, const std::optional<Ranged<Geom2d_Curve>> &against,
                                 double first, double last) {
            if (against)
                builder.UpdateEdge(e, along.curve, against->curve, surfaces[face], TopLoc_Location(), Precision::Confusion());
            else
                builder.UpdateEdge(e, along.curve, surfaces[face], TopLoc_Location(), Precision::Confusion());
            if (!IsSameRange(along, first, last)) {
                builder.Range(e, surfaces[face], TopLoc_Location(), along.first, along.last);
                builder.SameRange(e, false);
            }
        }

        TopoDS_Edge ShapeWriter::EdgeOf(uint32_t edge) {
            const std::vector<Use> &on = uses[edge];
            const Use &creator = *std::min_element(on.begin(), on.end(), [&](const Use &a, const Use &b) {
                return std::pair{CreatorRank(s.Faces()[a.face].Map()), a.face} < std::pair{CreatorRank(s.Faces()[b.face].Map()), b.face};
            });
            TopoDS_Edge e;
            builder.MakeEdge(e);
            double first = 0.0, last = 0.0;
            if (const std::optional<Ranged<Geom_Curve>> c = ExactCurveOf(s.Faces()[creator.face].Map(), creator.picture)) {
                builder.UpdateEdge(e, c->curve, Precision::Confusion());
                builder.Range(e, c->first, c->last);
                first = c->first;
                last = c->last;
            } else {
                const Ranged<Geom2d_Curve> p = PcurveOf(s.Faces()[creator.face].Map(), surfaces[creator.face], creator.picture);
                builder.UpdateEdge(e, p.curve, surfaces[creator.face], TopLoc_Location(), Precision::Confusion());
                builder.Range(e, p.first, p.last);
                BRepLib::BuildCurve3d(e, fit);
                first = p.first;
                last = p.last;
            }
            double stated = Precision::Confusion();
            for (size_t k = 0; k < on.size(); ++k) {
                const auto twin = std::find_if(on.begin(), on.end(), [&](const Use &u) { return u.face == on[k].face && &u != &on[k]; });
                if (twin != on.end() && !on[k].isAlong)
                    continue;
                const SurfaceMap &map = s.Faces()[on[k].face].Map();
                double c0 = 0.0, c1 = 0.0;
                const Handle(Geom_Curve) inSpace = BRep_Tool::Curve(e, c0, c1);
                const Ranged<Geom_Curve> curve{inSpace, first, last};
                // as it is where it runs with the edge's curve, else made on the edge's parameter; never written further off than OCC's tolerance
                const auto pcurveOf = [&](const Edge &picture) {
                    const Handle(Geom_Surface) &surface = surfaces[on[k].face];
                    Ranged<Geom2d_Curve> own = PcurveOf(map, surface, picture);
                    if (inSpace.IsNull() || IsSameRange(own, first, last) && ApartAlong(surface, own, curve) <= Precision::Confusion())
                        return own;
                    if (const Ranged<Geom2d_Curve> stretched = OnRange(own, first, last); ApartAlong(surface, stretched, curve) <= Precision::Confusion())
                        return stretched;
                    own = PcurveAlong(map, surface, picture, curve, false);
                    double off = ApartAlong(surface, own, curve);
                    // the picture and the edge's curve were fitted each on its own, apart within the face as well: the feet lie nearer, but for beside a pole
                    if (off > Precision::Confusion()) {
                        const Ranged<Geom2d_Curve> feet = PcurveAlong(map, surface, picture, curve, true);
                        if (const double nearer = ApartAlong(surface, feet, curve); nearer < off) {
                            own = feet;
                            off = nearer;
                        }
                    }
                    // what is measured is stated, and a twentieth more, as OCC does: the places asked need not hold the largest; further off than the body's own picture, by more than the fit, is no inaccuracy but a wrong curve
                    if (off > Precision::Confusion()) {
                        if (const double worse = WorseThanOwn(map, surface, picture, own, curve); worse > fit)
                            throw std::invalid_argument("ToOCCShape: edge " + std::to_string(edge) + ", face " + std::to_string(on[k].face) + ": the curve on the face lies " + NumberText(off) +
                                                        " off the edge, " + NumberText(worse) + " more than the body's own");
                        stated = std::max(stated, 1.05 * off);
                    }
                    return own;
                };
                const std::optional<Ranged<Geom2d_Curve>> against = twin == on.end() ? std::nullopt : std::optional{pcurveOf(twin->picture)};
                Pcurve(e, on[k].face, pcurveOf(on[k].picture), against, first, last);
            }
            const Edge3d &d = s.Edges()[edge];
            builder.Add(e, vertices[d.start].Oriented(TopAbs_FORWARD));
            builder.Add(e, vertices[d.end].Oriented(TopAbs_REVERSED));
            // every curve on a face runs with the edge's by now, measured: OCC's own `SameParameter` is not asked (it takes ranges and curves for equal that are not, and
            // ends the process on very short spans)
            // on every curve: the two on a seam's face carry none of their own yet
            builder.Range(e, first, last);
            builder.UpdateEdge(e, stated);
            builder.SameRange(e, true);
            builder.SameParameter(e, true);
            return e;
        }

        TopoDS_Edge ShapeWriter::FreeEdgeOf(const Edge3d &edge) {
            const auto asOcc = [](const Curve<double, Vector3> &x) -> Ranged<Geom_Curve> {
                const Handle(Geom_BSplineCurve) c = OccCurveOf(x);
                return {c, c->FirstParameter(), c->LastParameter()};
            };
            const Ranged<Geom_Curve> c = std::visit([&](const auto &x) -> Ranged<Geom_Curve> {
                if constexpr (requires { x.map; }) {
                    if (const std::optional<Ranged<Geom_Curve>> exact = ExactCurveOf(x.map, Edge(x.curve)))
                        return *exact;
                    const std::optional<Curve<double, Vector3>> fitted = SpaceCurve(edge, {s.Vertices()[edge.start].point, s.Vertices()[edge.end].point});
                    if (!fitted)
                        throw std::invalid_argument("ToOCCShape: a curve on a fillet's surface that bounds no face is not exported yet");
                    return asOcc(*fitted);
                } else
                    return asOcc(x.curve);
            }, edge.curve);
            TopoDS_Edge e;
            builder.MakeEdge(e, c.curve, Precision::Confusion());
            builder.Range(e, c.first, c.last);
            builder.Add(e, vertices[edge.start].Oriented(TopAbs_FORWARD));
            builder.Add(e, vertices[edge.end].Oriented(TopAbs_REVERSED));
            return e;
        }

        TopoDS_Edge ShapeWriter::DegeneratedEdge(uint32_t face, const gp_Pnt2d &a, const gp_Pnt2d &b, uint32_t vertex) {
            TopoDS_Edge e;
            builder.MakeEdge(e);
            builder.UpdateEdge(e, new Geom2d_Line(a, gp_Dir2d(b.XY() - a.XY())), surfaces[face], TopLoc_Location(), Precision::Confusion());
            builder.Range(e, 0.0, a.Distance(b));
            builder.Degenerated(e, true);
            builder.Add(e, vertices[vertex].Oriented(TopAbs_FORWARD));
            builder.Add(e, vertices[vertex].Oriented(TopAbs_REVERSED));
            return e;
        }

        // OCC's (u, v) shows a sphere's pole and a cone's tip as a line: an unlinked picture there and a turn at the tip
        // become degenerated edges on the vertex the loop is at; a turn before the loop's first edge goes first
        TopoDS_Wire ShapeWriter::WireOf(uint32_t face, const Wire &loop) {
            const SurfaceMap &map = s.Faces()[face].Map();
            const size_t n = loop.Size();
            std::vector<std::optional<uint32_t>> ends(n);
            for (size_t k = 0; k < n; ++k)
                if (const Properties &p = PropsOf(loop[k]); p && p->edge3d) {
                    const Edge3d &d = s.Edges()[*p->edge3d];
                    ends[k] = s.RunsAlong(face, loop[k]) ? d.end : d.start;
                }
            const auto vertexBefore = [&](size_t k) {
                for (size_t j = 1; j <= n; ++j)
                    if (const std::optional<uint32_t> v = ends[(k + n - j) % n])
                        return *v;
                return 0u;
            };
            TopoDS_Wire w;
            builder.MakeWire(w);
            for (size_t k = 0; k < n; ++k) {
                const Edge &e = loop[k];
                const size_t before = (k + n - 1) % n;
                if (const Edge &last = loop[before]; ends[before] && std::holds_alternative<ConeMap>(map) && Norm(EndOf(last)) <= Tol(Norm(StartOf(last)))) {
                    const gp_Pnt2d in = OccUVAt(map, last, 1.0), out = OccUVAt(map, e, 0.0);
                    if (std::abs(out.X() - in.X()) > Tol(std::abs(in.X()) + std::abs(out.X())))
                        builder.Add(w, DegeneratedEdge(face, in, out, *ends[before]));
                }
                const Properties &p = PropsOf(e);
                if (!(p && p->edge3d)) {
                    const std::array<gp_Pnt2d, 2> q = *OccSegment(map, e);
                    builder.Add(w, DegeneratedEdge(face, q[0], q[1], vertexBefore(k)));
                    continue;
                }
                builder.Add(w, edges[*p->edge3d].Oriented(s.RunsAlong(face, e) ? TopAbs_FORWARD : TopAbs_REVERSED));
            }
            return w;
        }

        // a vertex's tolerance reaches its edges' 3D curves' and pcurves' ends, and is at least theirs
        void ShapeWriter::MeasureVertices() {
            std::vector<double> reach(vertices.size(), Precision::Confusion());
            for (uint32_t k = 0; k < (uint32_t)edges.size(); ++k) {
                const Edge3d &d = s.Edges()[k];
                const double tol = BRep_Tool::Tolerance(edges[k]);
                const auto widen = [&](uint32_t v, const gp_Pnt &p) {
                    reach[v] = std::max({reach[v], tol, BRep_Tool::Pnt(vertices[v]).Distance(p)});
                };
                double f, l;
                const Handle(Geom_Curve) c = BRep_Tool::Curve(edges[k], f, l);
                widen(d.start, c->Value(f));
                widen(d.end, c->Value(l));
                for (const Use &u : uses[k]) {
                    const TopoDS_Edge e = TopoDS::Edge(edges[k].Oriented(u.isAlong ? TopAbs_FORWARD : TopAbs_REVERSED));
                    const Handle(Geom2d_Curve) q = BRep_Tool::CurveOnSurface(e, faces[u.face], f, l);
                    widen(d.start, surfaces[u.face]->Value(q->Value(f).X(), q->Value(f).Y()));
                    widen(d.end, surfaces[u.face]->Value(q->Value(l).X(), q->Value(l).Y()));
                }
            }
            for (size_t v = 0; v < vertices.size(); ++v)
                builder.UpdateVertex(vertices[v], reach[v]);
        }

        TopoDS_Shape ShapeWriter::Shape() const {
            TopoDS_Compound out;
            BRep_Builder b;
            b.MakeCompound(out);
            const auto made = [&](const Shell3d &shell, bool isClosed) {
                TopoDS_Shell sh;
                b.MakeShell(sh);
                for (const OrientedFace &o : shell.faces)
                    b.Add(sh, faces[o.face].Oriented(o.isReversed ? TopAbs_REVERSED : TopAbs_FORWARD));
                sh.Closed(isClosed);
                return sh;
            };
            std::vector<bool> isUsed(s.Shells().size());
            for (const Solid3d &solid : s.Solids()) {
                TopoDS_Solid so;
                b.MakeSolid(so);
                for (const Shell3d &shell : solid.Boundary(s))
                    b.Add(so, made(shell, true));
                for (const OrientedShell &l : solid.shells)
                    isUsed[l.shell] = true;
                b.Add(out, so);
            }
            for (uint32_t k = 0; k < (uint32_t)s.Shells().size(); ++k)
                if (!isUsed[k])
                    b.Add(out, made(s.Shells()[k], s.Shells()[k].IsClosed(s)));
            for (size_t e = 0; e < edges.size(); ++e)
                if (uses[e].empty())
                    b.Add(out, edges[e]);
            return out;
        }

        // Shape adds the solids first, in the own order
        Shape3 ShapeWriter::Tagged() const {
            Shape3 out(Shape());
            const auto tag = [&](TopAbs_ShapeEnum kind, const TopoDS_Shape &sub, const Properties &p) {
                if (const int i = out.IndexOf(sub); i >= 0)
                    out.SetProps(kind, i, p);
            };
            for (size_t v = 0; v < vertices.size(); ++v)
                tag(TopAbs_VERTEX, vertices[v], s.Vertices()[v].props);
            for (size_t e = 0; e < edges.size(); ++e)
                tag(TopAbs_EDGE, edges[e], s.Edges()[e].props);
            for (size_t f = 0; f < faces.size(); ++f)
                tag(TopAbs_FACE, faces[f], s.Faces()[f].Domain().Props());
            TopoDS_Iterator child(out.OCC());
            for (size_t k = 0; k < s.Solids().size(); ++k, child.Next())
                tag(TopAbs_SOLID, child.Value(), s.Solids()[k].props);
            return out;
        }

    }

    TopoDS_Shape OccShapeOf(const Shape3d &s) {
        static Timer timing("planex brep export to OCC");
        Region timed(timing);
        return ShapeWriter(s).Shape();
    }

    Shape3 Shape3Of(const Shape3d &s) {
        static Timer timing("planex brep export to OCC with properties");
        Region timed(timing);
        return ShapeWriter(s).Tagged();
    }

}
