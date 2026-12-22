// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/brepimport.hpp"

#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_SweptSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/shape3dbuilder.hpp"
#include "planex/core/timer.hpp"
#include "planex/curves/spline.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/edgereader.hpp"
#include "planex/integrations/netgenocc/occbsplinesurface.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"

namespace planex2d {

    namespace {

        // a left-handed gp_Ax3 keeps its x and y, its main direction reversed
        AxisSystem FrameOf(const gp_Ax3 &a) {
            const Vector3 x = Vector3Of(a.XDirection().XYZ());
            return AxisSystem(Vector3Of(a.Location().XYZ()), Cross(x, Vector3Of(a.YDirection().XYZ())), x);
        }

        double SideOf(const gp_Ax3 &a) { return a.Direct() ? 1.0 : -1.0; }

        // an edge OCC holds closed on the face is a seam: the direction its two pcurves lie a range apart in is closed, its
        // first pole row the row both sides share (the last is OCC's, within its tube)
        BSplineMap SeamedOf(BSplineMap m, const TopoDS_Face &face) {
            std::array<bool, 2> isClosed{m.isUClosed, m.isVClosed};
            for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(x.Current());
                if (!BRep_Tool::IsClosed(e, face))
                    continue;
                double f, l;
                const Handle(Geom2d_Curve) a = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), face, f, l);
                const Handle(Geom2d_Curve) b = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Oriented(TopAbs_REVERSED)), face, f, l);
                const gp_Pnt2d p = a->Value(0.5 * (f + l)), q = b->Value(0.5 * (f + l));
                const double uRange = m.uKnots[m.UCount()] - m.uKnots[m.uDegree], vRange = m.vKnots[m.VCount()] - m.vKnots[m.vDegree];
                isClosed[std::abs(p.X() - q.X()) / uRange >= std::abs(p.Y() - q.Y()) / vRange ? 0 : 1] = true;
            }
            if (isClosed[0] == m.isUClosed && isClosed[1] == m.isVClosed)
                return m;
            const size_t n = m.UCount(), k = m.VCount();
            for (size_t j = 0; isClosed[0] && !m.isUClosed && j < k; ++j) {
                m.poles[(n - 1) * k + j] = m.poles[j];
                if (!m.weights.empty())
                    m.weights[(n - 1) * k + j] = m.weights[j];
            }
            for (size_t i = 0; isClosed[1] && !m.isVClosed && i < n; ++i) {
                m.poles[i * k + k - 1] = m.poles[i * k];
                if (!m.weights.empty())
                    m.weights[i * k + k - 1] = m.weights[i * k];
            }
            return BSplineMap(m.uDegree, m.vDegree, std::move(m.uKnots), std::move(m.vKnots), std::move(m.poles), std::move(m.weights),
                              isClosed[0], isClosed[1]);
        }

        // a degenerated edge OCC holds on the face is a pole: the border pole row its pcurve runs along is one point, its
        // first pole (the others are OCC's, within its tube)
        BSplineMap PoledOf(BSplineMap m, const TopoDS_Face &face) {
            const size_t n = m.UCount(), k = m.VCount();
            bool isChanged = false;
            for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(x.Current());
                if (!BRep_Tool::Degenerated(e))
                    continue;
                double f, l;
                const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, face, f, l);
                const gp_Pnt2d a = c->Value(f), b = c->Value(l);
                const double u0 = m.uKnots[m.uDegree], u1 = m.uKnots[n], v0 = m.vKnots[m.vDegree], v1 = m.vKnots[k];
                if (std::abs(a.X() - b.X()) / (u1 - u0) >= std::abs(a.Y() - b.Y()) / (v1 - v0)) {
                    const size_t j = std::abs(a.Y() - v0) <= std::abs(a.Y() - v1) ? 0 : k - 1;
                    for (size_t i = 1; i < n; ++i)
                        m.poles[i * k + j] = m.poles[j];
                } else {
                    const size_t i = std::abs(a.X() - u0) <= std::abs(a.X() - u1) ? 0 : n - 1;
                    for (size_t j = 1; j < k; ++j)
                        m.poles[i * k + j] = m.poles[i * k];
                }
                isChanged = true;
            }
            if (!isChanged)
                return m;
            return BSplineMap(m.uDegree, m.vDegree, std::move(m.uKnots), std::move(m.vKnots), std::move(m.poles), std::move(m.weights), m.isUClosed,
                              m.isVClosed);
        }

        // OCC's (u, v) of a face in ours: (su u + shear v, sv v + ov), an angle run through quarter arcs first where isTurned;
        // or on a cone's sector (a plane's turned line's too) theta = su u, the distance from the tip s = coneStart + sv v and
        // the sector's point s (cos(theta sin), -sin(theta sin))
        class FaceReader {
            private:
                TopoDS_Face face;
                BRepAdaptor_Surface surface;
                SurfaceMap map;
                double su = 1.0, sv = 1.0, shear = 0.0, ov = 0.0;
                std::array<bool, 2> isTurned{};
                bool isSector = false;
                double coneStart = 0.0, coneSine = 0.0;

            public:
                FaceReader(const TopoDS_Face &f, size_t index) : face(f), surface(f) {
                    const std::string name = "Shape3dOf: face " + std::to_string(index);
                    switch (surface.GetType()) {
                        case GeomAbs_Plane:
                            map = PlaneMap{FrameOf(surface.Plane().Position())};
                            break;
                        case GeomAbs_Cylinder: {
                            const gp_Cylinder c = surface.Cylinder();
                            su = c.Radius();
                            sv = SideOf(c.Position());
                            map = CylinderMap{FrameOf(c.Position()), c.Radius()};
                            break;
                        }
                        case GeomAbs_Sphere: {
                            const gp_Sphere s = surface.Sphere();
                            su = s.Radius();
                            sv = s.Radius() * SideOf(s.Position());
                            map = SphereMap{FrameOf(s.Position()), s.Radius()};
                            break;
                        }
                        case GeomAbs_Torus: {
                            const gp_Torus t = surface.Torus();
                            if (!(t.MinorRadius() < t.MajorRadius())) {
                                double u0, u1, v0, v1;
                                BRepTools::UVBounds(face, u0, u1, v0, v1);
                                Spindle(FrameOf(t.Position()), t.MajorRadius(), t.MinorRadius(), SideOf(t.Position()), 0.0, v0, v1, name);
                                break;
                            }
                            su = t.MajorRadius() + t.MinorRadius();
                            sv = t.MinorRadius() * SideOf(t.Position());
                            map = TorusMap{FrameOf(t.Position()), t.MajorRadius(), t.MinorRadius()};
                            break;
                        }
                        case GeomAbs_Cone: {
                            const gp_Cone c = surface.Cone();
                            const gp_Ax3 &a = c.Position();
                            sv = c.SemiAngle() > 0.0 ? 1.0 : -1.0;
                            const Vector3 n = Vector3Of(a.Direction().XYZ()) * sv, x = Vector3Of(a.XDirection().XYZ());
                            su = Dot(Cross(n, x), Vector3Of(a.YDirection().XYZ())) > 0.0 ? 1.0 : -1.0;
                            coneSine = std::sin(std::abs(c.SemiAngle()));
                            coneStart = c.RefRadius() / coneSine;
                            isSector = true;
                            map = ConeMap{AxisSystem(Vector3Of(c.Apex().XYZ()), n, x), std::abs(c.SemiAngle()), MiddleAngle()};
                            break;
                        }
                        case GeomAbs_SurfaceOfExtrusion:
                        case GeomAbs_SurfaceOfRevolution:
                        case GeomAbs_BSplineSurface: {
                            try {
                                if (surface.GetType() == GeomAbs_BSplineSurface || !IsOwnKind()) {
                                    BSplineMap m = SeamedOf(PoledOf(BSplineOf(BRep_Tool::Surface(face)), face), face);
                                    su = m.uScale;
                                    sv = m.vScale;
                                    map = std::move(m);
                                }
                            } catch (const std::invalid_argument &e) {
                                throw std::invalid_argument(name + ": " + e.what());
                            }
                            break;
                        }
                        case GeomAbs_OffsetSurface: {
                            const Handle(Geom_OffsetSurface) offset = Handle(Geom_OffsetSurface)::DownCast(BRep_Tool::Surface(face));
                            try {
                                if (offset.IsNull())
                                    throw std::invalid_argument("its offset surface is trimmed");
                                OffsetMap m(SeamedOf(PoledOf(BSplineOf(offset->BasisSurface()), face), face), offset->Offset());
                                su = m.uScale;
                                sv = m.vScale;
                                map = std::move(m);
                            } catch (const std::invalid_argument &e) {
                                throw std::invalid_argument(name + ": " + e.what());
                            }
                            break;
                        }
                        default: {
                            static constexpr const char *kinds[] = {"", "", "", "", "", "a Bezier surface", "", "", "", "an offset surface",
                                                                    "another kind of surface"};
                            throw std::invalid_argument(name + " lies on " + kinds[std::min((int)surface.GetType(), 10)] +
                                                        "; only planes, cylinders, cones, spheres, tori, B-spline surfaces, surfaces of "
                                                        "revolution and of extrusion and their offsets are imported");
                        }
                    }
                }

                // a torus of tube radius r at or above its radius R (the frame's x towards the tube's centre), the tube's angle way v + start: the part the
                // face's v range lies on, the inner one seen from across the axis (R negative, x turned round, the angle from pi backwards)
                void Spindle(const AxisSystem &frame, double R, double r, double way, double start, double v0, double v1, const std::string &name) {
                    const double pi = std::numbers::pi, middle = way * 0.5 * (v0 + v1) + start, half = 0.5 * std::abs(v1 - v0);
                    const bool isInner = R + r * std::cos(middle) < 0.0;
                    const TorusMap torus = isInner ? TorusMap{AxisSystem(frame.Origin(), frame.Normal(), frame.XDirection() * -1.0), -R, r} : TorusMap{frame, R, r};
                    const double own = isInner ? pi - middle : middle, turns = std::round(own / (2.0 * pi));
                    if (std::abs(own - 2.0 * pi * turns) + half > torus.TubeEnd() / r + 1e-7)
                        throw std::invalid_argument(name + " lies on both parts of a torus whose tube reaches over its axis (tube radius " + NumberText(r) + ", radius " +
                                                    NumberText(R) + ")");
                    su = torus.majorRadius + r;
                    sv = r * (isInner ? -way : way);
                    ov = r * ((isInner ? pi - start : start) - 2.0 * pi * turns);
                    map = torus;
                }

                // a B-spline surface as it is, a surface of revolution or of extrusion as an exact B-spline over the face's range
                BSplineMap BSplineOf(const Handle(Geom_Surface) &given) {
                    const Handle(Geom_RectangularTrimmedSurface) trimmed = Handle(Geom_RectangularTrimmedSurface)::DownCast(given);
                    const Handle(Geom_Surface) s = trimmed.IsNull() ? given : trimmed->BasisSurface();
                    if (!s->IsKind(STANDARD_TYPE(Geom_SweptSurface)))
                        return BSplineMapOf(given);
                    double u0, u1, v0, v1;
                    BRepTools::UVBounds(face, u0, u1, v0, v1);
                    SweptMap swept = SweptMapOf(s, u0, u1, v0, v1);
                    isTurned = swept.isTurned;
                    return std::move(swept.map);
                }

                // a line or a circle swept into one of the five kinds, the file's numbers deciding within the face's tolerance
                // (the swept curve off that kind by at most it over the face's range): an extruded line a plane, a circle
                // extruded along its axis a cylinder; a line turned about an axis it is parallel to a cylinder, about one it meets
                // at a right angle a plane, about one it meets otherwise a cone; a circle turned about an axis in its plane a
                // sphere where its centre is on the axis, else a torus where its radius is below the centre's distance
                bool IsOwnKind() {
                    const Handle(Geom_RectangularTrimmedSurface) trimmed = Handle(Geom_RectangularTrimmedSurface)::DownCast(BRep_Tool::Surface(face));
                    const Handle(Geom_Surface) s = trimmed.IsNull() ? BRep_Tool::Surface(face) : trimmed->BasisSurface();
                    Handle(Geom_Curve) c = Handle(Geom_SweptSurface)::DownCast(s)->BasisCurve();
                    while (c->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
                        c = Handle(Geom_TrimmedCurve)::DownCast(c)->BasisCurve();
                    const Handle(Geom_Line) line = Handle(Geom_Line)::DownCast(c);
                    const Handle(Geom_Circle) circle = Handle(Geom_Circle)::DownCast(c);
                    if (line.IsNull() && circle.IsNull())
                        return false;
                    double u0, u1, v0, v1;
                    BRepTools::UVBounds(face, u0, u1, v0, v1);
                    const double tol = std::min(BRep_Tool::Tolerance(face), 1e-7), reach = std::max(std::abs(v0), std::abs(v1));
                    if (const Handle(Geom_SurfaceOfLinearExtrusion) e = Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(s); !e.IsNull()) {
                        const Vector3 d = Vector3Of(e->Direction().XYZ());
                        if (!line.IsNull()) {
                            const Vector3 l = Vector3Of(line->Lin().Direction().XYZ()), n = Cross(l, d);
                            if (!(Norm(n) > 0.0))
                                throw std::invalid_argument("its line is extruded along itself");
                            shear = Dot(d, l);
                            sv = Norm(n);
                            map = PlaneMap{AxisSystem(Vector3Of(line->Lin().Location().XYZ()), n, l)};
                            return true;
                        }
                        const Vector3 axis = Vector3Of(circle->Position().Direction().XYZ());
                        const double side = Dot(d, axis) > 0.0 ? 1.0 : -1.0;
                        if (Norm(d - axis * side) * reach > tol)
                            return false;
                        su = circle->Radius();
                        sv = side;
                        map = CylinderMap{FrameOf(gp_Ax3(circle->Position())), circle->Radius()};
                        return true;
                    }
                    const gp_Ax1 turn = Handle(Geom_SurfaceOfRevolution)::DownCast(s)->Axis();
                    const Vector3 o = Vector3Of(turn.Location().XYZ()), a = Vector3Of(turn.Direction().XYZ());
                    if (!line.IsNull()) {
                        const Vector3 l = Vector3Of(line->Lin().Direction().XYZ()), w = Vector3Of(line->Lin().Location().XYZ()) - o;
                        const Vector3 out = w - a * Dot(w, a);
                        const double along = Dot(l, a), side = along > 0.0 ? 1.0 : -1.0;
                        if (Norm(l - a * side) * reach <= tol) {
                            if (!(Norm(out) > tol))
                                throw std::invalid_argument("its line lies on the axis it turns about");
                            su = Norm(out);
                            sv = side;
                            map = CylinderMap{AxisSystem(o + a * Dot(w, a), a, out), Norm(out)};
                            return true;
                        }
                        const Vector3 n = Cross(l, a);
                        if (std::abs(Dot(w, n)) / Norm(n) > tol)
                            return false;
                        const double at = (along * Dot(w, a) - Dot(w, l)) / (1.0 - along * along), way = v0 + v1 > 2.0 * at ? 1.0 : -1.0;
                        if ((v0 - at) * (v1 - at) < 0.0)
                            throw std::invalid_argument("its line crosses the axis it turns about");
                        const Vector3 tip = o + w + l * at, g = l * way;
                        isSector = true;
                        sv = way;
                        coneStart = -way * at;
                        if (std::abs(along) * std::max(std::abs(v0 - at), std::abs(v1 - at)) <= tol) {
                            coneSine = 1.0;
                            su = -1.0;
                            map = PlaneMap{AxisSystem(tip, a, g)};
                            return true;
                        }
                        const Vector3 up = a * (Dot(g, a) > 0.0 ? 1.0 : -1.0);
                        coneSine = Norm(n);
                        su = Dot(up, a) > 0.0 ? 1.0 : -1.0;
                        map = ConeMap{AxisSystem(tip, up, g), std::atan2(coneSine, std::abs(along)), MiddleAngle()};
                        return true;
                    }
                    const gp_Ax2 &k = circle->Position();
                    const Vector3 centre = Vector3Of(k.Location().XYZ()), across = Vector3Of(k.Direction().XYZ());
                    const double r = circle->Radius();
                    if (std::abs(Dot(across, a)) * (Norm(centre - o) + r) > tol || std::abs(Dot(o - centre, across)) > tol)
                        return false;
                    const Vector3 foot = o + a * Dot(centre - o, a), out = centre - foot, around = Cross(a, across);
                    const double gamma = std::atan2(Dot(a, Vector3Of(k.YDirection().XYZ())), Dot(a, Vector3Of(k.XDirection().XYZ())));
                    const double middle = 0.5 * (v0 + v1), quarter = 0.5 * std::numbers::pi, turnAngle = 2.0 * std::numbers::pi;
                    if (!(Norm(out) > tol)) {
                        const double way = std::cos(middle + quarter - gamma) >= 0.0 ? 1.0 : -1.0;
                        const double turns = std::round((way * middle + quarter - way * gamma) / turnAngle);
                        su = r;
                        sv = r * way;
                        ov = r * (quarter - way * gamma - turnAngle * turns);
                        map = SphereMap{AxisSystem(centre, a, around * way), r};
                        return true;
                    }
                    const double way = Dot(out, around) > 0.0 ? 1.0 : -1.0;
                    if (!(r < Norm(out))) {
                        Spindle(AxisSystem(foot, a, out), Norm(out), r, way, quarter - way * gamma, v0, v1, "it");
                        return true;
                    }
                    su = Norm(out) + r;
                    sv = r * way;
                    ov = r * (quarter - way * gamma);
                    map = TorusMap{AxisSystem(foot, a, out), Norm(out), r};
                    return true;
                }

                // the cone's window: the middle of the face's angles about the axis, so that the turn nearest it is the face's
                double MiddleAngle() const {
                    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
                    for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
                        double f, l;
                        const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Current()), face, f, l);
                        for (double t : {f, 0.5 * (f + l), l}) {
                            lo = std::min(lo, su * c->Value(t).X());
                            hi = std::max(hi, su * c->Value(t).X());
                        }
                    }
                    return 0.5 * (lo + hi);
                }

                const SurfaceMap &Map() const { return map; }

                Vertex UV(const gp_Pnt2d &q) const {
                    if (isSector) {
                        const double s = coneStart + sv * q.Y(), phi = su * q.X() * coneSine;
                        return {s * std::cos(phi), -s * std::sin(phi)};
                    }
                    const double u = isTurned[0] ? QuarterArcsAt(q.X()) : q.X(), v = isTurned[1] ? QuarterArcsAt(q.Y()) : q.Y();
                    return {su * u + shear * v, sv * v + ov};
                }

                // a B-spline face's (u, v) is OCC's scaled, a plane's OCC's mapped (UV): the picture of an edge is OCC's pcurve
                // mapped, from a to b, on a plane where the edge bounds a B-spline face (no cut to fit it to). Where an angle runs
                // through quarter arcs only a line along u or v stays one; other pictures there, and on a sector, are fitted
                std::optional<Edge> StoredPicture(const TopoDS_Edge &use, const Vertex &a, const Vertex &b, bool isBesideBSpline,
                                                  const std::string &name) const {
                    if (isSector || (!std::holds_alternative<BSplineMap>(map) && !std::holds_alternative<OffsetMap>(map) &&
                                     !(isBesideBSpline && std::holds_alternative<PlaneMap>(map))))
                        return std::nullopt;
                    double f, l;
                    const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(use, face, f, l);
                    Handle(Geom2d_Curve) basis = c;
                    while (basis->IsKind(STANDARD_TYPE(Geom2d_TrimmedCurve)))
                        basis = Handle(Geom2d_TrimmedCurve)::DownCast(basis)->BasisCurve();
                    const bool isTurning = isTurned[0] || isTurned[1];
                    if (const Handle(Geom2d_Line) line = Handle(Geom2d_Line)::DownCast(basis); !line.IsNull()) {
                        if (isTurning && line->Direction().X() != 0.0 && line->Direction().Y() != 0.0)
                            return std::nullopt;
                        return Line(a, b);
                    }
                    if (isTurning)
                        return std::nullopt;
                    Curve<double, Vertex> scaled = CurveOf(Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(c, f, l)));
                    for (Vertex &p : scaled.poles)
                        p = UV(gp_Pnt2d(p.x, p.y));
                    std::vector<Spline> pieces = Spline::FromCurve(scaled);
                    if (pieces.size() != 1)
                        throw std::invalid_argument(name + ": its pcurve is " + std::to_string(pieces.size()) + " splines, not one");
                    pieces.front().Trim(a, b);
                    return pieces.front();
                }

                std::array<gp_Pnt2d, 2> Ends(const TopoDS_Edge &e) const {
                    double f, l;
                    const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, face, f, l);
                    return {c->Value(f), c->Value(l)};
                }

                // OCC's normal points out of the face's material where the face is forward; ours may be its opposite
                bool IsFlipped(const TopoDS_Edge &e) const {
                    double f, l;
                    const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, face, f, l);
                    const gp_Pnt2d q = c->Value(0.5 * (f + l));
                    gp_Pnt p;
                    gp_Vec du, dv;
                    surface.D1(q.X(), q.Y(), p, du, dv);
                    return Dot(Normal(map, UV(q)), Vector3Of(du.Crossed(dv).XYZ())) < 0.0;
                }

                // a cone's tip is (0, 0); at a sphere's pole every u is the vertex, so the pictures keep near's; on a B-spline
                // face's pole row likewise the coordinate along the row
                Vertex Corner(const Vector3 &p, const Vertex &near, bool isSingular) const {
                    if (const SphereMap *s = std::get_if<SphereMap>(&map); s && isSingular)
                        return {near.x, std::copysign(s->radius * std::numbers::pi / 2.0, s->frame.Height(p))};
                    if (const TorusMap *t = std::get_if<TorusMap>(&map); t && isSingular)
                        return {near.x, std::copysign(t->TubeEnd(), near.y)};
                    if (isSingular && std::holds_alternative<ConeMap>(map))
                        return {0.0, 0.0};
                    if ((std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map)) && isSingular) {
                        const BSplineMap::PoleRow row = PoleRowNear(p);
                        return row.isAlongU ? Vertex{near.x, row.at} : Vertex{row.at, near.y};
                    }
                    return NearestCopy(map, p, near);
                }

                Vector3 SingularPoint(const Vector3 &p) const {
                    if (const PlaneMap *s = std::get_if<PlaneMap>(&map))
                        return s->frame.Origin();
                    if (const SphereMap *s = std::get_if<SphereMap>(&map))
                        return s->frame.Origin() + s->frame.Normal() * std::copysign(s->radius, s->frame.Height(p));
                    if (const TorusMap *t = std::get_if<TorusMap>(&map))
                        return t->ToXYZ({0.0, std::copysign(t->TubeEnd(), t->frame.Height(p))});
                    if (std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map))
                        return PoleRowNear(p).point;
                    return std::get<ConeMap>(map).frame.Origin();
                }

                // a degenerated edge's vertex on a B-spline face or its offset: the pole row nearest it (the file's point within its tolerance)
                BSplineMap::PoleRow PoleRowNear(const Vector3 &p) const {
                    const OffsetMap *moved = std::get_if<OffsetMap>(&map);
                    const std::vector<BSplineMap::PoleRow> rows = moved ? moved->PoleRows() : std::get<BSplineMap>(map).PoleRows();
                    if (rows.empty())
                        throw std::invalid_argument("a degenerated edge lies on a B-spline face none of whose border pole rows is one point");
                    return *std::min_element(rows.begin(), rows.end(), [&](const BSplineMap::PoleRow &x, const BSplineMap::PoleRow &y) {
                        return Norm(x.point - p) < Norm(y.point - p);
                    });
                }
        };

    }

    // given's properties by OCC's map index (TopExp::MapShapes's order, from 0); the cleanup hands the vertices' and edges'
    // on. A degenerated edge has no own entity: its properties are dropped. Each entity keeps the tolerance OCC stored for
    // it, 1e-7 at most
    static Shape3d Shape3dOf(const TopoDS_Shape &shape, const Shape3 *given) {
        static constexpr double tube = 1e-7;
        static Timer timing("planex brep import from OCC");
        Region timed(timing);
        TopTools_IndexedMapOfShape vertices, edges, faces;
        TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
        TopExp::MapShapes(shape, TopAbs_EDGE, edges);
        TopExp::MapShapes(shape, TopAbs_FACE, faces);
        TopTools_IndexedDataMapOfShapeListOfShape vertexFaces, edgeFaces;
        TopExp::MapShapesAndAncestors(shape, TopAbs_VERTEX, TopAbs_FACE, vertexFaces);
        TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, edgeFaces);

        std::vector<FaceReader> readers;
        for (int i = 1; i <= faces.Extent(); ++i)
            readers.emplace_back(TopoDS::Face(faces(i).Oriented(TopAbs_FORWARD)), (size_t)i - 1);
        const auto mapsOf = [&](const TopTools_ListOfShape &on) {
            std::vector<const SurfaceMap *> out;
            for (const TopoDS_Shape &f : on)
                if (const SurfaceMap *m = &readers[faces.FindIndex(f) - 1].Map(); std::count(out.begin(), out.end(), m) == 0)
                    out.push_back(m);
            return out;
        };
        const auto indexOf = [&](const TopoDS_Shape &v) { return (uint32_t)vertices.FindIndex(v) - 1; };

        // a degenerated edge's vertex is its cone's tip or its sphere's pole
        std::vector<bool> isSingular(vertices.Extent());
        std::vector<Vector3> points(vertices.Extent());
        for (int i = 1; i <= edges.Extent(); ++i)
            if (const TopoDS_Edge &e = TopoDS::Edge(edges(i)); BRep_Tool::Degenerated(e)) {
                const uint32_t v = indexOf(TopExp::FirstVertex(e));
                isSingular[v] = true;
                points[v] = readers[faces.FindIndex(edgeFaces.FindFromKey(e).First()) - 1].SingularPoint(
                    Vector3Of(BRep_Tool::Pnt(TopExp::FirstVertex(e)).XYZ()));
            }
        const auto propsOf = [&](TopAbs_ShapeEnum kind, int i) { return given ? given->Props(kind, i) : Properties(); };
        Shape3dBuilder builder("Shape3dOf");
        for (int i = 1; i <= vertices.Extent(); ++i) {
            if (!isSingular[i - 1])
                points[i - 1] = Snapped(mapsOf(vertexFaces.FindFromKey(vertices(i))), Vector3Of(BRep_Tool::Pnt(TopoDS::Vertex(vertices(i))).XYZ()));
            builder.AddVertex(points[i - 1], propsOf(TopAbs_VERTEX, i - 1), std::min(BRep_Tool::Tolerance(TopoDS::Vertex(vertices(i))), tube));
        }
        std::vector<std::optional<uint32_t>> linkOf(edges.Extent());
        for (int i = 1; i <= edges.Extent(); ++i) {
            const TopoDS_Edge e = TopoDS::Edge(edges(i).Oriented(TopAbs_FORWARD));
            if (BRep_Tool::Degenerated(e))
                continue;
            const uint32_t from = indexOf(TopExp::FirstVertex(e)), to = indexOf(TopExp::LastVertex(e));
            if (edgeFaces.FindFromKey(e).IsEmpty()) {
                builder.AddFreeEdge(Edge3d{EdgeReader(e, points[from], points[to], {}).FreeCurve(), from, to, {}, propsOf(TopAbs_EDGE, i - 1), std::min(BRep_Tool::Tolerance(e), tube)});
                continue;
            }
            int creator = -1;
            for (const TopoDS_Shape &f : edgeFaces.FindFromKey(e)) {
                const int k = faces.FindIndex(f) - 1;
                if (creator < 0 || std::pair{CreatorRank(readers[k].Map()), k} < std::pair{CreatorRank(readers[creator].Map()), creator})
                    creator = k;
            }
            linkOf[i - 1] = builder.AddEdge(from, to, (uint32_t)creator, propsOf(TopAbs_EDGE, i - 1), std::min(BRep_Tool::Tolerance(e), tube));
        }

        std::vector<std::vector<Shape3dBuilder::Picture>> pictures(faces.Extent());
        std::vector<std::vector<std::pair<size_t, size_t>>> usesOf(edges.Extent());
        std::vector<std::vector<std::optional<Edge>>> storedOf(edges.Extent());
        std::vector<bool> isFlipped(faces.Extent());
        for (int i = 1; i <= faces.Extent(); ++i) {
            const TopoDS_Face face = TopoDS::Face(faces(i).Oriented(TopAbs_FORWARD));
            const FaceReader &reader = readers[i - 1];
            bool isOriented = false;
            for (TopExp_Explorer w(face, TopAbs_WIRE); w.More(); w.Next()) {
                std::vector<TopoDS_Edge> uses;
                std::vector<TopoDS_Vertex> corners;
                for (BRepTools_WireExplorer x(TopoDS::Wire(w.Current()), face); x.More(); x.Next()) {
                    uses.push_back(x.Current());
                    corners.push_back(x.CurrentVertex());
                }
                std::vector<std::array<gp_Pnt2d, 2>> params;
                for (const TopoDS_Edge &e : uses)
                    params.push_back(reader.Ends(e));
                std::vector<std::array<Vertex, 2>> ends(uses.size());
                std::vector<Vertex> corner(uses.size());
                const auto realEdgeAt = [&](size_t c) -> const TopoDS_Edge & {
                    return BRep_Tool::Degenerated(uses[c]) ? uses[(c + uses.size() - 1) % uses.size()] : uses[c];
                };
                for (size_t k = 0; k < uses.size(); ++k) {
                    const size_t j = (k + uses.size() - 1) % uses.size();
                    const size_t in = uses[k].Orientation() == TopAbs_REVERSED ? 1 : 0, out = uses[j].Orientation() == TopAbs_REVERSED ? 0 : 1;
                    const uint32_t v = indexOf(corners[k]);
                    const Vertex near = reader.UV(gp_Pnt2d((params[k][in].XY() + params[j][out].XY()) * 0.5));
                    corner[k] = reader.Corner(points[v], near, isSingular[v]);
                    // a vertex met again round the face (across a seam) is the first corner moved by whole turns: read from
                    // the file's own numbers the two are a turn apart only to their digits. A cone's turn is no translation. A
                    // pole is every u: there only the same edge's other use (a seam's) is a turned copy
                    for (size_t m = 0; m < k && !std::holds_alternative<ConeMap>(reader.Map()); ++m)
                        if (indexOf(corners[m]) == v) {
                            const Vertex turned = NearestCopy(reader.Map(), corner[m], corner[k]);
                            if (!isSingular[v] || (turned != corner[m] && realEdgeAt(m).IsSame(realEdgeAt(k))))
                                corner[k] = turned;
                            break;
                        }
                    ends[k][in] = ends[j][out] = corner[k];
                }
                for (size_t k = 0; k < uses.size(); ++k) {
                    const TopoDS_Edge e = TopoDS::Edge(uses[k].Oriented(TopAbs_FORWARD));
                    const uint32_t from = indexOf(TopExp::FirstVertex(e)), to = indexOf(TopExp::LastVertex(e));
                    const int index = edges.FindIndex(e) - 1;
                    if (BRep_Tool::Degenerated(e)) {
                        if (ends[k][0] != ends[k][1])
                            pictures[i - 1].push_back({Line(ends[k][0], ends[k][1]), std::nullopt, from, to});
                        continue;
                    }
                    if (!isOriented) {
                        isFlipped[i - 1] = reader.IsFlipped(e);
                        isOriented = true;
                    }
                    usesOf[index].emplace_back(i - 1, pictures[i - 1].size());
                    const std::vector<const SurfaceMap *> beside = mapsOf(edgeFaces.FindFromKey(e));
                    const bool isBesideBSpline =
                        std::any_of(beside.begin(), beside.end(), [](const SurfaceMap *m) { return std::holds_alternative<BSplineMap>(*m) || std::holds_alternative<OffsetMap>(*m); });
                    storedOf[index].push_back(reader.StoredPicture(uses[k], ends[k][0], ends[k][1], isBesideBSpline,
                                                                  "Shape3dOf: face " + std::to_string(i - 1) + ", edge " + std::to_string(index)));
                    pictures[i - 1].push_back({Line(ends[k][0], ends[k][1]), linkOf[index], from, to});
                }
            }
        }
        for (int i = 1; i <= edges.Extent(); ++i) {
            const TopoDS_Edge e = TopoDS::Edge(edges(i).Oriented(TopAbs_FORWARD));
            if (!linkOf[i - 1])
                continue;
            std::vector<EdgeReader::Use> uses;
            for (size_t u = 0; u < usesOf[i - 1].size(); ++u) {
                const auto &[f, k] = usesOf[i - 1][u];
                uses.push_back({&readers[f].Map(), StartOf(pictures[f][k].edge), EndOf(pictures[f][k].edge), storedOf[i - 1][u]});
            }
            const EdgeReader reader(e, points[indexOf(TopExp::FirstVertex(e))], points[indexOf(TopExp::LastVertex(e))],
                                    mapsOf(edgeFaces.FindFromKey(e)));
            const std::vector<Edge> courses = reader.Pictures(uses, "Shape3dOf: edge " + std::to_string(i - 1));
            for (size_t u = 0; u < uses.size(); ++u)
                pictures[usesOf[i - 1][u].first][usesOf[i - 1][u].second].edge = courses[u];
        }
        for (int i = 0; i < faces.Extent(); ++i)
            builder.AddFace(readers[i].Map(), std::move(pictures[i]), propsOf(TopAbs_FACE, i), {}, std::min(BRep_Tool::Tolerance(TopoDS::Face(faces(i + 1))), tube));

        const auto use = [&](const TopoDS_Shape &f) {
            const int k = faces.FindIndex(f) - 1;
            return OrientedFace{(uint32_t)k, (f.Orientation() == TopAbs_REVERSED) != isFlipped[k]};
        };
        builder.Clean();
        Shape3d out = builder.Build();
        TopTools_IndexedMapOfShape shells;
        TopExp::MapShapes(shape, TopAbs_SHELL, shells);
        std::vector<Shell3d> made((size_t)shells.Extent());
        for (int i = 1; i <= shells.Extent(); ++i)
            for (TopExp_Explorer fe(shells(i), TopAbs_FACE); fe.More(); fe.Next())
                made[(size_t)i - 1].faces.push_back(use(fe.Current()));
        // OCC's faces face out of their solid: a void's shell, each but the one whose box holds the others, is turned
        std::vector<Solid3d> solids;
        std::vector<int> solidOrder;
        for (TopExp_Explorer so(shape, TopAbs_SOLID); so.More(); so.Next()) {
            if (given)
                solidOrder.push_back(given->IndexOf(so.Current()));
            std::vector<uint32_t> held;
            std::vector<BBox3> boxes;
            for (TopExp_Explorer sh(so.Current(), TopAbs_SHELL); sh.More(); sh.Next()) {
                held.push_back((uint32_t)shells.FindIndex(sh.Current()) - 1);
                boxes.push_back(made[held.back()].Box(out));
            }
            Solid3d solid;
            for (size_t k = 0; k < held.size(); ++k) {
                const bool isOuter = std::all_of(boxes.begin(), boxes.end(), [&](const BBox3 &b) { return boxes[k].Holds(b); });
                if (!isOuter)
                    for (OrientedFace &o : made[held[k]].faces)
                        o.isReversed = !o.isReversed;
                solid.shells.insert(isOuter ? solid.shells.begin() : solid.shells.end(), OrientedShell{held[k], !isOuter});
            }
            solids.push_back(std::move(solid));
        }
        for (Shell3d &shell : made)
            out.AddShell(std::move(shell));
        for (TopExp_Explorer fe(shape, TopAbs_FACE, TopAbs_SHELL); fe.More(); fe.Next())
            out.AddShell(Shell3d{{use(fe.Current())}});
        for (Solid3d &solid : solids)
            out.AddSolid(std::move(solid));
        if (const std::vector<std::string> problems = out.Check(); !problems.empty()) {
            std::string text;
            for (const std::string &p : problems)
                text += (text.empty() ? "" : "; ") + p;
            throw std::invalid_argument("Shape3dOf: the shells are not valid: " + text);
        }
        for (uint32_t k = 0; given && k < (uint32_t)solidOrder.size(); ++k)
            out.SetSolidProps(k, given->Props(TopAbs_SOLID, solidOrder[k]));
        return out;
    }

    Shape3d Shape3dOf(const TopoDS_Shape &shape) { return Shape3dOf(shape, nullptr); }

    Shape3d Shape3dOf(const Shape3 &shape) { return Shape3dOf(shape.OCC(), &shape); }

}
