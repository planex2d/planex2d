// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/develop.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Ax2.hxx>
#include <BRep_Builder.hxx>
#include <TColStd_HArray1OfReal.hxx>
#include <Geom_Line.hxx>
#include <Geom_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <GCE2d_MakeSegment.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepLib.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Precision.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/project.hpp"

namespace planex2d {

    namespace {

        constexpr double inf = std::numeric_limits<double>::infinity();

        Handle(Geom_Surface) Untrimmed(const TopoDS_Face &face) {
            Handle(Geom_Surface) s = BRep_Tool::Surface(face);
            if (Handle(Geom_RectangularTrimmedSurface) t = Handle(Geom_RectangularTrimmedSurface)::DownCast(s); !t.IsNull())
                return t->BasisSurface();
            return s;
        }

    }

    Development::Development(const TopoDS_Face &face, const AxisSystem &plane, const std::optional<Vector3> &origin, std::optional<DevelopMode> mode)
        : surface(Untrimmed(face)), plane(plane) {
        const GeomAdaptor_Surface s(surface);
        type = s.GetType();
        if (type == GeomAbs_Cylinder) {
            axis = s.Cylinder().Axis();
            speed = 1.0;
            vmin = -inf;
            vmax = inf;
        } else if (type == GeomAbs_Cone) {
            const gp_Cone cone = s.Cone();
            axis = cone.Axis();
            speed = 1.0;
            sine = std::abs(std::sin(cone.SemiAngle()));
            apex = -cone.RefRadius() / std::sin(cone.SemiAngle());
            vmin = std::sin(cone.SemiAngle()) > 0.0 ? apex : -inf;
            vmax = std::sin(cone.SemiAngle()) > 0.0 ? inf : apex;
            end = "the cone's apex";
        } else if (type == GeomAbs_Sphere) {
            axis = s.Sphere().Position().Axis();
            speed = s.Sphere().Radius();
            vmin = -0.5 * std::numbers::pi;
            vmax = 0.5 * std::numbers::pi;
            end = "a pole of the sphere";
        } else if (type == GeomAbs_Torus) {
            axis = s.Torus().Axis();
            speed = s.Torus().MinorRadius();
            vmin = -inf;
            vmax = inf;
        } else if (type == GeomAbs_SurfaceOfRevolution) {
            axis = s.AxeOfRevolution();
            vmin = s.FirstVParameter();
            vmax = s.LastVParameter();
            end = "the end of the revolved profile";
        } else {
            throw std::invalid_argument("Develop: the face is no surface of revolution (a cylinder, cone, sphere, torus or revolved "
                                        "profile); Projection puts an object onto any face");
        }
        this->mode = mode.value_or(type == GeomAbs_Cylinder || type == GeomAbs_Cone ? DevelopMode::Exact : DevelopMode::HV);
        const gp_Pnt o(ToOCC(origin.value_or(plane.Origin())));
        if (gp_Lin(axis).Distance(o) <= Precision::Confusion())
            throw std::invalid_argument("Develop: the origin lies on the surface's axis, where a whole circle is as near; give origin=");
        const double reach = 10.0 * (o.Distance(axis.Location()) + 1.0);
        GeomAPI_ProjectPointOnSurf nearest(o, surface, 0.0, 2.0 * std::numbers::pi, std::max(vmin, -reach), std::min(vmax, reach),
                                           Precision::Confusion());
        if (nearest.NbPoints() == 0)
            throw std::invalid_argument("Develop: the origin has no nearest point on the surface; give origin=");
        nearest.LowerDistanceParameters(u0, v0);
        gp_Pnt p;
        gp_Vec du, dv;
        surface->D1(u0, v0, p, du, dv);
        if (du.Magnitude() <= Precision::Confusion())
            throw std::invalid_argument("Develop: the origin's nearest point is " + std::string(end) + ", where the surface has no circle; give origin=");
        const gp_Dir ec(du), em(dv);
        const gp_Vec normal = gp_Vec(ec).Crossed(gp_Vec(em));
        const gp_Vec h(ToOCC(plane.XDirection()));
        const gp_Vec along = h - normal * h.Dot(normal);
        if (along.Magnitude() <= Precision::Confusion())
            throw std::invalid_argument("Develop: the plane's h axis is normal to the surface at the origin; turn the object's plane");
        const gp_Vec hd = along.Normalized();
        const gp_Vec vd = normal.Crossed(hd) * (gp_Vec(ToOCC(plane.Normal())).Dot(normal) < 0.0 ? -1.0 : 1.0);
        ch = hd.Dot(gp_Vec(ec));
        mh = hd.Dot(gp_Vec(em));
        cv = vd.Dot(gp_Vec(ec));
        mv = vd.Dot(gp_Vec(em));
        rise = dv.Dot(gp_Vec(axis.Direction())) < 0.0 ? -1.0 : 1.0;
    }

    double Development::Radius(double v) const { return gp_Lin(axis).Distance(surface->Value(u0, v)); }
    double Development::Height(double v) const { return gp_Vec(axis.Location(), surface->Value(u0, v)).Dot(gp_Vec(axis.Direction())); }

    double Development::Checked(double v) const {
        if (v < vmin || v > vmax)
            throw std::invalid_argument(Past(end));
        return v;
    }

    double Development::Along(double v, double s) const {
        if (speed > 0.0)
            return Checked(v + s / speed);
        const GeomAdaptor_Curve meridian(surface->UIso(u0));
        const GCPnts_AbscissaPoint at(meridian, s, v);
        if (!at.IsDone())
            throw std::invalid_argument(Past(end));
        return Checked(at.Parameter());
    }

    double Development::OnHeight(double z) const {
        double v = v0;
        for (int k = 0; k < 50; ++k) {
            gp_Pnt p;
            gp_Vec du, dv;
            surface->D1(u0, v, p, du, dv);
            const double error = gp_Vec(axis.Location(), p).Dot(gp_Vec(axis.Direction())) - z;
            if (std::abs(error) <= 1e-3 * Precision::Confusion())
                return Checked(v);
            const double slope = dv.Dot(gp_Vec(axis.Direction()));
            if (std::abs(slope) <= Precision::Confusion())
                throw std::invalid_argument(Past("where the profile turns back along the axis"));
            v -= error / slope;
        }
        throw std::invalid_argument(Past("the profile's last point at that height"));
    }

    gp_Pnt2d Development::UV(double h, double v) const {
        const double c = ch * h + cv * v, m = mh * h + mv * v;
        if (mode == DevelopMode::Exact && type == GeomAbs_Cone) {
            const double away = v0 > apex ? 1.0 : -1.0;
            const double fromApex = std::abs(v0 - apex) + away * m;
            return {u0 + std::atan2(c, fromApex) / sine, Checked(apex + away * std::sqrt(c * c + fromApex * fromApex))};
        }
        if (mode == DevelopMode::V) {
            const double at = Along(v0, m), r = Radius(at);
            if (std::abs(c) > r)
                throw std::invalid_argument(Past("the side of the surface, h beyond its radius"));
            return {u0 + std::asin(c / r), at};
        }
        if (mode == DevelopMode::VH) {
            const double at = Along(v0, m), r = Radius(at);
            if (r <= Precision::Confusion())
                throw std::invalid_argument(Past(end));
            return {u0 + c / r, at};
        }
        const double u = u0 + c / Radius(v0);
        if (mode == DevelopMode::H)
            return {u, OnHeight(Height(v0) + rise * m)};
        return {u, Along(v0, m)};
    }

    // 1e-9 of the largest coordinate the result reaches, at least 1e-9 and at most OCC's 1e-7
    double Development::FitTolerance(const TopoDS_Shape &planar) const {
        double size = 1.0;
        for (TopExp_Explorer e(planar, TopAbs_EDGE); e.More(); e.Next()) {
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(TopoDS::Edge(e.Current()), f, l);
            for (int k = 0; k <= 8; ++k) {
                const Vertex hv = plane.ToHV(Vector3Of(c->Value(f + (l - f) * k / 8.0).XYZ()));
                const gp_Pnt2d uv = UV(hv.x, hv.y);
                const gp_Pnt p = surface->Value(uv.X(), uv.Y());
                size = std::max({size, std::abs(p.X()), std::abs(p.Y()), std::abs(p.Z())});
            }
        }
        return std::min(1e-9 * size, 1e-7);
    }

    // only where the map is affine
    Handle(Geom2d_Curve) Development::AffineImage(const Handle(Geom2d_Curve) &flat, double f, double l) const {
        if (Geom2dAdaptor_Curve(flat).GetType() == GeomAbs_Line) {
            const gp_Pnt2d a = flat->Value(f), b = flat->Value(l);
            return GCE2d_MakeSegment(UV(a.X(), a.Y()), UV(b.X(), b.Y())).Value();
        }
        Handle(Geom2d_BSplineCurve) image = Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(flat, f, l));
        for (int k = 1; k <= image->NbPoles(); ++k)
            image->SetPole(k, UV(image->Pole(k).X(), image->Pole(k).Y()));
        return image;
    }

    // the error measured on the surface, at the midpoints between the interpolated points; the first count is OCC's
    // former one (65 points plus 32 per turn)
    Handle(Geom2d_Curve) Development::Fitted(const Handle(Geom2d_Curve) &flat, double f, double l, double tol) const {
        const double length = GCPnts_AbscissaPoint::Length(Geom2dAdaptor_Curve(flat, f, l));
        int n = std::min(65 + 32 * (int)(length / Radius(v0)), 4097);
        const auto Image = [&](double t) {
            const gp_Pnt2d p = flat->Value(t);
            return UV(p.X(), p.Y());
        };
        while (true) {
            Handle(TColgp_HArray1OfPnt2d) points = new TColgp_HArray1OfPnt2d(1, n);
            Handle(TColStd_HArray1OfReal) at = new TColStd_HArray1OfReal(1, n);
            for (int k = 1; k <= n; ++k) {
                at->SetValue(k, f + (l - f) * (double)(k - 1) / (double)(n - 1));
                points->SetValue(k, Image(at->Value(k)));
            }
            Geom2dAPI_Interpolate fit(points, at, false, Precision::PConfusion());
            fit.Perform();
            const Handle(Geom2d_BSplineCurve) curve = fit.Curve();
            double error = 0.0;
            for (int k = 1; k < n; ++k) {
                const double t = 0.5 * (at->Value(k) + at->Value(k + 1));
                const gp_Pnt2d exact = Image(t), fitted = curve->Value(t);
                error = std::max(error, surface->Value(exact.X(), exact.Y()).Distance(surface->Value(fitted.X(), fitted.Y())));
            }
            if (error <= tol)
                return curve;
            if (n > 65536)
                throw std::runtime_error("Develop: a developed curve does not come within " + NumberText(tol) + " of its exact form with " +
                                         std::to_string(n) + " points");
            n = 2 * n - 1;
        }
    }

    // the line's and the circle's parameters are the cylinder's v and u
    std::optional<TopoDS_Edge> Development::OnAxisOrCircle(const Handle(Geom2d_Curve) &onSurface) const {
        if (type != GeomAbs_Cylinder)
            return std::nullopt;
        const Handle(Geom2d_TrimmedCurve) segment = Handle(Geom2d_TrimmedCurve)::DownCast(onSurface);
        if (segment.IsNull())
            return std::nullopt;
        const gp_Pnt2d a = segment->StartPoint(), b = segment->EndPoint();
        const gp_Cylinder cylinder = GeomAdaptor_Surface(surface).Cylinder();
        const gp_Ax3 frame = cylinder.Position();
        const double r = cylinder.Radius();
        if (std::abs(a.X() - b.X()) <= Precision::PConfusion() && std::abs(a.Y() - b.Y()) > Precision::PConfusion()) {
            const Handle(Geom_Line) line = new Geom_Line(surface->Value(a.X(), 0.0), frame.Direction());
            const Handle(Geom2d_Line) on = new Geom2d_Line(gp_Pnt2d(a.X(), 0.0), gp_Dir2d(0.0, 1.0));
            TopoDS_Edge e = BRepBuilderAPI_MakeEdge(line, std::min(a.Y(), b.Y()), std::max(a.Y(), b.Y())).Edge();
            BRep_Builder().UpdateEdge(e, on, surface, TopLoc_Location(), Precision::Confusion());
            return TopoDS::Edge(a.Y() < b.Y() ? e : e.Reversed());
        }
        const double turn = std::abs(a.X() - b.X());
        if (std::abs(a.Y() - b.Y()) <= Precision::PConfusion() && turn > Precision::PConfusion() && turn <= 2.0 * std::numbers::pi + Precision::PConfusion()) {
            // an indirect frame turns u the other way about its axis: the circle about the reversed axis keeps u as its parameter
            const gp_Ax2 at(frame.Location().Translated(gp_Vec(frame.Direction()) * a.Y()),
                            frame.Direct() ? frame.Direction() : frame.Direction().Reversed(), frame.XDirection());
            const Handle(Geom_Circle) circle = new Geom_Circle(at, r);
            const Handle(Geom2d_Line) on = new Geom2d_Line(gp_Pnt2d(0.0, a.Y()), gp_Dir2d(1.0, 0.0));
            TopoDS_Edge e = BRepBuilderAPI_MakeEdge(circle, std::min(a.X(), b.X()), std::max(a.X(), b.X())).Edge();
            BRep_Builder().UpdateEdge(e, on, surface, TopLoc_Location(), Precision::Confusion());
            return TopoDS::Edge(a.X() < b.X() ? e : e.Reversed());
        }
        return std::nullopt;
    }

    TopoDS_Edge Development::DevelopedEdge(const TopoDS_Edge &e, double tol) const {
        double f, l;
        const Handle(Geom_Curve) curve = BRep_Tool::Curve(e, f, l);
        const Handle(Geom2d_Curve) flat = GeomAPI::To2d(curve, gp_Pln(ToOCC(plane)));
        const Handle(Geom2d_Curve) onSurface = IsAffine() ? AffineImage(flat, f, l) : Fitted(flat, f, l, tol);
        TopoDS_Edge out;
        if (const std::optional<TopoDS_Edge> exact = OnAxisOrCircle(onSurface))
            out = *exact;
        else {
            out = BRepBuilderAPI_MakeEdge(onSurface, surface).Edge();
            BRepLib::BuildCurves3d(out, tol);
        }
        ReplaceProperties(out, PropertiesOf(e));
        if (e.Orientation() == TopAbs_REVERSED)
            out.Reverse();
        return out;
    }

    TopoDS_Shape Development::DevelopedVertex(const TopoDS_Shape &v) const {
        const Vertex hv = plane.ToHV(Vector3Of(BRep_Tool::Pnt(TopoDS::Vertex(v)).XYZ()));
        const gp_Pnt2d uv = UV(hv.x, hv.y);
        TopoDS_Shape out = BRepBuilderAPI_MakeVertex(surface->Value(uv.X(), uv.Y())).Vertex();
        ReplaceProperties(out, PropertiesOf(v));
        return out;
    }

    TopoDS_Shape Development::Developed(const TopoDS_Shape &planar) const {
        const double tol = FitTolerance(planar);
        std::vector<TopoDS_Shape> pieces;
        for (TopExp_Explorer w(planar, TopAbs_WIRE); w.More(); w.Next()) {
            BRepBuilderAPI_MakeWire wire;
            for (BRepTools_WireExplorer e(TopoDS::Wire(w.Current())); e.More(); e.Next())
                wire.Add(DevelopedEdge(e.Current(), tol));
            if (!wire.IsDone())
                throw std::runtime_error("Develop: OCC could not join the developed edges into a wire");
            pieces.push_back(wire.Wire());
        }
        for (TopExp_Explorer e(planar, TopAbs_EDGE, TopAbs_WIRE); e.More(); e.Next())
            pieces.push_back(DevelopedEdge(TopoDS::Edge(e.Current()), tol));
        for (TopExp_Explorer v(planar, TopAbs_VERTEX, TopAbs_EDGE); v.More(); v.Next())
            pieces.push_back(DevelopedVertex(v.Current()));
        if (pieces.empty())
            throw std::invalid_argument("Develop: the object has no edges or points");
        return pieces.size() == 1 ? pieces.front() : CompoundOf(pieces);
    }

}
