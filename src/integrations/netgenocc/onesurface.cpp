// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/onesurface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include <ElSLib.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Lin.hxx>
#include <gp_Mat.hxx>
#include <gp_Trsf.hxx>
#include <gp_Trsf2d.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Vec2d.hxx>

#include "planex/integrations/netgenocc/samedefinition.hpp"

namespace planex2d {

    namespace {

        bool IsSamePlacement(const gp_Trsf &a, const gp_Trsf &b, double size, double tol) {
            if (std::abs(a.ScaleFactor() - b.ScaleFactor()) * size > tol || a.TranslationPart().Subtracted(b.TranslationPart()).Modulus() > tol)
                return false;
            const gp_Mat d = a.HVectorialPart().Subtracted(b.HVectorialPart());
            for (int i = 1; i <= 3; ++i)
                for (int j = 1; j <= 3; ++j)
                    if (std::abs(d.Value(i, j)) * size > tol)
                        return false;
            return true;
        }

        Handle(Geom_Surface) PlacedSurface(const BRepAdaptor_Surface &s) {
            return Handle(Geom_Surface)::DownCast(s.Surface().Surface()->Transformed(s.Trsf()));
        }

        // a quick look before the definitions are compared: one B-spline or Bezier surface has the same corners and middle,
        // in some order (each direction kept or reversed); the surface's own range, a face's adaptor holds only the face's
        bool HaveSameCorners(const BRepAdaptor_Surface &a, const BRepAdaptor_Surface &b, double tol) {
            const auto Corners = [](const BRepAdaptor_Surface &s) {
                const Handle(Geom_Surface) &g = s.Surface().Surface();
                double u0, u1, v0, v1;
                g->Bounds(u0, u1, v0, v1);
                std::array<gp_Pnt, 5> p{g->Value(0.5 * (u0 + u1), 0.5 * (v0 + v1)), g->Value(u0, v0), g->Value(u1, v0), g->Value(u0, v1), g->Value(u1, v1)};
                for (gp_Pnt &q : p)
                    q.Transform(s.Trsf());
                return p;
            };
            const std::array<gp_Pnt, 5> x = Corners(a), y = Corners(b);
            if (x[0].Distance(y[0]) > tol)
                return false;
            return std::ranges::all_of(x, [&](const gp_Pnt &p) { return std::ranges::any_of(y, [&](const gp_Pnt &q) { return p.Distance(q) <= tol; }); });
        }

        // one surface object at one place shares its (u, v); another of the same definition maps onto it
        std::optional<UVMap> FreeFormMap(const BRepAdaptor_Surface &from, const BRepAdaptor_Surface &to, double size, double tol) {
            if (from.Surface().Surface() == to.Surface().Surface() && IsSamePlacement(from.Trsf(), to.Trsf(), size, tol))
                return UVMap{};
            if ((from.GetType() == GeomAbs_BSplineSurface || from.GetType() == GeomAbs_BezierSurface) && !HaveSameCorners(from, to, tol))
                return std::nullopt;
            return DefinitionMap(PlacedSurface(from), PlacedSurface(to), size, tol);
        }

    }

    void ParametersOn(const BRepAdaptor_Surface &s, const gp_Pnt &p, double &u, double &v) {
        if (s.GetType() == GeomAbs_Plane)
            ElSLib::Parameters(s.Plane(), p, u, v);
        else if (s.GetType() == GeomAbs_Cylinder)
            ElSLib::Parameters(s.Cylinder(), p, u, v);
        else if (s.GetType() == GeomAbs_Cone)
            ElSLib::Parameters(s.Cone(), p, u, v);
        else if (s.GetType() == GeomAbs_Sphere)
            ElSLib::Parameters(s.Sphere(), p, u, v);
        else
            ElSLib::Parameters(s.Torus(), p, u, v);
    }

    // the face's own parameters, moved by whole periods next to its middle (a fillet's quarter cylinder may lie about the
    // surface's seam: fuzz seed 3000)
    gp_Pnt2d FootOn(const BRepAdaptor_Surface &s, const gp_Pnt &x) {
        double u, v;
        ParametersOn(s, x, u, v);
        const double mu = 0.5 * (s.FirstUParameter() + s.LastUParameter()), mv = 0.5 * (s.FirstVParameter() + s.LastVParameter());
        return {s.IsUPeriodic() ? u + s.UPeriod() * std::round((mu - u) / s.UPeriod()) : u,
                s.IsVPeriodic() ? v + s.VPeriod() * std::round((mv - v) / s.VPeriod()) : v};
    }

    bool IsRevolutionSurface(const BRepAdaptor_Surface &s) {
        return s.GetType() == GeomAbs_Cylinder || s.GetType() == GeomAbs_Cone || s.GetType() == GeomAbs_Sphere || s.GetType() == GeomAbs_Torus;
    }

    gp_Ax1 RevolutionAxis(const BRepAdaptor_Surface &s) {
        if (s.GetType() == GeomAbs_Cylinder)
            return s.Cylinder().Axis();
        if (s.GetType() == GeomAbs_Cone)
            return s.Cone().Axis();
        if (s.GetType() == GeomAbs_Sphere)
            return s.Sphere().Position().Axis();
        return s.Torus().Axis();
    }

    // a sign and a shift in each direction as OCC's 2D transformation (the curve keeps its kind); a scale through the poles
    // of the curve over [first, last] as a B-spline (an affine map takes a B-spline's poles, its knots and weights stay)
    Handle(Geom2d_Curve) UVMap::Mapped(const Handle(Geom2d_Curve) &c, double first, double last) const {
        if (IsIdentity())
            return c;
        if (std::abs(su) == 1.0 && std::abs(sv) == 1.0) {
            gp_Trsf2d sense;
            if (su < 0.0 && sv < 0.0)
                sense.SetRotation(gp::Origin2d(), std::numbers::pi);
            else if (su < 0.0)
                sense.SetMirror(gp_Ax2d(gp::Origin2d(), gp::DY2d()));
            else if (sv < 0.0)
                sense.SetMirror(gp_Ax2d(gp::Origin2d(), gp::DX2d()));
            gp_Trsf2d shift;
            shift.SetTranslation(gp_Vec2d(du, dv));
            return Handle(Geom2d_Curve)::DownCast(c->Transformed(shift * sense));
        }
        const Handle(Geom2d_BSplineCurve) b = Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(c, first, last));
        for (int i = 1; i <= b->NbPoles(); ++i)
            b->SetPole(i, Of(b->Pole(i)));
        return b;
    }

    // two descriptions of one cylinder, cone, sphere or torus about one axis: their (u, v) differ by a sign and a shift each
    // (u turns about the axis, v runs along it, along the cone's line, from the equator or round the tube)
    // read off v = 0, or v = 1 where v = 0 is a cone's apex (any u reads there: a cone described from its apex mapped with a
    // turn of chance and no flip)
    UVMap ParameterMap(const BRepAdaptor_Surface &from, const BRepAdaptor_Surface &to) {
        const double v0 = from.GetType() == GeomAbs_Cone && from.Cone().RefRadius() == 0.0 ? 1.0 : 0.0;
        double a, b, c, d, e, f;
        ParametersOn(to, from.Value(0.0, v0), a, b);
        ParametersOn(to, from.Value(0.5 * std::numbers::pi, v0), c, d);
        ParametersOn(to, from.Value(0.0, v0 + 1.0), e, f);
        // the differences taken round a turn: on a turned surface a point at 0 may read just below a full turn
        const bool flipU = std::remainder(c - a, 2.0 * std::numbers::pi) < 0.0, flipV = std::remainder(f - b, 2.0 * std::numbers::pi) < 0.0;
        const double sv = flipV ? -1.0 : 1.0;
        return {flipU ? -1.0 : 1.0, a, sv, b - sv * v0};
    }

    // two cylinders, cones, spheres or tori that are one: the same axis and radius, apex, axis and angle, center, axis and
    // radius, or center, axis and both radii, within tol (a sphere about another axis has other (u, v)); free-form surfaces
    // of one definition
    bool IsSameSurface(const BRepAdaptor_Surface &a, const BRepAdaptor_Surface &b, double size, double tol) {
        if (a.GetType() != b.GetType())
            return false;
        if (a.GetType() != GeomAbs_Plane && !IsRevolutionSurface(a))
            return FreeFormMap(a, b, size, tol).has_value();
        const gp_Ax1 x = RevolutionAxis(a), y = RevolutionAxis(b);
        if (x.Direction().XYZ().Crossed(y.Direction().XYZ()).Modulus() * size > tol || gp_Lin(x).Distance(y.Location()) > tol)
            return false;
        if (a.GetType() == GeomAbs_Cylinder)
            return std::abs(a.Cylinder().Radius() - b.Cylinder().Radius()) <= tol;
        if (a.GetType() == GeomAbs_Sphere)
            return a.Sphere().Location().Distance(b.Sphere().Location()) <= tol && std::abs(a.Sphere().Radius() - b.Sphere().Radius()) <= tol;
        if (a.GetType() == GeomAbs_Torus)
            return a.Torus().Location().Distance(b.Torus().Location()) <= tol &&
                   std::abs(a.Torus().MajorRadius() - b.Torus().MajorRadius()) <= tol && std::abs(a.Torus().MinorRadius() - b.Torus().MinorRadius()) <= tol;
        const double along = x.Direction().Dot(y.Direction()) > 0.0 ? 1.0 : -1.0;
        return a.Cone().Apex().Distance(b.Cone().Apex()) <= tol &&
               std::abs(a.Cone().SemiAngle() - along * b.Cone().SemiAngle()) * size <= tol;
    }

    // where from's (u, v) lie in to's; none where they are not one surface
    std::optional<UVMap> SurfaceMap(const BRepAdaptor_Surface &from, const BRepAdaptor_Surface &to, double size, double tol) {
        if (from.GetType() != to.GetType())
            return std::nullopt;
        if (!IsRevolutionSurface(from))
            return FreeFormMap(from, to, size, tol);
        if (!IsSameSurface(from, to, size, tol))
            return std::nullopt;
        return ParameterMap(from, to);
    }

    // a face may hold its surface trimmed (a loft between two coaxial circles: a cone so): its periods and frame are the
    // surface's own, which OCC's adaptors see through the trim but the trimmed surface does not report
    Handle(Geom_Surface) UntrimmedSurface(const Handle(Geom_Surface) &s) {
        const Handle(Geom_RectangularTrimmedSurface) trimmed = Handle(Geom_RectangularTrimmedSurface)::DownCast(s);
        return trimmed.IsNull() ? s : trimmed->BasisSurface();
    }
}
