// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/samedefinition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <utility>

#include <BSplCLib.hxx>
#include <GeomConvert.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Lin.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

namespace planex2d {

    namespace {

        // a knot or a weight carried through a rescaled range or a file's digits
        constexpr double rounding = 1e-12;

        // u -> s u + d taking [a0, a1] onto [b0, b1], backwards when reversed
        std::pair<double, double> RangeMap(double a0, double a1, double b0, double b1, bool reversed) {
            const double s = (reversed ? -1.0 : 1.0) * (b1 - b0) / (a1 - a0);
            return {s, (reversed ? b1 : b0) - s * a0};
        }

        bool IsSameDirection(const gp_Dir &a, const gp_Dir &b, double size, double tol) { return a.XYZ().Subtracted(b.XYZ()).Modulus() * size <= tol; }

        bool AreSameReals(const TColStd_Array1OfReal &a, const TColStd_Array1OfReal &b, double scale) {
            if (a.Length() != b.Length())
                return false;
            for (int i = 0; i < a.Length(); ++i)
                if (std::abs(a(a.Lower() + i) - b(b.Lower() + i)) > rounding * scale)
                    return false;
            return true;
        }

        Handle(Geom_BSplineSurface) BSplineOf(const Handle(Geom_Surface) &s) {
            if (const Handle(Geom_BSplineSurface) b = Handle(Geom_BSplineSurface)::DownCast(s); !b.IsNull())
                return Handle(Geom_BSplineSurface)::DownCast(b->Copy());
            return GeomConvert::SurfaceToBSplineSurface(s);
        }

        Handle(Geom_BSplineCurve) BSplineOf(const Handle(Geom_Curve) &c) {
            if (const Handle(Geom_BSplineCurve) b = Handle(Geom_BSplineCurve)::DownCast(c); !b.IsNull())
                return Handle(Geom_BSplineCurve)::DownCast(b->Copy());
            return GeomConvert::CurveToBSplineCurve(c);
        }

        // OCC's UReverse reads u as first + last - u; the knots then rescaled onto [b0, b1]
        void Reparametrize(const Handle(Geom_BSplineSurface) &x, bool inU, double b0, double b1, bool reversed) {
            if (reversed)
                inU ? x->UReverse() : x->VReverse();
            TColStd_Array1OfReal knots = inU ? x->UKnots() : x->VKnots();
            BSplCLib::Reparametrize(b0, b1, knots);
            inU ? x->SetUKnots(knots) : x->SetVKnots(knots);
        }

        // knot insertion and degree elevation keep a B-spline's shape and parametrization: both raised to the higher degree
        // and given each other's knots, one surface has equal poles and weights
        void Refine(const Handle(Geom_BSplineSurface) &x, const Handle(Geom_BSplineSurface) &y, double scaleU, double scaleV) {
            const int du = std::max(x->UDegree(), y->UDegree()), dv = std::max(x->VDegree(), y->VDegree());
            x->IncreaseDegree(du, dv);
            y->IncreaseDegree(du, dv);
            for (const auto &[from, to] : {std::pair{x, y}, std::pair{y, x}}) {
                to->InsertUKnots(from->UKnots(), from->UMultiplicities(), rounding * scaleU, false);
                to->InsertVKnots(from->VKnots(), from->VMultiplicities(), rounding * scaleV, false);
            }
        }

        bool IsSameNet(const Handle(Geom_BSplineSurface) &x, const Handle(Geom_BSplineSurface) &y, double scaleU, double scaleV, double tol) {
            if (x->NbUPoles() != y->NbUPoles() || x->NbVPoles() != y->NbVPoles() || !AreSameReals(x->UKnots(), y->UKnots(), scaleU) ||
                !AreSameReals(x->VKnots(), y->VKnots(), scaleV))
                return false;
            for (int i = 1; i <= x->NbUPoles(); ++i)
                for (int j = 1; j <= x->NbVPoles(); ++j)
                    if (x->Pole(i, j).Distance(y->Pole(i, j)) > tol || std::abs(x->Weight(i, j) - y->Weight(i, j)) > rounding * std::abs(y->Weight(i, j)))
                        return false;
            return true;
        }

        // a quick look before the refinement: a's corners and middle land on b's
        bool AreCornersOn(const Handle(Geom_BSplineSurface) &a, const Handle(Geom_BSplineSurface) &b, const UVMap &m, double tol) {
            double u0, u1, v0, v1;
            a->Bounds(u0, u1, v0, v1);
            for (const auto &[u, v] : std::array<std::pair<double, double>, 5>{{{u0, v0}, {u1, v0}, {u0, v1}, {u1, v1}, {0.5 * (u0 + u1), 0.5 * (v0 + v1)}}})
                if (a->Value(u, v).Distance(b->Value(m.su * u + m.du, m.sv * v + m.dv)) > tol)
                    return false;
            return true;
        }

        // the same surface, u and v each kept or reversed and its range shifted and scaled onto the other's; a periodic one
        // starting elsewhere on its turn is another description
        std::optional<UVMap> BSplineMap(const Handle(Geom_BSplineSurface) &a, const Handle(Geom_BSplineSurface) &b, double tol) {
            if (a->IsUPeriodic() != b->IsUPeriodic() || a->IsVPeriodic() != b->IsVPeriodic())
                return std::nullopt;
            double au0, au1, av0, av1, bu0, bu1, bv0, bv1;
            a->Bounds(au0, au1, av0, av1);
            b->Bounds(bu0, bu1, bv0, bv1);
            const double scaleU = std::max({std::abs(bu0), std::abs(bu1), bu1 - bu0}), scaleV = std::max({std::abs(bv0), std::abs(bv1), bv1 - bv0});
            for (bool reversedU : {false, true})
                for (bool reversedV : {false, true}) {
                    const auto [su, du] = RangeMap(au0, au1, bu0, bu1, reversedU);
                    const auto [sv, dv] = RangeMap(av0, av1, bv0, bv1, reversedV);
                    const UVMap m{su, du, sv, dv};
                    if (!AreCornersOn(a, b, m, tol))
                        continue;
                    const Handle(Geom_BSplineSurface) x = Handle(Geom_BSplineSurface)::DownCast(a->Copy()), y = Handle(Geom_BSplineSurface)::DownCast(b->Copy());
                    Reparametrize(x, true, bu0, bu1, reversedU);
                    Reparametrize(x, false, bv0, bv1, reversedV);
                    Refine(x, y, scaleU, scaleV);
                    if (IsSameNet(x, y, scaleU, scaleV, tol))
                        return m;
                }
            return std::nullopt;
        }

        bool IsSameCurve(const Handle(Geom_Curve) &a, const Handle(Geom_Curve) &b, double size, double tol);

        // both raised to the higher degree and given each other's knots, as surfaces are: one curve has equal poles and weights
        bool IsSameRefinedCurve(const Handle(Geom_BSplineCurve) &x, const Handle(Geom_BSplineCurve) &y, double scale, double tol) {
            const int degree = std::max(x->Degree(), y->Degree());
            x->IncreaseDegree(degree);
            y->IncreaseDegree(degree);
            x->InsertKnots(y->Knots(), y->Multiplicities(), rounding * scale, false);
            y->InsertKnots(x->Knots(), x->Multiplicities(), rounding * scale, false);
            if (x->NbPoles() != y->NbPoles() || !AreSameReals(x->Knots(), y->Knots(), scale))
                return false;
            for (int i = 1; i <= x->NbPoles(); ++i)
                if (x->Pole(i).Distance(y->Pole(i)) > tol || std::abs(x->Weight(i) - y->Weight(i)) > rounding * std::abs(y->Weight(i)))
                    return false;
            return true;
        }

        bool IsSameBSplineCurve(const Handle(Geom_BSplineCurve) &x, const Handle(Geom_BSplineCurve) &y, double tol) {
            const double scale = std::max({std::abs(y->FirstParameter()), std::abs(y->LastParameter()), y->LastParameter() - y->FirstParameter()});
            return x->IsPeriodic() == y->IsPeriodic() && std::abs(x->FirstParameter() - y->FirstParameter()) <= rounding * scale &&
                   std::abs(x->LastParameter() - y->LastParameter()) <= rounding * scale && IsSameRefinedCurve(x, y, scale, tol);
        }

        // a's parameter onto b's (t -> s t + d, kept or reversed) where a moved by move(p, q) is b: move takes a's middle point p
        // onto b's there, q (none where no such motion does), then the two compare pole for pole after refining
        template <class Move>
        std::optional<std::pair<double, double>> CurveMap(const Handle(Geom_BSplineCurve) &a, const Handle(Geom_BSplineCurve) &b, double tol, Move move) {
            if (a->IsPeriodic() != b->IsPeriodic())
                return std::nullopt;
            const double a0 = a->FirstParameter(), a1 = a->LastParameter(), b0 = b->FirstParameter(), b1 = b->LastParameter();
            const double scale = std::max({std::abs(b0), std::abs(b1), b1 - b0});
            for (bool reversed : {false, true}) {
                const std::optional<gp_Trsf> m = move(a->Value(0.5 * (a0 + a1)), b->Value(0.5 * (b0 + b1)));
                if (!m)
                    continue;
                const Handle(Geom_BSplineCurve) x = Handle(Geom_BSplineCurve)::DownCast(a->Transformed(*m)), y = Handle(Geom_BSplineCurve)::DownCast(b->Copy());
                if (reversed)
                    x->Reverse();
                TColStd_Array1OfReal knots = x->Knots();
                BSplCLib::Reparametrize(b0, b1, knots);
                x->SetKnots(knots);
                if (IsSameRefinedCurve(x, y, scale, tol))
                    return RangeMap(a0, a1, b0, b1, reversed);
            }
            return std::nullopt;
        }

        bool IsSplineCurve(const Handle(Geom_Curve) &c) {
            const Handle(Geom_TrimmedCurve) t = Handle(Geom_TrimmedCurve)::DownCast(c);
            const Handle(Geom_Curve) basis = t.IsNull() ? c : t->BasisCurve();
            return !Handle(Geom_BSplineCurve)::DownCast(basis).IsNull() || !Handle(Geom_BezierCurve)::DownCast(basis).IsNull();
        }

        // C_b(u_b) = C_a(u_a) + t D: u by the curves' map, v shifted by t (and reversed where the directions are)
        std::optional<UVMap> ExtrusionMap(const Handle(Geom_SurfaceOfLinearExtrusion) &a, const Handle(Geom_SurfaceOfLinearExtrusion) &b, double size, double tol) {
            const gp_Dir d = b->Direction();
            const double sv = a->Direction().Dot(d) > 0.0 ? 1.0 : -1.0;
            if (!IsSameDirection(a->Direction(), sv > 0.0 ? d : d.Reversed(), size, tol))
                return std::nullopt;
            if (!IsSplineCurve(a->BasisCurve()) || !IsSplineCurve(b->BasisCurve()))
                return IsSameCurve(a->BasisCurve(), b->BasisCurve(), size, tol) ? std::optional{UVMap{}} : std::nullopt;
            const auto Along = [&](const gp_Pnt &p, const gp_Pnt &q) -> std::optional<gp_Trsf> {
                const gp_Vec step(p, q);
                if (step.Crossed(gp_Vec(d)).Magnitude() > tol)
                    return std::nullopt;
                gp_Trsf t;
                t.SetTranslation(step);
                return t;
            };
            const std::optional<std::pair<double, double>> u = CurveMap(BSplineOf(a->BasisCurve()), BSplineOf(b->BasisCurve()), tol, Along);
            if (!u)
                return std::nullopt;
            const double u0 = a->BasisCurve()->FirstParameter();
            const double t = gp_Vec(a->BasisCurve()->Value(u0), b->BasisCurve()->Value(u->first * u0 + u->second)).Dot(gp_Vec(d));
            return UVMap{u->first, u->second, sv, -t};
        }

        // C_b(v_b) = C_a(v_a) turned by theta about a's axis: v by the curves' map, u turned (and reversed where the axes are)
        std::optional<UVMap> RevolutionMap(const Handle(Geom_SurfaceOfRevolution) &a, const Handle(Geom_SurfaceOfRevolution) &b, double size, double tol) {
            const gp_Ax1 x = a->Axis();
            const double su = x.Direction().Dot(b->Axis().Direction()) > 0.0 ? 1.0 : -1.0;
            if (gp_Lin(x).Distance(b->Axis().Location()) > tol ||
                !IsSameDirection(x.Direction(), su > 0.0 ? b->Axis().Direction() : b->Axis().Direction().Reversed(), size, tol))
                return std::nullopt;
            if (!IsSplineCurve(a->BasisCurve()) || !IsSplineCurve(b->BasisCurve()))
                return IsSameCurve(a->BasisCurve(), b->BasisCurve(), size, tol) && su > 0.0 ? std::optional{UVMap{}} : std::nullopt;
            const gp_Vec along(x.Direction());
            const auto Radial = [&](const gp_Pnt &p) {
                const gp_Vec r(x.Location(), p);
                return r - along * r.Dot(along);
            };
            const auto Turn = [&](const gp_Pnt &p, const gp_Pnt &q) -> std::optional<double> {
                const gp_Vec rp = Radial(p), rq = Radial(q);
                if (std::abs((gp_Vec(x.Location(), p) - gp_Vec(x.Location(), q)).Dot(along)) > tol || std::abs(rp.Magnitude() - rq.Magnitude()) > tol ||
                    rp.Magnitude() <= tol)
                    return std::nullopt;
                return rp.AngleWithRef(rq, along);
            };
            const auto Around = [&](const gp_Pnt &p, const gp_Pnt &q) -> std::optional<gp_Trsf> {
                const std::optional<double> theta = Turn(p, q);
                if (!theta)
                    return std::nullopt;
                gp_Trsf t;
                t.SetRotation(x, *theta);
                return t;
            };
            const Handle(Geom_BSplineCurve) ca = BSplineOf(a->BasisCurve()), cb = BSplineOf(b->BasisCurve());
            const std::optional<std::pair<double, double>> v = CurveMap(ca, cb, tol, Around);
            if (!v)
                return std::nullopt;
            const double theta = *Turn(ca->Value(0.5 * (ca->FirstParameter() + ca->LastParameter())), cb->Value(0.5 * (cb->FirstParameter() + cb->LastParameter())));
            return UVMap{su, -su * theta, v->first, v->second};
        }

        bool IsSameFrame(const gp_Ax2 &a, const gp_Ax2 &b, double size, double tol) {
            return a.Location().Distance(b.Location()) <= tol && IsSameDirection(a.Direction(), b.Direction(), size, tol) &&
                   IsSameDirection(a.XDirection(), b.XDirection(), size, tol);
        }

        // one curve with one parametrization: a B-spline or Bezier curve by its poles, knots and weights; a line, circle or
        // ellipse by its frame and sizes; a trimmed curve by its range and the curve it trims
        bool IsSameCurve(const Handle(Geom_Curve) &a, const Handle(Geom_Curve) &b, double size, double tol) {
            if (const Handle(Geom_TrimmedCurve) ta = Handle(Geom_TrimmedCurve)::DownCast(a), tb = Handle(Geom_TrimmedCurve)::DownCast(b);
                !ta.IsNull() || !tb.IsNull()) {
                if (ta.IsNull() || tb.IsNull())
                    return false;
                const double scale = std::max({std::abs(tb->FirstParameter()), std::abs(tb->LastParameter()), 1.0});
                return std::abs(ta->FirstParameter() - tb->FirstParameter()) <= rounding * scale &&
                       std::abs(ta->LastParameter() - tb->LastParameter()) <= rounding * scale && IsSameCurve(ta->BasisCurve(), tb->BasisCurve(), size, tol);
            }
            const bool isSplineA = !Handle(Geom_BSplineCurve)::DownCast(a).IsNull() || !Handle(Geom_BezierCurve)::DownCast(a).IsNull();
            const bool isSplineB = !Handle(Geom_BSplineCurve)::DownCast(b).IsNull() || !Handle(Geom_BezierCurve)::DownCast(b).IsNull();
            if (isSplineA || isSplineB)
                return isSplineA && isSplineB && IsSameBSplineCurve(BSplineOf(a), BSplineOf(b), tol);
            if (a->DynamicType() != b->DynamicType())
                return false;
            if (const Handle(Geom_Line) la = Handle(Geom_Line)::DownCast(a); !la.IsNull()) {
                const gp_Ax1 x = la->Position(), y = Handle(Geom_Line)::DownCast(b)->Position();
                return x.Location().Distance(y.Location()) <= tol && IsSameDirection(x.Direction(), y.Direction(), size, tol);
            }
            if (const Handle(Geom_Circle) ca = Handle(Geom_Circle)::DownCast(a); !ca.IsNull()) {
                const Handle(Geom_Circle) cb = Handle(Geom_Circle)::DownCast(b);
                return std::abs(ca->Radius() - cb->Radius()) <= tol && IsSameFrame(ca->Position(), cb->Position(), size, tol);
            }
            if (const Handle(Geom_Ellipse) ea = Handle(Geom_Ellipse)::DownCast(a); !ea.IsNull()) {
                const Handle(Geom_Ellipse) eb = Handle(Geom_Ellipse)::DownCast(b);
                return std::abs(ea->MajorRadius() - eb->MajorRadius()) <= tol && std::abs(ea->MinorRadius() - eb->MinorRadius()) <= tol &&
                       IsSameFrame(ea->Position(), eb->Position(), size, tol);
            }
            return false;
        }

    }

    // two free-form surfaces of one definition, placed: B-spline and Bezier surfaces by their poles, knots and weights
    // after the reparametrization that takes one onto the other; an extrusion by its direction and its curve (shifted
    // along it), a surface of revolution by its axis and its curve (turned about it), an offset surface by the surface it
    // offsets and its distance
    std::optional<UVMap> DefinitionMap(const Handle(Geom_Surface) &from, const Handle(Geom_Surface) &to, double size, double tol) {
        const bool isSplineA = !Handle(Geom_BSplineSurface)::DownCast(from).IsNull() || !Handle(Geom_BezierSurface)::DownCast(from).IsNull();
        const bool isSplineB = !Handle(Geom_BSplineSurface)::DownCast(to).IsNull() || !Handle(Geom_BezierSurface)::DownCast(to).IsNull();
        if (isSplineA || isSplineB)
            return isSplineA && isSplineB ? BSplineMap(BSplineOf(from), BSplineOf(to), tol) : std::nullopt;
        if (from->DynamicType() != to->DynamicType())
            return std::nullopt;
        if (const Handle(Geom_SurfaceOfLinearExtrusion) a = Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(from); !a.IsNull())
            return ExtrusionMap(a, Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(to), size, tol);
        if (const Handle(Geom_SurfaceOfRevolution) a = Handle(Geom_SurfaceOfRevolution)::DownCast(from); !a.IsNull())
            return RevolutionMap(a, Handle(Geom_SurfaceOfRevolution)::DownCast(to), size, tol);
        // the base surfaces' map; a map that turns the normal round turns the offset's sign
        if (const Handle(Geom_OffsetSurface) a = Handle(Geom_OffsetSurface)::DownCast(from); !a.IsNull()) {
            const Handle(Geom_OffsetSurface) b = Handle(Geom_OffsetSurface)::DownCast(to);
            const std::optional<UVMap> m = DefinitionMap(a->BasisSurface(), b->BasisSurface(), size, tol);
            return m && std::abs(a->Offset() * (m->su * m->sv > 0.0 ? 1.0 : -1.0) - b->Offset()) <= tol ? m : std::nullopt;
        }
        return std::nullopt;
    }

}
