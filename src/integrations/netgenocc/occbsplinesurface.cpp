// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/occbsplinesurface.hpp"

#include <GeomConvert.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Conic.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_SweptSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <Precision.hxx>
#include <TColStd_Array2OfReal.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt.hxx>

#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "planex/brep/sweptmap.hpp"
#include "planex/brep/wrappedknots.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"

namespace planex2d {

    namespace {

        std::vector<double> RepeatedOf(const TColStd_Array1OfReal &distinct, const TColStd_Array1OfInteger &mults) {
            std::vector<double> knots;
            for (int i = distinct.Lower(); i <= distinct.Upper(); ++i)
                knots.insert(knots.end(), (size_t)mults(i), distinct(i));
            return knots;
        }

        // closed: periodic, or the first and last pole rows equal bitwise (clamped ends: the surface's edges there)
        BSplineMap MapOf(const Handle(Geom_BSplineSurface) &s) {
            TColStd_Array1OfReal uKnots(1, s->NbUKnots()), vKnots(1, s->NbVKnots());
            TColStd_Array1OfInteger uMults(1, s->NbUKnots()), vMults(1, s->NbVKnots());
            s->UKnots(uKnots);
            s->VKnots(vKnots);
            s->UMultiplicities(uMults);
            s->VMultiplicities(vMults);
            const int nu = s->NbUPoles(), nv = s->NbVPoles();
            const WrappedKnots u(RepeatedOf(uKnots, uMults), (size_t)s->UDegree(), (size_t)nu, s->IsUPeriodic());
            const WrappedKnots v(RepeatedOf(vKnots, vMults), (size_t)s->VDegree(), (size_t)nv, s->IsVPeriodic());
            const bool isRational = s->IsURational() || s->IsVRational();
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (const size_t i : u.rows)
                for (const size_t j : v.rows) {
                    const gp_Pnt q = s->Pole((int)i + 1, (int)j + 1);
                    poles.push_back({q.X(), q.Y(), q.Z()});
                    if (isRational)
                        weights.push_back(s->Weight((int)i + 1, (int)j + 1));
                }
            const auto isSame = [&](int i, int j, int k, int l) {
                const gp_Pnt a = s->Pole(i, j), b = s->Pole(k, l);
                return a.X() == b.X() && a.Y() == b.Y() && a.Z() == b.Z() && s->Weight(i, j) == s->Weight(k, l);
            };
            bool isUClosed = s->IsUPeriodic(), isVClosed = s->IsVPeriodic();
            if (!isUClosed) {
                isUClosed = true;
                for (int j = 1; j <= nv; ++j)
                    isUClosed = isUClosed && isSame(1, j, nu, j);
            }
            if (!isVClosed) {
                isVClosed = true;
                for (int i = 1; i <= nu; ++i)
                    isVClosed = isVClosed && isSame(i, 1, i, nv);
            }
            return BSplineMap((size_t)s->UDegree(), (size_t)s->VDegree(), u.knots, v.knots, std::move(poles), std::move(weights), isUClosed, isVClosed);
        }

    }

    ReadCurve ReadCurveOf(const Handle(Geom_Curve) &given) {
        Handle(Geom_Curve) c = given;
        while (c->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
            c = Handle(Geom_TrimmedCurve)::DownCast(c)->BasisCurve();
        ReadCurve out;
        out.name = c->DynamicType()->Name();
        if (given != c) {
            out.first = given->FirstParameter();
            out.last = given->LastParameter();
        }
        if (const Handle(Geom_Line) line = Handle(Geom_Line)::DownCast(c); !line.IsNull()) {
            out.frame.origin = Vector3Of(line->Lin().Location().XYZ());
            out.frame.x = Vector3Of(line->Lin().Direction().XYZ());
            return out;
        }
        if (const Handle(Geom_Conic) conic = Handle(Geom_Conic)::DownCast(c); !conic.IsNull()) {
            const gp_Ax2 &a = conic->Position();
            out.frame = {Vector3Of(a.Location().XYZ()), Vector3Of(a.Direction().XYZ()), Vector3Of(a.XDirection().XYZ()), Vector3Of(a.YDirection().XYZ())};
            if (const Handle(Geom_Circle) circle = Handle(Geom_Circle)::DownCast(c); !circle.IsNull()) {
                out.kind = ReadCurve::Kind::Circle;
                out.radius = circle->Radius();
            } else if (const Handle(Geom_Ellipse) ellipse = Handle(Geom_Ellipse)::DownCast(c); !ellipse.IsNull()) {
                out.kind = ReadCurve::Kind::Ellipse;
                out.radius = ellipse->MajorRadius();
                out.minorRadius = ellipse->MinorRadius();
            } else if (const Handle(Geom_Hyperbola) hyperbola = Handle(Geom_Hyperbola)::DownCast(c); !hyperbola.IsNull()) {
                out.kind = ReadCurve::Kind::Hyperbola;
                out.radius = hyperbola->MajorRadius();
                out.minorRadius = hyperbola->MinorRadius();
            } else {
                out.kind = ReadCurve::Kind::Parabola;
                out.radius = Handle(Geom_Parabola)::DownCast(c)->Focal();
            }
            return out;
        }
        out.kind = ReadCurve::Kind::Other;
        if (c->IsKind(STANDARD_TYPE(Geom_BSplineCurve)) || c->IsKind(STANDARD_TYPE(Geom_BezierCurve))) {
            out.kind = ReadCurve::Kind::BSpline;
            out.spline = CurveOf(GeomConvert::CurveToBSplineCurve(c));
        }
        return out;
    }

    ReadSurface SweptSurfaceOf(const Handle(Geom_Surface) &swept) {
        ReadSurface out;
        out.curve = ReadCurveOf(Handle(Geom_SweptSurface)::DownCast(swept)->BasisCurve());
        if (const Handle(Geom_SurfaceOfLinearExtrusion) e = Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(swept); !e.IsNull()) {
            out.kind = ReadSurface::Kind::Extrusion;
            out.frame.normal = Vector3Of(e->Direction().XYZ());
            return out;
        }
        const gp_Ax1 axis = Handle(Geom_SurfaceOfRevolution)::DownCast(swept)->Axis();
        out.kind = ReadSurface::Kind::Revolution;
        out.frame.origin = Vector3Of(axis.Location().XYZ());
        out.frame.normal = Vector3Of(axis.Direction().XYZ());
        return out;
    }

    // B-spline and Bezier surfaces as they are (a rectangular trim of one taken off: the same surface); surfaces of
    // revolution and of extrusion as SweptMapOf builds them over the trim's range (OCC's extrusion is endless)
    BSplineMap BSplineMapOf(const Handle(Geom_Surface) &surface) {
        const Handle(Geom_RectangularTrimmedSurface) trimmed = Handle(Geom_RectangularTrimmedSurface)::DownCast(surface);
        const Handle(Geom_Surface) basis = trimmed.IsNull() ? surface : trimmed->BasisSurface();
        if (basis->IsKind(STANDARD_TYPE(Geom_BSplineSurface)))
            return MapOf(Handle(Geom_BSplineSurface)::DownCast(basis));
        if (basis->IsKind(STANDARD_TYPE(Geom_BezierSurface)))
            return MapOf(GeomConvert::SurfaceToBSplineSurface(basis));
        if (!basis->IsKind(STANDARD_TYPE(Geom_SurfaceOfRevolution)) && !basis->IsKind(STANDARD_TYPE(Geom_SurfaceOfLinearExtrusion)))
            throw std::invalid_argument(std::string("a ") + basis->DynamicType()->Name() + " is not a B-spline, Bezier, revolution or extrusion surface");
        double u0, u1, v0, v1;
        surface->Bounds(u0, u1, v0, v1);
        if (Precision::IsInfinite(v0) || Precision::IsInfinite(v1))
            throw std::invalid_argument("a surface of extrusion or of a line's revolution is endless: trim it to its face's range first");
        return SweptMapOf(SweptSurfaceOf(basis), u0, u1, v0, v1).map;
    }

    // in OCC's terms: each run of equal knots one distinct knot and its multiplicity. A closed direction wrapped as
    // `WrappedKnots` wraps a periodic one (its knots running on before its range) periodic again: one period of knots from
    // the run its range starts in (index s, multiplicity m, the period's end knot as often), OCC's pole i our row
    // i + s + m - 1 - p of the period's rows (its rows undone); a clamped closed direction keeps both pole rows
    Handle(Geom_BSplineSurface) OccSurfaceOf(const BSplineMap &map) {
        struct Direction {
            std::vector<double> knots;
            std::vector<int> mults;
            std::vector<size_t> rows;
            bool isPeriodic = false;
        };
        const auto directionOf = [](const std::vector<double> &knots, size_t p, size_t n, bool isClosed) {
            Direction d;
            d.isPeriodic = isClosed && knots[0] != knots[p];
            const size_t count = d.isPeriodic ? n - p : n;
            size_t s = d.isPeriodic ? p : 0;
            while (s > 0 && knots[s - 1] == knots[p])
                --s;
            for (size_t k = s; k < (d.isPeriodic ? s + count : knots.size()); ++k)
                if (!d.knots.empty() && d.knots.back() == knots[k])
                    ++d.mults.back();
                else {
                    d.knots.push_back(knots[k]);
                    d.mults.push_back(1);
                }
            if (d.isPeriodic) {
                d.knots.push_back(knots[s + count]);
                d.mults.push_back(d.mults.front());
            }
            const long shift = d.isPeriodic ? (long)s + (long)d.mults.front() - 1 - (long)p : 0, c = (long)count;
            for (long i = 0; i < c; ++i)
                d.rows.push_back((size_t)((((i + shift) % c) + c) % c));
            return d;
        };
        const Direction u = directionOf(map.uKnots, map.uDegree, map.UCount(), map.isUClosed);
        const Direction v = directionOf(map.vKnots, map.vDegree, map.VCount(), map.isVClosed);
        const auto occOf = [](const auto &values) {
            NCollection_Array1<typename std::decay_t<decltype(values)>::value_type> out(1, (int)values.size());
            for (size_t i = 0; i < values.size(); ++i)
                out((int)i + 1) = values[i];
            return out;
        };
        const TColStd_Array1OfReal uKnots = occOf(u.knots), vKnots = occOf(v.knots);
        const TColStd_Array1OfInteger uMults = occOf(u.mults), vMults = occOf(v.mults);
        const int nu = (int)u.rows.size(), nv = (int)v.rows.size();
        TColgp_Array2OfPnt poles(1, nu, 1, nv);
        TColStd_Array2OfReal weights(1, nu, 1, nv);
        for (int i = 0; i < nu; ++i)
            for (int j = 0; j < nv; ++j) {
                const size_t k = u.rows[(size_t)i] * map.VCount() + v.rows[(size_t)j];
                poles(i + 1, j + 1) = gp_Pnt(map.poles[k].x, map.poles[k].y, map.poles[k].z);
                weights(i + 1, j + 1) = map.weights.empty() ? 1.0 : map.weights[k];
            }
        if (map.weights.empty())
            return new Geom_BSplineSurface(poles, uKnots, vKnots, uMults, vMults, (int)map.uDegree, (int)map.vDegree, u.isPeriodic, v.isPeriodic);
        return new Geom_BSplineSurface(poles, weights, uKnots, vKnots, uMults, vMults, (int)map.uDegree, (int)map.vDegree, u.isPeriodic, v.isPeriodic);
    }

}
