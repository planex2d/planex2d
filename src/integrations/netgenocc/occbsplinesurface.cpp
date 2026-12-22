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
#include <Geom_Line.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <Precision.hxx>
#include <TColStd_Array2OfReal.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt.hxx>

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"

namespace planex2d {

    namespace {

        // knots: flat; rows: OCC's pole index (1-based) of each of ours
        struct Direction {
            std::vector<double> knots;
            std::vector<int> rows;
        };

        // a periodic direction wrapped as CurveOf (occspline.cpp) wraps a curve: its knots run on past the period, its
        // poles from OCC's pole (degree + 1 - the first knot's multiplicity) on, every pole OCC's own
        Direction DirectionOf(const TColStd_Array1OfReal &distinct, const TColStd_Array1OfInteger &mults, long p, long n, bool periodic) {
            Direction d;
            std::vector<double> knots;
            for (int i = distinct.Lower(); i <= distinct.Upper(); ++i)
                knots.insert(knots.end(), (size_t)mults(i), distinct(i));
            if (!periodic) {
                d.knots = knots;
                for (long i = 0; i < n; ++i)
                    d.rows.push_back((int)i + 1);
                return d;
            }
            const double period = knots.back() - knots.front();
            const long shift = p + 1 - mults(mults.Lower());
            const auto wrap = [&](long j) { return ((j % n) + n) % n; };
            for (long j = -p; j <= n + p; ++j)
                d.knots.push_back(knots[(size_t)wrap(j)] + (double)((j - wrap(j)) / n) * period);
            for (long j = -p; j < n; ++j)
                d.rows.push_back((int)wrap(j + shift) + 1);
            return d;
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
            const Direction u = DirectionOf(uKnots, uMults, s->UDegree(), nu, s->IsUPeriodic());
            const Direction v = DirectionOf(vKnots, vMults, s->VDegree(), nv, s->IsVPeriodic());
            const bool isRational = s->IsURational() || s->IsVRational();
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (int i : u.rows)
                for (int j : v.rows) {
                    const gp_Pnt q = s->Pole(i, j);
                    poles.push_back({q.X(), q.Y(), q.Z()});
                    if (isRational)
                        weights.push_back(s->Weight(i, j));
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

        // a basis curve's exact NURBS form: a line's from f to l; a circle's or an ellipse's whole turn by quarter arcs (The
        // NURBS Book A7.1, weights 1, cos 45, 1), the poles at the axes' ends and corners, its parameter the angle at the
        // knots (isTurned); B-spline and Bezier curves in their own parameter. Closed: periodic, or its ends one pole
        struct Basis {
            Curve<double, Vector3> curve;
            bool isTurned = false;
            bool isClosed = false;
        };

        Basis BasisOf(const Handle(Geom_Curve) &given, double f, double l, const char *surface) {
            Handle(Geom_Curve) c = given;
            while (c->IsKind(STANDARD_TYPE(Geom_TrimmedCurve)))
                c = Handle(Geom_TrimmedCurve)::DownCast(c)->BasisCurve();
            Basis b;
            if (const Handle(Geom_Line) line = Handle(Geom_Line)::DownCast(c); !line.IsNull()) {
                const gp_Lin x = line->Lin();
                b.curve.degree = 1;
                b.curve.knots = {f, f, l, l};
                b.curve.poles = {Vector3Of(x.Location().XYZ() + x.Direction().XYZ() * f), Vector3Of(x.Location().XYZ() + x.Direction().XYZ() * l)};
                return b;
            }
            if (c->IsKind(STANDARD_TYPE(Geom_Circle)) || c->IsKind(STANDARD_TYPE(Geom_Ellipse))) {
                const Handle(Geom_Conic) conic = Handle(Geom_Conic)::DownCast(c);
                const Handle(Geom_Ellipse) ellipse = Handle(Geom_Ellipse)::DownCast(c);
                const double a = ellipse.IsNull() ? Handle(Geom_Circle)::DownCast(c)->Radius() : ellipse->MajorRadius();
                const double r = ellipse.IsNull() ? a : ellipse->MinorRadius();
                const Vector3 o = Vector3Of(conic->Location().XYZ()), x = Vector3Of(conic->XAxis().Direction().XYZ()) * a,
                              y = Vector3Of(conic->YAxis().Direction().XYZ()) * r;
                static constexpr double corners[9][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}, {1, 0}};
                const double quarter = 0.5 * std::numbers::pi;
                b.curve.degree = 2;
                b.curve.knots = {0.0, 0.0, 0.0, quarter, quarter, 2.0 * quarter, 2.0 * quarter, 3.0 * quarter, 3.0 * quarter, 4.0 * quarter,
                                 4.0 * quarter, 4.0 * quarter};
                for (size_t i = 0; i < 9; ++i) {
                    b.curve.poles.push_back(o + x * corners[i][0] + y * corners[i][1]);
                    b.curve.weights.push_back(i % 2 == 1 ? std::sqrt(0.5) : 1.0);
                }
                b.isTurned = b.isClosed = true;
                return b;
            }
            if (c->IsKind(STANDARD_TYPE(Geom_Conic)))
                throw std::invalid_argument(std::string("a surface of ") + surface + " of a " + c->DynamicType()->Name() + " is not read yet");
            if (!c->IsKind(STANDARD_TYPE(Geom_BSplineCurve)) && !c->IsKind(STANDARD_TYPE(Geom_BezierCurve)))
                throw std::invalid_argument(std::string("a surface of ") + surface + " of a " + c->DynamicType()->Name() + " has no exact B-spline form");
            const Handle(Geom_BSplineCurve) s = GeomConvert::CurveToBSplineCurve(c);
            b.curve = CurveOf(s);
            b.isClosed = s->IsPeriodic() || (Vector3Of(s->Pole(1).XYZ()) == Vector3Of(s->Pole(s->NbPoles()).XYZ()) && s->Weight(1) == s->Weight(s->NbPoles()));
            return b;
        }

    }

    double QuarterArcsAt(double angle) {
        const double quarter = 0.5 * std::numbers::pi, k = std::floor(angle / quarter), phi = angle - quarter * (k + 0.5);
        return quarter * (k + 0.5 + 0.5 * std::tan(0.5 * phi) / std::tan(0.125 * std::numbers::pi));
    }

    // OCC's layout. An extrusion: U the basis curve, V the length along the direction from v0 to v1 (degree 1), its pole rows
    // the curve's poles moved by v0 and by v1. A revolution: U the whole turn about the axis by quarter arcs (as BasisOf's
    // circle), V the basis curve: row 0 the curve's poles, the last row row 0 again, the middle rows' poles pushed out by
    // 1 / cos 45 (unit (b)'s construction, rows by knowing)
    SweptMap SweptMapOf(const Handle(Geom_Surface) &swept, double u0, double u1, double v0, double v1) {
        SweptMap out;
        if (const Handle(Geom_SurfaceOfLinearExtrusion) e = Handle(Geom_SurfaceOfLinearExtrusion)::DownCast(swept); !e.IsNull()) {
            const Basis b = BasisOf(e->BasisCurve(), u0, u1, "extrusion");
            const Vector3 d = Vector3Of(e->Direction().XYZ());
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < b.curve.poles.size(); ++i)
                for (const double v : {v0, v1}) {
                    poles.push_back(b.curve.poles[i] + d * v);
                    if (!b.curve.weights.empty())
                        weights.push_back(b.curve.weights[i]);
                }
            out.map = BSplineMap(b.curve.degree, 1, b.curve.knots, {v0, v0, v1, v1}, std::move(poles), std::move(weights), b.isClosed, false);
            out.isTurned = {b.isTurned, false};
            return out;
        }
        const Handle(Geom_SurfaceOfRevolution) r = Handle(Geom_SurfaceOfRevolution)::DownCast(swept);
        const Basis b = BasisOf(r->BasisCurve(), v0, v1, "revolution");
        const gp_Ax1 axis = r->Axis();
        const Vector3 o = Vector3Of(axis.Location().XYZ()), a = Vector3Of(axis.Direction().XYZ());
        static constexpr double corners[8][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}};
        const double quarter = 0.5 * std::numbers::pi;
        const size_t n = b.curve.poles.size();
        std::vector<Vector3> poles(9 * n);
        std::vector<double> weights(9 * n);
        for (size_t j = 0; j < n; ++j) {
            const Vector3 &p = b.curve.poles[j];
            const double z = Dot(p - o, a), w = b.curve.weights.empty() ? 1.0 : b.curve.weights[j];
            const Vector3 out0 = p - o - a * z, across = Cross(a, out0);
            for (size_t i = 0; i < 9; ++i) {
                poles[i * n + j] = i == 0 || i == 8 ? p : o + a * z + out0 * corners[i][0] + across * corners[i][1];
                weights[i * n + j] = i % 2 == 1 ? std::sqrt(0.5) * w : w;
            }
        }
        out.map = BSplineMap(2, b.curve.degree, {0.0, 0.0, 0.0, quarter, quarter, 2.0 * quarter, 2.0 * quarter, 3.0 * quarter, 3.0 * quarter,
                                                 4.0 * quarter, 4.0 * quarter, 4.0 * quarter},
                             b.curve.knots, std::move(poles), std::move(weights), true, b.isClosed);
        out.isTurned = {true, b.isTurned};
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
        return SweptMapOf(basis, u0, u1, v0, v1).map;
    }

    // in OCC's terms: each run of equal knots one distinct knot and its multiplicity. A closed direction wrapped as
    // DirectionOf wraps a periodic one (its knots running on before its range) periodic again: one period of knots from
    // the run its range starts in (index s, multiplicity m, the period's end knot as often), OCC's pole i our row
    // i + s + m - 1 - p of the period's rows (DirectionOf's rows undone); a clamped closed direction keeps both pole rows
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
