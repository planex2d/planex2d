// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/onanalytic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <random>
#include <vector>

#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <ElSLib.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomProjLib.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Curve.hxx>
#include <Precision.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_HArray1OfReal.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Ax3.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"

namespace planex2d {

    namespace {

        constexpr double turn = 2.0 * std::numbers::pi;

        gp_XYZ InFrame(const gp_Ax3 &frame, const gp_Pnt &p) {
            const gp_XYZ d = p.XYZ() - frame.Location().XYZ();
            return {d.Dot(frame.XDirection().XYZ()), d.Dot(frame.YDirection().XYZ()), d.Dot(frame.Direction().XYZ())};
        }

        void ParametersOnAnalytic(const BRepAdaptor_Surface &s, const gp_Pnt &p, double &u, double &v) {
            if (s.GetType() == GeomAbs_Plane)
                ElSLib::Parameters(s.Plane(), p, u, v);
            else
                ParametersOn(s, p, u, v);
        }

        // a face's normal is its surface's du x dv, turned round where the face is reversed
        gp_Vec NormalOf(const BRepAdaptor_Surface &s, const TopoDS_Face &f, double u, double v) {
            gp_Pnt p;
            gp_Vec du, dv;
            s.D1(u, v, p, du, dv);
            const gp_Vec n = du.Crossed(dv);
            return f.Orientation() == TopAbs_REVERSED ? n.Reversed() : n;
        }

        // the corners and the middle of the face's (u, v) first, then a grid over them, points at random and points along its edges,
        // all on the face's own surface; 16 x 16: a free-form surface off the analytic one shows at the points of its spans; 64 at
        // random, the same in every run (the engine's default seed, its output fixed by the standard): a surface off it in waves
        // that fit the grid's spacing shows between its points
        bool IsOnAnalytic(const TopoDS_Face &face, const BRepAdaptor_Surface &a, double tol) {
            const BRepAdaptor_Surface s(face);
            const auto IsOn = [&](double u, double v) { return DistanceToAnalytic(a, s.Value(u, v)) <= tol; };
            double u0, u1, v0, v1;
            BRepTools::UVBounds(face, u0, u1, v0, v1);
            if (!IsOn(u0, v0) || !IsOn(u1, v0) || !IsOn(u0, v1) || !IsOn(u1, v1) || !IsOn(0.5 * (u0 + u1), 0.5 * (v0 + v1)))
                return false;
            constexpr int n = 16;
            for (int i = 0; i <= n; ++i)
                for (int j = 0; j <= n; ++j)
                    if (!IsOn(u0 + (u1 - u0) * (double)i / n, v0 + (v1 - v0) * (double)j / n))
                        return false;
            std::mt19937_64 random;
            const auto Uniform = [&](double a, double b) { return a + (b - a) * (double)(random() >> 11) * 0x1.0p-53; };
            for (int k = 0; k < 64; ++k)
                if (!IsOn(Uniform(u0, u1), Uniform(v0, v1)))
                    return false;
            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
                double first, last;
                const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Current()), face, first, last);
                for (int i = 0; i <= n; ++i) {
                    const gp_Pnt2d uv = c->Value(first + (last - first) * (double)i / n);
                    if (!IsOn(uv.X(), uv.Y()))
                        return false;
                }
            }
            return true;
        }

        // u (and v round a torus) within half a turn of the point before, the first of from; a point on the axis (a pole, an apex)
        // has no u of its own and takes its neighbour's
        std::vector<gp_Pnt2d> ParametersAt(const Handle(Geom_Curve) &c, const BRepAdaptor_Surface &s, const std::vector<double> &t,
                                           std::optional<gp_Pnt2d> from, double tol) {
            const gp_Lin axis(RevolutionAxis(s));
            const bool hasPoles = s.GetType() == GeomAbs_Sphere || s.GetType() == GeomAbs_Cone;
            std::vector<gp_Pnt2d> uv(t.size());
            std::vector<bool> onAxis(t.size());
            for (size_t i = 0; i < t.size(); ++i) {
                const gp_Pnt p = c->Value(t[i]);
                double u, v;
                ParametersOn(s, p, u, v);
                onAxis[i] = hasPoles && axis.Distance(p) <= tol;
                if (!onAxis[i] && from) {
                    u += turn * std::round((from->X() - u) / turn);
                    if (s.GetType() == GeomAbs_Torus)
                        v += turn * std::round((from->Y() - v) / turn);
                }
                uv[i] = gp_Pnt2d(u, v);
                if (!onAxis[i])
                    from = uv[i];
            }
            for (size_t i = 0; i < t.size(); ++i)
                if (onAxis[i]) {
                    size_t k = i;
                    while (k > 0 && onAxis[k])
                        --k;
                    while (k + 1 < t.size() && onAxis[k])
                        ++k;
                    uv[i].SetX(uv[k].X());
                }
            return uv;
        }

        // none where two points are one (OCC's interpolation throws there)
        Handle(Geom2d_BSplineCurve) Interpolated(const std::vector<gp_Pnt2d> &uv, const std::vector<double> &t) {
            for (size_t i = 1; i < uv.size(); ++i)
                if (uv[i].IsEqual(uv[i - 1], 0.0))
                    return nullptr;
            const Handle(TColgp_HArray1OfPnt2d) points = new TColgp_HArray1OfPnt2d(1, (int)uv.size());
            const Handle(TColStd_HArray1OfReal) at = new TColStd_HArray1OfReal(1, (int)t.size());
            for (size_t i = 0; i < uv.size(); ++i) {
                points->SetValue((int)i + 1, uv[i]);
                at->SetValue((int)i + 1, t[i]);
            }
            Geom2dAPI_Interpolate fit(points, at, false, 0.0);
            fit.Perform();
            return fit.IsDone() ? fit.Curve() : nullptr;
        }

        // halfway between the points the curve went through
        double StrayOf(const Handle(Geom2d_Curve) &uv, const Handle(Geom_Curve) &c, const BRepAdaptor_Surface &s, const std::vector<double> &t) {
            double stray = 0.0;
            for (size_t i = 1; i < t.size(); ++i) {
                const double m = 0.5 * (t[i - 1] + t[i]);
                const gp_Pnt2d p = uv->Value(m);
                stray = std::max(stray, s.Value(p.X(), p.Y()).Distance(c->Value(m)));
            }
            return stray;
        }

        // a line or circle that is an iso-line: OCC projects it exactly; taken where it is a line within tol (the stray), moved by
        // whole turns to start where the interpolation would
        Handle(Geom2d_Curve) IsoLineOn(const BRepAdaptor_Surface &s, const Handle(Geom_Curve) &c, double first, double last, double tol) {
            const GeomAbs_CurveType kind = GeomAdaptor_Curve(c).GetType();
            if (kind != GeomAbs_Line && kind != GeomAbs_Circle)
                return nullptr;
            const Handle(Geom2d_Curve) line = GeomProjLib::Curve2d(c, first, last, BRep_Tool::Surface(s.Face()));
            if (line.IsNull() || Geom2dAdaptor_Curve(line).GetType() != GeomAbs_Line)
                return nullptr;
            std::vector<double> t(17);
            for (size_t i = 0; i < t.size(); ++i)
                t[i] = first + (last - first) * (double)i / 16.0;
            if (StrayOf(line, c, s, t) > tol)
                return nullptr;
            const gp_Pnt2d start = ParametersAt(c, s, {first, 0.5 * (first + last)}, std::nullopt, tol).front(), p = line->Value(first);
            const gp_Vec2d d(turn * std::round((start.X() - p.X()) / turn), s.GetType() == GeomAbs_Torus ? turn * std::round((start.Y() - p.Y()) / turn) : 0.0);
            return Handle(Geom2d_Curve)::DownCast(line->Translated(d));
        }

        // one cubic, continuous where the spans meet, each span's poles and knots as they were
        Handle(Geom2d_BSplineCurve) Joined(const std::vector<Handle(Geom2d_BSplineCurve)> &spans) {
            if (spans.size() == 1)
                return spans.front();
            std::vector<gp_Pnt2d> poles;
            std::vector<double> knots;
            std::vector<int> mults;
            for (size_t k = 0; k < spans.size(); ++k) {
                const Handle(Geom2d_BSplineCurve) &s = spans[k];
                for (int i = k == 0 ? 1 : 2; i <= s->NbPoles(); ++i)
                    poles.push_back(s->Pole(i));
                for (int i = k == 0 ? 1 : 2; i <= s->NbKnots(); ++i) {
                    knots.push_back(s->Knot(i));
                    mults.push_back(i == s->NbKnots() && k + 1 < spans.size() ? s->Degree() : s->Multiplicity(i));
                }
            }
            TColgp_Array1OfPnt2d p(1, (int)poles.size());
            TColStd_Array1OfReal u(1, (int)knots.size());
            TColStd_Array1OfInteger m(1, (int)mults.size());
            for (size_t i = 0; i < poles.size(); ++i)
                p((int)i + 1) = poles[i];
            for (size_t i = 0; i < knots.size(); ++i) {
                u((int)i + 1) = knots[i];
                m((int)i + 1) = mults[i];
            }
            return new Geom2d_BSplineCurve(p, u, m, spans.front()->Degree());
        }

        struct AtPole {
            double own = 0.0;
            double angle = 0.0;
        };

        // the face's real edges at a pole: each one's own u there and its angle on the analytic surface a tenth of the way along
        // it: OCC's curve may run past the pole within its tolerance next to it (a converted cone's edge of tolerance 12 runs
        // 0.025 beyond the apex, where the angle reads half a turn off)
        std::vector<AtPole> RealEdgesAt(const TopoDS_Vertex &pole, const TopoDS_Face &holder, const BRepAdaptor_Surface &s) {
            std::vector<AtPole> out;
            for (TopExp_Explorer x(holder, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge &e = TopoDS::Edge(x.Current());
                TopoDS_Vertex a, b;
                TopExp::Vertices(e, a, b);
                if (BRep_Tool::Degenerated(e) || (!a.IsSame(pole) && !b.IsSame(pole)))
                    continue;
                double first, last, v;
                const Handle(Geom2d_Curve) own = BRep_Tool::CurveOnSurface(e, holder, first, last);
                const Handle(Geom_Curve) c = BRep_Tool::Curve(e, first, last);
                const double at = BRep_Tool::Parameter(pole, e), away = std::abs(at - first) < std::abs(at - last) ? last : first;
                AtPole p;
                p.own = own->Value(at).X();
                ParametersOn(s, c->Value(at + 0.1 * (away - at)), p.angle, v);
                out.push_back(p);
            }
            return out;
        }

        // the own u the face's degenerated edges at a pole run over
        std::pair<double, double> PoleRun(const TopoDS_Vertex &pole, const TopoDS_Face &holder) {
            double from = std::numeric_limits<double>::infinity(), to = -from;
            for (TopExp_Explorer x(holder, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge &e = TopoDS::Edge(x.Current());
                if (!BRep_Tool::Degenerated(e) || !TopExp::FirstVertex(e).IsSame(pole))
                    continue;
                double first, last;
                const Handle(Geom2d_Curve) own = BRep_Tool::CurveOnSurface(e, holder, first, last);
                for (const double t : {first, last}) {
                    from = std::min(from, own->Value(t).X());
                    to = std::max(to, own->Value(t).X());
                }
            }
            return {from, to};
        }

    }

    bool IsAnalytic(const BRepAdaptor_Surface &s) { return s.GetType() == GeomAbs_Plane || IsRevolutionSurface(s); }

    gp_Vec NormalAtMiddle(const TopoDS_Face &face) {
        const BRepAdaptor_Surface s(face);
        double u0, u1, v0, v1;
        BRepTools::UVBounds(face, u0, u1, v0, v1);
        return NormalOf(s, face, 0.5 * (u0 + u1), 0.5 * (v0 + v1));
    }

    // a cone's line in the half plane through its axis and p runs from the reference radius at the semi-angle, the other nappe
    // past the apex
    double DistanceToAnalytic(const BRepAdaptor_Surface &s, const gp_Pnt &p) {
        if (s.GetType() == GeomAbs_Plane)
            return s.Plane().Distance(p);
        if (s.GetType() == GeomAbs_Cylinder)
            return std::abs(gp_Lin(s.Cylinder().Axis()).Distance(p) - s.Cylinder().Radius());
        if (s.GetType() == GeomAbs_Sphere)
            return std::abs(p.Distance(s.Sphere().Location()) - s.Sphere().Radius());
        if (s.GetType() == GeomAbs_Cone) {
            const gp_Cone c = s.Cone();
            const gp_XYZ q = InFrame(c.Position(), p);
            const double rho = std::sqrt(q.X() * q.X() + q.Y() * q.Y()), ca = std::cos(c.SemiAngle()), sa = std::sin(c.SemiAngle());
            return std::min(std::abs((rho - c.RefRadius()) * ca - q.Z() * sa), std::abs((-rho - c.RefRadius()) * ca - q.Z() * sa));
        }
        const gp_Torus t = s.Torus();
        const gp_XYZ q = InFrame(t.Position(), p);
        const double rho = std::sqrt(q.X() * q.X() + q.Y() * q.Y()) - t.MajorRadius();
        return std::abs(std::sqrt(rho * rho + q.Z() * q.Z()) - t.MinorRadius());
    }

    // a free-form face lying as a whole within tol on the plane, cylinder, cone, sphere or torus of an analytic face, facing either
    // way
    bool IsOnSurfaceOf(const TopoDS_Face &freeForm, const TopoDS_Face &analytic, double tol) {
        return config::state->occ_recognize_analytic_faces && IsOnAnalytic(freeForm, BRepAdaptor_Surface(analytic), tol);
    }

    // the two faces' outward normals at the free-form face's middle point the same way
    bool IsSameSense(const TopoDS_Face &freeForm, const TopoDS_Face &analytic) {
        const BRepAdaptor_Surface s(freeForm), a(analytic);
        double u0, u1, v0, v1;
        BRepTools::UVBounds(freeForm, u0, u1, v0, v1);
        double au, av;
        ParametersOnAnalytic(a, s.Value(0.5 * (u0 + u1), 0.5 * (v0 + v1)), au, av);
        return NormalAtMiddle(freeForm).Dot(NormalOf(a, analytic, au, av)) > 0.0;
    }

    // at the edge's own parameter, which its other curves keep: the surface's (u, v) of its points, interpolated span by span of
    // its 3D curve (a B-spline's spans may join only once differentiable) with twice the points until it strays at most tol from
    // the edge; none where 1024 points a span do not reach that. OCC's projection strays up to 4e-4 at a sphere's pole where the
    // edge's tolerance is 1e-7
    Handle(Geom2d_Curve) CurveOnAnalytic(const TopoDS_Edge &edge, const BRepAdaptor_Surface &s, double tol) {
        double first, last;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, first, last);
        if (const Handle(Geom2d_Curve) line = IsoLineOn(s, c, first, last, tol))
            return line;
        std::vector<double> ends{first};
        // a knot within OCC's parametric precision of an end makes no span (a circle's knot at 2 pi, its range ending a rounding below)
        if (const Handle(Geom_BSplineCurve) b = Handle(Geom_BSplineCurve)::DownCast(c); !b.IsNull())
            for (int k = 1; k <= b->NbKnots(); ++k)
                if (b->Knot(k) > ends.back() + Precision::PConfusion() && b->Knot(k) < last - Precision::PConfusion())
                    ends.push_back(b->Knot(k));
        ends.push_back(last);
        std::vector<Handle(Geom2d_BSplineCurve)> spans;
        std::optional<gp_Pnt2d> from;
        for (size_t k = 1; k < ends.size(); ++k) {
            std::vector<gp_Pnt2d> uv;
            for (int n = 8; spans.size() < k; n *= 2) {
                if (n > 1024)
                    return nullptr;
                std::vector<double> t((size_t)n + 1);
                for (int i = 0; i <= n; ++i)
                    t[(size_t)i] = ends[k - 1] + (ends[k] - ends[k - 1]) * (double)i / n;
                uv = ParametersAt(c, s, t, from, tol);
                if (const Handle(Geom2d_BSplineCurve) fit = Interpolated(uv, t); !fit.IsNull() && StrayOf(fit, c, s, t) <= tol)
                    spans.push_back(fit);
            }
            from = uv.back();
        }
        return Joined(spans);
    }

    // a pole's degenerated edge has no 3D curve: along the pole's line as far round as the face turns next to it, read off the
    // face's own (u, v) along the edge moved a thousandth of the way to its middle
    Handle(Geom2d_Curve) PoleCurveOnAnalytic(const TopoDS_Edge &edge, const TopoDS_Face &holder, const BRepAdaptor_Surface &s) {
        double first, last;
        const Handle(Geom2d_Curve) own = BRep_Tool::CurveOnSurface(edge, holder, first, last);
        const BRepAdaptor_Surface h(holder);
        double u0, u1, v0, v1;
        BRepTools::UVBounds(holder, u0, u1, v0, v1);
        const gp_Pnt2d a = own->Value(first), b = own->Value(last);
        const gp_Vec2d off = std::abs(b.X() - a.X()) > std::abs(b.Y() - a.Y()) ? gp_Vec2d(0.0, 1e-3 * (0.5 * (v0 + v1) - a.Y()))
                                                                                : gp_Vec2d(1e-3 * (0.5 * (u0 + u1) - a.X()), 0.0);
        constexpr int n = 16;
        double start = 0.0, end = 0.0, pu, pv;
        for (int i = 0; i <= n; ++i) {
            const gp_Pnt2d q = own->Value(first + (last - first) * (double)i / n).Translated(off);
            ParametersOn(s, h.Value(q.X(), q.Y()), pu, pv);
            end = i == 0 ? pu : pu + turn * std::round((end - pu) / turn);
            start = i == 0 ? pu : start;
        }
        // OCC's Boolean may leave a pole's degenerated edges running past the face in its own (u, v) (a converted cone's half,
        // 270 degrees): their run goes from one real edge's angle to the other's, the way the samples turn, each edge its share
        // by its own u; both ends at one angle (the face's seam there twice) make a whole turn
        const std::vector<AtPole> real = RealEdgesAt(TopExp::FirstVertex(edge), holder, s);
        const auto [from, to] = PoleRun(TopExp::FirstVertex(edge), holder);
        if (std::abs(b.X() - a.X()) > std::abs(b.Y() - a.Y()) && real.size() == 2 && to > from && end != start) {
            const bool firstAtFrom = std::abs(real[0].own - from) <= std::abs(real[1].own - from);
            const AtPole &at = firstAtFrom ? real[0] : real[1], &other = firstAtFrom ? real[1] : real[0];
            const double way = (end - start) * (b.X() - a.X()) > 0.0 ? 1.0 : -1.0;
            const double wrapped = std::fmod(way * (other.angle - at.angle), turn), span = wrapped < 0.0 ? wrapped + turn : wrapped;
            const double angles = span < 1e-6 ? turn : span;
            start = at.angle + way * angles * (a.X() - from) / (to - from);
            end = at.angle + way * angles * (b.X() - from) / (to - from);
        }
        ParametersOn(s, BRep_Tool::Pnt(TopExp::FirstVertex(edge)), pu, pv);
        TColgp_Array1OfPnt2d poles(1, 2);
        poles(1) = gp_Pnt2d(start, pv);
        poles(2) = gp_Pnt2d(end, pv);
        TColStd_Array1OfReal knots(1, 2);
        knots(1) = first;
        knots(2) = last;
        TColStd_Array1OfInteger mults(1, 2);
        mults.Init(2);
        return new Geom2d_BSplineCurve(poles, knots, mults, 1);
    }

}
