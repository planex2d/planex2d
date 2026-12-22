// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/flattenedboolean.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GC_MakeCircle.hxx>
#include <Geom_Circle.hxx>
#include <ElCLib.hxx>
#include <Extrema_LocateExtPC.hxx>
#include <Extrema_POnCurv.hxx>
#include <gp_Ax2.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Sphere.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <gp_Torus.hxx>
#include <Geom2d_Curve.hxx>
#include <GeomAPI_IntCS.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Line.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColStd_HArray1OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TColgp_HArray1OfPnt2d.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_DataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>

#include "planex/core/config.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/flattenedcut.hpp"
#include "planex/integrations/netgenocc/nearsurfaces.hpp"
#include "planex/integrations/netgenocc/onanalytic.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"
#include "planex/integrations/netgenocc/shapecheck.hpp"
#include "planex/integrations/netgenocc/stack.hpp"

namespace planex2d {

    namespace {

        // OCC's interpolation refuses points closer than its tolerance (1e-7), as two crossings near a grid node can be
        constexpr double same = 1e-7;
        // the pieces' copies of one cut edge lie on one curve: sewn within ten times OCC's point tolerance (1e-7)
        constexpr double sewing = 1e-6;
        // nearly coincident solids lie 1e-6 apart and less: a piece's sample is told inside or outside far below that
        constexpr double side = 1e-10;
        constexpr size_t none = (size_t)-1;

        double TurnBetween(double from, double to) { return to >= from ? to - from : to - from + 2.0 * std::numbers::pi; }

        // isAgainst: the stretch runs from the piece's end to its start (a circle runs one way only)
        struct Stretch {
            Handle(Geom_Curve) curve;
            double first = 0.0, last = 0.0;
            bool isAgainst = false;
            double tolerance = Precision::Confusion();
        };

        Stretch ArcAlong(const gp_Circ &circle, const gp_Pnt &first, const gp_Pnt &middle, const gp_Pnt &last, bool isClosed) {
            const Handle(Geom_Curve) c = new Geom_Circle(circle);
            const double f = ElCLib::Parameter(circle, first);
            if (isClosed)
                return {c, f, f + 2.0 * std::numbers::pi};
            const double l = ElCLib::Parameter(circle, last), m = ElCLib::Parameter(circle, middle);
            return TurnBetween(f, m) <= TurnBetween(f, l) ? Stretch{c, f, f + TurnBetween(f, l)} : Stretch{c, l, l + TurnBetween(l, f), true};
        }

        // within OCC's edge tolerance of the chord: a line lies on both faces as closely as an interpolation would
        bool IsStraight(const std::vector<gp_Pnt> &points) {
            const gp_Lin chord(points.front(), gp_Dir(gp_Vec(points.front(), points.back())));
            for (const gp_Pnt &p : points)
                if (chord.Distance(p) > Precision::Confusion())
                    return false;
            return true;
        }

        // within OCC's edge tolerance of the circle through three of them: an arc (a plane's cut of a sphere, of a cylinder or
        // cone about its normal), exact where an interpolation would not be
        std::optional<gp_Circ> CircleThrough(const std::vector<gp_Pnt> &points) {
            if (points.size() < 3)
                return std::nullopt;
            GC_MakeCircle make(points.front(), points[points.size() / 3], points[2 * points.size() / 3]);
            if (!make.IsDone())
                return std::nullopt;
            const gp_Circ circle = make.Value()->Circ();
            for (const gp_Pnt &p : points)
                if (circle.Distance(p) > Precision::Confusion())
                    return std::nullopt;
            return circle;
        }

        // a line or an arc only where it stays within OCC's tolerance of both surfaces all along, not just at the points (a
        // steep piece of two cylinders' crossing ellipse is a circle at its points, seed 31)
        bool IsOnCut(const Stretch &s, const FlattenedCut &cut, size_t samples) {
            for (size_t k = 0; k <= samples; ++k)
                if (cut.Gap(s.curve->Value(s.first + (s.last - s.first) * (double)k / (double)samples)) > Precision::Confusion())
                    return false;
            return true;
        }

        // the curve's points from first to last, its corners' own points: between them the traced ones. A closed curve
        // (one corner) without its repeated first point
        std::vector<gp_Pnt> PointsOf(const FlattenedCut &cut, const std::vector<gp_Pnt2d> &curve, const gp_Pnt &first, const gp_Pnt &last, bool &isClosed) {
            std::vector<gp_Pnt> points{first};
            for (size_t k = 1; k + 1 < curve.size(); ++k)
                if (const gp_Pnt x(cut.Point(curve[k].X(), curve[k].Y())); x.Distance(points.back()) > same)
                    points.push_back(x);
            while (points.size() > 1 && last.Distance(points.back()) <= same)
                points.pop_back();
            isClosed = first.Distance(last) <= same;
            if (!isClosed)
                points.push_back(last);
            return points;
        }

        // OCC's splitter takes an edge only within its tolerance of a face: an interpolated cut carries its own, twice its
        // largest gap from the surfaces at four samples a span (the largest lies between them), where above OCC's 1e-7
        std::optional<Stretch> Interpolated(const FlattenedCut &cut, const std::vector<gp_Pnt> &points, bool isClosed) {
            Handle(TColgp_HArray1OfPnt) at = new TColgp_HArray1OfPnt(1, (int)points.size());
            for (size_t k = 0; k < points.size(); ++k)
                at->SetValue((int)k + 1, points[k]);
            GeomAPI_Interpolate fit(at, isClosed, Precision::Confusion());
            fit.Perform();
            if (!fit.IsDone())
                return std::nullopt;
            const Handle(Geom_BSplineCurve) &c = fit.Curve();
            const size_t n = 4 * points.size();
            double gap = 0.0;
            for (size_t k = 0; k <= n; ++k)
                gap = std::max(gap, cut.Gap(c->Value(c->FirstParameter() + (c->LastParameter() - c->FirstParameter()) * (double)k / (double)n)));
            return Stretch{c, c->FirstParameter(), c->LastParameter(), false, gap > Precision::Confusion() ? 2.0 * gap : Precision::Confusion()};
        }

        // a line or an arc through the piece's points from its first corner to its last where they allow one: traced, the
        // points between the corners lie at one v where the cut is a circle about the flat face's axis; a corner at a junction
        // lies off it by its distance to the cut. An arc only where it reaches both corners as `EdgeOn` takes them: a
        // junction in a band is computed once and the cut ends on it, which may lie far along the band from the circle (fuzz
        // seeds 5028, 5046: spheres moved 1e-9 of their size, corners 8.5e-5 and 6.5e-4 off it); the curve through the
        // piece's points then
        std::optional<Stretch> ExactThrough(const FlattenedCut &cut, const std::vector<gp_Pnt> &points, const std::vector<gp_Pnt2d> &traced, const gp_Pnt &first,
                                            const gp_Pnt &last, bool isClosed) {
            const gp_Pnt &middle = points[points.size() / 2];
            const auto reaches = [&](const gp_Circ &c) { return std::max(c.Distance(first), c.Distance(last)) <= sewing; };
            if (const std::optional<gp_Circ> circle = cut.CircleOf(traced))
                return reaches(*circle) ? std::optional(ArcAlong(*circle, first, middle, last, isClosed)) : std::nullopt;
            if (!isClosed && IsStraight(points)) {
                const Stretch line{new Geom_Line(first, gp_Dir(gp_Vec(first, last))), 0.0, first.Distance(last)};
                if (IsOnCut(line, cut, 4 * points.size()))
                    return line;
            }
            if (const std::optional<gp_Circ> circle = CircleThrough(points); circle && reaches(*circle)) {
                const Stretch arc = ArcAlong(*circle, first, middle, last, isClosed);
                if (IsOnCut(arc, cut, 4 * points.size()))
                    return arc;
            }
            return std::nullopt;
        }

        std::optional<Stretch> CurveThrough(const FlattenedCut &cut, const std::vector<gp_Pnt2d> &curve, const std::vector<gp_Pnt2d> &traced, const gp_Pnt &first,
                                            const gp_Pnt &last) {
            bool isClosed;
            const std::vector<gp_Pnt> points = PointsOf(cut, curve, first, last, isClosed);
            if (points.size() < (isClosed ? 3u : 2u))
                return std::nullopt;
            if (const std::optional<Stretch> exact = ExactThrough(cut, points, traced, first, last, isClosed))
                return exact;
            const std::vector<gp_Pnt> dense = PointsOf(cut, cut.Refined(curve), first, last, isClosed);
            return Interpolated(cut, dense, isClosed);
        }

        // the Bernstein coefficients of the polynomial through values at the Chebyshev points (1 - cos(pi j / d)) / 2 of
        // [0, 1]: its Chebyshev coefficients (x = 2 tau - 1 runs through the points backwards), each T_k's Bernstein form of
        // degree d, the sum over i of (-1)^(k - i) C(2k, 2i) C(d - k, j - i), an exact integer, over C(d, j) (Rababah 2003)
        std::array<double, SeededPiece::degree + 1> BernsteinOf(const std::array<double, SeededPiece::degree + 1> &values) {
            constexpr size_t d = SeededPiece::degree;
            static const std::array<std::array<double, d + 1>, d + 1> form = [] {
                const auto choose = [](int64_t n, int64_t k) {
                    int64_t c = 1;
                    for (int64_t i = 1; i <= k; ++i)
                        c = c * (n - k + i) / i;
                    return c;
                };
                std::array<std::array<double, d + 1>, d + 1> m{};
                for (int64_t j = 0; j <= (int64_t)d; ++j)
                    for (int64_t k = 0; k <= (int64_t)d; ++k) {
                        int64_t sum = 0;
                        for (int64_t i = std::max<int64_t>(0, j - ((int64_t)d - k)); i <= std::min(k, j); ++i)
                            sum += ((k - i) % 2 == 0 ? 1 : -1) * choose(2 * k, 2 * i) * choose((int64_t)d - k, j - i);
                        m[j][k] = (double)sum / (double)choose((int64_t)d, j);
                    }
                return m;
            }();
            std::array<double, d + 1> c{}, out{};
            for (size_t k = 0; k <= d; ++k) {
                for (size_t j = 0; j <= d; ++j)
                    c[k] += (j == 0 || j == d ? 0.5 : 1.0) * values[j] * std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d);
                c[k] *= (k % 2 == 0 ? 2.0 : -2.0) / (double)d * (k == 0 || k == d ? 0.5 : 1.0);
            }
            for (size_t j = 0; j <= d; ++j)
                for (size_t k = 0; k <= d; ++k)
                    out[j] += form[j][k] * c[k];
            return out;
        }

        // the cut's curve, with its curves on both faces where they come with it (null: fitted to it afterwards)
        struct CutCurves {
            Stretch stretch;
            Handle(Geom2d_BSplineCurve) onFlat, onOther;
        };

        using Bezier = std::array<double, SeededPiece::degree + 1>;

        double BezierAt(Bezier b, double t) {
            for (size_t n = b.size() - 1; n > 0; --n)
                for (size_t j = 0; j < n; ++j)
                    b[j] += t * (b[j + 1] - b[j]);
            return b[0];
        }

        std::array<Bezier, 2> BezierHalves(Bezier b) {
            constexpr size_t d = SeededPiece::degree;
            std::array<Bezier, 2> out;
            for (size_t n = 0; n <= d; ++n) {
                out[0][n] = b[0];
                out[1][d - n] = b[d - n];
                for (size_t j = 0; j + n < d; ++j)
                    b[j] = 0.5 * (b[j] + b[j + 1]);
            }
            return out;
        }

        struct Gaps {
            double cut = 0.0, flat = 0.0, other = 0.0;
        };

        // a span's polynomials over its length: the cut's x, y, z, the flat face's u, v, the other face's u, v; their largest
        // gaps midway between the nodes: of the cut to both surfaces, of each face's curve to the cut's
        struct SpanForms {
            std::array<Bezier, 7> b;
            double length = 0.0;
            Gaps gaps;
        };

        Gaps GapsOf(const FlattenedCut &cut, const std::array<Bezier, 7> &b, const BRepAdaptor_Surface &flat, const BRepAdaptor_Surface &other) {
            constexpr size_t d = SeededPiece::degree;
            Gaps g;
            for (size_t j = 0; j < d; ++j) {
                const double t = 0.25 * (2.0 - std::cos(std::numbers::pi * (double)j / (double)d) - std::cos(std::numbers::pi * (double)(j + 1) / (double)d));
                const gp_Pnt x(BezierAt(b[0], t), BezierAt(b[1], t), BezierAt(b[2], t));
                g.cut = std::max(g.cut, cut.Gap(x));
                g.other = std::max(g.other, x.Distance(other.Value(BezierAt(b[5], t), BezierAt(b[6], t))));
                g.flat = std::max(g.flat, x.Distance(flat.Value(BezierAt(b[3], t), BezierAt(b[4], t))));
            }
            return g;
        }

        // the cut's polynomials split as they are (de Casteljau), and the flat face's where they are its own (not turned); a
        // face's taken from its (u, v) of its own points on each half, continuous from the span's start
        std::array<SpanForms, 2> HalvesOf(const SpanForms &s, const FlattenedCut &cut, const BRepAdaptor_Surface &flat, const BRepAdaptor_Surface &other) {
            constexpr size_t d = SeededPiece::degree;
            const size_t split = cut.IsTurned() ? 3 : 5;
            std::array<SpanForms, 2> out;
            for (size_t c = 0; c < split; ++c) {
                const std::array<Bezier, 2> h = BezierHalves(s.b[c]);
                out[0].b[c] = h[0];
                out[1].b[c] = h[1];
            }
            std::array<gp_Pnt2d, 2> from{gp_Pnt2d(s.b[3][0], s.b[4][0]), gp_Pnt2d(s.b[5][0], s.b[6][0])};
            for (SpanForms &half : out) {
                std::vector<gp_Pnt> points;
                for (size_t j = 0; j <= d; ++j) {
                    const double t = 0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)d));
                    points.emplace_back(BezierAt(half.b[0], t), BezierAt(half.b[1], t), BezierAt(half.b[2], t));
                }
                for (size_t face = split == 3 ? 0 : 1; face < 2; ++face) {
                    const BRepAdaptor_Surface &surface = face == 0 ? flat : other;
                    const double uPeriod = surface.IsUPeriodic() ? surface.UPeriod() : 0.0, vPeriod = surface.IsVPeriodic() ? surface.VPeriod() : 0.0;
                    const std::vector<gp_Pnt2d> st = face == 0 ? cut.OnFlat(points) : cut.OnOther(points);
                    const double du = uPeriod > 0.0 ? uPeriod * std::round((from[face].X() - st[0].X()) / uPeriod) : 0.0;
                    const double dv = vPeriod > 0.0 ? vPeriod * std::round((from[face].Y() - st[0].Y()) / vPeriod) : 0.0;
                    Bezier us, vs;
                    for (size_t j = 0; j <= d; ++j) {
                        us[j] = st[j].X() + du;
                        vs[j] = st[j].Y() + dv;
                    }
                    half.b[3 + 2 * face] = BernsteinOf(us);
                    half.b[4 + 2 * face] = BernsteinOf(vs);
                    from[face] = gp_Pnt2d(us[d], vs[d]);
                }
                half.length = 0.5 * s.length;
                half.gaps = GapsOf(cut, half.b, flat, other);
            }
            return out;
        }

        // each face's curve within OCC's precision of the cut's: near a sphere's pole or a cone's apex its u turns half a turn
        // within the cut's distance from that point, which no span's polynomial follows (fuzz seed 3132: 0.528 off, the cut
        // 5.95e-7 from the pole; its tolerance then took the pole in). Halved while that lowers the gap, at most a double's
        // resolution of the span deep
        void AddHalved(std::vector<SpanForms> &out, const SpanForms &s, const FlattenedCut &cut, const BRepAdaptor_Surface &flat, const BRepAdaptor_Surface &other,
                       int depth) {
            const auto faces = [](const Gaps &g) { return std::max(g.flat, g.other); };
            if (!(faces(s.gaps) > Precision::Confusion()) || depth == std::numeric_limits<double>::digits) {
                out.push_back(s);
                return;
            }
            const std::array<SpanForms, 2> halves = HalvesOf(s, cut, flat, other);
            if (!(std::max(faces(halves[0].gaps), faces(halves[1].gaps)) < faces(s.gaps))) {
                out.push_back(s);
                return;
            }
            for (const SpanForms &h : halves)
                AddHalved(out, h, cut, flat, other, depth + 1);
        }

        // a seeded piece's curve and its curves on both faces as B-splines over the same knots, so on the same parameter by
        // construction: each span's polynomials in their Bernstein form, joined where the spans meet, the knots the spans'
        // chord lengths; a closed one's 3D curve periodic (the curved split takes a piece across a closed curve's start only on
        // a periodic one, fuzz seed 44). Its tolerance twice the largest gap to both surfaces between the points, OCC's
        // precision at least
        CutCurves SpannedCurvesOf(const FlattenedCut &cut, const std::vector<std::vector<gp_Pnt2d>> &spans, bool isClosed) {
            constexpr size_t d = SeededPiece::degree;
            std::vector<gp_Pnt> points;
            for (const std::vector<gp_Pnt2d> &span : spans)
                for (const gp_Pnt2d &p : span)
                    points.emplace_back(cut.Point(p.X(), p.Y()));
            const std::vector<gp_Pnt2d> other = cut.OnOther(points), own = cut.IsTurned() ? cut.OnFlat(points) : std::vector<gp_Pnt2d>();
            const BRepAdaptor_Surface a(cut.FlatFace(), false), b(cut.OtherFace(), false);
            std::vector<SpanForms> forms;
            for (size_t k = 0; k < spans.size(); ++k) {
                std::array<Bezier, 7> values;
                SpanForms s;
                for (size_t j = 0; j <= d; ++j) {
                    const size_t n = k * (d + 1) + j;
                    values[0][j] = points[n].X();
                    values[1][j] = points[n].Y();
                    values[2][j] = points[n].Z();
                    values[3][j] = cut.IsTurned() ? own[n].X() : spans[k][j].X();
                    values[4][j] = cut.IsTurned() ? own[n].Y() : spans[k][j].Y();
                    values[5][j] = other[n].X();
                    values[6][j] = other[n].Y();
                    if (j > 0)
                        s.length += points[n].Distance(points[n - 1]);
                }
                for (size_t c = 0; c < s.b.size(); ++c)
                    s.b[c] = BernsteinOf(values[c]);
                s.gaps = GapsOf(cut, s.b, a, b);
                AddHalved(forms, s, cut, a, b, 0);
            }
            const int count = (int)forms.size(), size = (int)d * count + 1;
            TColgp_Array1OfPnt poles(1, size);
            TColgp_Array1OfPnt2d onFlat(1, size), onOther(1, size);
            TColStd_Array1OfReal knots(1, count + 1);
            TColStd_Array1OfInteger mults(1, count + 1);
            knots(1) = 0.0;
            mults(1) = (int)d + 1;
            double gap = 0.0;
            for (int k = 0; k < count; ++k) {
                const std::array<Bezier, 7> &f = forms[(size_t)k].b;
                for (size_t j = k == 0 ? 0 : 1; j <= d; ++j) {
                    const int at = k * (int)d + (int)j + 1;
                    poles(at) = gp_Pnt(f[0][j], f[1][j], f[2][j]);
                    onFlat(at) = gp_Pnt2d(f[3][j], f[4][j]);
                    onOther(at) = gp_Pnt2d(f[5][j], f[6][j]);
                }
                knots(k + 2) = knots(k + 1) + forms[(size_t)k].length;
                mults(k + 2) = k + 1 == count ? (int)d + 1 : (int)d;
                const Gaps &g = forms[(size_t)k].gaps;
                gap = std::max({gap, g.cut, g.flat, g.other});
            }
            Handle(Geom_BSplineCurve) curve;
            if (isClosed) {
                TColgp_Array1OfPnt round(1, size - 1);
                TColStd_Array1OfInteger each(1, count + 1);
                for (int k = 1; k < size; ++k)
                    round(k) = poles(k);
                each.Init((int)d);
                curve = new Geom_BSplineCurve(round, knots, each, (int)d, true);
            } else
                curve = new Geom_BSplineCurve(poles, knots, mults, (int)d);
            const Handle(Geom2d_BSplineCurve) flat = new Geom2d_BSplineCurve(onFlat, knots, mults, (int)d), on = new Geom2d_BSplineCurve(onOther, knots, mults, (int)d);
            return {{curve, knots(1), knots(count + 1), false, gap > Precision::Confusion() ? 2.0 * gap : Precision::Confusion()}, flat, on};
        }

        // a seeded piece's curve: a line or an arc where its points allow one, else its spans' B-splines; its ends at the
        // corners' own (u, v)
        std::optional<CutCurves> SpannedThrough(const FlattenedCut &cut, std::vector<std::vector<gp_Pnt2d>> spans, const std::vector<gp_Pnt2d> &uv,
                                                const std::vector<gp_Pnt2d> &traced, const gp_Pnt &first, const gp_Pnt &last) {
            bool isClosed;
            const std::vector<gp_Pnt> points = PointsOf(cut, uv, first, last, isClosed);
            if (points.size() < (isClosed ? 3u : 2u))
                return std::nullopt;
            if (const std::optional<Stretch> exact = ExactThrough(cut, points, traced, first, last, isClosed))
                return CutCurves{*exact, {}, {}};
            spans.front().front() = uv.front();
            spans.back().back() = uv.back();
            return SpannedCurvesOf(cut, spans, isClosed);
        }

        // the edge on its curve between the corners it is given: a corner is made once and every cut that ends there takes it,
        // so each split reads one point for them all (the plane's reader takes an edge's ends from its corners, the curved
        // one the corner it read first). A corner's tolerance covers how far the curve ends from it, with OCC's precision on
        // top (its check measures again); farther off than the pieces are sewn the cut is not the junction's: refused
        std::optional<TopoDS_Edge> EdgeOn(const Stretch &s, const TopoDS_Vertex &start, const TopoDS_Vertex &end) {
            const TopoDS_Vertex from = TopoDS::Vertex((s.isAgainst ? end : start).Oriented(TopAbs_FORWARD));
            const TopoDS_Vertex to = TopoDS::Vertex((s.isAgainst ? start : end).Oriented(TopAbs_REVERSED));
            const double offFrom = s.curve->Value(s.first).Distance(BRep_Tool::Pnt(from)), offTo = s.curve->Value(s.last).Distance(BRep_Tool::Pnt(to));
            if (std::max(offFrom, offTo) > sewing) {
                PreSplitCounts &counts = PreSplitCounted();
                counts.why = "a cut that ends " + NumberText(std::max(offFrom, offTo), 3) + " off its junction";
                counts.CountLeftToOCC();
                return std::nullopt;
            }
            BRep_Builder builder;
            TopoDS_Edge e;
            builder.MakeEdge(e, s.curve, s.tolerance);
            builder.Range(e, s.first, s.last);
            builder.Add(e, from);
            builder.Add(e, to);
            builder.UpdateVertex(from, s.first, e, std::max(s.tolerance, offFrom + Precision::Confusion()));
            builder.UpdateVertex(to, s.last, e, std::max(s.tolerance, offTo + Precision::Confusion()));
            return e;
        }

        // the face's curve of the edge through the cut's (u, v) on it, at the edge's parameters of the same points, each found
        // from the one before as they lie in order along the edge (a whole-curve search per point took 3.7 s on fuzz seed 31;
        // its ends at the edge's ends in the edge's direction: an open edge's by its nearer end, a closed one's by its points), kept only
        // where it lies within its corners' tolerance (which covers the edge's own and, at a junction, how far the curve ends
        // from the corner) of the 3D curve at 33 parameters (a ruling's three points once came out back to front). None
        // otherwise, or where the parameters turn back (a closed edge starting elsewhere than the points): the split fits it
        // then. OCC's interpolation throws on points closer than its tolerance; points kept 1e-7 apart in 3D lie at least
        // 1e-11 apart in (u, v) on surfaces up to 1e4 across
        Handle(Geom2d_Curve) CurveOnFace(const TopoDS_Edge &edge, const TopoDS_Face &face, const std::vector<gp_Pnt> &points,
                                         const std::vector<gp_Pnt2d> &uv) {
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, f, l);
            if (c.IsNull() || points.size() < 3)
                return nullptr;
            const bool isClosed = c->Value(f).Distance(c->Value(l)) <= same;
            if (isClosed && points.size() < 4)
                return nullptr;
            const GeomAdaptor_Curve along(c, f, l);
            std::vector<double> t;
            for (const gp_Pnt &p : points) {
                if (!t.empty())
                    if (const Extrema_LocateExtPC near(p, along, t.back(), Precision::PConfusion()); near.IsDone() && near.IsMin()) {
                        t.push_back(near.Point().Parameter());
                        continue;
                    }
                GeomAPI_ProjectPointOnCurve on(p, c, f, l);
                if (on.NbPoints() == 0)
                    return nullptr;
                t.push_back(on.LowerDistanceParameter());
            }
            const bool isForward = isClosed ? t[1] <= t[t.size() - 2] : points.front().Distance(c->Value(f)) <= points.front().Distance(c->Value(l));
            t.front() = isForward ? f : l;
            t.back() = isForward ? l : f;
            std::vector<size_t> kept;
            for (size_t n = 0; n < points.size(); ++n) {
                const size_t k = isForward ? n : points.size() - 1 - n;
                if (!kept.empty() && t[k] < t[kept.back()])
                    return nullptr;
                if (kept.empty() || (t[k] > t[kept.back()] && points[k].Distance(points[kept.back()]) > same))
                    kept.push_back(k);
                else if (n + 1 == points.size())
                    kept.back() = k;
            }
            if (kept.size() < 2)
                return nullptr;
            Handle(TColgp_HArray1OfPnt2d) nodes = new TColgp_HArray1OfPnt2d(1, (int)kept.size());
            Handle(TColStd_HArray1OfReal) params = new TColStd_HArray1OfReal(1, (int)kept.size());
            for (size_t n = 0; n < kept.size(); ++n) {
                nodes->SetValue((int)n + 1, uv[kept[n]]);
                params->SetValue((int)n + 1, t[kept[n]]);
            }
            Handle(Geom2d_Curve) out;
            try {
                Geom2dAPI_Interpolate fit(nodes, params, false, 1e-12);
                fit.Perform();
                if (!fit.IsDone())
                    return nullptr;
                out = fit.Curve();
            } catch (const Standard_Failure &) {
                return nullptr;
            }
            const BRepAdaptor_Surface s(face, false);
            const double tol = BRep_Tool::MaxTolerance(edge, TopAbs_VERTEX);
            for (int k = 0; k <= 32; ++k) {
                const double at = f + (l - f) * k / 32.0;
                const gp_Pnt2d p = out->Value(at);
                if (s.Value(p.X(), p.Y()).Distance(c->Value(at)) > tol)
                    return nullptr;
            }
            return out;
        }

        // a sphere turned about the axis it shares with the other has (u, v) of its own: its face takes its curve from the
        // face's own (u, v) of the points (`OnFlat`). The curves end at the corners' own (u, v) on each face (curve: the flat
        // one's): a corner on a face's boundary edge lies on that edge's curve there, which its point taken through the other
        // face's surface does not
        void AddCurvesOnFaces(const TopoDS_Edge &edge, const FlattenedCut &cut, const std::vector<gp_Pnt2d> &curve, const gp_Pnt &first, const gp_Pnt &last) {
            const std::vector<gp_Pnt2d> uv = cut.Refined(curve);
            std::vector<gp_Pnt> points{first};
            for (size_t k = 1; k + 1 < uv.size(); ++k)
                points.emplace_back(cut.Point(uv[k].X(), uv[k].Y()));
            points.push_back(last);
            BRep_Builder builder;
            const double tol = BRep_Tool::Tolerance(edge);
            if (const Handle(Geom2d_Curve) c = CurveOnFace(edge, cut.FlatFace(), points, cut.IsTurned() ? cut.OnFlat(points) : uv); !c.IsNull())
                builder.UpdateEdge(edge, c, cut.FlatFace(), tol);
            if (const Handle(Geom2d_Curve) c = CurveOnFace(edge, cut.OtherFace(), points, cut.OnOther(points)); !c.IsNull())
                builder.UpdateEdge(edge, c, cut.OtherFace(), tol);
        }

        struct Cuts {
            TopoDS_Compound all;
            TopTools_DataMapOfShapeListOfShape of;
            bool isEveryPairCrossing = true;
        };

        void AddCut(Cuts &cuts, const TopoDS_Shape &face, const TopoDS_Shape &edge) {
            if (!cuts.of.IsBound(face))
                cuts.of.Bind(face, TopTools_ListOfShape());
            cuts.of.ChangeFind(face).Append(edge);
        }

        // OCC places a curve's crossing of a surface nearly tangent to it only to its rounding over their angle (fuzz seed 146:
        // a rim through a cone turned 1e-6, 1.66e-7 off the exact point): Newton's steps from there on the surface less the
        // edge's own nearly equal one (of the faces beside the edge, the one whose normal there is nearest the surface's),
        // whose small coefficients round far less, while each step lowers the residual. OCC's point where either is no quadric
        double RefinedPierce(const Handle(Geom_Curve) &c, double w, const TopTools_ListOfShape &beside, const TopoDS_Face &face) {
            const gp_XYZ origin = c->Value(w).XYZ();
            const BRepAdaptor_Surface piercedSurface(face);
            std::optional<Quadric> pierced = QuadricOf(piercedSurface, origin);
            if (!pierced)
                return w;
            const gp_XYZ normal = pierced->Gradient(gp_XYZ());
            std::optional<Quadric> own;
            std::optional<BRepAdaptor_Surface> ownSurface;
            double nearest = -1.0;
            for (const TopoDS_Shape &f : beside) {
                const BRepAdaptor_Surface s(TopoDS::Face(f));
                if (const std::optional<Quadric> q = QuadricOf(s, origin)) {
                    const gp_XYZ n = q->Gradient(gp_XYZ());
                    if (const double cosine = std::abs(n.Dot(normal)) / (n.Modulus() * normal.Modulus()); cosine > nearest) {
                        nearest = cosine;
                        own = q;
                        ownSurface = s;
                    }
                }
            }
            if (!own)
                return w;
            // a cone against another kind about its apex (`ConeAboutApex`; a rim through a fillet, fuzz seeds 3090, 3110)
            if (piercedSurface.GetType() == GeomAbs_Cone && ownSurface->GetType() != GeomAbs_Cone)
                pierced = ConeAboutApex(piercedSurface.Cone(), origin);
            if (ownSurface->GetType() == GeomAbs_Cone && piercedSurface.GetType() != GeomAbs_Cone)
                own = ConeAboutApex(ownSurface->Cone(), origin);
            const Quadric difference = pierced->Minus(*own);
            double residual = std::abs(difference.Value(c->Value(w).XYZ() - origin));
            double off = std::abs(pierced->Value(c->Value(w).XYZ() - origin));
            // a step counts only where the point comes closer to the pierced surface too: an edge lies on its own face only
            // within its tolerance, and the difference's zero then lies off the pierced surface by that misfit (the docs' hub
            // moved along x: OCC's crossing exactly at a vertical edge's top corner moved 3.1e-8, a cut 2.7e-9 short)
            for (;;) {
                gp_Pnt x;
                gp_Vec d;
                c->D1(w, x, d);
                const double slope = difference.Gradient(x.XYZ() - origin).Dot(d.XYZ());
                if (slope == 0.0)
                    return w;
                const double next = w - difference.Value(x.XYZ() - origin) / slope;
                const gp_XYZ at = c->Value(next).XYZ() - origin;
                const double after = std::abs(difference.Value(at)), offAfter = std::abs(pierced->Value(at));
                if (!(after < residual) || !(offAfter < off))
                    return w;
                w = next;
                residual = after;
                off = offAfter;
            }
        }

        // an edge's curve as the plane split reads it (`ProjectEdge`): a line through its two corners, a circle about its
        // centre (moved onto the corners' chord's bisector where `Arc` moves it) through its first corner. The file's curve
        // lies within the edge's tolerance of those only, and a crossing on it is a corner off the split's own (the docs'
        // conrod drilled: its line 2.04e-11 off its corners', a cut 2.2e-11 short). Other curves as the file has them: the
        // split follows those, only their ends fixed to the corners
        Handle(Geom_Curve) CurveThroughCorners(const TopoDS_Edge &edge, double &f, double &l) {
            const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, f, l);
            if (c.IsNull())
                return c;
            const GeomAdaptor_Curve kind(c, f, l);
            const gp_XYZ s = BRep_Tool::Pnt(TopExp::FirstVertex(edge)).XYZ(), e = BRep_Tool::Pnt(TopExp::LastVertex(edge)).XYZ();
            if (kind.GetType() == GeomAbs_Line) {
                f = 0.0;
                l = (e - s).Modulus();
                return new Geom_Line(gp_Pnt(s), gp_Dir(e - s));
            }
            if (kind.GetType() != GeomAbs_Circle)
                return c;
            const gp_Circ circle = kind.Circle();
            const gp_XYZ n = circle.Axis().Direction().XYZ();
            const auto flat = [&](const gp_XYZ &v) { return v - n * v.Dot(n); };
            gp_XYZ center = circle.Location().XYZ();
            const gp_XYZ chord = flat(e - s);
            const double rs = flat(s - center).Modulus(), re = flat(e - center).Modulus(), off = std::abs(re - rs);
            if (chord.Modulus() > 0.0 && off > Tol(center.Modulus() + std::max(rs, re))) {
                const gp_XYZ along = chord.Normalized();
                const gp_XYZ moved = along * (center - (s + e) * 0.5).Dot(along);
                if (l - f <= std::numbers::pi || moved.Modulus() <= off)
                    center -= moved;
            }
            gp_Ax2 axes = circle.Position();
            axes.SetLocation(gp_Pnt(center));
            return new Geom_Circle(axes, flat(s - center).Modulus());
        }

        // where an edge of a face meets a face of the other solid (OCC's curve-surface intersection, exact for the analytic
        // kinds, kept inside or on that face), each edge against each face once. Where both solids' edges cross, four surfaces
        // meet in one point, which each face finds on its own: those within the edges' own tolerance are one junction, decided
        // here once. Each is a corner at its edge's own point there: a face takes the junction's corner on its
        // own boundary (no point need lie on both solids' edges: two rims pass 5e-11 apart, fuzz seed 66), a face the other
        // solid's edge runs through that edge's; a cut's two face copies then meet within the sewing
        class Junctions {
            private:
                // edge: none for a fork, which lies on face and beside
                struct Member {
                    gp_Pnt at;
                    TopoDS_Edge edge;
                    TopoDS_Face face;
                    TopoDS_Vertex corner;
                    TopoDS_Face beside;
                    bool isSeam = false;
                };
                const TopTools_IndexedDataMapOfShapeListOfShape &facesOf;
                std::vector<Member> members;
                std::vector<size_t> groupOf;
                std::set<std::pair<const void *, const void *>> known;

                void Add(const TopoDS_Edge &edge, const TopoDS_Face &face, bool isSeam) {
                    if (!known.emplace(edge.TShape().get(), face.TShape().get()).second)
                        return;
                    double f, l;
                    const Handle(Geom_Curve) c = CurveThroughCorners(edge, f, l);
                    if (c.IsNull())
                        return;
                    GeomAPI_IntCS meet(c, BRep_Tool::Surface(face));
                    if (!meet.IsDone() || meet.NbPoints() == 0)
                        return;
                    const BRepAdaptor_Surface s(face);
                    const BRepTopAdaptor_FClass2d inside(face, Precision::PConfusion());
                    for (int k = 1; k <= meet.NbPoints(); ++k) {
                        double u, v, w;
                        meet.Parameters(k, u, v, w);
                        w = RefinedPierce(c, w, facesOf.FindFromKey(edge), face);
                        // on a periodic curve the crossing's parameter is known only up to whole periods: brought into the
                        // edge's (a sphere's seam is half its circle; its crossing a period off was lost, fuzz seeds 55, 2015)
                        if (c->IsPeriodic())
                            w = ElCLib::InPeriod(w, f, f + c->Period());
                        if (w < f - Precision::PConfusion() || w > l + Precision::PConfusion() || inside.Perform(FootOn(s, c->Value(w))) == TopAbs_OUT)
                            continue;
                        members.push_back({c->Value(w), edge, face, {}, {}, isSeam});
                    }
                }
                static double ToleranceOf(const Member &m) { return m.edge.IsNull() ? Precision::Confusion() : BRep_Tool::Tolerance(m.edge); }
                size_t Root(size_t m) {
                    while (groupOf[m] != m)
                        m = groupOf[m] = groupOf[groupOf[m]];
                    return m;
                }
                static bool IsEdgeOf(const TopoDS_Edge &edge, const TopoDS_Face &face) {
                    for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
                        if (e.Current().IsSame(edge))
                            return true;
                    return false;
                }
                // on the face's boundary, or where the other solid's edge runs through the face
                bool IsOn(size_t group, const TopoDS_Face &face) const {
                    for (size_t m = 0; m < members.size(); ++m)
                        if (groupOf[m] == group && (members[m].face.IsSame(face) || members[m].beside.IsSame(face) || IsEdgeOf(members[m].edge, face)))
                            return true;
                    return false;
                }

            public:
                explicit Junctions(const TopTools_IndexedDataMapOfShapeListOfShape &facesOf) : facesOf(facesOf) {}
                // a seam (an edge closed on its face) bounds no face: the face runs on across it (fuzz probe: spheres 1e-3 apart,
                // their circle cut at the seam near the poles, the spheres left whole); a pole is one point (`AddPole`)
                void Add(const TopoDS_Face &a, const TopoDS_Face &b) {
                    for (const auto &[of, onto] : {std::pair{&a, &b}, std::pair{&b, &a}})
                        for (TopExp_Explorer e(*of, TopAbs_EDGE); e.More(); e.Next())
                            if (const TopoDS_Edge &edge = TopoDS::Edge(e.Current()); BRep_Tool::Degenerated(edge))
                                AddPole(edge, *of, *onto);
                            else if (!BRep_Tool::IsClosed(edge, *of))
                                Add(edge, *onto, false);
                }
                // a pole (a degenerated edge: one point for all of it) on the other face's surface within OCC's precision (as
                // every point of the model) and inside that face: a junction, as where an edge pierces it (the Viviani curve
                // through a sphere's pole ran through the sphere face's corner there: fuzz seed 3042). Not a cone's apex nor
                // a pole on one: the cone's equation has no gradient there, the cut a fork there or a touch, the special
                // points' (a touch's junction was set on the cut far off: fuzz seed 3003)
                void AddPole(const TopoDS_Edge &edge, const TopoDS_Face &of, const TopoDS_Face &face) {
                    if (!known.emplace(edge.TShape().get(), face.TShape().get()).second)
                        return;
                    const gp_Pnt x = BRep_Tool::Pnt(TopExp::FirstVertex(edge));
                    const BRepAdaptor_Surface s(face);
                    if (BRepAdaptor_Surface(of, false).GetType() == GeomAbs_Cone || (s.GetType() == GeomAbs_Cone && x.Distance(s.Cone().Apex()) <= Precision::Confusion()))
                        return;
                    const gp_Pnt2d uv = FootOn(s, x);
                    if (s.Value(uv.X(), uv.Y()).Distance(x) > Precision::Confusion() ||
                        BRepTopAdaptor_FClass2d(face, Precision::PConfusion()).Perform(uv) == TopAbs_OUT)
                        return;
                    members.push_back({x, edge, face, {}, {}, false});
                }
                // a pair's faces' seams: in a face's (u, v) a seam is outline, so a cut crossing one ends a piece there, on a
                // corner both solids' copies share (fuzz seed 2028: the cylinder's split ended the cut at its seam, the cone
                // kept it whole). A pole ends a seam (poles looked at again once every pair is seeded)
                void AddSeams(const TopoDS_Face &a, const TopoDS_Face &b) {
                    for (const auto &[of, onto] : {std::pair{&a, &b}, std::pair{&b, &a}})
                        for (TopExp_Explorer e(*of, TopAbs_EDGE); e.More(); e.Next())
                            if (const TopoDS_Edge &edge = TopoDS::Edge(e.Current()); !BRep_Tool::Degenerated(edge) && BRep_Tool::IsClosed(edge, *of))
                                Add(edge, *onto, true);
                }
                bool IsSeamOnly(size_t group) const {
                    for (size_t m = 0; m < members.size(); ++m)
                        if (groupOf[m] == group && !members[m].isSeam)
                            return false;
                    return true;
                }
                // a fork lies on both faces' surfaces by construction: no foot is measured, only whether it is inside
                void AddFork(const gp_Pnt &x, const TopoDS_Face &a, const TopoDS_Face &b) {
                    for (const TopoDS_Face *f : {&a, &b}) {
                        const BRepAdaptor_Surface s(*f);
                        if (BRepTopAdaptor_FClass2d(*f, Precision::PConfusion()).Perform(FootOn(s, x)) == TopAbs_OUT)
                            return;
                    }
                    members.push_back({x, TopoDS_Edge(), a, {}, b});
                }
                // a group with a fork lies on both planes of the pair, whatever else meets there (fuzz seed 116: the tori's
                // seams cross at their outer forks)
                bool HoldsFork(size_t group) const {
                    for (size_t m = 0; m < members.size(); ++m)
                        if (groupOf[m] == group && members[m].edge.IsNull())
                            return true;
                    return false;
                }
                void Group() {
                    groupOf.resize(members.size());
                    for (size_t m = 0; m < members.size(); ++m)
                        groupOf[m] = m;
                    for (size_t i = 0; i < members.size(); ++i)
                        for (size_t j = i + 1; j < members.size(); ++j)
                            if (members[i].at.Distance(members[j].at) <= std::max(ToleranceOf(members[i]), ToleranceOf(members[j])))
                                groupOf[Root(j)] = Root(i);
                    BRep_Builder builder;
                    for (size_t m = 0; m < members.size(); ++m) {
                        groupOf[m] = Root(m);
                        builder.MakeVertex(members[m].corner, members[m].at, Precision::Confusion());
                    }
                }
                // the junctions on both faces: each face's surface runs through such a point, so the pair's cut does (where both
                // solids' edges cross, all four pairs of their faces, whichever of them the edges were found to meet)
                std::vector<size_t> Between(const TopoDS_Face &a, const TopoDS_Face &b) const {
                    std::vector<size_t> out;
                    for (size_t g = 0; g < members.size(); ++g)
                        if (groupOf[g] == g && IsOn(g, a) && IsOn(g, b))
                            out.push_back(g);
                    return out;
                }
                const gp_Pnt &At(size_t group) const { return members[group].at; }
                // the first found in each case
                const TopoDS_Vertex &CornerOn(size_t group, const TopoDS_Face &face) const {
                    const Member *through = nullptr;
                    for (size_t m = 0; m < members.size(); ++m) {
                        if (groupOf[m] != group)
                            continue;
                        if (IsEdgeOf(members[m].edge, face))
                            return members[m].corner;
                        if (!through && (members[m].face.IsSame(face) || members[m].beside.IsSame(face)))
                            through = &members[m];
                    }
                    return (through ? through : &members[group])->corner;
                }
        };

        // where the tracer ends several curves at one (u, v) (branches meeting, a curve round the face closing), bit for bit
        // the same, they end at one corner. A curve that goes round the flat face ends a whole turn on from where another
        // starts, at that u plus a turn as the tracer writes it: the same corner (fuzz seed 126: of the cut round two
        // cylinders a stretch stayed out of the pieces, its chain open)
        class TracedCorners {
            private:
                std::map<std::pair<double, double>, TopoDS_Vertex> corners;

            public:
                const TopoDS_Vertex &At(const FlattenedCut &cut, const gp_Pnt2d &uv) {
                    const std::pair<double, double> key{uv.X(), uv.Y()}, turnOn{uv.X() + cut.Turn(), uv.Y()};
                    if (const auto known = corners.find(key); known != corners.end())
                        return known->second;
                    TopoDS_Vertex corner;
                    if (const auto closing = corners.find(turnOn); closing != corners.end())
                        corner = closing->second;
                    else
                        BRep_Builder().MakeVertex(corner, gp_Pnt(cut.Point(uv.X(), uv.Y())), Precision::Confusion());
                    corners.emplace(turnOn, corner);
                    return corners.emplace(key, corner).first->second;
                }
        };

        // two closed surfaces meet in closed curves: an even number of the cut's pieces end at each of its corners (two; four
        // where both solids' edges cross). Under review
        class CutEnds {
            private:
                std::map<size_t, size_t> atJunction;
                std::map<const void *, std::pair<size_t, gp_Pnt>> atCorner;

            public:
                void Add(size_t junction, const TopoDS_Vertex &corner) {
                    if (junction != none) {
                        ++atJunction[junction];
                        return;
                    }
                    auto &[count, at] = atCorner.try_emplace(corner.TShape().get(), 0, BRep_Tool::Pnt(corner)).first->second;
                    ++count;
                }
                std::optional<gp_Pnt> OpenAt(const Junctions &junctions) const {
                    for (const auto &[junction, count] : atJunction)
                        if (count % 2 != 0)
                            return junctions.At(junction);
                    for (const auto &[corner, end] : atCorner)
                        if (end.first % 2 != 0)
                            return end.second;
                    return std::nullopt;
                }
        };

        // a traced cut between two junctions (or the curve's own traced end: none), in the flat face's (u, v)
        struct CutPiece {
            std::vector<gp_Pnt2d> uv;
            size_t start = none, end = none;
            std::vector<std::vector<gp_Pnt2d>> spans;
        };

        struct Place {
            size_t curve = 0, span = 0, junction = 0;
            double t = 0.0, distance = std::numeric_limits<double>::infinity();
            gp_Pnt foot;
        };

        // a junction lies on both surfaces, so on one of the pair's traced curves: per curve the span whose chord is nearest,
        // there the cut's own point nearest the junction; the curve whose own point is nearest, not the one whose sampled
        // chord is (two cuts closer to each other than a chord to its curve)
        Place NearestPlace(const FlattenedCut &cut, const std::vector<std::vector<gp_Pnt2d>> &curves, const gp_Pnt &x) {
            Place best;
            for (size_t c = 0; c < curves.size(); ++c) {
                Place onChord;
                for (size_t k = 0; k + 1 < curves[c].size(); ++k) {
                    const gp_XYZ a = cut.Point(curves[c][k].X(), curves[c][k].Y()), d = cut.Point(curves[c][k + 1].X(), curves[c][k + 1].Y()) - a;
                    const double t = d.SquareModulus() > 0.0 ? std::clamp((x.XYZ() - a).Dot(d) / d.SquareModulus(), 0.0, 1.0) : 0.0;
                    if (const double distance = (a + d * t - x.XYZ()).Modulus(); distance < onChord.distance)
                        onChord = {c, k, 0, t, distance};
                }
                const gp_Pnt2d foot = cut.FootBetween(curves[c][onChord.span], curves[c][onChord.span + 1], x);
                onChord.foot = gp_Pnt(cut.Point(foot.X(), foot.Y()));
                onChord.distance = x.Distance(onChord.foot);
                if (onChord.distance < best.distance)
                    best = onChord;
            }
            return best;
        }

        // the curve cut at its junctions, in order along it; a closed curve's last piece runs on into its first
        std::vector<CutPiece> PiecesAt(const FlattenedCut &cut, const std::vector<gp_Pnt2d> &curve, std::vector<Place> at, const Junctions &junctions) {
            std::sort(at.begin(), at.end(), [](const Place &p, const Place &q) { return p.span < q.span || (p.span == q.span && p.t < q.t); });
            std::vector<CutPiece> out;
            CutPiece piece{{curve.front()}};
            size_t next = 0;
            for (size_t k = 0; k + 1 < curve.size(); ++k) {
                for (; next < at.size() && at[next].span == k; ++next) {
                    const gp_Pnt2d p = cut.ParametersNear(junctions.At(at[next].junction), curve[k]);
                    piece.uv.push_back(p);
                    piece.end = at[next].junction;
                    out.push_back(std::move(piece));
                    piece = CutPiece{{p}, at[next].junction};
                }
                piece.uv.push_back(curve[k + 1]);
            }
            out.push_back(std::move(piece));
            if (out.size() > 1 && curve.front().IsEqual(curve.back(), 0.0)) {
                CutPiece &last = out.back();
                last.uv.insert(last.uv.end(), out.front().uv.begin() + 1, out.front().uv.end());
                last.end = out.front().end;
                out.erase(out.begin());
            }
            return out;
        }

        // a plane pair's plane is known only to its rounding: its branch's first point off the pair's own other surface by
        // more than OCC's precision, if any
        std::optional<gp_Pnt> OffOther(const FlattenedCut &cut, const std::vector<SeededPiece> &pieces) {
            for (const SeededPiece &piece : pieces)
                for (const gp_Pnt2d &q : piece.uv)
                    if (!(std::abs(cut.DistanceToOther(q.X(), q.Y())) <= Precision::Confusion()))
                        return gp_Pnt(cut.Point(q.X(), q.Y()));
            return std::nullopt;
        }

        // a clean cut on a ruled face from seed to seed (the junctions), each point the root of its own ruling; else
        // the pieces of the pair's traced cuts inside both faces, each ending on its junctions: between two junctions a cut
        // crosses no boundary, so one point of it inside both faces tells (a piece without a traced point between its ends by
        // its own middle). A junction and the cut's nearest point both lie on both surfaces; where the faces cross at a
        // shallow angle the cut is placed only to rounding over that angle (1.1e-6 from its junction at turns of 1e-7 and
        // 1e-8, fuzz seeds 66, 11), and what lies between is on both surfaces as well. None where the way from the junction to the cut leaves a surface by more than the pieces
        // are sewn: the cut through that junction was not traced
        // folds: the pair's own (`SpecialPointsOf`); a plane pair's branches find theirs
        std::optional<std::vector<CutPiece>> CutPieces(const FlattenedCut &cut, const std::vector<double> &folds, const Junctions &junctions, const TopoDS_Face &a,
                                                       const TopoDS_Face &b, std::string &why) {
            static Timer trying("planex FlattenedBoolean seeded tried"), taking("planex FlattenedBoolean seeded taken");
            SeededCut seeded;
            const std::vector<size_t> between = junctions.Between(a, b);
            // a plane pair's cut only by its branches: next to a fork a point lies on both surfaces on either branch (fuzz
            // seed 126: the whole cut's spans ran through the forks)
            const std::optional<std::array<Quadric, 2>> planes = cut.PlanePair();
            if (!planes) {
                Region tried(trying);
                std::vector<gp_Pnt2d> seeds;
                for (const size_t g : between)
                    seeds.push_back(cut.ParametersOf(junctions.At(g)));
                seeded = cut.SeededPieces(seeds, folds);
            }
            if (seeded.pieces) {
                Region taken(taking);
                std::vector<CutPiece> out;
                for (SeededPiece &s : *seeded.pieces)
                    out.push_back({std::move(s.uv), s.start == SeededPiece::none ? none : between[s.start], s.end == SeededPiece::none ? none : between[s.end],
                                   std::move(s.spans)});
                return out;
            }
            // two cones or cylinders whose difference is a pair of planes: their cut the flat face's with each plane (two
            // conics crossing at forks, which no line direction resolves); each plane's seeds the junctions nearer it than
            // the other, the forks on both; its pieces those on the other face as well
            if (planes) {
                const std::array<FlattenedCut, 2> branches{cut.OnPlane((*planes)[0]), cut.OnPlane((*planes)[1])};
                std::vector<CutPiece> out;
                bool isTaken = true;
                for (size_t i = 0; i < 2 && isTaken; ++i) {
                    std::vector<size_t> own;
                    std::vector<gp_Pnt2d> seeds;
                    for (const size_t g : between)
                        if (junctions.HoldsFork(g) || branches[i].Gap(junctions.At(g)) <= branches[1 - i].Gap(junctions.At(g))) {
                            own.push_back(g);
                            seeds.push_back(cut.ParametersOf(junctions.At(g)));
                        }
                    const std::optional<SpecialPoints> special = branches[i].SpecialPointsOf();
                    SeededCut branch = special ? branches[i].SeededPieces(seeds, special->folds) : SeededCut{};
                    isTaken = branch.pieces.has_value();
                    if (isTaken)
                        if (const std::optional<gp_Pnt> off = OffOther(cut, *branch.pieces)) {
                            isTaken = false;
                            branch.unplacedAt = off;
                        }
                    if (!isTaken && !seeded.unplacedAt)
                        seeded.unplacedAt = branch.unplacedAt;
                    if (isTaken)
                        for (SeededPiece &piece : *branch.pieces)
                            out.push_back({std::move(piece.uv), piece.start == SeededPiece::none ? none : own[piece.start],
                                           piece.end == SeededPiece::none ? none : own[piece.end], std::move(piece.spans)});
                }
                if (isTaken) {
                    Region taken(taking);
                    return out;
                }
            }
            // a cut point off the other surface by more than OCC's precision, or with no place along the face (both slopes
            // 0): refused, not traced
            if (seeded.unplacedAt) {
                why = "a cut point not within OCC's precision of both surfaces or with no place along its face, at " + PointText(*seeded.unplacedAt);
                return std::nullopt;
            }
            // the traced path takes no seams (they broke near-coincident and torus pairs, batches c5 to c7)
            const std::vector<std::vector<gp_Pnt2d>> curves = cut.Traces();
            std::vector<std::vector<Place>> at(curves.size());
            if (!curves.empty())
                for (const size_t g : junctions.Between(a, b)) {
                    if (junctions.IsSeamOnly(g))
                        continue;
                    const gp_Pnt &x = junctions.At(g);
                    Place p = NearestPlace(cut, curves, x);
                    if (const double off = cut.Gap(gp_Pnt((x.XYZ() + p.foot.XYZ()) * 0.5)); off > sewing) {
                        why = "a junction at " + PointText(x) + ", " + NumberText(p.distance, 3) + " from the cut of two faces it lies on, " +
                              NumberText(off, 3) + " off their surfaces between";
                        return std::nullopt;
                    }
                    p.junction = g;
                    at[p.curve].push_back(p);
                }
            std::vector<CutPiece> out;
            for (size_t c = 0; c < curves.size(); ++c)
                for (CutPiece &piece : PiecesAt(cut, curves[c], at[c], junctions))
                    if (cut.IsOnBothFaces(piece.uv.size() > 2 ? piece.uv : cut.Refined(piece.uv)))
                        out.push_back(std::move(piece));
            return out;
        }

        // surfaces closer than this are one: OCC takes what lies within its precision (1e-7) or a face's own tolerance as one
        // place (fuzz seeds 40, 70, 131: spheres and tori 1e-8 apart)
        double ToleranceOf(const TopoDS_Face &a, const TopoDS_Face &b) {
            return std::max({Precision::Confusion(), BRep_Tool::Tolerance(a), BRep_Tool::Tolerance(b)});
        }

        // two faces of one kind, copies of one surface within precision by their parameters: axes or normals within OCC's
        // own angle for "the same" surfaces (1e-8 rad), positions and radii within tol. One surface then, though their far
        // ends may lie farther apart (the angle times their size). A global test for rigid copies of one kind only (a W over
        // a plane is close at one dip, its normals parallel at both). To be reconsidered (the user: "not quite happy with it
        // just yet")
        bool IsNearCopy(const TopoDS_Face &a, const TopoDS_Face &b, double tol) {
            constexpr double angle = 1e-8;
            const BRepAdaptor_Surface x(a, false), y(b, false);
            if (x.GetType() != y.GetType())
                return false;
            const auto isAlong = [&](const gp_Ax1 &p, const gp_Ax1 &q) { return p.Direction().XYZ().Crossed(q.Direction().XYZ()).Modulus() <= angle; };
            switch (x.GetType()) {
                case GeomAbs_Plane:
                    return isAlong(x.Plane().Axis(), y.Plane().Axis()) && y.Plane().Distance(x.Plane().Location()) <= tol;
                case GeomAbs_Cylinder:
                    return isAlong(x.Cylinder().Axis(), y.Cylinder().Axis()) && gp_Lin(y.Cylinder().Axis()).Distance(x.Cylinder().Location()) <= tol &&
                           std::abs(x.Cylinder().Radius() - y.Cylinder().Radius()) <= tol;
                case GeomAbs_Cone:
                    return isAlong(x.Cone().Axis(), y.Cone().Axis()) && x.Cone().Axis().Direction().Dot(y.Cone().Axis().Direction()) > 0.0 &&
                           x.Cone().Apex().Distance(y.Cone().Apex()) <= tol && std::abs(x.Cone().SemiAngle() - y.Cone().SemiAngle()) <= angle;
                case GeomAbs_Sphere:
                    return x.Sphere().Location().Distance(y.Sphere().Location()) <= tol && std::abs(x.Sphere().Radius() - y.Sphere().Radius()) <= tol;
                case GeomAbs_Torus:
                    return isAlong(x.Torus().Axis(), y.Torus().Axis()) && x.Torus().Location().Distance(y.Torus().Location()) <= tol &&
                           std::abs(x.Torus().MajorRadius() - y.Torus().MajorRadius()) <= tol && std::abs(x.Torus().MinorRadius() - y.Torus().MinorRadius()) <= tol;
                default:
                    return false;
            }
        }

        double DistanceToEdge(const gp_Pnt &p, const TopoDS_Edge &edge) {
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, f, l);
            if (c.IsNull())
                return std::numeric_limits<double>::infinity();
            double nearest = std::min(p.Distance(c->Value(f)), p.Distance(c->Value(l)));
            if (GeomAPI_ProjectPointOnCurve on(p, c, f, l); on.NbPoints() > 0)
                nearest = std::min(nearest, on.LowerDistance());
            return nearest;
        }

        double DistanceToBoundary(const gp_Pnt &p, const TopoDS_Shape &faces) {
            double nearest = std::numeric_limits<double>::infinity();
            for (TopExp_Explorer e(faces, TopAbs_EDGE); e.More(); e.Next())
                nearest = std::min(nearest, DistanceToEdge(p, TopoDS::Edge(e.Current())));
            return nearest;
        }

        // a face's split takes each of its cuts as it is: along an edge of the pieces, no corner of theirs inside it (fuzz seed
        // 2028: the cylinder's split ended the cut at its seam, the cone's kept it whole; 2047: the torus's split dropped a
        // chain the cylinder's took). Within the cut's corners' tolerance. Under review
        std::optional<std::string> WhyNotTakenWhole(const TopoDS_Edge &cut, const TopoDS_Shape &pieces) {
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(cut, f, l);
            const double tol = BRep_Tool::MaxTolerance(cut, TopAbs_VERTEX);
            if (const gp_Pnt middle = c->Value(0.5 * (f + l)); DistanceToBoundary(middle, pieces) > tol)
                return "a cut the split of its face dropped, at " + PointText(middle);
            const gp_Pnt start = BRep_Tool::Pnt(TopExp::FirstVertex(cut)), end = BRep_Tool::Pnt(TopExp::LastVertex(cut));
            for (TopExp_Explorer v(pieces, TopAbs_VERTEX); v.More(); v.Next())
                if (const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(v.Current())); p.Distance(start) > tol && p.Distance(end) > tol && DistanceToEdge(p, cut) <= tol)
                    return "a corner of a face's split inside a cut, at " + PointText(p);
            return std::nullopt;
        }

        // where two faces lie on one surface, an edge of one is the other's nearest edge where the faces beyond the two lie on
        // one surface too: both lie where the same two surfaces meet. Their distance does not tell: on surfaces each within
        // the tolerance of the other's they lie up to the tolerance over the sine of half the surfaces' angle apart (fuzz seed
        // 147: cylinders grown 1e-8, planes and sides 9.96e-8 apart, the rims 1.41e-7). A seam's face is beyond it
        class SharedEdges {
            private:
                const TopTools_IndexedDataMapOfShapeListOfShape &facesOf;
                std::set<std::pair<const void *, const void *>> onOneSurface;

                TopoDS_Shape Beyond(const TopoDS_Edge &edge, const TopoDS_Face &face) const {
                    for (const TopoDS_Shape &f : facesOf.FindFromKey(edge))
                        if (!f.IsSame(face))
                            return f;
                    return face;
                }

            public:
                explicit SharedEdges(const TopTools_IndexedDataMapOfShapeListOfShape &facesOf) : facesOf(facesOf) {}
                void AddOnOneSurface(const TopoDS_Face &a, const TopoDS_Face &b) {
                    onOneSurface.emplace(a.TShape().get(), b.TShape().get());
                    onOneSurface.emplace(b.TShape().get(), a.TShape().get());
                }
                bool IsShared(const TopoDS_Edge &edge, const TopoDS_Face &of, const TopoDS_Face &onto) const {
                    const BRepAdaptor_Curve c(edge);
                    const gp_Pnt middle = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
                    TopoDS_Edge nearest;
                    double best = std::numeric_limits<double>::infinity();
                    for (TopExp_Explorer e(onto, TopAbs_EDGE); e.More(); e.Next())
                        if (const double d = DistanceToEdge(middle, TopoDS::Edge(e.Current())); d < best) {
                            best = d;
                            nearest = TopoDS::Edge(e.Current());
                        }
                    return !nearest.IsNull() && onOneSurface.contains({Beyond(edge, of).TShape().get(), Beyond(nearest, onto).TShape().get()});
                }
        };

        // a cut or the other face's boundary edge within the faces' tolerance of the face's boundary all along is that
        // boundary edge: cut there, the face would keep a sliver thinner than OCC's precision (fuzz seeds 15, 61: cylinders
        // moved, boxes turned by 1e-9)
        bool IsAlongBoundary(const TopoDS_Edge &edge, const TopoDS_Face &face, double tol) {
            const BRepAdaptor_Curve c(edge);
            for (int k = 0; k <= 8; ++k)
                if (DistanceToBoundary(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 8.0), face) > tol)
                    return false;
            return true;
        }

        // the piece as one edge between its corners, for the faces that take those corners: a corner at a junction is the
        // junction's on that face, so the piece's (u, v) end at that corner's own; false where the edge is refused
        bool AddCutEdge(Cuts &out, const FlattenedCut &cut, const CutPiece &piece, const TopoDS_Vertex &start, const TopoDS_Vertex &end,
                        std::initializer_list<const TopoDS_Face *> faces, double tol) {
            const gp_Pnt first = BRep_Tool::Pnt(start), last = BRep_Tool::Pnt(end);
            std::vector<gp_Pnt2d> uv = piece.uv;
            if (piece.start != none)
                uv.front() = cut.ParametersNear(first, uv[1]);
            if (piece.end != none)
                uv.back() = cut.ParametersNear(last, uv[uv.size() - 2]);
            static Timer fitting("planex FlattenedBoolean cut edge curve"), onFaces("planex FlattenedBoolean cut edge on faces"),
                along("planex FlattenedBoolean cut edge along boundary");
            const std::vector<gp_Pnt2d> traced(uv.begin() + (piece.start != none), uv.end() - (piece.end != none));
            std::optional<CutCurves> c;
            {
                Region fit(fitting);
                if (!piece.spans.empty())
                    c = SpannedThrough(cut, piece.spans, uv, traced, first, last);
                else if (const std::optional<Stretch> s = CurveThrough(cut, uv, traced, first, last))
                    c = CutCurves{*s, {}, {}};
            }
            if (!c)
                return true;
            const std::optional<TopoDS_Edge> e = EdgeOn(c->stretch, start, end);
            if (!e)
                return false;
            {
                Region fit(onFaces);
                if (c->onOther.IsNull())
                    AddCurvesOnFaces(*e, cut, uv, first, last);
                else {
                    BRep_Builder builder;
                    const double tol = BRep_Tool::Tolerance(*e);
                    builder.UpdateEdge(*e, c->onFlat, cut.FlatFace(), tol);
                    builder.UpdateEdge(*e, c->onOther, cut.OtherFace(), tol);
                }
            }
            Region test(along);
            for (const TopoDS_Face *face : faces)
                if (!IsAlongBoundary(*e, *face, tol))
                    AddCut(out, *face, *e);
            BRep_Builder().Add(out.all, *e);
            return true;
        }

        // two faces on one surface each split where the other ends; a sphere's poles are edges of no length, no cut (fuzz
        // seeds 57, 127: the curved split's fit of a pole threw). The junctions of all pairs first, then each pair's cuts
        // between them, every cut on its corners: one edge for both faces, or a copy each where the faces take a junction's
        // corner apart
        std::optional<Cuts> CutsOf(const TopoDS_Shape &a, const TopoDS_Shape &b, size_t cells) {
            static Timer flattening("planex FlattenedBoolean flatten"), meeting("planex FlattenedBoolean junctions"),
                tracing("planex FlattenedBoolean trace"), building("planex FlattenedBoolean cut edges");
            struct Pair {
                TopoDS_Face a, b;
                FlattenedCut cut;
                double tol;
                bool isOnOneSurface;
                std::vector<double> folds;
            };
            std::vector<Pair> pairs;
            TopTools_IndexedDataMapOfShapeListOfShape facesOf;
            TopExp::MapShapesAndUniqueAncestors(a, TopAbs_EDGE, TopAbs_FACE, facesOf);
            TopExp::MapShapesAndUniqueAncestors(b, TopAbs_EDGE, TopAbs_FACE, facesOf);
            Junctions junctions(facesOf);
            for (TopExp_Explorer fa(a, TopAbs_FACE); fa.More(); fa.Next()) {
                Bnd_Box boxA;
                BRepBndLib::Add(fa.Current(), boxA);
                for (TopExp_Explorer fb(b, TopAbs_FACE); fb.More(); fb.Next()) {
                    Bnd_Box boxB;
                    BRepBndLib::Add(fb.Current(), boxB);
                    if (boxA.IsOut(boxB))
                        continue;
                    const TopoDS_Face &faceA = TopoDS::Face(fa.Current()), &faceB = TopoDS::Face(fb.Current());
                    const double tol = ToleranceOf(faceA, faceB);
                    std::optional<FlattenedCut> cut;
                    bool isOnOneSurface = false;
                    {
                        Region flat(flattening);
                        cut = FlattenedCut::Of(faceA, faceB, cells);
                        if (!cut) {
                            PreSplitCounts &counts = PreSplitCounted();
                            counts.why = "a face on a surface other than a plane, cylinder, cone, sphere or torus";
                            counts.CountLeftToOCC();
                            return std::nullopt;
                        }
                        isOnOneSurface = IsNearCopy(faceA, faceB, tol) || cut->IsOnOneSurface(tol);
                    }
                    std::vector<double> folds;
                    if (!isOnOneSurface) {
                        Region meet(meeting);
                        junctions.Add(faceA, faceB);
                        // every crossing pair's special points once, before the junctions are grouped: its forks junctions,
                        // its folds kept for its line machine; where the points are not isolated nothing tells the forks:
                        // refused. A cut that is a plane pair has its forks in closed form, each point computed once (the
                        // same forks from the discriminant as well were two junctions on one point: fuzz seed 51 crashed)
                        const std::optional<SpecialPoints> special = cut->SpecialPointsOf();
                        if (!special) {
                            PreSplitCounts &counts = PreSplitCounted();
                            counts.why = "the points of a cut where its two faces' normals are parallel are not isolated";
                            counts.CountLeftToOCC();
                            return std::nullopt;
                        }
                        const std::optional<std::array<Quadric, 2>> planes = cut->PlanePair();
                        for (const gp_Pnt &x : planes ? cut->Forks(*planes) : special->forks)
                            junctions.AddFork(x, faceA, faceB);
                        folds = special->folds;
                    }
                    pairs.push_back({faceA, faceB, std::move(*cut), tol, isOnOneSurface, std::move(folds)});
                }
            }
            {
                Region meet(meeting);
                junctions.Group();
            }
            // every crossing pair's seams are junctions, all added before the junctions are grouped again (a seam added
            // among the pairs left the groups behind the junctions: batch t3's crashes); the shearing runs once per pair, in
            // CutPieces, and the traced path leaves seam-only junctions out
            {
                Region meet(meeting);
                for (const Pair &p : pairs)
                    if (!p.isOnOneSurface)
                        junctions.AddSeams(p.a, p.b);
                junctions.Group();
            }
            SharedEdges shared(facesOf);
            for (const Pair &p : pairs)
                if (p.isOnOneSurface)
                    shared.AddOnOneSurface(p.a, p.b);
            // each crossing pair's pieces on a thread of its own (the junctions only read), put together in the pairs' order
            std::vector<std::optional<std::vector<CutPiece>>> piecesOf(pairs.size());
            std::vector<std::string> whyOf(pairs.size());
            {
                Region trace(tracing);
                ForEachIndex(pairs.size(), [&](size_t k) {
                    if (!pairs[k].isOnOneSurface)
                        piecesOf[k] = CutPieces(pairs[k].cut, pairs[k].folds, junctions, pairs[k].a, pairs[k].b, whyOf[k]);
                });
            }
            Cuts out;
            BRep_Builder().MakeCompound(out.all);
            CutEnds ends;
            for (size_t k = 0; k < pairs.size(); ++k) {
                const Pair &p = pairs[k];
                if (p.isOnOneSurface) {
                    out.isEveryPairCrossing = false;
                    for (const auto &[of, onto] : {std::pair{&p.b, &p.a}, std::pair{&p.a, &p.b}})
                        for (TopExp_Explorer e(*of, TopAbs_EDGE); e.More(); e.Next()) {
                            const TopoDS_Edge &edge = TopoDS::Edge(e.Current());
                            if (BRep_Tool::Degenerated(edge) || IsAlongBoundary(edge, *onto, p.tol) || shared.IsShared(edge, *of, *onto))
                                continue;
                            AddCut(out, *onto, edge);
                            BRep_Builder().Add(out.all, edge);
                        }
                    continue;
                }
                const std::optional<std::vector<CutPiece>> &pieces = piecesOf[k];
                if (!pieces) {
                    PreSplitCounts &counts = PreSplitCounted();
                    counts.why = whyOf[k];
                    counts.CountLeftToOCC();
                    return std::nullopt;
                }
                Region build(building);
                TracedCorners traced;
                const auto Corner = [&](size_t junction, const gp_Pnt2d &uv, const TopoDS_Face &face) {
                    return junction == none ? traced.At(p.cut, uv) : junctions.CornerOn(junction, face);
                };
                for (const CutPiece &piece : *pieces) {
                    // a closed curve the tracer ends where it starts, a turn on: one corner
                    const gp_Pnt2d &front = piece.uv.front(), &back = piece.uv.back();
                    const bool isLoop = piece.start == none && piece.end == none &&
                                        gp_Pnt(p.cut.Point(front.X(), front.Y())).Distance(gp_Pnt(p.cut.Point(back.X(), back.Y()))) <= same;
                    const TopoDS_Vertex startA = Corner(piece.start, front, p.a), startB = Corner(piece.start, front, p.b);
                    const TopoDS_Vertex endA = isLoop ? startA : Corner(piece.end, back, p.a), endB = isLoop ? startB : Corner(piece.end, back, p.b);
                    ends.Add(piece.start, startA);
                    ends.Add(piece.end, endA);
                    if (startA.IsSame(startB) && endA.IsSame(endB)) {
                        if (!AddCutEdge(out, p.cut, piece, startA, endA, {&p.a, &p.b}, p.tol))
                            return std::nullopt;
                        continue;
                    }
                    if (!AddCutEdge(out, p.cut, piece, startA, endA, {&p.a}, p.tol) || !AddCutEdge(out, p.cut, piece, startB, endB, {&p.b}, p.tol))
                        return std::nullopt;
                }
            }
            if (out.isEveryPairCrossing)
                if (const std::optional<gp_Pnt> open = ends.OpenAt(junctions)) {
                    PreSplitCounts &counts = PreSplitCounted();
                    counts.why = "the cut is open at " + PointText(*open) + ": an odd number of its pieces end there";
                    counts.CountLeftToOCC();
                    return std::nullopt;
                }
            return out;
        }

        // the face split by its cuts in planex 2D alone (`SplitFace`); none where planex refuses (its reason counted) or fails:
        // then OCC's splitter would decide, which fails at junctions, seams and shallow crossings (fuzz seeds 41, 25)
        std::optional<TopoDS_Shape> SplitInPlanex(const TopoDS_Face &face, const TopoDS_Shape &solid, const TopoDS_Compound &cuts) {
            try {
                return SplitFace(face, solid, cuts);
            } catch (const Standard_Failure &) {
                return std::nullopt;
            } catch (const std::exception &) {
                return std::nullopt;
            }
        }

        // each face split only by the cuts found on it: another pair's cut may run within 1e-4 of it (nearly coincident
        // surfaces, seed 125). A face its cuts only touch comes back whole, its warning held: it is no news to the caller
        std::optional<TopoDS_Compound> PiecesOf(const TopoDS_Shape &solid, const Cuts &cuts) {
            std::vector<TopoDS_Face> faces;
            for (TopExp_Explorer f(solid, TopAbs_FACE); f.More(); f.Next())
                faces.push_back(TopoDS::Face(f.Current()));
            std::vector<std::optional<TopoDS_Shape>> splits(faces.size());
            std::vector<std::string> whyOf(faces.size());
            std::vector<std::string> held;
            const HeldWarnings hold(held);
            // each face split on a thread of its own (its pieces its own, the cuts only read), put together in the faces'
            // order; a refusal's reason taken on the thread that met it (the counts are each thread's own)
            ForEachIndex(faces.size(), [&](size_t k) {
                const TopTools_ListOfShape *edges = cuts.of.Seek(faces[k]);
                if (!edges) {
                    splits[k] = faces[k];
                    return;
                }
                BRep_Builder builder;
                TopoDS_Compound tools;
                builder.MakeCompound(tools);
                for (TopTools_ListIteratorOfListOfShape e(*edges); e.More(); e.Next())
                    builder.Add(tools, e.Value());
                PreSplitCounted().why.clear();
                splits[k] = SplitInPlanex(faces[k], solid, tools);
                if (!splits[k]) {
                    whyOf[k] = PreSplitCounted().why;
                    return;
                }
                if (cuts.isEveryPairCrossing)
                    for (TopTools_ListIteratorOfListOfShape e(*edges); e.More(); e.Next())
                        if (const std::optional<std::string> why = WhyNotTakenWhole(TopoDS::Edge(e.Value()), *splits[k])) {
                            whyOf[k] = *why;
                            splits[k].reset();
                            return;
                        }
            });
            BRep_Builder builder;
            TopoDS_Compound out;
            builder.MakeCompound(out);
            for (size_t k = 0; k < faces.size(); ++k) {
                if (!splits[k]) {
                    PreSplitCounts &counts = PreSplitCounted();
                    counts.why = whyOf[k];
                    counts.CountLeftToOCC();
                    return std::nullopt;
                }
                for (TopExp_Explorer p(*splits[k], TopAbs_FACE); p.More(); p.Next())
                    builder.Add(out, p.Current());
            }
            return out;
        }

        std::optional<TopoDS_Face> OnlyFace(const TopoDS_Shape &solid) {
            TopExp_Explorer f(solid, TopAbs_FACE);
            if (!f.More())
                return std::nullopt;
            const TopoDS_Face face = TopoDS::Face(f.Current());
            f.Next();
            return f.More() ? std::nullopt : std::optional(face);
        }

        // the imprint refuses a circle through a sphere's poles: about the common axis the cut is a line of its (u, v)
        TopoDS_Shape Turned(const TopoDS_Shape &solid, const TopoDS_Shape &other) {
            const std::optional<TopoDS_Face> face = OnlyFace(solid);
            if (!face)
                return solid;
            const BRepAdaptor_Surface s(*face, false);
            if (s.GetType() != GeomAbs_Sphere)
                return solid;
            for (TopExp_Explorer g(other, TopAbs_FACE); g.More(); g.Next())
                if (const std::optional<gp_Dir> axis = CommonAxis(s.Sphere(), BRepAdaptor_Surface(TopoDS::Face(g.Current()), false)))
                    return BRepPrimAPI_MakeSphere(gp_Ax2(s.Sphere().Location(), *axis), s.Sphere().Radius()).Solid();
            return solid;
        }

        // within the classifier's tolerance on the boundary: a torus and its copy differ by rounding (fuzz seeds 0, 36, 145)
        TopAbs_State StateByDistance(const gp_Pnt &p, const TopoDS_Face &bound) {
            const BRepAdaptor_Surface s(bound, false);
            double d;
            if (s.GetType() == GeomAbs_Sphere)
                d = p.Distance(s.Sphere().Location()) - s.Sphere().Radius();
            else {
                const gp_Torus t = s.Torus();
                const gp_XYZ q = p.XYZ() - t.Location().XYZ(), a = t.Axis().Direction().XYZ();
                const double h = q.Dot(a), rho = std::sqrt(std::max(0.0, q.SquareModulus() - h * h)) - t.MajorRadius();
                d = std::sqrt(rho * rho + h * h) - t.MinorRadius();
            }
            if (std::abs(d) <= side)
                return TopAbs_ON;
            return (d < 0.0) == (bound.Orientation() != TopAbs_REVERSED) ? TopAbs_IN : TopAbs_OUT;
        }

        std::optional<gp_Pnt2d> InwardOf(const TopoDS_Edge &edge, const TopoDS_Face &f, const BRepTopAdaptor_FClass2d &inside, double size) {
            double t0, t1;
            const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(edge, f, t0, t1);
            if (c.IsNull())
                return std::nullopt;
            gp_Pnt2d m;
            gp_Vec2d d;
            c->D1(0.5 * (t0 + t1), m, d);
            if (d.Magnitude() == 0.0)
                return std::nullopt;
            const gp_XY n = gp_XY(-d.Y(), d.X()) / d.Magnitude();
            for (double step = 1e-2 * size; step > 1e-9 * size; step *= 0.1)
                for (const double side : {1.0, -1.0})
                    if (const gp_Pnt2d p(m.XY() + n * (side * step)); inside.Perform(p) == TopAbs_IN)
                        return p;
            return std::nullopt;
        }

        // a thin piece (a crescent where a cap pokes past the other's side) has no point of PointsIn's grid inside: points
        // stepped in from its edges' middles by ever smaller steps
        std::vector<gp_Pnt2d> PointsInPiece(const TopoDS_Face &f) {
            std::vector<gp_Pnt2d> out = PointsIn(f);
            if (!out.empty())
                return out;
            double u0, u1, v0, v1;
            BRepTools::UVBounds(f, u0, u1, v0, v1);
            const BRepTopAdaptor_FClass2d inside(f, Precision::PConfusion());
            for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next())
                if (const std::optional<gp_Pnt2d> p = InwardOf(TopoDS::Edge(e.Current()), f, inside, std::max(u1 - u0, v1 - v0)))
                    out.push_back(*p);
            return out;
        }

        gp_XYZ OutwardNormal(const TopoDS_Face &f, const BRepAdaptor_Surface &s, double u, double v) {
            gp_Pnt x;
            gp_Vec du, dv;
            s.D1(u, v, x, du, dv);
            const gp_XYZ n = du.Crossed(dv).XYZ();
            return f.Orientation() == TopAbs_REVERSED ? n.Reversed() : n;
        }

        struct Foot {
            double distance = std::numeric_limits<double>::infinity();
            double tol = 0.0;
            gp_XYZ away;
            gp_XYZ outward;
        };

        // the solid's faces have the analytic kinds where the cut is traced; another kind lies apart from the piece
        Foot NearestFoot(const gp_Pnt &x, const TopoDS_Face &piece, const TopoDS_Shape &solid) {
            Foot out;
            for (TopExp_Explorer g(solid, TopAbs_FACE); g.More(); g.Next()) {
                const TopoDS_Face &face = TopoDS::Face(g.Current());
                const BRepAdaptor_Surface s(face);
                if (!IsAnalytic(s))
                    continue;
                const gp_Pnt2d uv = FootOn(s, x);
                const gp_Pnt foot = s.Value(uv.X(), uv.Y());
                if (const double d = x.Distance(foot);
                    d < out.distance && BRepTopAdaptor_FClass2d(face, Precision::PConfusion()).Perform(uv) != TopAbs_OUT)
                    out = {d, ToleranceOf(piece, face), x.XYZ() - foot.XYZ(), OutwardNormal(face, s, uv.X(), uv.Y())};
            }
            return out;
        }

        // by the exact distance to the solid's nearest face: within the faces' tolerance on it; up to a thousand
        // tolerances off on the side that face's normal says, where OCC's classifier, working at about the tolerance, put
        // slivers 1e-7 to 3.5e-7 thin on the wrong side (fuzz seeds 75, 90, 100); farther the nearest face's side need not
        // be the solid's
        std::optional<TopAbs_State> StateNear(const gp_Pnt &x, const TopoDS_Face &piece, const TopoDS_Shape &solid) {
            const Foot foot = NearestFoot(x, piece, solid);
            if (foot.distance <= foot.tol)
                return TopAbs_ON;
            if (foot.distance > 1e3 * foot.tol)
                return std::nullopt;
            return foot.away.Dot(foot.outward) < 0.0 ? TopAbs_IN : TopAbs_OUT;
        }

        // the first of the face's samples, from its middle on, inside or outside the solid: one on its boundary tells nothing
        // (a cap whose middle lies on the line where the other's side touches its plane, OCC 1767). One near the solid's
        // faces tells only where no sample farther off does: near-copies taken for one surface lie a few tolerances apart on
        // either side with no cut between (fuzz seeds 5019, 5041: 8.5e-7 and 3.2e-7 both ways), the first near one tells
        // then. A far one may not tell the other side than a near one: the piece crosses the solid's boundary where no cut
        // was found (fuzz seed 6076: a crescent 1.8e-7 deep, far thinner than the grid's cells, the sphere's middle on it,
        // the rest of the face 5.8 and more outside), none then. A solid bounded by one sphere or torus by its exact signed
        // distance, as precise as the cut (OCC's classifier takes a point 7e-7 inside a sphere for outside, spheres 1e-6
        // apart)
        std::optional<TopAbs_State> StateOf(const TopoDS_Face &f, const TopoDS_Shape &solid) {
            std::optional<TopoDS_Face> bound = OnlyFace(solid);
            if (bound) {
                const GeomAbs_SurfaceType kind = BRepAdaptor_Surface(*bound, false).GetType();
                if (kind != GeomAbs_Sphere && kind != GeomAbs_Torus)
                    bound.reset();
            }
            const std::vector<gp_Pnt2d> uv = PointsInPiece(f);
            const BRepAdaptor_Surface s(f, false);
            BRepClass3d_SolidClassifier classify(solid);
            std::optional<TopAbs_State> near;
            bool isOn = false;
            for (size_t k = 0; k < uv.size(); ++k) {
                const gp_Pnt2d &p = uv[(uv.size() / 2 + k) % uv.size()];
                const gp_Pnt x = s.Value(p.X(), p.Y());
                if (const std::optional<TopAbs_State> state = StateNear(x, f, solid)) {
                    if (*state == TopAbs_ON)
                        isOn = true;
                    else if (!near)
                        near = state;
                    continue;
                }
                TopAbs_State state;
                if (bound)
                    state = StateByDistance(x, *bound);
                else {
                    classify.Perform(x, side);
                    state = classify.State();
                }
                if (state == TopAbs_IN || state == TopAbs_OUT)
                    return near && *near != state ? std::nullopt : std::optional(state);
                isOn |= state == TopAbs_ON;
            }
            if (near)
                return near;
            return isOn ? TopAbs_ON : TopAbs_UNKNOWN;
        }

        // a piece on the other's boundary (faces on one surface) is kept once, a's: where both face one way by a union or a
        // common, where they face apart by a difference
        bool IsKeptOn(const TopoDS_Face &piece, const TopoDS_Shape &other, BooleanOp op) {
            const std::vector<gp_Pnt2d> uv = PointsInPiece(piece);
            if (uv.empty())
                return false;
            const gp_Pnt2d &p = uv[uv.size() / 2];
            const BRepAdaptor_Surface s(piece, false);
            const Foot foot = NearestFoot(s.Value(p.X(), p.Y()), piece, other);
            if (foot.distance > foot.tol)
                return false;
            return (OutwardNormal(piece, s, p.X(), p.Y()).Dot(foot.outward) > 0.0) == (op != BooleanOp::Difference);
        }

        bool AddKept(BRepBuilderAPI_Sewing &sew, const TopoDS_Shape &pieces, const TopoDS_Shape &other, TopAbs_State keep, bool isTurned,
                     std::optional<BooleanOp> onKeptBy) {
            for (TopExp_Explorer f(pieces, TopAbs_FACE); f.More(); f.Next()) {
                const TopoDS_Face &face = TopoDS::Face(f.Current());
                const std::optional<TopAbs_State> state = StateOf(face, other);
                if (!state) {
                    PreSplitCounted().why = "a piece of a face on both sides of the other part: a cut between them not found";
                    return false;
                }
                if (*state == keep || (*state == TopAbs_ON && onKeptBy && IsKeptOn(face, other, *onKeptBy)))
                    sew.Add(isTurned ? face.Reversed() : TopoDS_Shape(face));
            }
            return true;
        }

        TopoDS_Shell ShellOf(const TopoDS_Shape &face) {
            BRep_Builder builder;
            TopoDS_Shell shell;
            builder.MakeShell(shell);
            builder.Add(shell, face);
            shell.Closed(true);
            return shell;
        }

        TopoDS_Solid SolidOf(const TopoDS_Shell &shell) {
            BRep_Builder builder;
            TopoDS_Solid solid;
            builder.MakeSolid(solid);
            builder.Add(solid, shell);
            return solid;
        }

        // the kept faces keep their sides, so a closed shell facing inwards (the infinite point inside it) bounds a cavity;
        // an open one stays a solid of its own, which its check then refuses
        bool IsCavity(const TopoDS_Shell &shell) {
            BRepClass3d_SolidClassifier classify(SolidOf(shell));
            classify.PerformInfinitePoint(Precision::Confusion());
            return classify.State() == TopAbs_IN;
        }

        size_t SolidCount(const TopoDS_Shape &shape) {
            size_t n = 0;
            for (TopExp_Explorer s(shape, TopAbs_SOLID); s.More(); s.Next())
                ++n;
            return n;
        }

        // sewing leaves a single face as it is (a whole sphere no cut has split). A cavity goes into the solid around it;
        // only between several solids is its side classified, as a cavity 1e-6 inside is where OCC's classifier fails
        TopoDS_Compound SolidsOf(const TopoDS_Shape &sewn) {
            std::vector<TopoDS_Shell> shells;
            for (TopExp_Explorer s(sewn, TopAbs_SHELL); s.More(); s.Next())
                shells.push_back(TopoDS::Shell(s.Current()));
            for (TopExp_Explorer f(sewn, TopAbs_FACE, TopAbs_SHELL); f.More(); f.Next())
                shells.push_back(ShellOf(f.Current()));
            std::vector<TopoDS_Solid> solids;
            std::vector<TopoDS_Shell> cavities;
            for (const TopoDS_Shell &s : shells)
                if (BRep_Tool::IsClosed(s) && IsCavity(s))
                    cavities.push_back(s);
                else
                    solids.push_back(SolidOf(s));
            BRep_Builder builder;
            for (const TopoDS_Shell &c : cavities)
                for (TopoDS_Solid &s : solids)
                    if (solids.size() == 1 || StateOf(TopoDS::Face(TopExp_Explorer(c, TopAbs_FACE).Current()), s) == TopAbs_IN) {
                        builder.Add(s, c);
                        break;
                    }
            TopoDS_Compound out;
            builder.MakeCompound(out);
            for (const TopoDS_Solid &s : solids)
                builder.Add(out, s);
            return out;
        }

    }

    std::optional<TopoDS_Compound> FlattenedCuts(const TopoDS_Shape &a, const TopoDS_Shape &b, size_t cells) {
        const std::optional<Cuts> cuts = CutsOf(Turned(a, b), Turned(b, a), cells);
        return cuts ? std::optional(cuts->all) : std::nullopt;
    }

    // a sphere turned before it is cut, so that its cut and its split share one (u, v) (the cut's seam junctions taken on
    // the original sphere, the split on the turned one: corners where the turned seam crosses a cut, fuzz seeds 2015, 55)
    std::optional<Imprints> FlattenedImprints(const TopoDS_Shape &a, const TopoDS_Shape &b, size_t cells) {
        static Timer cutting("planex FlattenedBoolean cut"), imprinting("planex FlattenedBoolean imprint");
        const TopoDS_Shape ta = Turned(a, b), tb = Turned(b, a);
        std::optional<Cuts> cuts;
        {
            Region reg(cutting);
            cuts = CutsOf(ta, tb, cells);
        }
        if (!cuts)
            return std::nullopt;
        Region reg(imprinting);
        const std::optional<TopoDS_Compound> pa = PiecesOf(ta, *cuts), pb = PiecesOf(tb, *cuts);
        if (!pa || !pb)
            return std::nullopt;
        return Imprints{cuts->all, *pa, *pb};
    }

    // a result its check refuses is not taken: the caller then raises, as where OCC fails (fuzz seeds 27, 90, 100, 111)
    std::optional<TopoDS_Shape> FlattenedBoolean(const TopoDS_Shape &a, const TopoDS_Shape &b, BooleanOp op, size_t cells) {
        static Timer whole("planex FlattenedBoolean"), classifying("planex FlattenedBoolean classify"), sewn("planex FlattenedBoolean sew"),
            checking("planex FlattenedBoolean check");
        Region all(whole);
        const std::optional<Imprints> pieces = FlattenedImprints(a, b, cells);
        if (!pieces)
            return std::nullopt;
        BRepBuilderAPI_Sewing sew(sewing);
        {
            Region reg(classifying);
            if (!AddKept(sew, pieces->a, b, op == BooleanOp::Intersection ? TopAbs_IN : TopAbs_OUT, false, op) ||
                !AddKept(sew, pieces->b, a, op == BooleanOp::Union ? TopAbs_OUT : TopAbs_IN, op == BooleanOp::Difference, std::nullopt))
                return std::nullopt;
        }
        std::optional<Region> reg(std::in_place, sewn);
        sew.Perform();
        const TopoDS_Compound out = SolidsOf(sew.SewedShape());
        if (!TopExp_Explorer(out, TopAbs_FACE).More())
            return out;
        reg.emplace(checking);
        const ShapeCheck check = CheckShape(out);
        if (!check.valid || !check.closed || check.freeEdges != 0) {
            PreSplitCounted().why = std::string("the result's check: ") + (check.valid ? "valid" : "not valid") + ", " + (check.closed ? "closed" : "open") +
                                    ", " + NumberText((double)check.freeEdges) + " free edges, " + NumberText((double)SolidCount(out)) + " solids";
            return std::nullopt;
        }
        return out;
    }

    std::vector<std::optional<TopoDS_Shape>> FlattenedBooleans(const std::vector<FlattenedCall> &calls, size_t cells) {
        std::vector<std::optional<TopoDS_Shape>> out(calls.size());
        ForEachIndex(calls.size(), [&](size_t k) { out[k] = FlattenedBoolean(calls[k].a, calls[k].b, calls[k].op, cells); });
        return out;
    }

}
