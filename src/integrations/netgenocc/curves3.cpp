// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/curves3.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <array>
#include <stdexcept>

#include <BRepAlgoAPI_Section.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <Bnd_Box.hxx>
#include <BRepBndLib.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRepLProp_CLProps.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GeomConvert.hxx>
#include <GeomLib.hxx>
#include <Geom_BoundedCurve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Lin.hxx>
#include <gp_Pnt2d.hxx>

#include "planex/core/vertex.hpp"
#include "planex/curves/blend.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"

namespace planex2d {

    namespace {

        void CheckEnds(const gp_Pnt &a, const gp_Pnt &b, const char *call) {
            if (a.Distance(b) <= Precision::Confusion())
                throw std::invalid_argument(std::string(call) + ": its two ends are one point");
        }

        TopoDS_Edge EdgeOf(const GC_MakeArcOfCircle &arc, const char *message) {
            if (!arc.IsDone())
                throw std::invalid_argument(message);
            return BRepBuilderAPI_MakeEdge(arc.Value()).Edge();
        }

        CurvePoint AtParameter(const BRepAdaptor_Curve &c, double t, bool reversed) {
            gp_Pnt p;
            gp_Vec d;
            c.D1(t, p, d);
            return {p, reversed ? -d.Normalized() : d.Normalized()};
        }

        std::string Index(size_t i) { return std::to_string(i); }

        Vector3 Of(const gp_XYZ &p) { return {p.X(), p.Y(), p.Z()}; }

        double ParameterNearest(const TopoDS_Edge &e, const gp_Pnt &p) {
            BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(p).Vertex(), e);
            if (d.SupportTypeShape2(1) != BRepExtrema_IsOnEdge)
                return BRep_Tool::Parameter(TopoDS::Vertex(d.SupportOnShape2(1)), e);
            double t;
            d.ParOnEdgeS2(1, t);
            return t;
        }

        double DistanceTo(const TopoDS_Shape &s, const gp_Pnt &p) {
            return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), s).Value();
        }

        struct CutPiece {
            TopoDS_Edge edge;
            size_t origin;
        };

        // the curve's edges in order, each cut where the cutter meets it into pieces in its own direction, named under its
        // id along it (id.1, id.2); origin counts the curve's edges
        std::vector<CutPiece> Cut(const TopoDS_Shape &givenCurve, const TopoDS_Shape &givenCutter, const std::string &call) {
            const std::vector<TopoDS_Shape> both = CopiedForOCC({givenCurve, givenCutter});
            const TopoDS_Shape &curve = both[0], &cutter = both[1];
            BRepAlgoAPI_Splitter split;
            TopTools_ListOfShape arguments, tools;
            arguments.Append(curve);
            tools.Append(cutter);
            split.SetArguments(arguments);
            split.SetTools(tools);
            split.Build();
            if (!split.IsDone())
                throw std::runtime_error(call + ": OCC could not cut the curve");
            std::vector<CutPiece> out;
            bool cut = false;
            const std::vector<TopoDS_Edge> edges = CurveEdges(curve);
            for (size_t k = 0; k < edges.size(); ++k) {
                const TopoDS_Edge &e = edges[k];
                if (split.Modified(e).Extent() < 2) {
                    out.push_back({e, k});
                    continue;
                }
                cut = true;
                const bool reversed = e.Orientation() == TopAbs_REVERSED;
                std::vector<std::pair<double, TopoDS_Edge>> along;
                for (const TopoDS_Shape &p : split.Modified(e)) {
                    TopoDS_Edge piece = TopoDS::Edge(p);
                    const CurvePoint mid = PointAlong(piece, 0.5);
                    const double t = ParameterNearest(e, mid.point);
                    if (NearestOn(e, mid.point).tangent.Dot(mid.tangent) < 0.0)
                        piece.Reverse();
                    along.emplace_back(reversed ? -t : t, piece);
                }
                std::sort(along.begin(), along.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
                const std::string id = IdOf(e);
                for (size_t j = 0; j < along.size(); ++j) {
                    SetIdOf(along[j].second, id + "." + std::to_string(j + 1));
                    out.push_back({along[j].second, k});
                }
            }
            if (!cut)
                throw std::invalid_argument(call + ": the cutter does not meet the curve");
            return out;
        }

        TopoDS_Shape Joined(const std::vector<TopoDS_Edge> &edges) {
            return JoinedEdges(std::vector<TopoDS_Shape>(edges.begin(), edges.end()));
        }

        double ParameterAt(const BRepAdaptor_Curve &c, double fraction, bool reversed) {
            const double first = reversed ? c.LastParameter() : c.FirstParameter(), last = reversed ? c.FirstParameter() : c.LastParameter();
            if (fraction == 0.0 || fraction == 1.0)
                return fraction == 0.0 ? first : last;
            return GCPnts_AbscissaPoint(c, (reversed ? -fraction : fraction) * GCPnts_AbscissaPoint::Length(c), first).Parameter();
        }

    }

    // a curve of one edge or a point is named by its id itself, its other elements under it (id.Vertex.1, id.Edge.2)
    Shape3 CurveOf(const TopoDS_Shape &s, const std::string &id) {
        if (s.ShapeType() == TopAbs_EDGE || s.ShapeType() == TopAbs_VERTEX)
            SetIdOf(s, id);
        return Shape3(s, id);
    }

    TopoDS_Edge LineEdge(const gp_Pnt &a, const gp_Pnt &b) {
        CheckEnds(a, b, "Line");
        return BRepBuilderAPI_MakeEdge(a, b).Edge();
    }

    TopoDS_Edge ArcThrough(const gp_Pnt &a, const gp_Pnt &through, const gp_Pnt &b) {
        CheckEnds(a, b, "Arc");
        return EdgeOf(GC_MakeArcOfCircle(a, through, b), "Arc: its ends and through= lie on one line, which fixes no plane");
    }

    // as in 2D, the end is where the ray from the center through b meets the circle through a
    TopoDS_Edge ArcAround(const gp_Pnt &a, const gp_Pnt &b, const gp_Pnt &center, bool longWay) {
        CheckEnds(a, b, "Arc");
        const gp_Vec ca(center, a), cb(center, b);
        const double r = ca.Magnitude();
        if (r <= Precision::Confusion() || cb.Magnitude() <= Precision::Confusion())
            throw std::invalid_argument("Arc: an end is its center");
        const gp_Vec n = ca.Crossed(cb);
        if (n.Magnitude() <= Precision::Angular() * r * cb.Magnitude())
            throw std::invalid_argument("Arc: its ends and center= lie on one line, which fixes no plane: give it by its radius "
                                        "with normal=");
        const gp_Circ circle(gp_Ax2(center, longWay ? gp_Dir(-n) : gp_Dir(n), gp_Dir(ca)), r);
        return EdgeOf(GC_MakeArcOfCircle(circle, a, center.Translated(cb.Normalized() * r), true), "Arc: no arc around center=");
    }

    TopoDS_Edge ArcLeaving(const gp_Pnt &a, const gp_Vec &tangent, const gp_Pnt &b) {
        CheckEnds(a, b, "Arc");
        if (tangent.Magnitude() <= Precision::Confusion() || tangent.IsParallel(gp_Vec(a, b), Precision::Angular()))
            throw std::invalid_argument("Arc: the tangent at its start runs along the line to its end, which fixes no plane");
        return EdgeOf(GC_MakeArcOfCircle(a, tangent, b), "Arc: no arc leaving along tangent=");
    }

    // as in 2D: r > 0 runs counterclockwise about the normal the short way, r < 0 clockwise, longWay the other way round
    TopoDS_Edge ArcOfRadius(const gp_Pnt &a, const gp_Pnt &b, double r, const gp_Dir &normal, bool longWay) {
        CheckEnds(a, b, "Arc");
        const gp_Vec chord(a, b);
        const double half = 0.5 * chord.Magnitude(), radius = std::abs(r);
        if (std::abs(chord.Dot(gp_Vec(normal))) > Precision::Confusion())
            throw std::invalid_argument("Arc: normal= is not at right angles to the line between its ends");
        if (radius < half - Precision::Confusion())
            throw std::invalid_argument("Arc: the radius " + NumberText(radius) + " is below half the distance between its ends, " +
                                        NumberText(half));
        const double h = radius > half ? std::sqrt(radius * radius - half * half) : 0.0;
        const gp_Vec left = gp_Vec(normal).Crossed(chord).Normalized();
        const gp_Pnt center = a.Translated(chord * 0.5 + left * ((r > 0.0) != longWay ? h : -h));
        const gp_Circ circle(gp_Ax2(center, r > 0.0 ? normal : normal.Reversed(), gp_Dir(gp_Vec(center, a))), radius);
        return EdgeOf(GC_MakeArcOfCircle(circle, a, b, true), "Arc: no arc of this radius");
    }

    // a corner's arc takes cut = r tan(turn / 2) off each of its lines; two such cuts must fit on the line between them
    TopoDS_Wire PolylineWire(const std::vector<gp_Pnt> &points, bool closed, const std::map<size_t, double> &radii) {
        const size_t n = points.size();
        if (n < (closed ? 3u : 2u))
            throw std::invalid_argument(closed ? "Polyline: a closed polyline needs three points" : "Polyline: two points at least");
        const size_t segments = closed ? n : n - 1;
        for (size_t i = 0; i < segments; ++i)
            if (points[i].Distance(points[(i + 1) % n]) <= Precision::Confusion())
                throw std::invalid_argument("Polyline: points " + Index(i) + " and " + Index((i + 1) % n) + " are one point");
        std::vector<double> cut(n, 0.0);
        std::vector<gp_Vec> in(n), out(n);
        for (size_t i = 0; i < n; ++i) {
            in[i] = gp_Vec(points[(i + n - 1) % n], points[i]).Normalized();
            out[i] = gp_Vec(points[i], points[(i + 1) % n]).Normalized();
        }
        for (const auto &[i, r] : radii) {
            if (i >= n)
                throw std::invalid_argument("Polyline: a radius at point " + Index(i) + ", which it does not have");
            if (!closed && (i == 0 || i == n - 1))
                throw std::invalid_argument("Polyline: point " + Index(i) + " is an end, which has no corner to round");
            if (!(r > 0.0))
                throw std::invalid_argument("Polyline: the radius at point " + Index(i) + " is not above 0");
            const double turn = in[i].Angle(out[i]);
            if (turn <= Precision::Angular() || turn >= std::numbers::pi - Precision::Angular())
                throw std::invalid_argument("Polyline: point " + Index(i) + " is no corner to round: its lines run straight on or "
                                            "turn back");
            cut[i] = r * std::tan(0.5 * turn);
        }
        for (size_t i = 0; i < segments; ++i) {
            const size_t j = (i + 1) % n;
            const double length = points[i].Distance(points[j]);
            if (cut[i] + cut[j] > length + Precision::Confusion())
                throw std::invalid_argument("Polyline: the radii at points " + Index(i) + " and " + Index(j) + " do not fit: their arcs " +
                                            "take " + NumberText(cut[i] + cut[j]) + " of the line between them, which is " +
                                            NumberText(length) + " long");
        }
        BRepBuilderAPI_MakeWire wire;
        for (size_t i = 0; i < segments; ++i) {
            const size_t j = (i + 1) % n;
            const gp_Pnt from = points[i].Translated(out[i] * cut[i]), to = points[j].Translated(-in[j] * cut[j]);
            if (from.Distance(to) > Precision::Confusion())
                wire.Add(BRepBuilderAPI_MakeEdge(from, to).Edge());
            if (cut[j] > 0.0)
                wire.Add(ArcLeaving(to, in[j], points[j].Translated(out[j] * cut[j])));
        }
        return wire.Wire();
    }

    TopoDS_Edge SplineEdge(const Curve<double, Vector3> &c) {
        std::vector<double> u;
        std::vector<int> mult;
        for (double k : c.knots) {
            if (!u.empty() && k == u.back()) {
                ++mult.back();
            } else {
                u.push_back(k);
                mult.push_back(1);
            }
        }
        TColgp_Array1OfPnt poles(1, (int)c.poles.size());
        for (size_t i = 0; i < c.poles.size(); ++i)
            poles.SetValue((int)i + 1, gp_Pnt(c.poles[i].x, c.poles[i].y, c.poles[i].z));
        TColStd_Array1OfReal knots(1, (int)u.size());
        TColStd_Array1OfInteger mults(1, (int)u.size());
        for (size_t i = 0; i < u.size(); ++i) {
            knots.SetValue((int)i + 1, u[i]);
            mults.SetValue((int)i + 1, mult[i]);
        }
        return BRepBuilderAPI_MakeEdge(Handle(Geom_BSplineCurve)(new Geom_BSplineCurve(poles, knots, mults, (int)c.degree))).Edge();
    }

    // as the sketch's Spline: clamped scales the tangents as OCC does, whatever their length
    TopoDS_Edge SplineThrough(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                              SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings) {
        CheckSpline(points, tangents, periodic, tol, settings);
        std::vector<size_t> at;
        std::vector<Vector3> given;
        std::vector<TangentSetting<double>> set;
        for (const auto &[i, v] : tangents) {
            at.push_back(i);
            given.push_back(style == SplineStyle::Clamped ? v : Normalized(v));
            const auto s = settings.find(i);
            set.push_back(s == settings.end() ? TangentSetting<double>{} : s->second);
        }
        return SplineEdge(Interpolate<double, Vector3>(points, at, given, periodic, style, set));
    }

    TopoDS_Edge ConnectEdge(const CurvePoint &from, const gp_Vec &k0, const CurvePoint &to, const gp_Vec &k1, bool curvature, double tension0,
                            double tension1) {
        const Vector3 p0 = Of(from.point.XYZ()), t0 = Of(from.tangent.Normalized().XYZ()), p1 = Of(to.point.XYZ()), t1 = Of(to.tangent.Normalized().XYZ());
        if (curvature)
            return SplineEdge(G2Blend(p0, t0, Of(k0.XYZ()), p1, t1, Of(k1.XYZ()), tension0, tension1));
        return SplineEdge(G1Blend<double, Vector3>(p0, t0, p1, t1, tension0, tension1));
    }

    std::vector<TopoDS_Edge> CurveEdges(const TopoDS_Shape &curve) {
        const TopoDS_Shape s = Unwrapped(curve);
        std::vector<TopoDS_Edge> out;
        if (s.ShapeType() == TopAbs_WIRE)
            for (BRepTools_WireExplorer e(TopoDS::Wire(s)); e.More(); e.Next())
                out.push_back(e.Current());
        else
            for (TopExp_Explorer e(s, TopAbs_EDGE); e.More(); e.Next())
                out.push_back(TopoDS::Edge(e.Current()));
        return out;
    }

    TopoDS_Shape CutCurve(const TopoDS_Shape &curve, const TopoDS_Shape &cutter, const std::string &call) {
        std::vector<TopoDS_Edge> edges;
        for (const CutPiece &p : Cut(curve, cutter, call))
            edges.push_back(p.edge);
        return Joined(edges);
    }

    // as the sketch's Trim: the run between the cuts nearest the point goes (reverse: the next nearest); an edge left in
    // one piece keeps its id, in several its pieces are numbered again along it; a closed curve's first and last runs
    // are one
    TopoDS_Shape TrimmedCurve(const TopoDS_Shape &curve, const TopoDS_Shape &cutter, const gp_Pnt &near, bool reverse) {
        std::vector<std::string> ids;
        for (const TopoDS_Edge &e : CurveEdges(curve))
            ids.push_back(IdOf(e));
        const std::vector<CutPiece> pieces = Cut(curve, cutter, "Trim");
        std::vector<std::vector<size_t>> runs(1);
        for (size_t k = 0; k < pieces.size(); ++k) {
            if (k > 0 && pieces[k].origin == pieces[k - 1].origin)
                runs.emplace_back();
            runs.back().push_back(k);
        }
        if (BRep_Tool::IsClosed(Unwrapped(curve)) && runs.size() > 1) {
            runs.back().insert(runs.back().end(), runs.front().begin(), runs.front().end());
            runs.erase(runs.begin());
        }
        if (runs.size() < 2)
            throw std::invalid_argument("Trim: the cutter meets the curve once round, which leaves nothing to take away");
        std::vector<std::pair<double, size_t>> nearest;
        for (size_t r = 0; r < runs.size(); ++r) {
            double d = INFINITY;
            for (size_t k : runs[r])
                d = std::min(d, DistanceTo(pieces[k].edge, near));
            nearest.emplace_back(d, r);
        }
        std::sort(nearest.begin(), nearest.end());
        const size_t gone = nearest[reverse ? 1 : 0].second;
        std::vector<TopoDS_Edge> kept;
        std::map<size_t, std::vector<TopoDS_Edge>> left;
        for (size_t r = 0; r < runs.size(); ++r)
            if (r != gone)
                for (size_t k : runs[r]) {
                    kept.push_back(pieces[k].edge);
                    left[pieces[k].origin].push_back(pieces[k].edge);
                }
        for (const auto &[origin, edges] : left)
            if (IdOf(edges.front()) != ids[origin])
                for (size_t j = 0; j < edges.size(); ++j)
                    SetIdOf(edges[j], edges.size() == 1 ? ids[origin] : ids[origin] + "." + std::to_string(j + 1));
        return Joined(kept);
    }

    TopoDS_Shape SectionOf(const TopoDS_Shape &a, const TopoDS_Shape &b, const std::string &call) {
        const std::vector<TopoDS_Shape> both = CopiedForOCC({a, b});
        BRepAlgoAPI_Section section(both[0], both[1], false);
        section.Build();
        if (!section.IsDone())
            throw std::runtime_error(call + ": OCC could not intersect them");
        std::vector<TopoDS_Shape> edges, points;
        for (TopExp_Explorer e(section.Shape(), TopAbs_EDGE); e.More(); e.Next())
            edges.push_back(e.Current());
        if (!edges.empty())
            return JoinedEdges(edges);
        for (TopExp_Explorer v(section.Shape(), TopAbs_VERTEX); v.More(); v.Next())
            points.push_back(v.Current());
        if (points.empty())
            throw std::invalid_argument(call + ": they do not meet");
        return points.size() == 1 ? points.front() : TopoDS_Shape(CompoundOf(points));
    }

    // GeomLib's continuity: 1 tangent, 2 curvature; it reaches the point the length away along the end's tangent
    TopoDS_Edge ExtendedEdge(const TopoDS_Edge &e, bool atEnd, double length, bool curvature) {
        const BRepAdaptor_Curve c(e);
        const CurvePoint end = PointAlong(e, atEnd ? 1.0 : 0.0);
        const gp_Vec out = atEnd ? end.tangent : -end.tangent;
        if (c.GetType() == GeomAbs_Line) {
            const gp_Pnt far = end.point.Translated(out * length);
            return atEnd ? LineEdge(PointAlong(e, 0.0).point, far) : LineEdge(far, PointAlong(e, 1.0).point);
        }
        double f, l;
        const Handle(Geom_Curve) g = BRep_Tool::Curve(e, f, l);
        const bool reversed = e.Orientation() == TopAbs_REVERSED, after = atEnd != reversed;
        if (c.GetType() == GeomAbs_Circle && curvature) {
            const double turn = length / c.Circle().Radius();
            if (l - f + turn >= 2.0 * std::numbers::pi - Precision::Angular())
                throw std::invalid_argument("Extend: the arc would close on itself");
            TopoDS_Edge x = BRepBuilderAPI_MakeEdge(g, after ? f : f - turn, after ? l + turn : l).Edge();
            return reversed ? TopoDS::Edge(x.Reversed()) : x;
        }
        Handle(Geom_BoundedCurve) bounded = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(g, f, l));
        GeomLib::ExtendCurveToPoint(bounded, end.point.Translated(out * length), curvature ? 2 : 1, after);
        TopoDS_Edge x = BRepBuilderAPI_MakeEdge(bounded).Edge();
        return reversed ? TopoDS::Edge(x.Reversed()) : x;
    }

    TopoDS_Edge ExtendedUntil(const TopoDS_Edge &e, bool atEnd, const TopoDS_Shape &target, bool curvature) {
        Bnd_Box box;
        BRepBndLib::Add(e, box);
        BRepBndLib::Add(target, box);
        double reach = 2.0 * std::sqrt(box.SquareExtent());
        const BRepAdaptor_Curve c(e);
        if (c.GetType() == GeomAbs_Circle && curvature)
            reach = std::min(reach, c.Circle().Radius() * (2.0 * std::numbers::pi - (c.LastParameter() - c.FirstParameter())) * 0.999);
        const TopoDS_Edge longer = ExtendedEdge(e, atEnd, reach, curvature);
        const gp_Pnt end = PointAlong(e, atEnd ? 1.0 : 0.0).point;
        double f, l;
        const Handle(Geom_Curve) g = BRep_Tool::Curve(longer, f, l);
        const bool after = atEnd != (longer.Orientation() == TopAbs_REVERSED);
        const double from = ParameterNearest(longer, end);
        std::optional<double> hit;
        BRepAlgoAPI_Section section(longer, CopiedForOCC(target), false);
        section.Build();
        for (TopExp_Explorer v(section.Shape(), TopAbs_VERTEX); v.More(); v.Next()) {
            const double t = ParameterNearest(longer, BRep_Tool::Pnt(TopoDS::Vertex(v.Current())));
            if ((after ? t - from : from - t) > Precision::PConfusion() && (!hit || (after ? t < *hit : t > *hit)))
                hit = t;
        }
        if (!hit)
            throw std::invalid_argument("Extend: the curve extended meets its target nowhere");
        TopoDS_Edge x = BRepBuilderAPI_MakeEdge(g, after ? f : *hit, after ? *hit : l).Edge();
        return longer.Orientation() == TopAbs_REVERSED ? TopoDS::Edge(x.Reversed()) : x;
    }

    namespace {

        struct CornerSide {
            TopoDS_Edge edge;
            bool ends;
            double length;

            double Fraction(double fromCorner) const { return ends ? 1.0 - fromCorner / length : fromCorner / length; }
            CurvePoint Away(double fromCorner) const {
                CurvePoint p = PointAlong(edge, Fraction(fromCorner));
                if (ends)
                    p.tangent.Reverse();
                return p;
            }
            TopoDS_Edge Kept(double fromCorner) const {
                const BRepAdaptor_Curve c(edge);
                const bool reversed = edge.Orientation() == TopAbs_REVERSED;
                const double t = ParameterAt(c, Fraction(fromCorner), reversed);
                double f, l;
                const Handle(Geom_Curve) g = BRep_Tool::Curve(edge, f, l);
                const bool lower = ends != reversed;
                TopoDS_Edge piece = BRepBuilderAPI_MakeEdge(g, lower ? f : t, lower ? t : l).Edge();
                if (reversed)
                    piece.Reverse();
                SetIdOf(piece, IdOf(edge));
                return piece;
            }
        };

        CornerSide SideAt(const TopoDS_Edge &e, const gp_Pnt &corner, double tol) {
            if (PointAlong(e, 1.0).point.Distance(corner) <= tol)
                return {e, true, GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e))};
            return {e, false, GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e))};
        }

    }

    // the arc of radius r touching both curves in the corner's plane: its center r inside each, found by Newton's method
    // on the two distances from the corner, starting from the lines' r tan(turn / 2); curves that leave that plane have no
    // such arc, only px.Curvature's blend between the touch points
    FilletedCorner FilletCorner(const TopoDS_Edge &a, const TopoDS_Edge &b, const gp_Pnt &corner, double r, bool curvature) {
        const double tol = Precision::Confusion();
        const CornerSide sa = SideAt(a, corner, tol), sb = SideAt(b, corner, tol);
        const gp_Vec in = -sa.Away(0.0).tangent, out = sb.Away(0.0).tangent;
        const double turn = in.Angle(out);
        if (turn <= Precision::Angular() || turn >= std::numbers::pi - Precision::Angular())
            throw std::invalid_argument("Fillet: the curves run straight on or turn back at the corner, which has nothing to round");
        const gp_Dir normal(in.Crossed(out));
        const gp_Vec e1 = in.Normalized(), e2 = gp_Vec(normal).Crossed(e1);
        const auto miss = [&](double da, double db) {
            const CurvePoint pa = sa.Away(da), pb = sb.Away(db);
            const gp_Vec ca = gp_Vec(pa.point.XYZ()) + gp_Vec(normal).Crossed(-pa.tangent.Normalized()) * r;
            const gp_Vec cb = gp_Vec(pb.point.XYZ()) + gp_Vec(normal).Crossed(pb.tangent.Normalized()) * r;
            const gp_Vec d = ca - cb;
            return std::array<double, 3>{d.Dot(e1), d.Dot(e2), d.Dot(gp_Vec(normal))};
        };
        double da = r * std::tan(0.5 * turn), db = da;
        const double h = 1e-7 * (sa.length + sb.length);
        for (int k = 0; k < 50; ++k) {
            const std::array<double, 3> f = miss(da, db);
            if (std::abs(f[0]) + std::abs(f[1]) <= 1e-10 * r)
                break;
            const std::array<double, 3> fa = miss(da + h, db), fb = miss(da, db + h);
            const double j00 = (fa[0] - f[0]) / h, j10 = (fa[1] - f[1]) / h, j01 = (fb[0] - f[0]) / h, j11 = (fb[1] - f[1]) / h;
            const double det = j00 * j11 - j01 * j10;
            if (std::abs(det) <= 1e-300)
                break;
            da -= (j11 * f[0] - j01 * f[1]) / det;
            db -= (j00 * f[1] - j10 * f[0]) / det;
        }
        const std::array<double, 3> f = miss(da, db);
        if (!(da > 0.0 && db > 0.0 && da < sa.length && db < sb.length) || std::abs(f[0]) + std::abs(f[1]) > 1e-7 * r)
            throw std::invalid_argument("Fillet: the radius " + NumberText(r) + " does not fit at the corner");
        if (!curvature && std::abs(f[2]) > tol)
            throw std::invalid_argument("Fillet: the curves leave the corner's plane, so no arc touches both; px.Curvature blends them");
        const CurvePoint pa = sa.Away(da), pb = sb.Away(db);
        const CurvePoint from{pa.point, -pa.tangent}, to{pb.point, pb.tangent};
        const TopoDS_Edge arc = curvature ? ConnectEdge(from, CurvatureAt(a, sa.Fraction(da)), to, CurvatureAt(b, sb.Fraction(db)), true, 1.0, 1.0)
                                          : ArcLeaving(from.point, from.tangent, to.point);
        return {sa.Kept(da), arc, sb.Kept(db)};
    }

    TopoDS_Shape ReplacedEdges(const TopoDS_Shape &curve, const std::vector<std::pair<TopoDS_Shape, TopoDS_Edge>> &swaps) {
        std::vector<TopoDS_Edge> edges = CurveEdges(curve);
        for (TopoDS_Edge &e : edges)
            for (const auto &[old, by] : swaps)
                if (e.IsSame(old))
                    e = by;
        return Joined(edges);
    }

    // the start itself is no hit: a line from a point on a face leaves it
    std::optional<gp_Pnt> FirstHit(const gp_Pnt &from, const gp_Dir &d, const TopoDS_Shape &target) {
        IntCurvesFace_ShapeIntersector hits;
        hits.Load(target, Precision::Confusion());
        hits.Perform(gp_Lin(from, d), Precision::Confusion(), std::numeric_limits<double>::max());
        if (!hits.IsDone() || hits.NbPnt() == 0)
            return std::nullopt;
        hits.SortResult();
        return hits.Pnt(1);
    }

    std::optional<gp_Pnt> FirstHit(const gp_Pnt &from, const gp_Dir &d, const gp_Pln &plane) {
        const double along = d.Dot(plane.Axis().Direction());
        if (std::abs(along) <= Precision::Angular())
            return std::nullopt;
        const double t = gp_Vec(from, plane.Location()).Dot(gp_Vec(plane.Axis().Direction())) / along;
        if (t <= Precision::Confusion())
            return std::nullopt;
        return from.Translated(gp_Vec(d) * t);
    }

    // along the edge's own direction; its ends are its vertices exactly, so curves that share an end meet bit for bit
    CurvePoint PointAlong(const TopoDS_Edge &e, double fraction) {
        const BRepAdaptor_Curve c(e);
        const bool reversed = e.Orientation() == TopAbs_REVERSED;
        CurvePoint at = AtParameter(c, ParameterAt(c, fraction, reversed), reversed);
        if (fraction == 0.0 || fraction == 1.0)
            at.point = BRep_Tool::Pnt(fraction == 0.0 ? TopExp::FirstVertex(e, true) : TopExp::LastVertex(e, true));
        return at;
    }

    CurvePoint NearestOn(const TopoDS_Edge &e, const gp_Pnt &p) {
        return AtParameter(BRepAdaptor_Curve(e), ParameterNearest(e, p), e.Orientation() == TopAbs_REVERSED);
    }

    // the curvature times the unit normal toward the center, the same either way along the edge; none where it runs
    // straight
    gp_Vec CurvatureAt(const TopoDS_Edge &e, double fraction) {
        const BRepAdaptor_Curve c(e);
        BRepLProp_CLProps props(c, ParameterAt(c, fraction, e.Orientation() == TopAbs_REVERSED), 2, Precision::Confusion());
        if (!props.IsTangentDefined() || props.Curvature() <= Precision::Confusion())
            return gp_Vec(0.0, 0.0, 0.0);
        gp_Dir n;
        props.Normal(n);
        return gp_Vec(n) * props.Curvature();
    }

    std::optional<gp_Pnt> CenterOf(const TopoDS_Edge &e) {
        const BRepAdaptor_Curve c(e);
        if (c.GetType() != GeomAbs_Circle)
            return std::nullopt;
        return c.Circle().Location();
    }

    bool IsStraight(const TopoDS_Edge &e) { return BRepAdaptor_Curve(e).GetType() == GeomAbs_Line; }

    // BRepGProp_Face's normal points out of the face as its orientation has it
    gp_Dir NormalNear(const TopoDS_Face &f, const gp_Pnt &p) {
        BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(p).Vertex(), f);
        const gp_Pnt2d uv = ShapeAnalysis_Surface(BRep_Tool::Surface(f)).ValueOfUV(d.PointOnShape2(1), Precision::Confusion());
        gp_Pnt at;
        gp_Vec n;
        BRepGProp_Face(f).Normal(uv.X(), uv.Y(), at, n);
        return gp_Dir(n);
    }

}
