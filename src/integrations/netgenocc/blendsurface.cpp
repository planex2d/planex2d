// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/blendsurface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

#include <GeomAPI_Interpolate.hxx>
#include <Geom_BSplineSurface.hxx>
#include <TColStd_HArray1OfReal.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <TColgp_HArray1OfPnt.hxx>
#include <TColStd_Array1OfInteger.hxx>
#include <TColStd_Array1OfReal.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomLProp_SLProps.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Curve.hxx>
#include <Law_Interpol.hxx>
#include <Precision.hxx>
#include <TColgp_Array1OfPnt.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_XYZ.hxx>

#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/blend.hpp"
#include "planex/integrations/netgenocc/boundaryface.hpp"
#include "planex/integrations/netgenocc/curves3.hpp"
#include "planex/integrations/netgenocc/compound.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"

namespace planex2d {

    namespace {

        void CarryProperties(const TopoDS_Shape &from, const TopoDS_Shape &to) {
            if (netgen::OCCGeometry::HaveProperties(from))
                netgen::OCCGeometry::GetProperties(to).Merge(netgen::OCCGeometry::GetProperties(from));
        }

        std::string PointText3(const gp_Pnt &p) { return "(" + NumberText(p.X()) + ", " + NumberText(p.Y()) + ", " + NumberText(p.Z()) + ")"; }

        struct EdgeSpan {
            TopoDS_Edge edge;
            double from, to;
        };

        // s runs along the walk from 0 to 1; u is the fraction of the wire's own length from its own start; a turned
        // walk runs against the wire, a closed one starts at u = shift
        class WirePath {
            public:
                explicit WirePath(const TopoDS_Wire &w) : wire(w), curve(w), closed(BRep_Tool::IsClosed(w)) {
                    length = GCPnts_AbscissaPoint::Length(curve);
                    double at = 0.0;
                    for (BRepTools_WireExplorer e(w); e.More(); e.Next()) {
                        const double l = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e.Current()));
                        spans.push_back({e.Current(), at / length, (at + l) / length});
                        at += l;
                    }
                }

                void Turn() {
                    turned = true;
                    if (!closed)
                        shift = 1.0;
                }
                void StartAt(double u) { shift = u; }

                double Fraction(double s) const {
                    const double u = turned ? shift - s : shift + s;
                    return closed ? u - std::floor(u) : u;
                }
                gp_Pnt Point(double s) const { return curve.Value(Param(Fraction(s))); }
                gp_Vec Tangent(double s) const {
                    gp_Pnt p;
                    gp_Vec d;
                    curve.D1(Param(Fraction(s)), p, d);
                    return turned ? -d : d;
                }

                // a corner at the walk's own start is its start, 0
                std::vector<double> Corners() const {
                    std::vector<double> out;
                    for (size_t k = closed ? 0 : 1; k < spans.size(); ++k) {
                        if (!MeetAtCorner(spans[(k + spans.size() - 1) % spans.size()].edge, spans[k].edge))
                            continue;
                        double s = turned ? shift - spans[k].from : spans[k].from - shift;
                        if (closed)
                            s -= std::floor(s);
                        out.push_back(s < 1e-9 || s > 1.0 - 1e-9 ? 0.0 : s);
                    }
                    std::sort(out.begin(), out.end());
                    return out;
                }

                const TopoDS_Edge &EdgeAt(double s) const {
                    const double u = Fraction(s);
                    for (const EdgeSpan &e : spans)
                        if (u <= e.to)
                            return e.edge;
                    return spans.back().edge;
                }

                // a closed walk has as many vertices as edges, wherever it starts; an open one those between its ends
                size_t VertexCount() const { return closed ? spans.size() : spans.size() - 1; }

                bool StartsAtVertex() const { return InnerVertices().size() + 1 == spans.size(); }

                // as a fraction of the wire
                double VertexNearest(const gp_Pnt &p) const {
                    double best = INFINITY, at = 0.0;
                    for (const EdgeSpan &e : spans)
                        if (const double d = BRep_Tool::Pnt(TopExp::FirstVertex(e.edge, true)).Distance(p); d < best) {
                            best = d;
                            at = e.from;
                        }
                    return at;
                }

                // a closed walk's, as a fraction of the wire
                std::optional<double> CornerNearest(const gp_Pnt &p) const {
                    double best = INFINITY;
                    std::optional<double> at;
                    for (size_t k = 0; k < spans.size(); ++k)
                        if (MeetAtCorner(spans[(k + spans.size() - 1) % spans.size()].edge, spans[k].edge))
                            if (const double d = BRep_Tool::Pnt(TopExp::FirstVertex(spans[k].edge, true)).Distance(p); d < best) {
                                best = d;
                                at = spans[k].from;
                            }
                    return at;
                }

                std::vector<double> InnerVertices() const {
                    std::vector<double> out;
                    for (const EdgeSpan &e : spans) {
                        double s = turned ? shift - e.from : e.from - shift;
                        if (closed)
                            s -= std::floor(s);
                        if (s > 1e-9 && s < 1.0 - 1e-9)
                            out.push_back(s);
                    }
                    std::sort(out.begin(), out.end());
                    return out;
                }

                std::optional<double> FractionOf(const gp_Pnt &p, double tol) const {
                    double best = INFINITY, at = 0.0;
                    for (const EdgeSpan &e : spans) {
                        const BRepAdaptor_Curve ec(e.edge);
                        const bool forward = e.edge.Orientation() != TopAbs_REVERSED;
                        const auto consider = [&](double t) {
                            const double d = ec.Value(t).Distance(p);
                            if (d >= best)
                                return;
                            best = d;
                            at = e.from + (forward ? GCPnts_AbscissaPoint::Length(ec, ec.FirstParameter(), t)
                                                   : GCPnts_AbscissaPoint::Length(ec, t, ec.LastParameter())) / length;
                        };
                        consider(ec.FirstParameter());
                        consider(ec.LastParameter());
                        double f, l;
                        const Handle(Geom_Curve) g = BRep_Tool::Curve(e.edge, f, l);
                        GeomAPI_ProjectPointOnCurve on(p, g, f, l);
                        if (on.NbPoints() > 0)
                            consider(on.LowerDistanceParameter());
                    }
                    if (best > tol)
                        return std::nullopt;
                    return at - std::floor(at);
                }

                std::vector<TopoDS_Edge> Piece(double s0, double s1) const {
                    double a = Fraction(s0), b = Fraction(s1);
                    if (turned)
                        std::swap(a, b);
                    std::vector<std::pair<double, double>> runs{{a, b}};
                    if (closed && b <= a)
                        runs = {{a, 1.0}, {0.0, b}};
                    std::vector<TopoDS_Edge> out;
                    for (const auto &[from, to] : runs)
                        for (const EdgeSpan &e : spans)
                            if (std::min(to, e.to) - std::max(from, e.from) > 1e-12)
                                out.push_back(Trimmed(e, std::max(from, e.from), std::min(to, e.to)));
                    if (turned) {
                        std::reverse(out.begin(), out.end());
                        for (TopoDS_Edge &e : out)
                            e = TopoDS::Edge(e.Reversed());
                    }
                    return out;
                }

                TopoDS_Wire wire;
                BRepAdaptor_CompCurve curve;
                bool closed;
                bool turned = false;
                double shift = 0.0, length = 0.0;
                std::vector<EdgeSpan> spans;

            private:
                double Param(double u) const { return GCPnts_AbscissaPoint(curve, u * length, curve.FirstParameter()).Parameter(); }

                TopoDS_Edge Trimmed(const EdgeSpan &e, double lo, double hi) const {
                    if (lo - e.from < 1e-12 && e.to - hi < 1e-12)
                        return e.edge;
                    const BRepAdaptor_Curve ec(e.edge);
                    const bool forward = e.edge.Orientation() != TopAbs_REVERSED;
                    const double u0 = forward ? ec.FirstParameter() : ec.LastParameter(), sign = forward ? 1.0 : -1.0;
                    const double pa = GCPnts_AbscissaPoint(ec, sign * (lo - e.from) * length, u0).Parameter();
                    const double pb = GCPnts_AbscissaPoint(ec, sign * (hi - e.from) * length, u0).Parameter();
                    double f, l;
                    const Handle(Geom_Curve) g = BRep_Tool::Curve(e.edge, f, l);
                    TopoDS_Edge piece = BRepBuilderAPI_MakeEdge(g, std::min(pa, pb), std::max(pa, pb)).Edge();
                    if (!forward)
                        piece.Reverse();
                    CarryProperties(e.edge, piece);
                    return piece;
                }
        };

        // a corner of either curve is a station, in the place of the even station nearest it when that lies within a quarter
        // of their spacing
        std::vector<double> EvenStations(const WirePath &a, const WirePath &b, int intervals) {
            std::vector<double> out;
            std::vector<bool> taken((size_t)intervals + 1, false);
            for (int k = 0; k <= intervals; ++k)
                out.push_back(k / (double)intervals);
            for (const WirePath *path : {&a, &b})
                for (double corner : path->Corners()) {
                    const long k = std::lround(corner * intervals);
                    if (k == 0)
                        continue;
                    if (!taken[(size_t)k] && std::abs(corner - (double)k / intervals) < 0.25 / intervals) {
                        out[(size_t)k] = corner;
                        taken[(size_t)k] = true;
                    } else {
                        out.push_back(corner);
                    }
                }
            std::sort(out.begin(), out.end());
            out.erase(std::unique(out.begin(), out.end()), out.end());
            return out;
        }

        // an interval's turn is taken from the tangents inside it, so a corner at its end does not count
        double TurnBetween(const WirePath &p, double s0, double s1) {
            constexpr int samples = 8;
            double turn = 0.0;
            gp_Vec before = p.Tangent(s0 + 0.5 * (s1 - s0) / samples);
            for (int j = 1; j < samples; ++j) {
                const gp_Vec t = p.Tangent(s0 + (j + 0.5) * (s1 - s0) / samples);
                turn += before.Angle(t);
                before = t;
            }
            return turn;
        }

        std::vector<std::pair<double, double>> Refined(const WirePath &a, const WirePath &b, const std::vector<std::pair<double, double>> &stations) {
            constexpr double maxTurn = 0.05;
            std::vector<std::pair<double, double>> out{stations.front()};
            for (size_t k = 1; k < stations.size(); ++k) {
                const auto [a0, b0] = stations[k - 1];
                const auto [a1, b1] = stations[k];
                const int pieces = (int)std::ceil(std::max(TurnBetween(a, a0, a1), TurnBetween(b, b0, b1)) / maxTurn);
                for (int j = 1; j < pieces; ++j)
                    out.emplace_back(a0 + (a1 - a0) * j / pieces, b0 + (b1 - b0) * j / pieces);
                out.push_back(stations[k]);
            }
            return out;
        }

        // the skin interpolates the cross curves exactly: 160 intervals in all (at least 8 per stretch between matched
        // vertices) and at most 0.05 rad of a curve's turn between two kept an airfoil's skins within tol and tangent
        // (40 intervals and 0.1 rad: 8e-4 off); a tension that changes along a curve changes the cross curves faster:
        // twice as many intervals
        std::vector<std::pair<double, double>> Stations(const WirePath &a, const WirePath &b, Coupling coupling, int intervals,
                                                        const std::string &call) {
            const std::vector<double> va = a.InnerVertices(), vb = b.InnerVertices();
            if (coupling == Coupling::Vertices && a.VertexCount() != b.VertexCount()) {
                const size_t n = b.VertexCount();
                throw std::invalid_argument(call + "(coupling=px3.Vertices): the second curve has " + std::to_string(n) + (n == 1 ? " vertex" : " vertices") +
                                            (a.closed ? "" : " between its ends") + ", the first " + std::to_string(a.VertexCount()));
            }
            if (coupling == Coupling::Vertices && va.size() != vb.size())
                throw std::invalid_argument(call + "(coupling=px3.Vertices): one curve starts at a vertex and the other between two; give "
                                                   "starts= at vertices");
            std::vector<std::pair<double, double>> out;
            if (coupling == Coupling::Ratio || va.size() != vb.size()) {
                for (double s : EvenStations(a, b, intervals))
                    out.emplace_back(s, s);
                return Refined(a, b, out);
            }
            std::vector<double> fa{0.0}, fb{0.0};
            fa.insert(fa.end(), va.begin(), va.end());
            fb.insert(fb.end(), vb.begin(), vb.end());
            fa.push_back(1.0);
            fb.push_back(1.0);
            const int steps = std::max(8, (int)std::ceil(intervals / (double)(fa.size() - 1)));
            for (size_t i = 0; i + 1 < fa.size(); ++i)
                for (int j = 0; j < steps; ++j)
                    out.emplace_back(fa[i] + (fa[i + 1] - fa[i]) * j / steps, fb[i] + (fb[i + 1] - fb[i]) * j / steps);
            out.emplace_back(1.0, 1.0);
            return Refined(a, b, out);
        }

        // a profile spline whose end poles repeat has no derivative there, nor its extrusion a normal: the normal a step
        // inside stands for it
        gp_Dir NormalOn(const TopoDS_Face &face, const gp_Pnt &p, const std::string &call) {
            const Handle(Geom_Surface) surface = BRep_Tool::Surface(face);
            GeomAPI_ProjectPointOnSurf on(p, surface);
            double u, v;
            on.LowerDistanceParameters(u, v);
            GeomLProp_SLProps props(surface, u, v, 1, Precision::Confusion());
            if (props.IsNormalDefined())
                return props.Normal();
            double u0, u1, v0, v1;
            BRepTools::UVBounds(face, u0, u1, v0, v1);
            props.SetParameters(u + 1e-6 * (u0 + u1 - 2.0 * u), v + 1e-6 * (v0 + v1 - 2.0 * v));
            if (!props.IsNormalDefined())
                throw std::invalid_argument(call + ": a face has no normal at " + PointText3(p));
            return props.Normal();
        }

        // the support's border edge at p, continued past p away from the support
        std::optional<gp_Vec> BorderTangent(const TopoDS_Face &support, const TopoDS_Wire &curve, const gp_Pnt &p, double tol) {
            for (TopExp_Explorer e(support, TopAbs_EDGE); e.More(); e.Next()) {
                const TopoDS_Edge edge = TopoDS::Edge(e.Current());
                bool ofCurve = BRep_Tool::Degenerated(edge);
                for (TopExp_Explorer c(curve, TopAbs_EDGE); c.More() && !ofCurve; c.Next())
                    ofCurve = c.Current().IsSame(edge);
                if (ofCurve)
                    continue;
                const BRepAdaptor_Curve ec(edge);
                gp_Pnt a, b;
                gp_Vec ta, tb;
                ec.D1(ec.FirstParameter(), a, ta);
                ec.D1(ec.LastParameter(), b, tb);
                if (a.Distance(p) <= tol)
                    return -ta;
                if (b.Distance(p) <= tol)
                    return tb;
            }
            return std::nullopt;
        }

        // the direction of the edge the support goes with, either way: at a corner the curve's own is its neighbour's; a
        // point at the edge's end may have no foot on it
        gp_Vec TangentOn(const TopoDS_Edge &edge, const gp_Pnt &p) {
            double first, last;
            const Handle(Geom_Curve) curve = BRep_Tool::Curve(edge, first, last);
            GeomAPI_ProjectPointOnCurve on(p, curve, first, last);
            double t = p.Distance(curve->Value(first)) <= p.Distance(curve->Value(last)) ? first : last;
            if (on.NbPoints() > 0 && on.LowerDistance() < p.Distance(curve->Value(t)))
                t = on.LowerDistanceParameter();
            gp_Pnt q;
            gp_Vec d;
            curve->D1(t, q, d);
            // a spline whose end poles repeat has no derivative there: the direction a step inside stands for it
            if (d.Magnitude() <= Precision::Confusion())
                curve->D1(t + 1e-6 * (first + last - 2.0 * t), q, d);
            return d;
        }

        bool Bounds(const TopoDS_Face &face, const TopoDS_Edge &edge) {
            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
                if (e.Current().IsSame(edge))
                    return true;
            return false;
        }

        // a curve's one face, or the one of its faces that the edge at s bounds
        const TopoDS_Face &SupportAt(const BlendSide &side, const WirePath &path, double s) {
            if (side.supports.size() == 1)
                return side.supports.front();
            const TopoDS_Edge &edge = path.EdgeAt(s);
            for (const TopoDS_Face &face : side.supports)
                if (Bounds(face, edge))
                    return face;
            return side.supports.front();
        }

        void CheckSupports(const BlendSide &side, const std::string &which, const std::string &call) {
            if (side.supports.size() < 2)
                return;
            if (side.trim)
                throw std::invalid_argument(call + "(trim=): " + which + " bounds several faces; trim= cuts one face along a curve inside it");
            for (TopExp_Explorer e(side.curve, TopAbs_EDGE); e.More(); e.Next())
                if (std::none_of(side.supports.begin(), side.supports.end(), [&](const TopoDS_Face &f) { return Bounds(f, TopoDS::Edge(e.Current())); }))
                    throw std::invalid_argument(call + ": an edge of " + which + " bounds none of the faces given with it");
            for (const TopoDS_Face &face : side.supports) {
                bool bounded = false;
                for (TopExp_Explorer e(side.curve, TopAbs_EDGE); e.More() && !bounded; e.Next())
                    bounded = Bounds(face, TopoDS::Edge(e.Current()));
                if (!bounded)
                    throw std::invalid_argument(call + ": a face given with " + which + " is bounded by none of its edges");
            }
        }

        // in the support's tangent plane, square to the curve, toward the other curve; without a support along the chord
        // px.Coincident meets the curve only, as without a face
        // 1 at an end, 0 from half the curve on, a smooth step between
        double Fade(double t) {
            const double u = std::min(t / 0.5, 1.0);
            return 1.0 - u * u * (3.0 - 2.0 * u);
        }

        // with borders=, an open curve's end leaves along the face's border and the curve turns into the square direction
        // over half its length: turned at the end alone, the skin folds out past its side edge between the end's cross
        // curve and the next
        gp_Vec Leaving(const WirePath &path, const BlendSide &side, double s, const gp_Pnt &p, const gp_Vec &chord, double tol,
                       const std::string &call) {
            if (side.supports.empty() || side.order == GeomAbs_C0)
                return chord;
            const TopoDS_Face &support = SupportAt(side, path, s);
            gp_Vec d = gp_Vec(NormalOn(support, p, call)).Crossed(TangentOn(path.EdgeAt(s), p)).Normalized();
            if (d.Dot(chord) < 0.0)
                d.Reverse();
            if (path.closed)
                return d;
            for (double end : {0.0, 1.0}) {
                const double w = Fade(std::abs(s - end));
                if (w == 0.0 || !side.borders[path.Fraction(end) < 0.5 ? 0 : 1])
                    continue;
                if (const std::optional<gp_Vec> border = BorderTangent(SupportAt(side, path, end), side.curve, path.Point(end), tol))
                    d = d * (1.0 - w) + border->Normalized() * w;
            }
            return d;
        }

        // twice the area the closed walk circles, as a vector along the way it turns
        gp_Vec AreaOf(const WirePath &path) {
            gp_XYZ sum(0.0, 0.0, 0.0), before = path.Point(0.0).XYZ();
            for (int k = 1; k <= 64; ++k) {
                const gp_XYZ p = path.Point(k / 64.0).XYZ();
                sum += before.Crossed(p);
                before = p;
            }
            return gp_Vec(sum);
        }

        // the second curve turned when it then circles the way the first does (their areas within 84 degrees of each
        // other's directions), else when its points then lie closer to their partners: open curves compared at their
        // ends, closed ones round the loop; a start twisted against the other leaves distances nearly even, and at a
        // corner the curves' directions can be square to each other, deciding nothing
        bool SecondTurned(const WirePath &a, const WirePath &b) {
            if (!a.closed)
                return a.Point(0.0).Distance(b.Point(1.0)) + a.Point(1.0).Distance(b.Point(0.0)) <
                       a.Point(0.0).Distance(b.Point(0.0)) + a.Point(1.0).Distance(b.Point(1.0));
            const gp_Vec ea = AreaOf(a), eb = AreaOf(b);
            if (std::abs(ea.Dot(eb)) > 0.1 * ea.Magnitude() * eb.Magnitude())
                return ea.Dot(eb) < 0.0;
            double forward = 0.0, turned = 0.0;
            for (double s : {0.125, 0.375, 0.625, 0.875}) {
                forward += a.Point(s).Distance(b.Point(s));
                turned += a.Point(s).Distance(b.Point(-s));
            }
            return turned < forward;
        }

        // the cross curves in runs between the curves' corners, each skinned on its own so that it meets the curves
        // exactly; a closed walk's runs go round through its start, its last cross curve being its first
        std::vector<std::vector<TopoDS_Edge>> Runs(const std::vector<TopoDS_Edge> &cross, const std::vector<bool> &corner, bool closed) {
            const size_t n = closed ? cross.size() - 1 : cross.size(), steps = closed ? n : n - 1;
            size_t start = 0;
            if (closed)
                while (start + 1 < n && !corner[start])
                    ++start;
            if (closed && !corner[start])
                start = 0;
            std::vector<std::vector<TopoDS_Edge>> out(1);
            for (size_t j = 0; j <= steps; ++j) {
                const size_t k = closed ? (start + j) % n : j;
                out.back().push_back(cross[k]);
                if (corner[k] && j > 0 && j < steps)
                    out.push_back({cross[k]});
            }
            return out;
        }

        // past the first and last tension given an open curve keeps their values and a closed one runs on round to the
        // first: OCC's law would go on with its own polynomial there
        Handle(Law_Interpol) TensionLaw(const std::vector<gp_Pnt2d> &given, bool closed) {
            std::vector<gp_Pnt2d> at;
            if (closed) {
                for (int shift : {-1, 0, 1})
                    for (const gp_Pnt2d &t : given)
                        if (t.X() < 1.0 || given.front().X() > 0.0)
                            at.emplace_back(t.X() + shift, t.Y());
            } else {
                if (given.front().X() > 0.0)
                    at.emplace_back(0.0, given.front().Y());
                at.insert(at.end(), given.begin(), given.end());
                if (given.back().X() < 1.0)
                    at.emplace_back(1.0, given.back().Y());
            }
            TColgp_Array1OfPnt2d values(1, (int)at.size());
            for (size_t k = 0; k < at.size(); ++k)
                values.SetValue((int)k + 1, at[k]);
            Handle(Law_Interpol) law = new Law_Interpol();
            law->Set(values);
            return law;
        }

        TopoDS_Edge CrossCurve(const gp_Pnt &p0, const gp_Vec &d0, const gp_Pnt &p1, const gp_Vec &d1, double tension0, double tension1) {
            const auto v = [](const gp_XYZ &x) { return Vector3{x.X(), x.Y(), x.Z()}; };
            const Curve<double, Vector3> c = G1Blend<double, Vector3>(v(p0.XYZ()), v(d0.Normalized().XYZ()), v(p1.XYZ()), v(d1.Normalized().XYZ()),
                                                                      tension0, tension1);
            TColgp_Array1OfPnt poles(1, 4);
            for (int k = 0; k < 4; ++k)
                poles.SetValue(k + 1, gp_Pnt(c.poles[(size_t)k].x, c.poles[(size_t)k].y, c.poles[(size_t)k].z));
            return BRepBuilderAPI_MakeEdge(Handle(Geom_BezierCurve)(new Geom_BezierCurve(poles))).Edge();
        }

        // each row of the cross curves' poles (cubic Beziers) interpolated along the run at the mean chord lengths between
        // them, so the skin passes through every cross curve; OCC's ThruSections, which approximates, gave a run walked one
        // way twice its area. A closed run without corners is periodic, its last cross curve its first
        TopoDS_Face Skin(const std::vector<TopoDS_Edge> &cross, bool periodic) {
            std::vector<std::array<gp_Pnt, 4>> run;
            for (const TopoDS_Edge &e : cross) {
                double f, l;
                const Handle(Geom_BezierCurve) b = Handle(Geom_BezierCurve)::DownCast(BRep_Tool::Curve(e, f, l));
                run.push_back({b->Pole(1), b->Pole(2), b->Pole(3), b->Pole(4)});
            }
            const int n = (int)run.size() - (periodic ? 1 : 0);
            Handle(TColStd_HArray1OfReal) params = new TColStd_HArray1OfReal(1, (int)run.size());
            double at = 0.0;
            for (size_t i = 0; i < run.size(); ++i) {
                if (i > 0)
                    at += 0.5 * (run[i][0].Distance(run[i - 1][0]) + run[i][3].Distance(run[i - 1][3]));
                params->SetValue((int)i + 1, at);
            }
            std::array<Handle(Geom_BSplineCurve), 4> rows;
            for (size_t j = 0; j < 4; ++j) {
                Handle(TColgp_HArray1OfPnt) points = new TColgp_HArray1OfPnt(1, n);
                for (int i = 0; i < n; ++i)
                    points->SetValue(i + 1, run[(size_t)i][j]);
                GeomAPI_Interpolate fit(points, params, periodic, Precision::Confusion());
                fit.Perform();
                if (!fit.IsDone())
                    throw std::runtime_error("Blend: the cross curves could not be skinned");
                rows[j] = fit.Curve();
            }
            const Handle(Geom_BSplineCurve) &u = rows[0];
            TColgp_Array2OfPnt poles(1, u->NbPoles(), 1, 4);
            for (int i = 1; i <= u->NbPoles(); ++i)
                for (size_t j = 0; j < 4; ++j)
                    poles.SetValue(i, (int)j + 1, rows[j]->Pole(i));
            TColStd_Array1OfReal uKnots(1, u->NbKnots()), vKnots(1, 2);
            TColStd_Array1OfInteger uMults(1, u->NbKnots()), vMults(1, 2);
            u->Knots(uKnots);
            u->Multiplicities(uMults);
            vKnots.SetValue(1, 0.0);
            vKnots.SetValue(2, 1.0);
            vMults.SetValue(1, 4);
            vMults.SetValue(2, 4);
            const Handle(Geom_BSplineSurface) s = new Geom_BSplineSurface(poles, uKnots, vKnots, uMults, vMults, u->Degree(), 3, periodic, false);
            return BRepBuilderAPI_MakeFace(s, Precision::Confusion()).Face();
        }

        // the skin's normal on the side the first curve's face's normal is, where they meet, so that it thickens the way
        // that face does
        TopoDS_Face Oriented(TopoDS_Face skin, const BlendSide &side, const gp_Pnt &p) {
            if (side.supports.empty())
                return skin;
            const TopoDS_Face &support = *std::min_element(side.supports.begin(), side.supports.end(), [&](const TopoDS_Face &a, const TopoDS_Face &b) {
                return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), a).Value() <
                       BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), b).Value();
            });
            if (NormalNear(skin, p).Dot(NormalNear(support, p)) < 0.0)
                skin.Reverse();
            return skin;
        }

        TopoDS_Face TrimmedSupport(const TopoDS_Face &support, const TopoDS_Wire &curve, const gp_Pnt &behind, const std::string &call) {
            bool bounds = true;
            for (TopExp_Explorer c(curve, TopAbs_EDGE); c.More() && bounds; c.Next()) {
                bool found = false;
                for (TopExp_Explorer e(support, TopAbs_EDGE); e.More() && !found; e.Next())
                    found = e.Current().IsSame(c.Current());
                bounds = found;
            }
            if (bounds)
                return support;
            TopTools_ListOfShape arguments, tools;
            arguments.Append(support);
            for (TopExp_Explorer c(curve, TopAbs_EDGE); c.More(); c.Next())
                tools.Append(c.Current());
            BRepAlgoAPI_Splitter split;
            split.SetArguments(arguments);
            split.SetTools(tools);
            split.Build();
            GeomAPI_ProjectPointOnSurf on(behind, BRep_Tool::Surface(support));
            double u, v;
            on.LowerDistanceParameters(u, v);
            for (TopExp_Explorer f(split.Shape(), TopAbs_FACE); f.More(); f.Next())
                if (BRepClass_FaceClassifier(TopoDS::Face(f.Current()), gp_Pnt2d(u, v), Precision::Confusion()).State() == TopAbs_IN) {
                    CarryProperties(support, f.Current());
                    return TopoDS::Face(f.Current());
                }
            throw std::runtime_error(call + "(trim=): OCC could not trim the support along its curve");
        }

    }

    TopoDS_Shape BlendSurface(const BlendCall &c) {
        for (const BlendSide &side : c.sides)
            if (side.order == GeomAbs_G2)
                throw std::invalid_argument(c.call + ": curvature continuity is not available for a blend; OpenCASCADE's filling does not meet "
                                                     "it (use px.Tangent)");
        CheckSupports(c.sides[0], "the first curve", c.call);
        CheckSupports(c.sides[1], "the second curve", c.call);
        WirePath first(c.sides[0].curve), second(c.sides[1].curve);
        if (first.closed != second.closed)
            throw std::invalid_argument(c.call + ": the curves are both open or both closed");
        // the skin reaches 1e-7 of its size
        const double tol = BoundaryTol(OneOrCompound(std::vector<TopoDS_Shape>{first.wire, second.wire}), c.tol, 1e-6);
        const std::array<WirePath *, 2> paths{&first, &second};
        for (size_t k = 0; k < 2; ++k) {
            if (!c.sides[k].start)
                continue;
            if (!paths[k]->closed)
                throw std::invalid_argument(c.call + "(starts=): a start is for a closed curve");
            const std::optional<double> u = paths[k]->FractionOf(*c.sides[k].start, tol);
            if (!u)
                throw std::invalid_argument(c.call + "(starts=): the point " + PointText3(*c.sides[k].start) + " is not on the " +
                                            (k == 0 ? "first" : "second") + " curve");
            paths[k]->StartAt(*u);
        }
        // a closed first curve with corners starts at one, wherever its wire starts; the second then at its corner nearest
        // there, corner meets corner; else, with as many vertices on each and the first starting at a corner (any vertex
        // with px3.Vertices), at its vertex nearest there: vertex meets vertex; a smooth curve's seam is no corner, so
        // circles keep the nearest point
        if (first.closed && !c.sides[0].start)
            if (const std::vector<double> corners = first.Corners(); !corners.empty())
                first.StartAt(first.Fraction(corners.front()));
        if (first.closed && !c.sides[1].start) {
            second.StartAt(*second.FractionOf(first.Point(0.0), INFINITY));
            const std::vector<double> corners = first.Corners();
            const bool atCorner = !corners.empty() && corners.front() == 0.0;
            const std::optional<double> corner = second.CornerNearest(first.Point(0.0));
            if (c.coupling != Coupling::Vertices && atCorner && corner)
                second.StartAt(*corner);
            else if ((c.coupling == Coupling::Vertices || (c.coupling == Coupling::Auto && atCorner)) &&
                     first.VertexCount() == second.VertexCount() && first.StartsAtVertex())
                second.StartAt(second.VertexNearest(first.Point(0.0)));
        }
        if (c.sides[0].reverse || c.sides[1].reverse) {
            for (size_t k = 0; k < 2; ++k)
                if (c.sides[k].reverse.value_or(false))
                    paths[k]->Turn();
        } else if (SecondTurned(first, second)) {
            second.Turn();
        }
        const auto varies = [](const BlendSide &side) {
            return std::any_of(side.tensions.begin(), side.tensions.end(), [&](const gp_Pnt2d &t) { return t.Y() != side.tensions.front().Y(); });
        };
        const int intervals = varies(c.sides[0]) || varies(c.sides[1]) ? 320 : 160;
        const std::vector<std::pair<double, double>> stations = Stations(first, second, c.coupling, intervals, c.call);
        const std::vector<double> corners0 = first.Corners(), corners1 = second.Corners();
        std::vector<bool> corner;
        for (const auto &[s0, s1] : stations)
            corner.push_back(std::find(corners0.begin(), corners0.end(), s0) != corners0.end() ||
                             std::find(corners1.begin(), corners1.end(), s1) != corners1.end());
        const Handle(Law_Interpol) tension0 = TensionLaw(c.sides[0].tensions, first.closed);
        const Handle(Law_Interpol) tension1 = TensionLaw(c.sides[1].tensions, second.closed);
        std::vector<TopoDS_Edge> cross;
        for (size_t k = 0; k < stations.size(); ++k) {
            const auto [s0, s1] = stations[k];
            const gp_Pnt p0 = first.Point(s0), p1 = second.Point(s1);
            const gp_Vec chord(p0, p1);
            if (chord.Magnitude() <= tol)
                throw std::invalid_argument(c.call + ": the curves meet at " + PointText3(p0) + "; a blend needs a gap between them");
            const gp_Vec d0 = Leaving(first, c.sides[0], s0, p0, chord, tol, c.call);
            const gp_Vec d1 = -Leaving(second, c.sides[1], s1, p1, -chord, tol, c.call);
            cross.push_back(CrossCurve(p0, d0, p1, d1, tension0->Value(first.Fraction(s0)), tension1->Value(second.Fraction(s1))));
        }
        if (first.closed)
            cross.back() = cross.front();
        std::vector<TopoDS_Shape> faces;
        const bool periodic = first.closed && std::none_of(corner.begin(), corner.end(), [](bool c) { return c; });
        for (const std::vector<TopoDS_Edge> &run : Runs(cross, corner, first.closed))
            faces.push_back(Oriented(Skin(run, periodic), c.sides[0], BRep_Tool::Pnt(TopExp::FirstVertex(run.front(), true))));
        std::vector<FillCheck> checks;
        for (size_t k = 0; k < 2; ++k) {
            const BlendSide &side = c.sides[k];
            const bool tangent = !side.supports.empty() && side.order != GeomAbs_C0;
            for (size_t f = 0; f < (tangent ? side.supports.size() : 1); ++f) {
                FillCheck check{{}, tangent ? std::optional(side.supports[f]) : std::nullopt, k == 0 ? "the first curve" : "the second curve"};
                for (TopExp_Explorer e(side.curve, TopAbs_EDGE); e.More(); e.Next())
                    if (!tangent || side.supports.size() == 1 || Bounds(side.supports[f], TopoDS::Edge(e.Current())))
                        check.edges.push_back(TopoDS::Edge(e.Current()));
                checks.push_back(check);
            }
        }
        WarnMisses(OneOrCompound(faces), checks, tol, c.call);
        for (size_t k = 0; k < 2; ++k) {
            const BlendSide &side = c.sides[k];
            if (!side.trim || side.supports.empty())
                continue;
            const auto [m0, m1] = stations[stations.size() / 2];
            const double s = k == 0 ? m0 : m1;
            const gp_Pnt p = paths[k]->Point(s), other = paths[1 - k]->Point(k == 0 ? m1 : m0);
            const gp_Vec away = Leaving(*paths[k], side, s, p, gp_Vec(p, other), tol, c.call);
            faces.push_back(TrimmedSupport(side.supports.front(), side.curve, p.Translated(-away.Normalized() * (0.01 * paths[k]->length)),
                                           c.call));
        }
        return faces.size() > 1 ? SewnFaces(faces, tol) : faces.front();
    }

}
