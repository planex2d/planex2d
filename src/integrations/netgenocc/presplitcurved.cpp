// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <BRepAdaptor_Surface.hxx>
#include <BRepLib.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomProjLib.hxx>
#include <Geom_Curve.hxx>
#include <Geom_ElementarySurface.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_DataMapOfShapeShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

#include "planex/boolean/snap.hpp"
#include "planex/core/config.hpp"
#include "planex/curves/edge.hpp"
#include "planex/curves/spline.hpp"
#include "planex/integrations/netgenocc/fixededges.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"
#include "planex/integrations/netgenocc/onanalytic.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"
#include "planex/integrations/netgenocc/stack.hpp"
#include "planex/shape/shape.hpp"
#include "planex/shape/shapeops.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        // halvings of a bracket: below a double's resolution of it
        constexpr int halvings = 60;

        constexpr double turn = 2.0 * std::numbers::pi;

        Vertex VertexOf(const gp_Pnt2d &p) { return {p.X(), p.Y()}; }

        // the face holds e both ways: OCC's IsClosed asks only whether e has two curves on the surface, which an edge along the
        // seam line may have where the face holds it once (an outline drawn up to the seam line)
        bool IsOwnSeam(const TopoDS_Edge &e, const TopoDS_Face &face) {
            int held = 0;
            for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next())
                held += x.Current().IsSame(e) ? 1 : 0;
            return held > 1;
        }

        std::nullopt_t Refused(const char *why) {
            PreSplitCounted().why = why;
            return std::nullopt;
        }

        // a curve on the surface in planex 2D, running as the curve does: a line exact, else OCC's B-spline of it
        // one Newton step from t towards p's foot on c: p lies a rounding off the curve near c(t)
        double ParameterNear(const Handle(Geom_Curve) &c, double t, const gp_Pnt &p) {
            gp_Pnt at;
            gp_Vec d;
            c->D1(t, at, d);
            return t + gp_Vec(at, p).Dot(d) / d.SquareMagnitude();
        }

        std::vector<Edge> Edges2d(const Handle(Geom2d_Curve) &c, double f, double l) {
            std::vector<Edge> out;
            if (Geom2dAdaptor_Curve(c).GetType() == GeomAbs_Line) {
                out.emplace_back(Line(VertexOf(c->Value(f)), VertexOf(c->Value(l))));
                return out;
            }
            const Handle(Geom2d_BSplineCurve) bs = Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(c, f, l));
            for (const Spline &s : Spline::FromCurve(CurveOf(bs)))
                out.emplace_back(s);
            return out;
        }

        Shape Rectangle(double u0, double u1, double v0, double v1) {
            Wire w;
            w.Add(Line({u0, v0}, {u1, v0}));
            w.Add(Line({u1, v0}, {u1, v1}));
            w.Add(Line({u1, v1}, {u0, v1}));
            w.Add(Line({u0, v1}, {u0, v0}));
            return Shape(std::move(w), nullptr);
        }

        std::string WhereOn(const BRepAdaptor_Surface &s) {
            if (!IsRevolutionSurface(s))
                return " on a free-form surface";
            const gp_Ax1 axis = RevolutionAxis(s);
            return " on the surface round the axis through " + PointText(axis.Location()) + " along " + PointText(gp_Pnt(axis.Direction().XYZ()));
        }

        // the parts' faces on one cylinder, cone, sphere or torus in the first one's (u, v): each face's outline from its edges' curves on
        // it, its edges tagged (FixedEdges), laid into one turn [w, w + turn] and cut at the seam line u = w; glued in planex,
        // each glued edge becomes one OCC edge: a trimmed copy of the OCC edge it runs along (its curve on the surface added:
        // the parts' own stay as they are), or a stretch of the seam line, which the pieces on its two sides share with a curve
        // each, as OCC's seams are made. A corner on the seam line at u = w + turn is its twin at u = w; a pole (a sphere's, a
        // cone's apex) is a line in (u, v), its stretches edges of no length. The pieces then take the parts' fixed edges and
        // corners as on a plane
        class CurvedSplit {
            private:
                const std::vector<TopoDS_Shape> &parts;
                const std::vector<AncestorMaps> &ancestors;
                const FacesOfParts &faces;
                const std::vector<std::optional<UVMap>> &maps;
                const CurvesOfParts &curves;
                std::vector<Wire> curveWires;
                double q;
                BRepAdaptor_Surface surface;
                TopLoc_Location location;
                Handle(Geom_Surface) geom;
                Handle(Geom_Surface) turned;
                double tol;
                double w = 0.0;
                double toTurned = 0.0;
                FixedEdges book;
                bool revolution, periodicU, periodicV;
                double turnU, turnV, wV;
                std::vector<Handle(Geom2d_Curve)> onBase;
                std::vector<size_t> outlineOf;
                std::vector<Vertex> atSeamLine, atSeamLineV;
                std::vector<double> poles;
                std::map<std::pair<double, double>, TopoDS_Vertex> corners;
                std::map<std::pair<double, double>, TopoDS_Edge> seamAt, seamAtV;
                TopTools_IndexedMapOfShape readCorners;
                std::vector<std::vector<Vertex>> readAt;
                TopTools_DataMapOfShapeInteger madeFrom;
                BRep_Builder builder;
                // a piece on a part's own curve and the corners made for its ends
                struct OnOwnCurve {
                    TopoDS_Edge edge;
                    Handle(Geom_Curve) curve;
                    TopoDS_Vertex start, end;
                };
                std::vector<OnOwnCurve> onOwnCurves;

                // a face off the surface holds e, or an edge that no face on it holds has one of e's corners; never a face's
                // own seam, nor an edge of no length at a pole (the pole is a fixed corner through the edges that end there)
                bool IsFixed(const TopoDS_Edge &e, const TopoDS_Face &face, const TopTools_IndexedDataMapOfShapeListOfShape &facesOf,
                             const TopTools_MapOfShape &mine, const TopTools_IndexedDataMapOfShapeListOfShape &edgesOf) const {
                    if (IsOwnSeam(e, face) || BRep_Tool::Degenerated(e))
                        return false;
                    for (const TopoDS_Shape &f : facesOf.FindFromKey(e))
                        if (!mine.Contains(f))
                            return true;
                    for (TopoDS_Iterator v(e); v.More(); v.Next())
                        for (const TopoDS_Shape &x : edgesOf.FindFromKey(v.Value())) {
                            bool on = false;
                            for (const TopoDS_Shape &f : facesOf.FindFromKey(x))
                                on = on || mine.Contains(f);
                            if (!on)
                                return true;
                        }
                    return false;
                }

                // a face without a map is a free-form face lying on the analytic surface: its edges' curves there, at their own
                // parameter
                std::optional<Wire> OutlineOf(size_t part, const TopoDS_Face &face, const std::optional<UVMap> &map, const TopTools_IndexedDataMapOfShapeListOfShape &facesOf,
                                              const TopTools_MapOfShape &mine, const TopTools_IndexedDataMapOfShapeListOfShape &edgesOf) {
                    Wire outline;
                    std::vector<TopoDS_Edge> edges;
                    std::vector<bool> isFixed, projected;
                    std::vector<size_t> useOf;
                    std::vector<std::pair<TopoDS_Vertex, TopoDS_Vertex>> cornersOf;
                    for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) {
                        const TopoDS_Edge &e = TopoDS::Edge(x.Current());
                        double f, l;
                        Handle(Geom2d_Curve) own = BRep_Tool::CurveOnSurface(e, face, f, l);
                        const bool isProjected = own.IsNull() || !map;
                        if (own.IsNull() && map) {
                            const Handle(Geom_Curve) c3 = BRep_Tool::Curve(e, f, l);
                            if (c3.IsNull())
                                return Refused("an edge without a 3D curve");
                            own = GeomProjLib::Curve2d(c3, f, l, BRepAdaptor_Surface(face, false).Surface().Surface());
                            if (own.IsNull())
                                return Refused("an edge whose curve does not project onto the surface");
                        }
                        const Handle(Geom2d_Curve) c = map ? map->Mapped(own, f, l) : OnAnalytic(e, face);
                        if (c.IsNull())
                            return Refused("an edge of a free-form face with no curve on the surface within its tolerance");
                        if (BRep_Tool::Degenerated(e))
                            poles.push_back(c->Value(f).Y());
                        const TopoDS_Edge forward = TopoDS::Edge(e.Oriented(TopAbs_FORWARD));
                        if ((size_t)book.sources.Add(forward) > onBase.size())
                            onBase.push_back(c);
                        const bool fixed = IsFixed(forward, face, facesOf, mine, edgesOf);
                        const size_t from = outline.Size(), use = useOf.empty() ? 0 : useOf.back() + 1;
                        for (Edge &p : Edges2d(c, f, l)) {
                            outline.Add(std::move(p));
                            edges.push_back(forward);
                            isFixed.push_back(fixed);
                            projected.push_back(isProjected);
                            useOf.push_back(use);
                            cornersOf.emplace_back();
                        }
                        TopExp::Vertices(forward, cornersOf[from].first, cornersOf.back().second);
                    }
                    AlignProjected(outline, edges, useOf, projected);
                    for (size_t j = 0; j < outline.Size(); ++j) {
                        if (!cornersOf[j].first.IsNull())
                            Wire::MoveEnd(outline[j], false, ReadCorner(cornersOf[j].first, StartOf(outline[j])));
                        if (!cornersOf[j].second.IsNull())
                            Wire::MoveEnd(outline[j], true, ReadCorner(cornersOf[j].second, EndOf(outline[j])));
                    }
                    book.Tag(part, outline, edges, isFixed);
                    Wire cleaned = InitialClean(outline);
                    // an outline that does not close is dropped by the cleanup: empty, its turn would be -inf
                    if (cleaned.Size() == 0)
                        return Refused("a face whose outline does not close on the surface");
                    return cleaned;
                }

                struct CurveRead {
                    Handle(Geom2d_Curve) c;
                    std::vector<Edge> pieces;
                };

                // a curve that has its own on the first face (a cut traced in that face's (u, v)) keeps it: fitted again from
                // its 3D curve it would be a second approximation. Read on its own, side by side with the others: none where
                // it is not on the surface; the surface's adaptor its own (one on a free-form surface caches as it evaluates)
                std::optional<CurveRead> ReadCurve(const TopoDS_Edge &edge) const {
                    const TopoDS_Edge forward = TopoDS::Edge(edge.Oriented(TopAbs_FORWARD));
                    double f, l, ownF, ownL;
                    BRep_Tool::Range(forward, f, l);
                    Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(forward, faces.front().second, ownF, ownL);
                    if (c.IsNull())
                        c = CurveOnAnalytic(forward, BRepAdaptor_Surface(surface.Face(), false), std::max(tol, BRep_Tool::Tolerance(forward)));
                    if (c.IsNull())
                        return std::nullopt;
                    return CurveRead{c, Edges2d(c, f, l)};
                }

                std::optional<Wire> CurveOf(size_t part, const TopoDS_Edge &edge, std::optional<CurveRead> read) {
                    if (!read)
                        return Refused("a curve not on the surface within its tolerance");
                    const TopoDS_Edge forward = TopoDS::Edge(edge.Oriented(TopAbs_FORWARD));
                    if ((size_t)book.sources.Add(forward) > onBase.size())
                        onBase.push_back(read->c);
                    Wire w;
                    for (Edge &p : read->pieces)
                        w.Add(std::move(p));
                    if (w.Size() == 0)
                        return Refused("a curve of no length on the surface");
                    TopoDS_Vertex a, b;
                    TopExp::Vertices(forward, a, b);
                    Wire::MoveEnd(w[0], false, ReadCorner(a, StartOf(w[0])));
                    Wire::MoveEnd(w[w.Size() - 1], true, ReadCorner(b, EndOf(w[w.Size() - 1])));
                    book.Tag(part, w, std::vector<TopoDS_Edge>(w.Size(), forward), std::vector<bool>(w.Size(), true));
                    return w;
                }

                Handle(Geom2d_Curve) OnAnalytic(const TopoDS_Edge &e, const TopoDS_Face &face) const {
                    return BRep_Tool::Degenerated(e) ? PoleCurveOnAnalytic(e, face, surface) : CurveOnAnalytic(e, surface, BRep_Tool::Tolerance(e));
                }

                // ends this close in (u, v) meet: far below a corner's distance to another, and to its twin a turn away
                double Meets() const { return 1e-6 * std::max({turnU, turnV, 1.0}); }

                // where corner v was read before within Meets (a free-form face's curves end at a corner only within their
                // precision), else p
                Vertex ReadCorner(const TopoDS_Vertex &v, const Vertex &p) {
                    const size_t k = (size_t)readCorners.Add(v) - 1;
                    if (k == readAt.size())
                        readAt.emplace_back();
                    for (const Vertex &r : readAt[k])
                        if (r.IsClose(p, Meets()))
                            return r;
                    readAt[k].push_back(p);
                    return p;
                }

                // an edge's curve projected onto the surface (an edge another part's step gave this face has none on it) may lie
                // whole turns off: such edges moved one after another by the whole turns that put them on the edges placed
                // already (the face's own curves first, then the edges moved), the closest fit first
                // useOf: the edge's turn in the face's list, each piece's (a seam's two uses may follow each other)
                void AlignProjected(Wire &outline, const std::vector<TopoDS_Edge> &edges, const std::vector<size_t> &useOf, const std::vector<bool> &projected) const {
                    std::vector<Vertex> ends;
                    std::vector<std::pair<size_t, size_t>> runs;
                    for (size_t j = 0; j < outline.Size();) {
                        size_t k = j + 1;
                        while (k < outline.Size() && useOf[k] == useOf[j])
                            ++k;
                        if (projected[j])
                            runs.emplace_back(j, k);
                        else
                            for (size_t i = j; i < k; ++i) {
                                ends.push_back(StartOf(outline[i]));
                                ends.push_back(EndOf(outline[i]));
                            }
                        j = k;
                    }
                    // a face whose curves are all projected (a free-form face on the analytic surface) keeps its first edge where it is;
                    // the two runs of its own seam, projected alike, lie a turn apart
                    std::vector<std::pair<TopoDS_Edge, Vertex>> placed;
                    if (ends.empty() && !runs.empty()) {
                        for (size_t i = runs.front().first; i < runs.front().second; ++i) {
                            ends.push_back(StartOf(outline[i]));
                            ends.push_back(EndOf(outline[i]));
                        }
                        placed.emplace_back(edges[runs.front().first], StartOf(outline[runs.front().first]));
                        runs.erase(runs.begin());
                    }
                    const auto Gap = [&](const Vertex &p) {
                        double d = std::numeric_limits<double>::infinity();
                        for (const Vertex &q : ends)
                            d = std::min(d, Norm(q - p));
                        return d;
                    };
                    const int turnsU = periodicU ? 2 : 0, turnsV = periodicV ? 2 : 0;
                    // an end on a placed edge first (the other end may meet an edge not placed yet), then the ends' gaps together
                    const double meets = Meets();
                    const auto IsCloser = [&](double end, double both, double bestEnd, double bestBoth) {
                        return end <= meets ? bestEnd > meets || both < bestBoth : bestEnd > meets && end < bestEnd;
                    };
                    const auto IsOnTwin = [&](const TopoDS_Edge &e, const Vertex &start) {
                        return std::ranges::any_of(placed, [&](const auto &p) { return p.first.IsSame(e) && p.second.IsClose(start, meets); });
                    };
                    while (!runs.empty() && !ends.empty()) {
                        size_t chosen = 0;
                        Vertex best;
                        double bestEnd = std::numeric_limits<double>::infinity(), bestBoth = bestEnd;
                        for (size_t r = 0; r < runs.size(); ++r) {
                            const Vertex a = StartOf(outline[runs[r].first]), b = EndOf(outline[runs[r].second - 1]);
                            for (int ku = -turnsU; ku <= turnsU; ++ku)
                                for (int kv = -turnsV; kv <= turnsV; ++kv) {
                                    const Vertex d{turnU * ku, turnV * kv};
                                    const double ga = Gap(a + d), gb = Gap(b + d);
                                    if (!IsOnTwin(edges[runs[r].first], a + d) && IsCloser(std::min(ga, gb), ga + gb, bestEnd, bestBoth)) {
                                        bestEnd = std::min(ga, gb);
                                        bestBoth = ga + gb;
                                        best = d;
                                        chosen = r;
                                    }
                                }
                        }
                        for (size_t i = runs[chosen].first; i < runs[chosen].second; ++i) {
                            std::visit([&](auto &x) { x.Translate(best); }, outline[i]);
                            ends.push_back(StartOf(outline[i]));
                            ends.push_back(EndOf(outline[i]));
                        }
                        placed.emplace_back(edges[runs[chosen].first], StartOf(outline[runs[chosen].first]));
                        runs.erase(runs.begin() + (long)chosen);
                    }
                }

                // the seam of a face that goes round the axis, so that the pieces keep it where the parts' faces have it (the faces
                // that only cross it are cut there, as OCC splits a face at its seam); without one the middle of the widest gap
                // between the faces, cutting none of them; faces that leave no gap meet at a line, the seam line there
                void ChooseSeamLine(const std::vector<Wire> &outlines) {
                    if (!revolution)
                        return;
                    std::vector<std::pair<double, double>> spans;
                    for (const Wire &o : outlines) {
                        const BBox box = o.Box();
                        const double start = box.x0 - turn * std::floor(box.x0 / turn);
                        if (box.x1 - box.x0 >= turn * (1.0 - 1e-9)) {
                            w = start;
                            return;
                        }
                        spans.emplace_back(start, start + box.x1 - box.x0);
                    }
                    std::sort(spans.begin(), spans.end());
                    double reach = spans.front().second, widest = 0.0;
                    for (size_t k = 1; k <= spans.size(); ++k) {
                        const double next = k < spans.size() ? spans[k].first : spans.front().first + turn;
                        if (next - reach > widest) {
                            widest = next - reach;
                            w = reach + 0.5 * widest;
                        }
                        if (k < spans.size())
                            reach = std::max(reach, spans[k].second);
                    }
                    if (widest <= 1e-9 * turn)
                        w = spans.front().first;
                }

                // the pieces lie on the surface turned about its axis so that its u = 0 is the seam line: their u in [0, turn], as
                // OCC's faces on a cylinder or a cone are (its intersections go wrong past a turn); a left-handed frame (a mirrored
                // part) counts u the other way
                void TurnToSeamLine() {
                    if (!revolution) {
                        turned = geom;
                        return;
                    }
                    const Handle(Geom_ElementarySurface) e = Handle(Geom_ElementarySurface)::DownCast(geom);
                    turned = Handle(Geom_Surface)::DownCast(geom->Rotated(e->Axis(), e->Position().Direct() ? w : -w));
                    toTurned = w;
                }

                // the whole periods that bring an outline in the box to start in [w, w + turnU) in u and, where v goes round too (a
                // torus, a free-form surface closed in v), in [wV, wV + turnV): that seam the surface's own, as no turn of the
                // surface moves it (a free-form surface keeps its own seam in u too)
                Vertex TurnsInto(const BBox &box) const {
                    return {periodicU ? -turnU * std::floor((box.x0 - w) / turnU + 1e-9) : 0.0,
                            periodicV ? -turnV * std::floor((box.y0 - wV) / turnV + 1e-9) : 0.0};
                }

                bool IsPastTurn(double u) const { return periodicU && u > w + turnU + 1e-9 * turnU; }
                bool IsPastTurnV(double v) const { return periodicV && v > wV + turnV + 1e-9 * turnV; }

                // a curve laid into the turn as InTurn lays an outline: its edges split wherever they cross a seam line x = from +
                // k turn (or y), the point put on the line, each piece moved by the whole turns that bring its middle into
                // [from, from + turn) (a cut round a cylinder, a circle about a sphere's axis, a cut round a torus once or more
                // either way, fuzz seeds 71, 96, 116); 64 samples an edge find each crossing of a curve that turns at most a few
                // times across it
                static void CutAtSeams(Wire &c, bool isU, double from, double turn, double tol) {
                    constexpr int samples = 64;
                    const auto turnOf = [&](const Vertex &p) { return std::floor(((isU ? p.x : p.y) - from) / turn); };
                    std::vector<std::vector<Vertex>> points(c.Size());
                    for (size_t k = 0; k < c.Size(); ++k)
                        std::visit(
                            [&](const auto &e) {
                                const auto f = [&](double t) { return turnOf(e.PointAtFraction(t)); };
                                for (int i = 0; i < samples; ++i) {
                                    double lo = (double)i / samples, hi = (double)(i + 1) / samples;
                                    const double before = f(lo), after = f(hi);
                                    if (before == after)
                                        continue;
                                    const double at = from + turn * std::max(before, after);
                                    const auto isPast = [&](double t) { const Vertex p = e.PointAtFraction(t); return (isU ? p.x : p.y) > at; };
                                    const bool isLoPast = isPast(lo);
                                    for (int h = 0; h < halvings; ++h) {
                                        const double mid = 0.5 * (lo + hi);
                                        (isPast(mid) == isLoPast ? lo : hi) = mid;
                                    }
                                    Vertex x = e.PointAtFraction(0.5 * (lo + hi));
                                    (isU ? x.x : x.y) = at;
                                    points[k].push_back(x);
                                }
                            },
                            c[k]);
                    // Wire::SplitAt leaves splines whole, and a cut is a spline unless it runs along a line of the surface
                    Wire cut(c.Axes());
                    for (size_t k = 0; k < c.Size(); ++k)
                        std::visit(
                            [&](const auto &e) {
                                using E = std::decay_t<decltype(e)>;
                                if constexpr (IsCircle<E>) {
                                    cut.Add(Edge(e));
                                } else {
                                    SplitPoints pts;
                                    for (const Vertex &p : points[k])
                                        if constexpr (std::is_same_v<E, Spline>)
                                            pts.Add(e.Param(p, tol), p);
                                        else
                                            pts.Add(e.Param(p), p);
                                    for (E &piece : Split(e, pts, tol)) {
                                        const double back = -turn * turnOf(piece.MidPoint());
                                        piece.Translate(isU ? Vertex{back, 0.0} : Vertex{0.0, back});
                                        cut.Add(Edge(std::move(piece)));
                                    }
                                }
                            },
                            c[k]);
                    c = std::move(cut);
                }

                static Shape CutAtTurn(const Shape &region, const Shape &near, const Shape &far, const Vertex &back) {
                    ShapeList inNear, inFar;
                    inNear.push_back(region);
                    inNear.push_back(near);
                    inFar.push_back(region);
                    inFar.push_back(far);
                    Shape beyond = Intersect(inFar);
                    beyond.Translate(back);
                    ShapeList both;
                    both.push_back(Intersect(inNear));
                    both.push_back(beyond);
                    return Unify(both);
                }

                Shape InTurn(Wire outline, const Vertex &shift) const {
                    Shape region(std::move(outline), nullptr);
                    region.Translate(shift);
                    BBox box = region.Edges().Box();
                    if (IsPastTurn(box.x1)) {
                        region = CutAtTurn(region, Rectangle(w, w + turnU, box.y0 - 1.0, box.y1 + 1.0),
                                           Rectangle(w + turnU, w + 2.0 * turnU, box.y0 - 1.0, box.y1 + 1.0), Vertex{-turnU, 0.0});
                        box = region.Edges().Box();
                    }
                    if (IsPastTurnV(box.y1))
                        region = CutAtTurn(region, Rectangle(box.x0 - 1.0, box.x1 + 1.0, wV, wV + turnV),
                                           Rectangle(box.x0 - 1.0, box.x1 + 1.0, wV + turnV, wV + 2.0 * turnV), Vertex{0.0, -turnV});
                    return region;
                }

                // a point of an outline where InTurn puts it, as InTurn computes it
                Vertex InTurnPoint(const Vertex &p, const Vertex &shift) const {
                    Vertex near = p + shift;
                    if (IsPastTurn(near.x))
                        near = near + Vertex{-turnU, 0.0};
                    if (IsPastTurnV(near.y))
                        near = near + Vertex{0.0, -turnV};
                    return near;
                }

                bool IsOnSeamLine(const Vertex &p) const {
                    return periodicU && (std::abs(p.x - w) <= 1e-9 * turnU || std::abs(p.x - w - turnU) <= 1e-9 * turnU);
                }
                bool IsOnSeamLineV(const Vertex &p) const {
                    return periodicV && (std::abs(p.y - wV) <= 1e-9 * turnV || std::abs(p.y - wV - turnV) <= 1e-9 * turnV);
                }

                // the v of the pole line p lies on (a sphere's pole, a cone's apex: a line in (u, v), one point)
                std::optional<double> PoleAt(const Vertex &p) const {
                    for (double v : poles)
                        if (std::abs(p.y - v) <= 1e-9 * (1.0 + std::abs(v)))
                            return v;
                    return std::nullopt;
                }

                // a corner where the glued pieces have it once: on a pole line the pole, on a seam line its twin at u = w and v = 0
                Vertex Canonical(const Vertex &p) const {
                    if (const std::optional<double> v = PoleAt(p))
                        return {w, *v};
                    return TwinV(Twin(p));
                }

                // a corner on the seam line (at u = w or w + turn) is the glued pieces' corner at u = w, the nearest within q
                Vertex Twin(const Vertex &p) const {
                    if (!IsOnSeamLine(p))
                        return p;
                    const Vertex *best = nullptr;
                    for (const Vertex &s : atSeamLine)
                        if (std::abs(s.y - p.y) <= q && (!best || std::abs(s.y - p.y) < std::abs(best->y - p.y)))
                            best = &s;
                    return best ? *best : p;
                }

                // a corner on a torus' seam line in v (at v = 0 or turn) is the glued pieces' corner at v = 0, the nearest within q
                Vertex TwinV(const Vertex &p) const {
                    if (!IsOnSeamLineV(p))
                        return p;
                    const Vertex *best = nullptr;
                    for (const Vertex &s : atSeamLineV)
                        if (std::abs(s.x - p.x) <= q && (!best || std::abs(s.x - p.x) < std::abs(best->x - p.x)))
                            best = &s;
                    return best ? *best : p;
                }

                // a fixed edge's end where the glued pieces have it: on the seam line its twin, else their corner within rounding
                // (the turn's Booleans may move a corner by a rounding)
                Vertex GluedCorner(const Vertex &p, const Wire &glued) const {
                    if (PoleAt(p) || IsOnSeamLine(p) || IsOnSeamLineV(p))
                        return Canonical(p);
                    const double t = glued.Tol();
                    for (const Edge &e : glued)
                        for (const Vertex &c : {StartOf(e), EndOf(e)})
                            if (c.IsClose(p, t))
                                return c;
                    return p;
                }

                TopoDS_Vertex CornerAt(const Vertex &p) {
                    if (const auto it = corners.find({p.x, p.y}); it != corners.end())
                        return it->second;
                    TopoDS_Vertex v;
                    builder.MakeVertex(v, surface.Value(p.x, p.y), tol);
                    corners.emplace(std::pair{p.x, p.y}, v);
                    return v;
                }

                // a stretch of the seam line, x from a to b: the face beyond it (u near w + turn) runs it up, the one before it down;
                // its two sides one edge, found by their ends paired across this seam line only (paired across both, a stretch to
                // a torus' far v would end where it starts)
                std::pair<TopoDS_Edge, bool> SeamPiece(const Edge &x, const Vertex &a, const Vertex &b) {
                    const std::pair<double, double> key = std::minmax(Twin(StartOf(x)).y, Twin(EndOf(x)).y), range = std::minmax(StartOf(x).y, EndOf(x).y);
                    const bool down = StartOf(x).y > EndOf(x).y;
                    if (const auto it = seamAt.find(key); it != seamAt.end())
                        return {it->second, down};
                    TopoDS_Edge e;
                    builder.MakeEdge(e, turned->UIso(w - toTurned), location, tol);
                    builder.UpdateEdge(e, new Geom2d_Line(gp_Pnt2d(w - toTurned + turnU, 0.0), gp::DY2d()), new Geom2d_Line(gp_Pnt2d(w - toTurned, 0.0), gp::DY2d()),
                                       turned, location, tol);
                    const TopoDS_Vertex lo = CornerAt(down ? b : a), hi = CornerAt(down ? a : b);
                    builder.Add(e, lo.Oriented(TopAbs_FORWARD));
                    builder.Add(e, hi.Oriented(TopAbs_REVERSED));
                    builder.Range(e, range.first, range.second);
                    builder.UpdateVertex(TopoDS::Vertex(lo.Oriented(TopAbs_FORWARD)), range.first, e, tol);
                    builder.UpdateVertex(TopoDS::Vertex(hi.Oriented(TopAbs_REVERSED)), range.second, e, tol);
                    seamAt.emplace(key, e);
                    return {e, down};
                }

                // a stretch of a torus' seam line in v, x from a to b: the face above it (v near 0) runs it along u, the one below
                // it (v near turn) back
                std::pair<TopoDS_Edge, bool> SeamPieceV(const Edge &x, const Vertex &a, const Vertex &b) {
                    const std::pair<double, double> key = std::minmax(TwinV(StartOf(x)).x, TwinV(EndOf(x)).x);
                    const bool back = StartOf(x).x > EndOf(x).x;
                    if (const auto it = seamAtV.find(key); it != seamAtV.end())
                        return {it->second, back};
                    const double lo = std::min(StartOf(x).x, EndOf(x).x) - toTurned, hi = std::max(StartOf(x).x, EndOf(x).x) - toTurned;
                    TopoDS_Edge e;
                    builder.MakeEdge(e, turned->VIso(wV), location, tol);
                    builder.UpdateEdge(e, new Geom2d_Line(gp_Pnt2d(0.0, wV), gp::DX2d()), new Geom2d_Line(gp_Pnt2d(0.0, wV + turnV), gp::DX2d()), turned,
                                       location, tol);
                    const TopoDS_Vertex first = CornerAt(back ? b : a), last = CornerAt(back ? a : b);
                    builder.Add(e, first.Oriented(TopAbs_FORWARD));
                    builder.Add(e, last.Oriented(TopAbs_REVERSED));
                    builder.Range(e, lo, hi);
                    builder.UpdateVertex(TopoDS::Vertex(first.Oriented(TopAbs_FORWARD)), lo, e, tol);
                    builder.UpdateVertex(TopoDS::Vertex(last.Oriented(TopAbs_REVERSED)), hi, e, tol);
                    seamAtV.emplace(key, e);
                    return {e, back};
                }

                // a stretch of a pole line: an edge of no length at the pole, its curve in (u, v) only
                std::pair<TopoDS_Edge, bool> PolePiece(const Edge &x, const Vertex &pole) {
                    const double ua = StartOf(x).x, ub = EndOf(x).x;
                    TopoDS_Edge e;
                    builder.MakeEdge(e);
                    builder.UpdateEdge(e, new Geom2d_Line(gp_Pnt2d(0.0, pole.y), gp::DX2d()), turned, location, tol);
                    builder.Degenerated(e, true);
                    const TopoDS_Vertex v = CornerAt(pole);
                    builder.Add(e, v.Oriented(TopAbs_FORWARD));
                    builder.Add(e, v.Oriented(TopAbs_REVERSED));
                    builder.Range(e, std::min(ua, ub) - toTurned, std::max(ua, ub) - toTurned);
                    return {e, ua > ub};
                }

                // source k's curve on the turned surface, moved by whole turns so that its point at parameter t lies near near
                Handle(Geom2d_Curve) CurveOnTurned(size_t k, double t, const Vertex &near) const {
                    const Handle(Geom2d_Curve) &on = onBase[k];
                    const gp_Pnt2d at = on->Value(t);
                    const double su = periodicU ? turnU * std::round((near.x - at.X()) / turnU) : 0.0;
                    const double sv = periodicV ? turnV * std::round((near.y - at.Y()) / turnV) : 0.0;
                    return Handle(Geom2d_Curve)::DownCast(on->Translated(gp_Vec2d(su - toTurned, sv)));
                }

                bool IsAlongCurve(const Handle(Geom_Curve) &c, double t, const Edge &x) const {
                    const Vertex m = MidPointOf(x);
                    const Vertex d = std::visit([](const auto &y) { return y.TangentAtFraction(0.5); }, x);
                    gp_Pnt p, q;
                    gp_Vec du, dv, dc;
                    surface.D1(m.x, m.y, p, du, dv);
                    c->D1(t, q, dc);
                    return (du * d.x + dv * d.y).Dot(dc) > 0.0;
                }

                // a closed piece: the whole curve, from its start
                std::optional<CurveRange> RangeOf(const Handle(Geom_Curve) &c, double f, double l, double tolerance, const Vertex &a, const Vertex &b,
                                                  const Edge &x) const {
                    const Vertex m = MidPointOf(x);
                    const gp_Pnt pm = surface.Value(m.x, m.y);
                    if (a != b) {
                        if (const std::optional<CurveRange> r = RangeOn(c, f, l, tolerance, surface.Value(a.x, a.y), surface.Value(b.x, b.y), pm))
                            return r;
                        return Refused("a piece across the end of a curve that is not periodic");
                    }
                    if (!c->IsPeriodic() && c->Value(f).Distance(c->Value(l)) > tolerance)
                        return Refused("a closed piece of an open curve");
                    const double ta = ParameterOn(c, f, l, surface.Value(a.x, a.y));
                    const bool against = !IsAlongCurve(c, ParameterOn(c, f, l, pm), x);
                    return c->IsPeriodic() ? CurveRange{ta, ta + c->Period(), against} : CurveRange{f, l, against};
                }

                // from the curve's end p to the corner c in the turned surface's (u, v), whole turns taken out
                gp_Vec2d ShiftTo(const gp_Pnt2d &p, const Vertex &c) const {
                    const double du = c.x - toTurned - p.X(), dv = c.y - p.Y();
                    return {turnU > 0.0 ? std::remainder(du, turnU) : du, turnV > 0.0 ? std::remainder(dv, turnV) : dv};
                }

                // a corner the cleanup moved (a gap closed), off the source's curve by more than its tolerance: the piece's curve in
                // (u, v) ends at the corners, its end poles moved there, and its 3D curve is the surface's image of it, so that the
                // edge moves with the corner instead of a tolerance covering the gap
                TopoDS_Edge MovedPiece(const Handle(Geom2d_Curve) &on, const CurveRange &r, const Vertex &from, const Vertex &to) {
                    const Handle(Geom2d_BSplineCurve) s = Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(on, r.ta, r.tb));
                    s->SetPole(1, s->Pole(1).Translated(ShiftTo(s->StartPoint(), from)));
                    s->SetPole(s->NbPoles(), s->Pole(s->NbPoles()).Translated(ShiftTo(s->EndPoint(), to)));
                    TopoDS_Edge e;
                    builder.MakeEdge(e);
                    builder.UpdateEdge(e, s, turned, location, tol);
                    builder.Range(e, s->FirstParameter(), s->LastParameter());
                    BRepLib::BuildCurve3d(e, tol);
                    return e;
                }

                std::optional<std::pair<TopoDS_Edge, bool>> SourcePiece(size_t k, const Vertex &a, const Vertex &b, const Edge &x) {
                    const TopoDS_Edge &source = TopoDS::Edge(book.sources((int)k + 1));
                    double f, l;
                    const Handle(Geom_Curve) c = BRep_Tool::Curve(source, f, l);
                    if (c.IsNull())
                        return Refused("an edge without a 3D curve");
                    const std::optional<CurveRange> r = RangeOf(c, f, l, BRep_Tool::Tolerance(source), a, b, x);
                    if (!r)
                        return std::nullopt;
                    const Vertex &from = r->against ? b : a, &to = r->against ? a : b;
                    const TopoDS_Vertex va = CornerAt(from), vb = CornerAt(to);
                    // the piece's own middle: a projection onto a closed curve may land a turn off, at its start
                    const Handle(Geom2d_Curve) on = CurveOnTurned(k, 0.5 * (r->ta + r->tb), MidPointOf(x));
                    const bool isMoved = (book.IsMovedTo(from) || book.IsMovedTo(to)) &&
                                         std::max(c->Value(r->ta).Distance(BRep_Tool::Pnt(va)), c->Value(r->tb).Distance(BRep_Tool::Pnt(vb))) >
                                             BRep_Tool::Tolerance(source);
                    TopoDS_Edge e = isMoved ? MovedPiece(on, *r, from, to) : TopoDS::Edge(source.EmptyCopied().Oriented(TopAbs_FORWARD));
                    if (!isMoved) {
                        builder.UpdateEdge(e, on, turned, location, BRep_Tool::Tolerance(source));
                        builder.Range(e, r->ta, r->tb);
                        onOwnCurves.push_back({e, c, va, vb});
                    }
                    double t0, t1;
                    const Handle(Geom_Curve) made = BRep_Tool::Curve(e, t0, t1);
                    if (made.IsNull())
                        return Refused("no 3D curve through a moved corner");
                    builder.Add(e, va.Oriented(TopAbs_FORWARD));
                    builder.Add(e, vb.Oriented(TopAbs_REVERSED));
                    // a free-form edge's 3D curve and its curve on the surface part by up to the edge's tolerance (a projection's): a
                    // corner put on the surface takes its distance to the 3D curve into its tolerance, as OCC asks of a vertex, with
                    // OCC's precision on top (its check measures again)
                    const double off = std::max(made->Value(t0).Distance(BRep_Tool::Pnt(va)), made->Value(t1).Distance(BRep_Tool::Pnt(vb)));
                    const double reach = std::max({tol, BRep_Tool::Tolerance(e), off + Precision::Confusion()});
                    // OCC finds the corner in the edge by its orientation: a closed piece has the same one at both ends
                    builder.UpdateVertex(TopoDS::Vertex(va.Oriented(TopAbs_FORWARD)), t0, e, reach);
                    builder.UpdateVertex(TopoDS::Vertex(vb.Oriented(TopAbs_REVERSED)), t1, e, reach);
                    return std::pair{e, r->against};
                }

                // the parts' own corners come with TakeFixed, after the pieces: a piece on a part's own curve ended at the corner made
                // from 2D (up to 1.3e-8 off the own one, a cap's area 3e-8 short) and now ends at the own one
                void RangeToOwnCorners() {
                    for (const OnOwnCurve &p : onOwnCurves) {
                        const TopoDS_Shape *a = book.own.Seek(p.start.Oriented(TopAbs_FORWARD)), *b = book.own.Seek(p.end.Oriented(TopAbs_FORWARD));
                        const bool closed = p.start.IsSame(p.end);
                        if ((!a && !b) || (closed && !p.curve->IsPeriodic()))
                            continue;
                        double ta, tb;
                        BRep_Tool::Range(p.edge, ta, tb);
                        const double sa = a ? ParameterNear(p.curve, ta, BRep_Tool::Pnt(TopoDS::Vertex(*a))) : ta;
                        const double sb = closed ? sa + (tb - ta) : b ? ParameterNear(p.curve, tb, BRep_Tool::Pnt(TopoDS::Vertex(*b))) : tb;
                        builder.Range(p.edge, sa, sb);
                        builder.UpdateVertex(TopoDS::Vertex(p.start.Oriented(TopAbs_FORWARD)), sa, p.edge, BRep_Tool::Tolerance(p.start));
                        builder.UpdateVertex(TopoDS::Vertex(p.end.Oriented(TopAbs_REVERSED)), sb, p.edge, BRep_Tool::Tolerance(p.end));
                    }
                }

                // corners on a pole or the seam line canonical
                std::optional<std::pair<TopoDS_Edge, bool>> EdgeOf(const Edge &x, const Vertex &a, const Vertex &b) {
                    if (const std::optional<double> pole = PoleAt(StartOf(x)); pole && PoleAt(EndOf(x)) == pole && PoleAt(MidPointOf(x)) == pole)
                        return PolePiece(x, a);
                    std::optional<size_t> k = FixedEdges::SourceIndexOf(x);
                    if (const std::optional<size_t> f = FixedEdges::FixedIndexOf(x))
                        k = (size_t)book.sources.FindIndex(book.fixed[*f].edge) - 1;
                    const Vertex m = MidPointOf(x);
                    if (IsOnSeamLine(StartOf(x)) && IsOnSeamLine(EndOf(x)) && IsOnSeamLine(m))
                        return SeamPiece(x, a, b);
                    if (IsOnSeamLineV(StartOf(x)) && IsOnSeamLineV(EndOf(x)) && IsOnSeamLineV(m))
                        return SeamPieceV(x, a, b);
                    if (!k)
                        return Refused("a piece's edge that comes from no part's edge and lies on no seam line");
                    return SourcePiece(*k, a, b, x);
                }

                // a part's own edge e that the pieces take where the glued edge x is: its curve on the turned surface, both on a
                // seam line (on the one in u the curve at u = turn for the way e runs up v, on the one in v the curve at v = 0 for
                // the way e runs along u)
                void AddCurvesOnTurned(const TopoDS_Edge &e, const Edge &x) {
                    const size_t k = (size_t)book.sources.FindIndex(e.Oriented(TopAbs_FORWARD)) - 1;
                    double f, l;
                    BRep_Tool::Range(e, f, l);
                    const Vertex m = MidPointOf(x);
                    const Handle(Geom2d_Curve) c = CurveOnTurned(k, 0.5 * (f + l), m);
                    const bool seamU = IsOnSeamLine(StartOf(x)) && IsOnSeamLine(EndOf(x)) && IsOnSeamLine(m);
                    const bool seamV = IsOnSeamLineV(StartOf(x)) && IsOnSeamLineV(EndOf(x)) && IsOnSeamLineV(m);
                    if (!seamU && !seamV) {
                        builder.UpdateEdge(e, c, turned, location, BRep_Tool::Tolerance(e));
                        return;
                    }
                    const gp_Pnt2d mid = c->Value(0.5 * (f + l)), start = c->Value(f), end = c->Value(l);
                    const bool atZero = seamU ? mid.X() - (w - toTurned) < 0.5 * turnU : mid.Y() - wV < 0.5 * turnV;
                    const gp_Vec2d step = seamU ? gp_Vec2d(atZero ? turnU : -turnU, 0.0) : gp_Vec2d(0.0, atZero ? turnV : -turnV);
                    const Handle(Geom2d_Curve) other = Handle(Geom2d_Curve)::DownCast(c->Translated(step));
                    const Handle(Geom2d_Curve) &high = atZero ? other : c, &low = atZero ? c : other;
                    const Handle(Geom2d_Curve) &forward = seamU ? (end.Y() > start.Y() ? high : low) : (end.X() > start.X() ? low : high);
                    builder.UpdateEdge(e, forward, forward == high ? low : high, turned, location, BRep_Tool::Tolerance(e));
                }

                // the loops in their senses from the bookkeeping
                TopoDS_Face PieceOf(const Shape &glued, uint32_t group, const std::vector<size_t> &index) {
                    TopoDS_Face out;
                    builder.MakeFace(out, turned, location, tol);
                    const Face face = glued.FaceOf(group, index);
                    const Wire &edges = face.Edges();
                    for (const NestedLoop &n : edges.Nesting()) {
                        if (n.depth > 1)
                            continue;
                        const bool along = (edges.LoopArea(n.loop.edges) > 0.0) == (n.depth == 0);
                        TopoDS_Wire wire;
                        builder.MakeWire(wire);
                        for (size_t k = 0; k < n.loop.edges.size(); ++k) {
                            const auto [j, forward] = n.loop.edges[along ? k : n.loop.edges.size() - 1 - k];
                            const auto &[e, against] = book.edgeOf[index[j]];
                            builder.Add(wire, e.Oriented((forward == along) != against ? TopAbs_FORWARD : TopAbs_REVERSED));
                        }
                        wire.Closed(true);
                        builder.Add(out, wire);
                    }
                    return out;
                }

                // the piece faces the way face k (forward) does where the piece is
                bool IsSameSide(const Vertex &at, size_t k) const {
                    if (!revolution)
                        return !maps[k] || !maps[k]->IsTurnedOver();
                    const TopoDS_Face f = TopoDS::Face(faces[k].second.Oriented(TopAbs_FORWARD));
                    gp_Pnt p;
                    gp_Vec du, dv;
                    surface.D1(at.x, at.y, p, du, dv);
                    const BRepAdaptor_Surface s(f, false);
                    // a free-form face lying on the surface faces one way all over it
                    if (!IsRevolutionSurface(s))
                        return IsSameSense(f, TopoDS::Face(faces.front().second.Oriented(TopAbs_FORWARD)));
                    double u, v;
                    ParametersOn(s, p, u, v);
                    gp_Pnt o;
                    gp_Vec fu, fv;
                    s.D1(u, v, o, fu, fv);
                    return du.Crossed(dv).Dot(fu.Crossed(fv)) > 0.0;
                }

                std::optional<std::vector<Wire>> Outlines() {
                    std::vector<TopTools_MapOfShape> mine(parts.size());
                    for (const auto &[part, face] : faces)
                        mine[part].Add(face);
                    std::vector<Wire> outlines;
                    for (size_t k = 0; k < faces.size(); ++k) {
                        const auto &[i, face] = faces[k];
                        std::optional<Wire> o = OutlineOf(i, face, maps[k], ancestors[i].facesOf, mine[i], ancestors[i].edgesOf);
                        if (!o)
                            return std::nullopt;
                        outlines.push_back(std::move(*o));
                        outlineOf.resize(book.fixed.size(), outlines.size() - 1);
                    }
                    // the curves read side by side (their splines' fits most of a split's time: fuzz seed 2040, 0.19 of 0.23
                    // s), taken in order
                    std::vector<std::optional<CurveRead>> read(curves.size());
                    ForEachIndex(curves.size(), [&](size_t k) { read[k] = ReadCurve(curves[k].second); });
                    for (size_t k = 0; k < curves.size(); ++k) {
                        std::optional<Wire> w = CurveOf(curves[k].first, curves[k].second, std::move(read[k]));
                        if (!w)
                            return std::nullopt;
                        curveWires.push_back(std::move(*w));
                        outlineOf.resize(book.fixed.size(), outlines.size() + curveWires.size() - 1);
                    }
                    return outlines;
                }

                // each outline in the turn, the fixed edges' ends with it; then gaps closed (corners of faces read a turn apart meet
                // only here)
                std::optional<std::vector<Wire>> InTurnRegions(std::vector<Wire> outlines) {
                    std::vector<Vertex> shifts;
                    std::vector<Wire> regions;
                    for (Wire &o : outlines) {
                        shifts.push_back(TurnsInto(o.Box()));
                        regions.push_back(InTurn(std::move(o), shifts.back()).Edges());
                    }
                    for (Wire &c : curveWires) {
                        shifts.push_back(TurnsInto(c.Box()));
                        c.Translate(shifts.back());
                        if (IsPastTurn(c.Box().x1))
                            CutAtSeams(c, true, w, turnU, 1e-9 * turnU);
                        if (IsPastTurnV(c.Box().y1))
                            CutAtSeams(c, false, wV, turnV, 1e-9 * turnV);
                        if (const BBox box = c.Box(); IsPastTurn(box.x1) || IsPastTurnV(box.y1)) {
                            PreSplitCounted().why = "a curve round the surface more than once: u " + NumberText(box.x0, 6) + " to " +
                                                    NumberText(box.x1, 6) + ", v " + NumberText(box.y0, 6) + " to " + NumberText(box.y1, 6) +
                                                    " against the turn from (" + NumberText(w, 6) + ", " + NumberText(wV, 6) + ")" + WhereOn(surface);
                            return std::nullopt;
                        }
                    }
                    for (size_t k = 0; k < book.fixed.size(); ++k) {
                        FixedEdges::Fixed &f = book.fixed[k];
                        f.start = InTurnPoint(f.start, shifts[outlineOf[k]]);
                        f.end = InTurnPoint(f.end, shifts[outlineOf[k]]);
                    }
                    std::vector<size_t> partOf;
                    for (const auto &f : faces)
                        partOf.push_back(f.first);
                    book.CloseGaps(regions, partOf, config::state->occ_fuse_pre_split_cleanup.close_gaps_smaller, false);
                    return regions;
                }

                // the two sides of a seam line are one edge each stretch: a corner on one side (an outline up to the seam line, as a
                // mark engraved there) cuts the other side's edge at its twin a turn away
                void CutSeamLinesAtTwins(Wire &g) const {
                    std::vector<Vertex> twins;
                    for (const Edge &e : g)
                        for (const Vertex &p : {StartOf(e), EndOf(e)}) {
                            if (periodicU && std::abs(p.x - w) <= 1e-9 * turnU)
                                twins.push_back({w + turnU, p.y});
                            if (periodicU && std::abs(p.x - w - turnU) <= 1e-9 * turnU)
                                twins.push_back({w, p.y});
                            if (periodicV && std::abs(p.y - wV) <= 1e-9 * turnV)
                                twins.push_back({p.x, wV + turnV});
                            if (periodicV && std::abs(p.y - wV - turnV) <= 1e-9 * turnV)
                                twins.push_back({p.x, wV});
                        }
                    std::ranges::sort(twins, [](const Vertex &a, const Vertex &b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
                    twins.erase(std::unique(twins.begin(), twins.end()), twins.end());
                    const double t = g.Tol();
                    std::vector<std::vector<Vertex>> at(g.Size());
                    for (size_t i = 0; i < g.Size(); ++i)
                        if (const Line *l = std::get_if<Line>(&g[i]))
                            for (const Vertex &q : twins)
                                if (l->Locate(q, t) == Location::Inside)
                                    at[i].push_back(q);
                    g.SplitAt(at, t);
                }

                bool MakeEdges(const Wire &g) {
                    for (const Edge &e : g)
                        for (const Vertex &p : {StartOf(e), EndOf(e)}) {
                            if (periodicU && std::abs(p.x - w) <= 1e-9 * turnU)
                                atSeamLine.push_back(p);
                            if (periodicV && std::abs(p.y - wV) <= 1e-9 * turnV)
                                atSeamLineV.push_back(p);
                        }
                    for (FixedEdges::Fixed &f : book.fixed) {
                        f.start = GluedCorner(f.start, g);
                        f.end = GluedCorner(f.end, g);
                    }
                    for (size_t i = 0; i < g.Size(); ++i) {
                        const Vertex a = Canonical(StartOf(g[i])), b = Canonical(EndOf(g[i]));
                        std::optional<std::pair<TopoDS_Edge, bool>> e;
                        // which glued edge OCC's edge builder refuses, in the reason
                        try {
                            e = EdgeOf(g[i], a, b);
                        } catch (const Standard_Failure &x) {
                            PreSplitCounted().why = "OCC refused the edge from " + PointText(a) + " to " + PointText(b) + " in (u, v)" + WhereOn(surface) + ": " +
                                                    x.GetMessageString();
                            return false;
                        }
                        if (!e)
                            return false;
                        book.endsOf.emplace_back(a, b);
                        book.edgeOf.push_back(*e);
                        if (!madeFrom.IsBound(e->first))
                            madeFrom.Bind(e->first, (int)i);
                    }
                    return true;
                }

                // the pieces first, then the chains of cut fixed edges
                std::vector<TopoDS_Shape> Rebuilt(const Wire &g, const Shape &glued, const std::vector<std::pair<uint32_t, std::vector<size_t>>> &pieceIndices) {
                    for (TopTools_DataMapOfShapeShape::Iterator it(book.own); it.More(); it.Next())
                        if (it.Key().ShapeType() == TopAbs_EDGE)
                            AddCurvesOnTurned(TopoDS::Edge(it.Value().Oriented(TopAbs_FORWARD)), g[(size_t)madeFrom.Find(it.Key())]);
                    TopoDS_Compound made;
                    builder.MakeCompound(made);
                    for (const auto &[group, index] : pieceIndices)
                        builder.Add(made, PieceOf(glued, group, index));
                    for (const PreSplitSwap &s : book.toRebuild)
                        builder.Add(made, s.to);
                    std::vector<TopoDS_Shape> rebuilt;
                    for (TopoDS_Iterator it(book.toOwn->Apply(made)); it.More(); it.Next())
                        rebuilt.push_back(it.Value());
                    return rebuilt;
                }

                // each part's face as the pieces inside it, a face of its own for a piece a face before it took already
                std::optional<std::vector<TopoDS_Compound>> Inside(const Shape &glued, const std::vector<std::pair<uint32_t, std::vector<size_t>>> &pieceIndices,
                                                                   const std::vector<Shape> &regions, const std::vector<TopoDS_Shape> &rebuilt) {
                    std::vector<TopoDS_Compound> inside(faces.size());
                    for (TopoDS_Compound &c : inside)
                        builder.MakeCompound(c);
                    for (size_t c = 0; c < pieceIndices.size(); ++c) {
                        const std::optional<Vertex> at = glued.FaceOf(pieceIndices[c].first, pieceIndices[c].second).Edges().InteriorPoint();
                        if (!at)
                            return Refused("a piece without an inner point");
                        bool taken = false;
                        for (size_t k = 0; k < faces.size(); ++k) {
                            bool in = false;
                            for (const Face &r : regions[k].Faces())
                                in = in || r.Edges().Contains(*at);
                            if (!in)
                                continue;
                            const TopoDS_Shape face = taken ? PieceCopyOf(TopoDS::Face(rebuilt[c])) : rebuilt[c];
                            taken = true;
                            builder.Add(inside[k], IsSameSide(*at, k) ? face : face.Reversed());
                        }
                    }
                    return inside;
                }

            public:
                CurvedSplit(const std::vector<TopoDS_Shape> &parts, const std::vector<AncestorMaps> &ancestors, const FacesOfParts &faces,
                            const std::vector<std::optional<UVMap>> &maps, const CurvesOfParts &curves, double q)
                    : parts(parts), ancestors(ancestors), faces(faces), maps(maps), curves(curves), q(q), surface(TopoDS::Face(faces.front().second.Oriented(TopAbs_FORWARD)), false),
                      geom(UntrimmedSurface(BRep_Tool::Surface(faces.front().second, location))), tol(BRep_Tool::Tolerance(faces.front().second)),
                      book(parts, WhereOn(surface)), revolution(IsRevolutionSurface(surface)),
                      periodicU(revolution || geom->IsUClosed()), periodicV(surface.GetType() == GeomAbs_Torus || (!revolution && geom->IsVClosed())),
                      turnU(revolution ? turn : 0.0), turnV(surface.GetType() == GeomAbs_Torus ? turn : 0.0), wV(0.0) {
                    // a free-form surface's own seams, at its first u and v; a closed one that is not periodic goes round once
                    // over its range (OCC's seam edges on it have their curves at both ends)
                    if (!revolution) {
                        double u1, u2, v1, v2;
                        geom->Bounds(u1, u2, v1, v2);
                        w = u1;
                        wV = v1;
                        turnU = !periodicU ? 0.0 : geom->IsUPeriodic() ? geom->UPeriod() : u2 - u1;
                        turnV = !periodicV ? 0.0 : geom->IsVPeriodic() ? geom->VPeriod() : v2 - v1;
                    }
                }

                std::optional<std::vector<PreSplitSwap>> Swaps(size_t &pieces) {
                    std::optional<std::vector<Wire>> outlines = Outlines();
                    if (!outlines)
                        return std::nullopt;
                    ChooseSeamLine(*outlines);
                    TurnToSeamLine();
                    const std::optional<std::vector<Wire>> regionEdges = InTurnRegions(std::move(*outlines));
                    if (!regionEdges)
                        return std::nullopt;
                    std::vector<Shape> regions;
                    ShapeList all;
                    for (const Wire &r : *regionEdges) {
                        regions.emplace_back(r, nullptr);
                        all.push_back(regions.back());
                    }
                    for (const Wire &c : curveWires)
                        all.emplace_back(AxisSystem(), FaceList{}, WireList{c});
                    Shape glued = Glue(all);
                    CutSeamLinesAtTwins(glued.Edges());
                    const Wire &g = glued.Edges();
                    if (!MakeEdges(g))
                        return std::nullopt;
                    std::vector<Wire> read = *regionEdges;
                    read.insert(read.end(), curveWires.begin(), curveWires.end());
                    book.Sources(g, read);
                    if (!book.TakeFixed())
                        return std::nullopt;
                    RangeToOwnCorners();
                    const auto pieceIndices = glued.FaceIndices();
                    const std::vector<TopoDS_Shape> rebuilt = Rebuilt(g, glued, pieceIndices);
                    const std::optional<std::vector<TopoDS_Compound>> inside = Inside(glued, pieceIndices, regions, rebuilt);
                    if (!inside)
                        return std::nullopt;
                    std::vector<PreSplitSwap> swaps = std::move(book.swaps);
                    for (size_t k = 0; k < book.toRebuild.size(); ++k)
                        swaps.push_back({book.toRebuild[k].part, book.toRebuild[k].from, rebuilt[pieceIndices.size() + k]});
                    for (size_t k = 0; k < faces.size(); ++k)
                        swaps.push_back({faces[k].first, faces[k].second.Oriented(TopAbs_FORWARD), (*inside)[k]});
                    pieces += pieceIndices.size();
                    return swaps;
                }
        };

    }

    std::optional<std::vector<PreSplitSwap>> CurvedSwaps(const std::vector<TopoDS_Shape> &parts, const std::vector<AncestorMaps> &ancestors,
                                                         const FacesOfParts &faces, const std::vector<std::optional<UVMap>> &maps,
                                                         const CurvesOfParts &curves, double q, size_t &pieces) {
        return CurvedSplit(parts, ancestors, faces, maps, curves, q).Swaps(pieces);
    }

}
