// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/multisections.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepLib.hxx>
#include <BRepOffsetAPI_MakePipeShell.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>

#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/compound.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"
#include "planex/integrations/netgenocc/guidedloft.hpp"
#include "planex/integrations/netgenocc/prism.hpp"

namespace planex2d {

    namespace {

        using Edges = std::vector<TopoDS_Edge>;

        std::string Which(size_t i) { return "section " + std::to_string(i + 1); }

        Edges OrderedEdges(const TopoDS_Wire &w) {
            Edges out;
            for (BRepTools_WireExplorer e(w); e.More(); e.Next())
                out.push_back(e.Current());
            return out;
        }

        TopoDS_Wire WireOf(const Edges &edges) {
            BRepBuilderAPI_MakeWire make;
            for (const TopoDS_Edge &e : edges)
                make.Add(e);
            return make.Wire();
        }

        // OCC's loft reads a wire's edges in their stored order whatever the wire's own orientation: the edges reversed,
        // last first
        TopoDS_Wire ReversedWire(const TopoDS_Wire &w) {
            Edges edges = OrderedEdges(w);
            std::reverse(edges.begin(), edges.end());
            for (TopoDS_Edge &e : edges)
                e.Reverse();
            return WireOf(edges);
        }

        double LengthOf(const TopoDS_Edge &e) { return GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e)); }

        // cuts increasing along the curve; the pieces come in the order the wire runs
        Edges Pieces(const TopoDS_Edge &e, const std::vector<double> &cuts) {
            double first, last;
            const Handle(Geom_Curve) curve = BRep_Tool::Curve(e, first, last);
            std::vector<double> at{first};
            at.insert(at.end(), cuts.begin(), cuts.end());
            at.push_back(last);
            Edges out;
            for (size_t k = 0; k + 1 < at.size(); ++k) {
                const TopoDS_Edge piece = BRepBuilderAPI_MakeEdge(curve, at[k], at[k + 1]).Edge();
                MergeProperties(e, piece);
                out.push_back(piece);
            }
            if (e.Orientation() == TopAbs_REVERSED) {
                std::reverse(out.begin(), out.end());
                for (TopoDS_Edge &piece : out)
                    piece = TopoDS::Edge(piece.Reversed());
            }
            return out;
        }

        double ParameterAlong(const TopoDS_Edge &e, double s) {
            const BRepAdaptor_Curve c(e);
            const bool reversed = e.Orientation() == TopAbs_REVERSED;
            return GCPnts_AbscissaPoint(c, reversed ? -s : s, reversed ? c.LastParameter() : c.FirstParameter()).Parameter();
        }

        std::vector<double> VertexFractions(const Edges &edges) {
            double total = 0.0;
            for (const TopoDS_Edge &e : edges)
                total += LengthOf(e);
            std::vector<double> out;
            double along = 0.0;
            for (const TopoDS_Edge &e : edges) {
                out.push_back(along / total);
                along += LengthOf(e);
            }
            return out;
        }

        Edges SplitAt(const Edges &edges, const std::vector<double> &fractions) {
            double total = 0.0;
            for (const TopoDS_Edge &e : edges)
                total += LengthOf(e);
            const double tol = 1e-9;
            Edges out;
            double along = 0.0;
            for (const TopoDS_Edge &e : edges) {
                const double length = LengthOf(e);
                std::vector<double> cuts;
                for (double f : fractions)
                    if (f * total > along + tol * total && f * total < along + length - tol * total)
                        cuts.push_back(ParameterAlong(e, f * total - along));
                std::sort(cuts.begin(), cuts.end());
                const Edges pieces = cuts.empty() ? Edges{e} : Pieces(e, cuts);
                out.insert(out.end(), pieces.begin(), pieces.end());
                along += length;
            }
            return out;
        }

        Edges StartingAt(const Edges &edges, const gp_Pnt &p, size_t i) {
            double size = 0.0;
            for (const TopoDS_Edge &e : edges)
                size += LengthOf(e);
            const double tol = 1e-9 * std::max(1.0, size);
            for (size_t k = 0; k < edges.size(); ++k)
                if (BRep_Tool::Pnt(TopExp::FirstVertex(edges[k], true)).Distance(p) <= tol) {
                    Edges out(edges.begin() + (long)k, edges.end());
                    out.insert(out.end(), edges.begin(), edges.begin() + (long)k);
                    return out;
                }
            for (size_t k = 0; k < edges.size(); ++k) {
                double first, last;
                const Handle(Geom_Curve) curve = BRep_Tool::Curve(edges[k], first, last);
                GeomAPI_ProjectPointOnCurve on(p, curve, first, last);
                if (on.NbPoints() == 0 || on.LowerDistance() > tol)
                    continue;
                const Edges halves = Pieces(edges[k], {on.LowerDistanceParameter()});
                Edges out{halves[1]};
                out.insert(out.end(), edges.begin() + (long)k + 1, edges.end());
                out.insert(out.end(), edges.begin(), edges.begin() + (long)k);
                out.push_back(halves[0]);
                return out;
            }
            throw std::invalid_argument("MultiSections(starts=): the point (" + NumberText(p.X()) + ", " + NumberText(p.Y()) + ", " +
                                        NumberText(p.Z()) + ") is not on " + Which(i));
        }

        std::vector<TopoDS_Shape> Prepared(const std::vector<TopoDS_Shape> &loop, const MultiSectionsCall &c, bool outer) {
            const bool started = outer && std::any_of(c.starts.begin(), c.starts.end(), [](const auto &s) { return s.has_value(); });
            if (!started && c.coupling == Coupling::Auto)
                return loop;
            std::vector<Edges> edges(loop.size());
            for (size_t i = 0; i < loop.size(); ++i) {
                if (loop[i].ShapeType() == TopAbs_VERTEX)
                    continue;
                edges[i] = OrderedEdges(TopoDS::Wire(loop[i]));
                if (outer && c.starts[i]) {
                    if (!BRep_Tool::IsClosed(loop[i]))
                        throw std::invalid_argument("MultiSections(starts=): " + Which(i) + " is not closed; a start is for a closed section");
                    edges[i] = StartingAt(edges[i], *c.starts[i], i);
                }
            }
            if (c.coupling == Coupling::Vertices) {
                size_t count = 0;
                for (size_t i = 0; i < loop.size(); ++i)
                    if (!edges[i].empty() && count && edges[i].size() != count)
                        throw std::invalid_argument("MultiSections(coupling=px3.Vertices): " + Which(i) + " has " + std::to_string(edges[i].size()) +
                                                    (edges[i].size() == 1 ? " vertex" : " vertices") + ", an earlier section " + std::to_string(count));
                    else if (!edges[i].empty())
                        count = edges[i].size();
            }
            if (c.coupling == Coupling::Ratio) {
                std::vector<double> all;
                for (const Edges &e : edges)
                    if (!e.empty())
                        for (double f : VertexFractions(e))
                            all.push_back(f);
                std::sort(all.begin(), all.end());
                for (Edges &e : edges)
                    if (!e.empty())
                        e = SplitAt(e, all);
            }
            std::vector<TopoDS_Shape> out = loop;
            for (size_t i = 0; i < loop.size(); ++i)
                if (!edges[i].empty())
                    out[i] = WireOf(edges[i]);
            return out;
        }

        const TopoDS_Shape &FirstWire(const std::vector<TopoDS_Shape> &loop) {
            return *std::find_if(loop.begin(), loop.end(), [](const TopoDS_Shape &s) { return s.ShapeType() != TopAbs_VERTEX; });
        }

        void MergeSectionProperties(BRepBuilderAPI_MakeShape &made, const std::vector<TopoDS_Shape> &loop) {
            for (const TopoDS_Shape &s : loop)
                if (s.ShapeType() != TopAbs_VERTEX)
                    MergeSweptProperties(made, s, s);
        }

        // OCC's compatibility check moves a loop's start and turns a loop: off for loops cut at their starts or turned
        TopoDS_Shape Lofted(const std::vector<TopoDS_Shape> &loop, bool solid, const MultiSectionsCall &c, int first, bool started) {
            if (c.spine) {
                BRepOffsetAPI_MakePipeShell pipe(*c.spine);
                pipe.SetMode(false);
                pipe.SetTolerance(1e-7, 1e-7, 1e-7);
                for (const TopoDS_Shape &s : loop)
                    pipe.Add(s, false, false);
                pipe.Build();
                if (!pipe.IsDone())
                    throw std::invalid_argument("MultiSections(spine=): OCC cannot sweep through the sections along the spine");
                if (solid && !pipe.MakeSolid())
                    throw std::invalid_argument("MultiSections(spine=): OCC cannot close the sweep into a solid");
                MergeSectionProperties(pipe, loop);
                TagSwept(pipe, FirstWire(loop), first);
                return pipe.Shape();
            }
            BRepOffsetAPI_ThruSections loft(solid, c.ruled);
            for (const TopoDS_Shape &s : loop)
                if (s.ShapeType() == TopAbs_VERTEX)
                    loft.AddVertex(TopoDS::Vertex(s));
                else
                    loft.AddWire(TopoDS::Wire(s));
            loft.CheckCompatibility(c.coupling == Coupling::Auto && !started);
            loft.Build();
            if (!loft.IsDone())
                throw std::invalid_argument("MultiSections: OCC cannot loft through the sections");
            MergeSectionProperties(loft, loop);
            TagSwept(loft, FirstWire(loop), first);
            return loft.Shape();
        }

        void CheckGuides(const MultiSectionsCall &c) {
            if (c.guides.size() == 1)
                throw std::invalid_argument("MultiSections(guides=): give two guides or more");
            if (c.ruled)
                throw std::invalid_argument("MultiSections(ruled=): a ruled loft joins the sections with straight lines; leave guides= out");
            if (c.spine)
                throw std::invalid_argument("MultiSections(spine=): the guides lead the loft between the sections; give spine= or guides=");
            if (c.coupling != Coupling::Auto || std::any_of(c.starts.begin(), c.starts.end(), [](const auto &s) { return s.has_value(); }) ||
                !c.reversed.empty())
                throw std::invalid_argument("MultiSections(guides=): the guides couple the sections; leave coupling=, starts= and reverse= out");
            for (size_t i = 0; i < c.sections.size(); ++i)
                if (c.sections[i].ShapeType() == TopAbs_VERTEX)
                    throw std::invalid_argument("MultiSections(guides=): " + Which(i) + " is a point; the guides cross curves");
        }

        std::vector<std::vector<TopoDS_Shape>> Loops(const std::vector<TopoDS_Shape> &sections) {
            std::vector<std::vector<TopoDS_Shape>> loops;
            size_t holes = 0;
            bool counted = false;
            for (size_t i = 0; i < sections.size(); ++i) {
                if (sections[i].ShapeType() != TopAbs_FACE)
                    continue;
                size_t n = 0;
                for (TopExp_Explorer w(sections[i], TopAbs_WIRE); w.More(); w.Next())
                    ++n;
                if (counted && n - 1 != holes)
                    throw std::invalid_argument("MultiSections: " + Which(i) + " has " + std::to_string(n - 1) + " holes, an earlier section " +
                                                std::to_string(holes) + "; every section needs as many");
                holes = n - 1;
                counted = true;
            }
            loops.assign(holes + 1, {});
            for (const TopoDS_Shape &s : sections) {
                if (s.ShapeType() != TopAbs_FACE) {
                    for (auto &loop : loops)
                        loop.push_back(s);
                    continue;
                }
                const TopoDS_Wire outer = BRepTools::OuterWire(TopoDS::Face(s));
                loops[0].push_back(outer);
                size_t k = 1;
                for (TopExp_Explorer w(s, TopAbs_WIRE); w.More(); w.Next())
                    if (!w.Current().IsSame(outer))
                        loops[k++].push_back(w.Current());
            }
            return loops;
        }

    }

    TopoDS_Shape MultiSectionsShape(const MultiSectionsCall &c) {
        if (c.sections.size() < 2)
            throw std::invalid_argument("MultiSections: give two sections or more");
        if (c.ruled && c.spine)
            throw std::invalid_argument("MultiSections(ruled=): a ruled loft joins the sections directly; leave spine= out");
        bool faces = false, wires = false;
        for (size_t i = 0; i < c.sections.size(); ++i) {
            const TopAbs_ShapeEnum kind = c.sections[i].ShapeType();
            faces |= kind == TopAbs_FACE;
            wires |= kind == TopAbs_WIRE;
            if (kind == TopAbs_VERTEX && i != 0 && i + 1 != c.sections.size())
                throw std::invalid_argument("MultiSections: a point is a section only at the start or the end; " + Which(i) + " is one");
        }
        if (faces && wires)
            throw std::invalid_argument("MultiSections: sections are all faces (a solid) or all wires (a surface), not both");
        if (!c.guides.empty())
            CheckGuides(c);
        std::vector<std::vector<TopoDS_Shape>> loops = Loops(c.sections);
        // with reverse= given the sections run as given, a reversed one the other way; OCC's compatibility check, which
        // would turn them, stays off as for loops cut at their starts
        const bool turned = !c.reversed.empty();
        for (std::vector<TopoDS_Shape> &loop : loops)
            for (size_t i = 0; i < loop.size(); ++i)
                if (i < c.reversed.size() && c.reversed[i] && loop[i].ShapeType() == TopAbs_WIRE)
                    loop[i] = ReversedWire(TopoDS::Wire(loop[i]));
        const bool started = std::any_of(c.starts.begin(), c.starts.end(), [](const auto &s) { return s.has_value(); });
        if (started && loops.size() > 1)
            throw std::invalid_argument("MultiSections(starts=): a start is for sections without holes; loft the outer outlines with "
                                        "starts= and subtract a loft of the holes' outlines");
        const std::vector<TopoDS_Shape> outer = c.guides.empty() ? Prepared(loops[0], c, true) : loops[0];
        TopoDS_Shape result = c.guides.empty() ? Lofted(outer, faces, c, 1, started || turned) : GuidedLoft(loops[0], c.guides, faces);
        int first = EdgeCount(FirstWire(outer)) + 1;
        for (size_t k = 1; k < loops.size(); ++k) {
            const std::vector<TopoDS_Shape> inner = Prepared(loops[k], c, false);
            const TopoDS_Shape tool = Lofted(inner, true, c, first, turned);
            first += EdgeCount(FirstWire(inner));
            BRepAlgoAPI_Cut hole(result, tool);
            if (!hole.IsDone() || hole.HasErrors())
                throw std::runtime_error("MultiSections: OCC could not cut a hole of the sections out of the loft");
            PropagateProperties(hole, result);
            PropagateProperties(hole, tool);
            result = hole.Shape();
        }
        if (faces) {
            int pieces = 0;
            for (TopExp_Explorer s(result, TopAbs_SOLID); s.More(); s.Next())
                ++pieces;
            if (pieces > 1 && loops.size() > 1)
                throw std::invalid_argument("MultiSections: the lofts of the holes cross the outer loft (" + std::to_string(pieces) +
                                            " pieces); match the sections with starts= or leave coupling= out");
            TopoDS_Solid solid = OneSolid(result, "MultiSections");
            BRepLib::OrientClosedSolid(solid);
            for (const TopoDS_Shape &s : c.sections)
                if (s.ShapeType() == TopAbs_FACE) {
                    netgen::OCCGeometry::GetProperties(solid) = SolidProperties(NetgenPropertiesOf(s));
                    break;
                }
            return solid;
        }
        return result;
    }

}
