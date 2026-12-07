// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/planarfaces.hpp"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <numbers>
#include <optional>
#include <string_view>
#include <type_traits>
#include <vector>

#include <BOPAlgo_BOP.hxx>
#include <BOPAlgo_Builder.hxx>
#include <BOPAlgo_Splitter.hxx>
#include <BOPDS_DS.hxx>
#include <BOPTools_AlgoTools.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Geom_Surface.hxx>
#include <Message_ProgressScope.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/project.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        // a direction in the plane's 2D and the signed curvature there (positive turning left)
        struct Heading {
            Vertex direction;
            double bend = 0.0;

            Heading Reversed() const { return {-direction, -bend}; }
        };

        Heading HeadingAt(const BRepAdaptor_Curve &c, double t, const AxisSystem &axes) {
            gp_Pnt p;
            gp_Vec d1, d2;
            c.D2(t, p, d1, d2);
            const auto flat = [&](const gp_Vec &v) {
                return Vertex{Dot(Vector3Of(v.XYZ()), axes.XDirection()), Dot(Vector3Of(v.XYZ()), axes.YDirection())};
            };
            const Vertex a = flat(d1), b = flat(d2);
            const double n = Norm(a);
            return {a / n, Cross(a, b) / (n * n * n)};
        }

        // an edge as a loop runs it
        struct Run {
            TopoDS_Edge edge;
            TopoDS_Vertex from, to;
            Heading leave, arrive;
        };

        Run RunOf(const TopoDS_Edge &edge, const AxisSystem &axes) {
            const BRepAdaptor_Curve c(edge);
            const Heading first = HeadingAt(c, c.FirstParameter(), axes), last = HeadingAt(c, c.LastParameter(), axes);
            if (edge.Orientation() == TopAbs_REVERSED)
                return {edge, TopExp::FirstVertex(edge, true), TopExp::LastVertex(edge, true), last.Reversed(), first.Reversed()};
            return {edge, TopExp::FirstVertex(edge, true), TopExp::LastVertex(edge, true), first, last};
        }

        // tangent edges meet at OCC's vertex, placed within its tolerance (1e-7): their directions there differ by about that over
        // their radius; edges less than 1e-6 rad apart are tangent and their curvatures decide
        constexpr double tangentTurn = 1e-6;

        struct Turn {
            double angle = 0.0;
            double bend = 0.0;

            bool IsBefore(const Turn &o) const { return std::abs(angle - o.angle) > tangentTurn ? angle < o.angle : bend > o.bend; }
        };

        // clockwise from back, the way the edge came: the first edge met is the sharpest left turn; an edge leaving along back
        // comes first if it bends right of the edge come by, else last
        Turn TurnFrom(const Heading &back, const Heading &out) {
            constexpr double full = 2.0 * std::numbers::pi;
            double a = std::atan2(Cross(out.direction, back.direction), Dot(out.direction, back.direction));
            if (a < 0.0)
                a += full;
            if (a <= tangentTurn || a >= full - tangentTurn)
                a = out.bend < back.bend ? 0.0 : full;
            return {a, out.bend};
        }

        bool IsSameEdges(const TopoDS_Shape &a, const TopoDS_Shape &b) {
            TopTools_IndexedMapOfShape x, y;
            TopExp::MapShapes(a, TopAbs_EDGE, x);
            TopExp::MapShapes(b, TopAbs_EDGE, y);
            if (x.Extent() != y.Extent())
                return false;
            for (int i = 1; i <= x.Extent(); ++i)
                if (!y.Contains(x(i)))
                    return false;
            return true;
        }

        double SecondsSince(std::chrono::steady_clock::time_point start) {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }

        bool IsSharingEdge(const TopoDS_Wire &a, const TopoDS_Wire &b) {
            TopTools_IndexedMapOfShape edges;
            TopExp::MapShapes(a, TopAbs_EDGE, edges);
            for (TopoDS_Iterator e(b); e.More(); e.Next())
                if (edges.Contains(e.Value()))
                    return true;
            return false;
        }

        bool IsSamePieces(const TopTools_ListOfShape &occ, const std::vector<TopoDS_Face> &planex) {
            if (occ.Extent() != (int)planex.size())
                return false;
            for (const TopoDS_Face &p : planex) {
                bool found = false;
                for (const TopoDS_Shape &o : occ)
                    found = found || IsSameEdges(o, p);
                if (!found)
                    return false;
            }
            return true;
        }

        // a planar face split along the edges OCC found on it (the pieces of its own, the other parts' edges in it and the section
        // edges, these both ways): the loops chained at OCC's vertices, each taking the sharpest left turn, so a piece runs
        // counterclockwise about the plane's normal and a hole clockwise; the pieces are made of OCC's edges, nothing moves; none
        // where an edge ends inside the face (OCC keeps it there as an internal edge)
        class PlanarSplit {
            private:
                TopoDS_Face face;
                AxisSystem axes;
                std::vector<Run> runs;
                TopTools_IndexedMapOfShape vertices;
                std::vector<std::vector<size_t>> leaving;

                size_t VertexIndex(const TopoDS_Vertex &v) const { return (size_t)vertices.FindIndex(v) - 1; }

                bool HasLooseEnd() const {
                    std::vector<int> degree((size_t)vertices.Extent());
                    TopTools_MapOfShape counted;
                    for (const Run &r : runs)
                        if (counted.Add(r.edge)) {
                            ++degree[VertexIndex(r.from)];
                            ++degree[VertexIndex(r.to)];
                        }
                    for (int d : degree)
                        if (d == 1)
                            return true;
                    return false;
                }

                std::optional<size_t> Next(size_t k) const {
                    const Run &in = runs[k];
                    const Heading back = in.arrive.Reversed();
                    std::optional<size_t> best;
                    Turn bestTurn;
                    for (size_t j : leaving[VertexIndex(in.to)]) {
                        if (runs[j].edge.IsSame(in.edge) && runs[j].edge.Orientation() != in.edge.Orientation())
                            continue;
                        const Turn t = TurnFrom(back, runs[j].leave);
                        if (!best || t.IsBefore(bestTurn)) {
                            best = j;
                            bestTurn = t;
                        }
                    }
                    return best;
                }

                std::optional<std::vector<TopoDS_Wire>> Loops() const {
                    std::vector<bool> used(runs.size());
                    std::vector<TopoDS_Wire> loops;
                    BRep_Builder builder;
                    for (size_t first = 0; first < runs.size(); ++first) {
                        if (used[first])
                            continue;
                        TopoDS_Wire loop;
                        builder.MakeWire(loop);
                        for (size_t k = first;;) {
                            used[k] = true;
                            builder.Add(loop, runs[k].edge);
                            const std::optional<size_t> next = Next(k);
                            if (!next || (*next != first && used[*next]))
                                return std::nullopt;
                            if (*next == first)
                                break;
                            k = *next;
                        }
                        loop.Closed(true);
                        loops.push_back(loop);
                    }
                    return loops;
                }

                Wire OutlineOf(const TopoDS_Wire &loop) const {
                    Wire outline(axes);
                    for (TopoDS_Iterator e(loop); e.More(); e.Next())
                        for (Edge &x : ProjectEdge(TopoDS::Edge(e.Value()), axes, nullptr).edges)
                            outline.Add(std::move(x));
                    return outline;
                }

                Vertex PointOn(const TopoDS_Wire &loop) const {
                    const BRepAdaptor_Curve c(TopoDS::Edge(TopoDS_Iterator(loop).Value()));
                    return axes.ToHV(Vector3Of(c.Value(0.5 * (c.FirstParameter() + c.LastParameter())).XYZ()));
                }

            public:
                PlanarSplit(const TopoDS_Face &forward, const std::vector<TopoDS_Edge> &edges) : face(forward) {
                    const gp_Pln plane = BRepAdaptor_Surface(forward, false).Plane();
                    axes = AxesAlong(Vector3Of(plane.Location().XYZ()), Vector3Of(OutwardNormalOf(plane, forward).XYZ()));
                    for (const TopoDS_Edge &e : edges) {
                        runs.push_back(RunOf(e, axes));
                        vertices.Add(runs.back().from);
                        vertices.Add(runs.back().to);
                    }
                    leaving.resize((size_t)vertices.Extent());
                    for (size_t k = 0; k < runs.size(); ++k)
                        leaving[VertexIndex(runs[k].from)].push_back(k);
                }

                // a hole goes into the smallest piece around it; one in none lies outside the face. The hole's point lies on its own
                // edges, so a piece they bound (the island in the hole) is never around it
                std::optional<std::vector<TopoDS_Face>> Pieces() const {
                    if (HasLooseEnd())
                        return std::nullopt;
                    const std::optional<std::vector<TopoDS_Wire>> loops = Loops();
                    if (!loops)
                        return std::nullopt;
                    BRep_Builder builder;
                    TopLoc_Location location;
                    const Handle(Geom_Surface) surface = BRep_Tool::Surface(face, location);
                    std::vector<TopoDS_Face> pieces;
                    std::vector<double> areas;
                    std::vector<Wire> outlines;
                    std::vector<TopoDS_Wire> outers, holes;
                    for (const TopoDS_Wire &loop : *loops) {
                        const double area = SignedAreaOf(loop, axes);
                        if (area == 0.0)
                            return std::nullopt;
                        if (area < 0.0) {
                            holes.push_back(loop);
                            continue;
                        }
                        TopoDS_Face piece;
                        builder.MakeFace(piece, surface, location, BRep_Tool::Tolerance(face));
                        builder.Add(piece, loop);
                        pieces.push_back(piece);
                        areas.push_back(area);
                        outlines.push_back(OutlineOf(loop));
                        outers.push_back(loop);
                    }
                    for (const TopoDS_Wire &hole : holes) {
                        const Vertex p = PointOn(hole);
                        std::optional<size_t> around;
                        for (size_t i = 0; i < pieces.size(); ++i)
                            if (!IsSharingEdge(outers[i], hole) && outlines[i].Contains(p) && (!around || areas[i] < areas[*around]))
                                around = i;
                        if (around)
                            builder.Add(pieces[*around], hole);
                    }
                    return pieces;
                }
        };

        // OCC's split faces first, then planex's in place of the planar ones, compared with OCC's
        template <class Builder>
        class PlanarFaceBuilder : public Builder {
            private:
                // the face's edges as OCC's BuildSplitFaces collects them; none where the face holds an internal edge
                std::optional<std::vector<TopoDS_Edge>> EdgesOn(int i, const TopoDS_Face &forward) const {
                    std::vector<TopoDS_Edge> edges;
                    for (TopExp_Explorer x(forward, TopAbs_EDGE); x.More(); x.Next()) {
                        const TopoDS_Edge &e = TopoDS::Edge(x.Current());
                        if (e.Orientation() != TopAbs_FORWARD && e.Orientation() != TopAbs_REVERSED)
                            return std::nullopt;
                        const TopTools_ListOfShape *splits = this->myImages.Seek(e);
                        if (!splits) {
                            edges.push_back(e);
                            continue;
                        }
                        for (const TopoDS_Shape &s : *splits) {
                            TopoDS_Edge piece = TopoDS::Edge(s.Oriented(e.Orientation()));
                            if (BOPTools_AlgoTools::IsSplitToReverse(piece, e, this->myContext))
                                piece.Reverse();
                            edges.push_back(piece);
                        }
                    }
                    const BOPDS_FaceInfo &info = this->myDS->FaceInfo(i);
                    for (const auto *blocks : {&info.PaveBlocksIn(), &info.PaveBlocksSc()})
                        for (int k = 1; k <= blocks->Extent(); ++k) {
                            const TopoDS_Shape &e = this->myDS->Shape((*blocks)(k)->Edge());
                            edges.push_back(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)));
                            edges.push_back(TopoDS::Edge(e.Oriented(TopAbs_REVERSED)));
                        }
                    return edges;
                }

            protected:
                void BuildSplitFaces(const Message_ProgressRange &range) override {
                    PlanarFacesCounts &counts = PlanarFacesCounted();
                    const auto occStart = std::chrono::steady_clock::now();
                    Builder::BuildSplitFaces(range);
                    counts.occFacesSeconds += SecondsSince(occStart);
                    if (this->HasErrors())
                        return;
                    const auto start = std::chrono::steady_clock::now();
                    for (int i = 0; i < this->myDS->NbSourceShapes(); ++i) {
                        const BOPDS_ShapeInfo &info = this->myDS->ShapeInfo(i);
                        if (info.ShapeType() != TopAbs_FACE || !this->myDS->HasFaceInfo(i))
                            continue;
                        const TopoDS_Face &face = TopoDS::Face(info.Shape());
                        TopTools_ListOfShape *images = this->myImages.ChangeSeek(face);
                        if (!images || BRepAdaptor_Surface(face, false).GetType() != GeomAbs_Plane ||
                            (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED))
                            continue;
                        const TopoDS_Face forward = TopoDS::Face(face.Oriented(TopAbs_FORWARD));
                        const std::optional<std::vector<TopoDS_Edge>> edges = EdgesOn(i, forward);
                        const std::optional<std::vector<TopoDS_Face>> pieces =
                            edges ? PlanarSplit(forward, *edges).Pieces() : std::nullopt;
                        if (!pieces) {
                            ++counts.leftToOCC;
                            continue;
                        }
                        ++(IsSamePieces(*images, *pieces) ? counts.asOCC : counts.otherThanOCC);
                        images->Clear();
                        for (const TopoDS_Face &p : *pieces)
                            images->Append(p.Oriented(face.Orientation()));
                    }
                    counts.planexFacesSeconds += SecondsSince(start);
                }

            public:
                explicit PlanarFaceBuilder(const Handle(NCollection_BaseAllocator) &allocator) : Builder(allocator) {}
        };

    }

    bool IsPlanarFacesTrial() {
        static const bool on = [] {
            const char *value = std::getenv("PLANEX_PLANAR_FACES");
            return value && std::string_view(value) == "1";
        }();
        return on;
    }

    PlanarFacesCounts &PlanarFacesCounted() {
        static PlanarFacesCounts counts;
        return counts;
    }

    // OCC's Build with a builder that makes the planar faces in planex
    template <class Op>
    void WithPlanarFaces<Op>::Build(const Message_ProgressRange &range) {
        constexpr bool boolean = std::is_base_of_v<BRepAlgoAPI_BooleanOperation, Op>;
        constexpr bool split = std::is_base_of_v<BRepAlgoAPI_Splitter, Op>;
        this->NotDone();
        this->Clear();
        Message_ProgressScope scope(range, nullptr, 100);
        TopTools_ListOfShape all = this->myArguments;
        if constexpr (boolean || split)
            for (const TopoDS_Shape &t : this->myTools)
                all.Append(t);
        PlanarFacesCounts &counts = PlanarFacesCounted();
        const auto start = std::chrono::steady_clock::now();
        this->IntersectShapes(all, scope.Next(70));
        counts.intersectSeconds += SecondsSince(start);
        if (this->HasErrors())
            return;
        if constexpr (boolean) {
            auto *bop = new PlanarFaceBuilder<BOPAlgo_BOP>(this->myAllocator);
            bop->SetArguments(this->myArguments);
            bop->SetTools(this->myTools);
            bop->SetOperation(this->myOperation);
            this->myBuilder = bop;
        } else if constexpr (split) {
            auto *splitter = new PlanarFaceBuilder<BOPAlgo_Splitter>(this->myAllocator);
            splitter->SetArguments(this->myArguments);
            splitter->SetTools(this->myTools);
            this->myBuilder = splitter;
        } else {
            this->myBuilder = new PlanarFaceBuilder<BOPAlgo_Builder>(this->myAllocator);
            this->myBuilder->SetArguments(this->myArguments);
        }
        const auto build = std::chrono::steady_clock::now();
        this->BuildResult(scope.Next(30));
        counts.buildSeconds += SecondsSince(build);
    }

    template class WithPlanarFaces<BRepAlgoAPI_Fuse>;
    template class WithPlanarFaces<BRepAlgoAPI_Cut>;
    template class WithPlanarFaces<BRepAlgoAPI_Common>;
    template class WithPlanarFaces<BRepAlgoAPI_BuilderAlgo>;
    template class WithPlanarFaces<BRepAlgoAPI_Splitter>;

}
