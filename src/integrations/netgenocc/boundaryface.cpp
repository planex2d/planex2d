// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/boundaryface.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GProp_GProps.hxx>
#include <GeomLProp_SLProps.hxx>
#include <Geom_Plane.hxx>
#include <Precision.hxx>
#include <ShapeFix_Edge.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <gp.hxx>
#include <gp_Vec.hxx>

#include "planex/core/config.hpp"
#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/compound.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/pairfilter.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"

namespace planex2d {

    namespace {

        // Extract's test for tangent faces
        constexpr double tangencyLimit = 1e-4;

        struct LoopEdge {
            TopoDS_Edge edge;
            size_t piece;
        };

        gp_Pnt StartOf(const TopoDS_Edge &e) { return BRep_Tool::Pnt(TopExp::FirstVertex(e, true)); }
        gp_Pnt EndOf(const TopoDS_Edge &e) { return BRep_Tool::Pnt(TopExp::LastVertex(e, true)); }

        void AddWithPieces(const ThroughPreSplit<BRepAlgoAPI_Splitter> &split, const TopoDS_Shape &s, TopTools_IndexedMapOfShape &into) {
            const TopTools_ListOfShape pieces = split.Modified(s);
            if (pieces.IsEmpty())
                into.Add(s);
            for (const TopoDS_Shape &piece : pieces)
                into.Add(piece);
        }

        struct OutlineCut {
            TopoDS_Shape result;
            TopTools_IndexedMapOfShape cuts, boundary, poles;
        };

        // the pre-split builds a lone face's border anew, with no history to it
        void AddBorders(OutlineCut &cut) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(cut.result, TopAbs_EDGE, TopAbs_FACE, owners);
            for (TopExp_Explorer f(cut.result, TopAbs_FACE); f.More(); f.Next())
                for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next()) {
                    const TopoDS_Edge &edge = TopoDS::Edge(e.Current());
                    if (edge.Orientation() != TopAbs_INTERNAL && owners.FindFromKey(edge).Extent() == 1 && !BRep_Tool::IsClosed(edge, TopoDS::Face(f.Current())))
                        (BRep_Tool::Degenerated(edge) ? cut.poles : cut.boundary).Add(edge);
                }
        }

        OutlineCut CutAlong(const TopoDS_Face &givenFace, const TopoDS_Shape &givenOutline, const std::string &call) {
            return WithPreSplitOrWhole([&](bool presplit) {
                const std::vector<TopoDS_Shape> both = CopiedForOCC({givenFace, givenOutline});
                const TopoDS_Face face = TopoDS::Face(both[0]);
                TopTools_ListOfShape arguments, tools;
                arguments.Append(face);
                for (TopExp_Explorer e(both[1], TopAbs_EDGE); e.More(); e.Next())
                    tools.Append(e.Current());
                const PreSplitParts preSplit = presplit ? PreSplitTogether(arguments, tools) : PreSplitParts();
                const OCCOperation<BRepAlgoAPI_Splitter> made = OCCOperation<BRepAlgoAPI_Splitter>::Of(arguments, tools, preSplit.planeOf, true);
                BRepAlgoAPI_Splitter &split = *made.op;
                split.SetArguments(arguments);
                split.SetTools(tools);
                split.Build();
                if (!split.IsDone() || split.HasErrors())
                    throw std::runtime_error(call + ": OCC could not split the face along the outline");
                const ThroughPreSplit<BRepAlgoAPI_Splitter> history(preSplit.images, split);
                OutlineCut out{split.Shape(), {}, {}, {}};
                for (TopExp_Explorer e(both[1], TopAbs_EDGE); e.More(); e.Next())
                    AddWithPieces(history, e.Current(), out.cuts);
                AddBorders(out);
                return out;
            });
        }

        std::vector<LoopEdge> Chained(const std::vector<BoundaryPiece> &pieces, double tol, const std::string &call) {
            std::vector<LoopEdge> loose;
            for (size_t k = 0; k < pieces.size(); ++k)
                for (const TopoDS_Edge &e : pieces[k].edges)
                    loose.push_back({e, k});
            if (loose.empty())
                throw std::invalid_argument(call + "(boundary): the boundary has no edges");
            std::vector<LoopEdge> chain{loose.front()};
            loose.erase(loose.begin());
            bool turnedFirst = false;
            while (!loose.empty()) {
                const gp_Pnt end = EndOf(chain.back().edge);
                size_t best = 0;
                bool reversed = false;
                double nearest = INFINITY;
                for (size_t i = 0; i < loose.size(); ++i) {
                    const double forward = end.SquareDistance(StartOf(loose[i].edge)), backward = end.SquareDistance(EndOf(loose[i].edge));
                    if (std::min(forward, backward) < nearest) {
                        nearest = std::min(forward, backward);
                        best = i;
                        reversed = backward < forward;
                    }
                }
                if (nearest > tol * tol && chain.size() == 1 && !turnedFirst) {
                    chain.front().edge = TopoDS::Edge(chain.front().edge.Reversed());
                    turnedFirst = true;
                    continue;
                }
                if (nearest > tol * tol)
                    throw std::invalid_argument(call + "(boundary): a gap of " + NumberText(std::sqrt(nearest)) + " after piece " +
                                                std::to_string(chain.back().piece + 1) + "; the pieces meet end to end within tol");
                LoopEdge next = loose[best];
                if (reversed)
                    next.edge = TopoDS::Edge(next.edge.Reversed());
                chain.push_back(next);
                loose.erase(loose.begin() + (long)best);
            }
            const double closing = EndOf(chain.back().edge).Distance(StartOf(chain.front().edge));
            if (closing > tol)
                throw std::invalid_argument(call + "(boundary): the boundary does not close, its ends are " + NumberText(closing) + " apart");
            return chain;
        }

        bool IsClosedLoop(const std::vector<TopoDS_Edge> &edges, double tol) {
            std::vector<gp_Pnt> ends;
            for (const TopoDS_Edge &e : edges) {
                ends.push_back(StartOf(e));
                ends.push_back(EndOf(e));
            }
            for (size_t i = 0; i < ends.size(); ++i) {
                bool met = false;
                for (size_t j = 0; j < ends.size() && !met; ++j)
                    met = j != i && ends[i].SquareDistance(ends[j]) <= tol * tol;
                if (!met)
                    return false;
            }
            return true;
        }

        TopoDS_Wire WireOf(const std::vector<LoopEdge> &chain, const std::string &call) {
            BRepBuilderAPI_MakeWire wire;
            for (const LoopEdge &e : chain)
                wire.Add(e.edge);
            if (!wire.IsDone())
                throw std::invalid_argument(call + "(boundary): OCC cannot join the boundary's edges into one wire; join them first with "
                                                   "px3.Wires(edges, tol)");
            return wire.Wire();
        }

        std::optional<gp_Pln> PlaneOf(const TopoDS_Shape &edges) {
            BRepLib_FindSurface found(edges, Precision::Confusion(), true);
            if (!found.Found())
                return std::nullopt;
            return Handle(Geom_Plane)::DownCast(found.Surface())->Pln();
        }

        TopoDS_Shape OnSurface(const TopoDS_Face &surface, const TopoDS_Shape &outline, const std::string &call) {
            std::vector<TopoDS_Shape> regions;
            for (const TopoDS_Face &r : InsideOutlines(surface, outline, call, "boundary")) {
                if (netgen::OCCGeometry::HaveProperties(surface))
                    netgen::OCCGeometry::GetProperties(r).Merge(netgen::OCCGeometry::GetProperties(surface));
                regions.push_back(r);
            }
            return JoinedFaces(regions);
        }

        double DistanceTo(const Handle(Geom_Surface) & surface, const gp_Pnt &p) {
            GeomAPI_ProjectPointOnSurf on(p, surface);
            return on.NbPoints() > 0 ? on.LowerDistance() : INFINITY;
        }

        std::optional<gp_Dir> NormalAt(const Handle(Geom_Surface) & surface, const gp_Pnt &p) {
            GeomAPI_ProjectPointOnSurf on(p, surface);
            if (on.NbPoints() == 0)
                return std::nullopt;
            double u, v;
            on.LowerDistanceParameters(u, v);
            GeomLProp_SLProps props(surface, u, v, 1, Precision::Confusion());
            if (!props.IsNormalDefined())
                return std::nullopt;
            return props.Normal();
        }

    }

    // by default a share of the boundary's bounding-box diagonal
    double BoundaryTol(const TopoDS_Shape &boundary, const std::optional<double> &tol, double share) {
        if (tol)
            return *tol;
        Bnd_Box box;
        BRepBndLib::Add(boundary, box, false);
        return share * std::sqrt(box.SquareExtent());
    }

    // the face split along the outlines; the pieces at the face's own boundary are outside, and crossing an outline
    // changes inside and outside (a seam is no boundary and no outline, a pole no boundary); a face closed all round (a
    // sphere) has only its poles to start from
    std::vector<TopoDS_Face> InsideOutlines(const TopoDS_Face &face, const TopoDS_Shape &outline, const std::string &call,
                                            const std::string &argument) {
        if (!TopExp_Explorer(outline, TopAbs_EDGE).More())
            throw std::invalid_argument(call + "(" + argument + "): the outline has no edges");
        const OutlineCut split = CutAlong(face, outline, call);
        const TopTools_IndexedMapOfShape &cuts = split.cuts, &outer = split.boundary.IsEmpty() ? split.poles : split.boundary;
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndAncestors(split.result, TopAbs_EDGE, TopAbs_FACE, owners);
        TopTools_IndexedMapOfShape pieces;
        TopExp::MapShapes(split.result, TopAbs_FACE, pieces);
        std::map<int, int> depth;
        std::vector<int> next;
        for (int k = 1; k <= pieces.Extent(); ++k)
            for (TopExp_Explorer e(pieces(k), TopAbs_EDGE); e.More() && !depth.count(k); e.Next())
                if (outer.Contains(e.Current())) {
                    depth[k] = 0;
                    next.push_back(k);
                }
        while (!next.empty()) {
            const int k = next.back();
            next.pop_back();
            for (TopExp_Explorer e(pieces(k), TopAbs_EDGE); e.More(); e.Next())
                for (const TopoDS_Shape &other : owners.FindFromKey(e.Current())) {
                    const int j = pieces.FindIndex(other);
                    if (j == k || depth.count(j))
                        continue;
                    depth[j] = depth[k] + (cuts.Contains(e.Current()) ? 1 : 0);
                    next.push_back(j);
                }
        }
        std::vector<TopoDS_Face> inside;
        for (const auto &[k, d] : depth)
            if (d % 2 == 1)
                inside.push_back(TopoDS::Face(pieces(k)));
        if (inside.empty())
            throw std::invalid_argument(call + "(" + argument + "): the outline encloses no part of the face; give closed outlines lying on the "
                                               "face");
        return inside;
    }

    // a loop inside an odd number of others is a hole of the loop just around it
    std::vector<TopoDS_Face> NestedFaces(const gp_Pln &plane, const std::vector<TopoDS_Wire> &loops) {
        std::vector<TopoDS_Face> alone;
        for (const TopoDS_Wire &w : loops)
            alone.push_back(BRepBuilderAPI_MakeFace(plane, w, true).Face());
        const auto inside = [&](size_t k, size_t j) {
            BRepAdaptor_Curve curve(TopoDS::Edge(TopExp_Explorer(loops[k], TopAbs_EDGE).Current()));
            const gp_Pnt p = curve.Value(0.5 * (curve.FirstParameter() + curve.LastParameter()));
            return BRepClass_FaceClassifier(alone[j], p, Precision::Confusion()).State() == TopAbs_IN;
        };
        std::vector<size_t> depth(loops.size(), 0);
        for (size_t k = 0; k < loops.size(); ++k)
            for (size_t j = 0; j < loops.size(); ++j)
                if (j != k && inside(k, j))
                    ++depth[k];
        std::vector<TopoDS_Face> out;
        for (size_t k = 0; k < loops.size(); ++k) {
            if (depth[k] % 2 == 1)
                continue;
            BRepBuilderAPI_MakeFace face(alone[k]);
            for (size_t j = 0; j < loops.size(); ++j)
                if (depth[j] == depth[k] + 1 && inside(j, k))
                    face.Add(TopoDS::Wire(BRepTools::OuterWire(alone[j]).Reversed()));
            out.push_back(face.Face());
        }
        return out;
    }

    // OCC's filling needs the edge's curve on its support face
    TopoDS_Edge OnFace(const TopoDS_Edge &edge, const TopoDS_Face &face, double tol, const std::string &what, const std::string &call) {
        for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
            if (e.Current().IsSame(edge))
                return edge;
        const Handle(Geom_Surface) surface = BRep_Tool::Surface(face);
        BRepAdaptor_Curve curve(edge);
        double off = 0.0;
        for (int i = 0; i <= 8; ++i)
            off = std::max(off, DistanceTo(surface, curve.Value(curve.FirstParameter() + (curve.LastParameter() - curve.FirstParameter()) * i / 8.0)));
        if (off > tol)
            throw std::invalid_argument(call + ": " + what + " lies off its face by " + NumberText(off) + " (tol " + NumberText(tol) + ")");
        TopoDS_Edge copy = TopoDS::Edge(BRepBuilderAPI_Copy(edge).Shape());
        if (netgen::OCCGeometry::HaveProperties(edge))
            netgen::OCCGeometry::GetProperties(copy).Merge(netgen::OCCGeometry::GetProperties(edge));
        ShapeFix_Edge().FixAddPCurve(copy, face, false, tol);
        return copy;
    }

    // OCC aims at a hundredth of tol: between its own points a fill strays up to 50 times further; 30 points per edge,
    // 4 iterations, degree up to 10 and 20 segments as in the probe; 1e-5 and 0.1 are OCC's own parameter and curvature
    // tolerances; degree: the order of the energy OCC's plate minimizes
    void SetFillTolerances(BRepOffsetAPI_MakeFilling &fill, double tol, int degree) {
        fill.SetConstrParam(1e-5, 0.01 * tol, tangencyLimit, 0.1);
        fill.SetResolParam(degree, 30, 4, false);
        fill.SetApproxParam(10, 20);
    }

    // in the edge's own orientation
    gp_Vec DirectionAt(const TopoDS_Edge &edge, bool atEnd) {
        const BRepAdaptor_Curve curve(edge);
        const bool reversed = edge.Orientation() == TopAbs_REVERSED;
        gp_Pnt p;
        gp_Vec d;
        curve.D1(atEnd != reversed ? curve.LastParameter() : curve.FirstParameter(), p, d);
        return reversed ? d.Reversed() : d;
    }

    // a corner: more than 0.01 rad between the directions, or one edge without a direction there
    bool MeetAtCorner(const TopoDS_Edge &before, const TopoDS_Edge &after) {
        const gp_Vec a = DirectionAt(before, true), b = DirectionAt(after, false);
        return a.Magnitude() <= gp::Resolution() || b.Magnitude() <= gp::Resolution() || a.Angle(b) > 0.01;
    }

    namespace {

        bool HasCorner(const std::vector<LoopEdge> &chain) {
            for (size_t k = 0; k < chain.size(); ++k)
                if (MeetAtCorner(chain[k].edge, chain[(k + 1) % chain.size()].edge))
                    return true;
            return false;
        }

    }

    // inner points only: at a corner two supports may meet at an angle
    void WarnMisses(const TopoDS_Shape &result, const std::vector<FillCheck> &checks, double tol, const std::string &call) {
        std::vector<Handle(Geom_Surface)> surfaces;
        for (TopExp_Explorer f(result, TopAbs_FACE); f.More(); f.Next())
            surfaces.push_back(BRep_Tool::Surface(TopoDS::Face(f.Current())));
        for (const FillCheck &k : checks) {
            double off = 0.0, angle = 0.0;
            for (const TopoDS_Edge &e : k.edges) {
                BRepAdaptor_Curve curve(e);
                for (int i = 1; i < 20; ++i) {
                    const gp_Pnt p = curve.Value(curve.FirstParameter() + (curve.LastParameter() - curve.FirstParameter()) * i / 20.0);
                    size_t nearest = 0;
                    double d = INFINITY;
                    for (size_t s = 0; s < surfaces.size(); ++s)
                        if (const double ds = DistanceTo(surfaces[s], p); ds < d) {
                            d = ds;
                            nearest = s;
                        }
                    off = std::max(off, d);
                    if (!k.tangentTo || surfaces.empty())
                        continue;
                    const std::optional<gp_Dir> a = NormalAt(surfaces[nearest], p), b = NormalAt(BRep_Tool::Surface(*k.tangentTo), p);
                    if (a && b)
                        angle = std::max(angle, std::atan2(gp_Vec(*a).Crossed(gp_Vec(*b)).Magnitude(), std::abs(a->Dot(*b))));
                }
            }
            if (off > tol)
                Warning() << call << ": the surface misses " << k.what << " by " << NumberText(off) << " (tol " << NumberText(tol) << ")";
            if (angle > tangencyLimit)
                Warning() << call << ": the surface is not tangent to the face of " << k.what << ", " << NumberText(angle)
                          << " rad off (the limit is 1e-4)";
        }
    }

    // the plate's energy of order 2 keeps to a smooth boundary it only meets, where order 3 can fold far past it; a corner
    // or a tangency needs order 3 (OCC advises 2 plus the constraints' highest order); OCC's filling may run the boundary
    // the wrong way round in the surface's parameters: the face's area comes out negative and netgen cannot mesh it; the
    // face's own orientation does not change that, its wire reversed does
    TopoDS_Face FilledFace(const std::vector<BoundaryPiece> &pieces, const FaceCall &c, double tol) {
        for (const BoundaryPiece &p : pieces)
            if (p.order == GeomAbs_G2)
                throw std::invalid_argument(c.call + ": curvature continuity is not available for a fill; OpenCASCADE's filling does not "
                                                     "meet it (use px.Tangent)");
        const std::vector<LoopEdge> chain = Chained(pieces, tol, c.call);
        const bool tangent = std::any_of(pieces.begin(), pieces.end(), [](const BoundaryPiece &p) { return p.support && p.order != GeomAbs_C0; });
        BRepOffsetAPI_MakeFilling fill;
        SetFillTolerances(fill, tol, tangent || HasCorner(chain) ? 3 : 2);
        std::vector<FillCheck> checks;
        for (size_t k = 0; k < pieces.size(); ++k)
            checks.push_back({{}, pieces[k].order == GeomAbs_G1 ? pieces[k].support : std::nullopt,
                              pieces[k].what.empty() ? "piece " + std::to_string(k + 1) : pieces[k].what});
        for (const LoopEdge &e : chain) {
            const BoundaryPiece &p = pieces[e.piece];
            const TopoDS_Edge added = p.support ? OnFace(e.edge, *p.support, tol, checks[e.piece].what, c.call) : e.edge;
            if (p.support)
                fill.Add(added, *p.support, p.order);
            else
                fill.Add(added, GeomAbs_C0);
            checks[e.piece].edges.push_back(added);
        }
        for (size_t k = 0; k < c.curves.size(); ++k) {
            fill.Add(c.curves[k], GeomAbs_C0, false);
            checks.push_back({{c.curves[k]}, std::nullopt, "passing curve " + std::to_string(k + 1)});
        }
        for (const gp_Pnt &p : c.points)
            fill.Add(p);
        fill.Build();
        if (!fill.IsDone())
            throw std::runtime_error(c.call + ": OCC could not fill the boundary");
        TopoDS_Face face = TopoDS::Face(fill.Shape());
        GProp_GProps area;
        BRepGProp::SurfaceProperties(face, area);
        if (area.Mass() < 0.0) {
            const TopoDS_Shape wire = BRepTools::OuterWire(face).Reversed();
            face = TopoDS::Face(face.EmptyCopied());
            BRep_Builder().Add(face, wire);
        }
        for (size_t k = 0; k < pieces.size(); ++k)
            for (const TopoDS_Edge &e : checks[k].edges)
                if (netgen::OCCGeometry::HaveProperties(e))
                    for (const TopoDS_Shape &made : fill.Generated(e))
                        netgen::OCCGeometry::GetProperties(made).Merge(netgen::OCCGeometry::GetProperties(e));
        WarnMisses(face, checks, tol, c.call);
        const Handle(Geom_Surface) surface = BRep_Tool::Surface(face);
        for (size_t k = 0; k < c.points.size(); ++k)
            if (const double off = DistanceTo(surface, c.points[k]); off > tol)
                Warning() << c.call << ": the surface misses passing point " << k + 1 << " by " << NumberText(off) << " (tol "
                          << NumberText(tol) << ")";
        return face;
    }

    // two or more pieces that each close on their own are loops, holes in the planar case or on a surface; otherwise all
    // pieces make one loop
    TopoDS_Shape BoundaryFace(const FaceCall &c) {
        std::vector<TopoDS_Shape> edges;
        bool plain = c.points.empty() && c.curves.empty();
        for (const BoundaryPiece &p : c.pieces) {
            plain = plain && !p.support;
            edges.insert(edges.end(), p.edges.begin(), p.edges.end());
        }
        const TopoDS_Shape all = OneOrCompound(edges);
        // a fill reaches about 5e-5 of its size between OCC's points
        const double tol = BoundaryTol(all, c.tol, 1e-4);
        std::vector<std::vector<BoundaryPiece>> loops{c.pieces};
        if (plain && c.pieces.size() > 1 &&
            std::all_of(c.pieces.begin(), c.pieces.end(), [&](const BoundaryPiece &p) { return IsClosedLoop(p.edges, tol); })) {
            loops.clear();
            for (const BoundaryPiece &p : c.pieces)
                loops.push_back({p});
        }
        if (c.surface) {
            if (!plain)
                throw std::invalid_argument(c.call + "(surface=): the boundary lies on the surface; leave out its supports and through=");
            return OnSurface(*c.surface, all, c.call);
        }
        if (plain)
            if (const std::optional<gp_Pln> plane = PlaneOf(all)) {
                std::vector<TopoDS_Wire> wires;
                for (const std::vector<BoundaryPiece> &loop : loops)
                    wires.push_back(WireOf(Chained(loop, tol, c.call), c.call));
                return OneOrCompound(NestedFaces(*plane, wires));
            }
        if (loops.size() != 1)
            throw std::invalid_argument(c.call + "(boundary): a fill has one boundary loop; holes need a planar boundary or surface=");
        return FilledFace(c.pieces, c, tol);
    }

}
