// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/partsplit.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepTools_History.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <ElSLib.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_DataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>

#include "planex/core/disjointsets.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/pairfilter.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"

namespace planex2d {

    namespace {

        using Group = std::vector<TopoDS_Shape>;

        constexpr double inf = std::numeric_limits<double>::infinity();

        struct Kinds {
            TopAbs_ShapeEnum piece;
            TopAbs_ShapeEnum border;
            TopAbs_ShapeEnum split;
        };

        Kinds KindsOf(const TopoDS_Shape &part) {
            if (TopExp_Explorer(part, TopAbs_SOLID).More())
                return {TopAbs_SOLID, TopAbs_FACE, TopAbs_FACE};
            if (TopExp_Explorer(part, TopAbs_FACE).More())
                return {TopAbs_FACE, TopAbs_EDGE, TopAbs_FACE};
            return {TopAbs_EDGE, TopAbs_VERTEX, TopAbs_EDGE};
        }

        std::vector<Group> Connected(const TopoDS_Shape &s, Kinds k, const TopTools_IndexedMapOfShape &cut) {
            TopTools_IndexedMapOfShape all;
            TopExp::MapShapes(s, k.piece, all);
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(s, k.border, k.piece, owners);
            DisjointSets sets((size_t)all.Extent());
            for (int i = 1; i <= owners.Extent(); ++i)
                if (!cut.Contains(owners.FindKey(i)))
                    for (const TopoDS_Shape &o : owners(i))
                        sets.Join((size_t)all.FindIndex(owners(i).First()) - 1, (size_t)all.FindIndex(o) - 1);
            std::vector<Group> members((size_t)all.Extent());
            for (int i = 1; i <= all.Extent(); ++i)
                members[sets.Find((size_t)i - 1)].push_back(all(i));
            std::erase_if(members, [](const Group &g) { return g.empty(); });
            return members;
        }

        // in OCC's history the cutter's own shapes, their images and what the intersections generate lie on the cutter
        TopTools_IndexedMapOfShape CutBorders(const ThroughPreSplit<BRepAlgoAPI_Splitter> &split, const TopoDS_Shape &part,
                                              const TopoDS_Shape &cutter) {
            TopTools_IndexedMapOfShape out;
            for (TopAbs_ShapeEnum kind : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
                for (TopExp_Explorer x(cutter, kind); x.More(); x.Next()) {
                    out.Add(x.Current());
                    for (const TopoDS_Shape &m : split.Modified(x.Current()))
                        out.Add(m);
                }
            for (const TopoDS_Shape &s : {part, cutter})
                for (TopAbs_ShapeEnum kind : {TopAbs_FACE, TopAbs_EDGE})
                    for (TopExp_Explorer x(s, kind); x.More(); x.Next())
                        for (const TopoDS_Shape &g : split.Generated(x.Current()))
                            out.Add(g);
            return out;
        }

        TopoDS_Shape ShapeOf(const Group &g, TopAbs_ShapeEnum kind) {
            if (g.size() == 1)
                return g.front();
            if (kind == TopAbs_FACE)
                return JoinedFaces(g);
            if (kind == TopAbs_EDGE)
                return JoinedEdges(g);
            return CompoundOf(g);
        }

        TopoDS_Shape WithoutSlits(const TopoDS_Shape &s, const TopTools_IndexedMapOfShape &borders) {
            BRepTools_ReShape reshape;
            for (TopExp_Explorer x(s, TopAbs_EDGE); x.More(); x.Next())
                if (x.Current().Orientation() == TopAbs_INTERNAL && borders.Contains(x.Current()))
                    reshape.Remove(x.Current());
            const TopoDS_Shape out = reshape.Apply(s);
            PropagateProperties(*reshape.History(), s);
            return out;
        }

        struct PartCut {
            Kinds kinds;
            std::vector<Group> bodies;
            std::vector<std::vector<Group>> pieces;
            TopTools_IndexedMapOfShape borders;
            bool byCurves;
            bool splits;

            bool Separates() const {
                for (const std::vector<Group> &p : pieces)
                    if (p.size() > 1)
                        return true;
                return false;
            }
            bool IsCut() const { return Separates() || (byCurves && splits); }
            TopoDS_Shape Whole(size_t b) const {
                Group all;
                for (const Group &g : pieces[b])
                    all.insert(all.end(), g.begin(), g.end());
                return WithoutSlits(ShapeOf(all, kinds.piece), borders);
            }
            TopoDS_Shape Kept(size_t b) const { return byCurves ? Whole(b) : ShapeOf(bodies[b], kinds.piece); }
            TopoDS_Shape Piece(const Group &g) const {
                return byCurves ? WithoutSlits(ShapeOf(g, kinds.piece), borders) : FacesMerged(ShapeOf(g, kinds.piece));
            }
        };

        PartCut CutOf(const TopoDS_Shape &givenPart, const TopoDS_Shape &givenCutter) {
            return WithPreSplitOrWhole([&](bool split) {
                const std::vector<TopoDS_Shape> both = CopiedForOCC({givenPart, givenCutter});
                const TopoDS_Shape &part = both[0], &cutter = both[1];
                TopTools_ListOfShape arguments, tools;
                arguments.Append(part);
                tools.Append(cutter);
                const PreSplitParts preSplit = split ? PreSplitTogether(arguments, tools) : PreSplitParts();
                const OCCOperation<BRepAlgoAPI_Splitter> made = OCCOperation<BRepAlgoAPI_Splitter>::Of(arguments, tools, preSplit.planeOf, true);
                BRepAlgoAPI_Splitter &splitter = *made.op;
                splitter.SetArguments(arguments);
                splitter.SetTools(tools);
                splitter.SetRunParallel(true);
                splitter.Build();
                if (!splitter.IsDone())
                    throw std::runtime_error("OCC's split failed");
                ThroughPreSplit<BRepAlgoAPI_Splitter> history(preSplit.images, splitter);
                PropagateProperties(history, part);
                PropagateProperties(history, cutter);
                PartCut c{KindsOf(part), {}, {}, CutBorders(history, part, cutter), !TopExp_Explorer(cutter, TopAbs_FACE).More(), false};
                c.splits = CountOf(splitter.Shape(), c.kinds.split) > CountOf(part, c.kinds.split);
                c.bodies = Connected(part, c.kinds, TopTools_IndexedMapOfShape());
                TopTools_DataMapOfShapeInteger bodyOf;
                for (size_t b = 0; b < c.bodies.size(); ++b)
                    for (const TopoDS_Shape &s : c.bodies[b]) {
                        bodyOf.Bind(s, (int)b);
                        for (const TopoDS_Shape &m : history.Modified(s))
                            bodyOf.Bind(m, (int)b);
                    }
                c.pieces.resize(c.bodies.size());
                for (Group &piece : Connected(splitter.Shape(), c.kinds, c.borders))
                    c.pieces[(size_t)bodyOf.Find(piece.front())].push_back(std::move(piece));
                return c;
            });
        }

        // +1 on the side the cutter's normal points to, -1 on the other, from the face of the cutter nearest to p
        int SideOf(const gp_Pnt &p, const TopoDS_Shape &cutter) {
            const TopoDS_Shape vertex = OCCPoint(p);
            Nearest3 best{inf, {}, {}};
            TopoDS_Face face;
            for (TopExp_Explorer x(cutter, TopAbs_FACE); x.More(); x.Next())
                if (const Nearest3 n = NearestOCC(vertex, x.Current()); n.d < best.d) {
                    best = n;
                    face = TopoDS::Face(x.Current());
                }
            double u, v;
            GeomAPI_ProjectPointOnSurf(best.b, BRep_Tool::Surface(face)).LowerDistanceParameters(u, v);
            gp_Pnt at;
            gp_Vec normal;
            BRepGProp_Face(face).Normal(u, v, at, normal);
            const double s = gp_Vec(best.b, p).Dot(normal);
            return s > 0.0 ? 1 : s < 0.0 ? -1 : 0;
        }

        // the midpoint of an edge of the piece off the cutter lies wholly on the piece's side
        int SideOf(const Group &piece, const TopTools_IndexedMapOfShape &onCutter, const TopoDS_Shape &cutter) {
            for (const TopoDS_Shape &s : piece)
                for (TopExp_Explorer x(s, TopAbs_EDGE); x.More(); x.Next())
                    if (!onCutter.Contains(x.Current()) && !BRep_Tool::Degenerated(TopoDS::Edge(x.Current())))
                        return SideOf(gp_Pnt(ToOCC(MidpointOf(TopoDS::Edge(x.Current())))), cutter);
            return 0;
        }

        std::vector<size_t> OnSide(const std::vector<Group> &pieces, const PartCut &c, const TopoDS_Shape &cutter, bool left) {
            if (!TopExp_Explorer(cutter, TopAbs_FACE).More())
                throw std::invalid_argument("Trim: keep_left and keep_right need a cutter with faces; its normal tells the sides");
            TopTools_IndexedMapOfShape onCutter;
            for (int i = 1; i <= c.borders.Extent(); ++i)
                TopExp::MapShapes(c.borders(i), TopAbs_EDGE, onCutter);
            std::vector<size_t> out;
            for (size_t k = 0; k < pieces.size(); ++k)
                if (SideOf(pieces[k], onCutter, cutter) == (left ? 1 : -1))
                    out.push_back(k);
            if (out.empty())
                throw std::invalid_argument(std::string("Trim: no piece lies on the ") + (left ? "left" : "right") +
                                            " of the cutter (left is the side its normal points to)");
            return out;
        }

        size_t Best(const std::vector<Group> &pieces, TopAbs_ShapeEnum kind, const PartRule &r) {
            size_t best = 0;
            double bestValue = inf;
            for (size_t k = 0; k < pieces.size(); ++k) {
                const Mass3 m = MassOf(ShapeOf(pieces[k], kind));
                const double value = r.kind == TrimRule::KeepLargest  ? -m.mass
                                     : r.kind == TrimRule::KeepSmallest ? m.mass
                                                                        : r.point.SquareDistance(gp_Pnt(ToOCC(m.center)));
                if (value < bestValue) {
                    bestValue = value;
                    best = k;
                }
            }
            return best;
        }

        std::vector<size_t> Chosen(const std::vector<Group> &pieces, const PartCut &c, const TopoDS_Shape &cutter, const PartRule &r) {
            if (r.kind == TrimRule::KeepLeft || r.kind == TrimRule::KeepRight)
                return OnSide(pieces, c, cutter, r.kind == TrimRule::KeepLeft);
            const size_t best = Best(pieces, c.kinds.piece, r);
            if (r.kind != TrimRule::RemoveClosest)
                return {best};
            std::vector<size_t> out;
            for (size_t k = 0; k < pieces.size(); ++k)
                if (k != best)
                    out.push_back(k);
            return out;
        }

    }

    TopoDS_Shape PlaneCutter(const gp_Pln &plane, const TopoDS_Shape &part) {
        Bnd_Box box;
        BRepBndLib::Add(part, box);
        const double r = std::sqrt(box.SquareExtent());
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        double u, v;
        ElSLib::Parameters(plane, gp_Pnt(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1)), u, v);
        return BRepBuilderAPI_MakeFace(plane, u - r, u + r, v - r, v + r).Face();
    }

    std::vector<TopoDS_Shape> SplitPieces(const TopoDS_Shape &part, const TopoDS_Shape &cutter) {
        const PartCut c = CutOf(part, cutter);
        if (!c.IsCut()) {
            Warning() << "Split: the cutter separates nothing; the part comes back as it is";
            return {part};
        }
        std::vector<TopoDS_Shape> out;
        for (size_t b = 0; b < c.bodies.size(); ++b) {
            if (c.pieces[b].size() < 2)
                out.push_back(c.Kept(b));
            else
                for (const Group &piece : c.pieces[b])
                    out.push_back(c.Piece(piece));
        }
        return out;
    }

    TopoDS_Shape TrimmedPart(const TopoDS_Shape &part, const TopoDS_Shape &cutter, const PartRule &rule) {
        const PartCut c = CutOf(part, cutter);
        if (!c.Separates()) {
            Warning() << "Trim: the cutter separates nothing; the part comes back as it is";
            return part;
        }
        std::vector<TopoDS_Shape> kept;
        for (size_t b = 0; b < c.bodies.size(); ++b) {
            if (c.pieces[b].size() < 2) {
                kept.push_back(c.Kept(b));
                continue;
            }
            for (size_t k : Chosen(c.pieces[b], c, cutter, rule))
                kept.push_back(c.Piece(c.pieces[b][k]));
        }
        return kept.size() == 1 ? kept.front() : TopoDS_Shape(CompoundOf(kept));
    }

    TopoDS_Shape Imprinted(const TopoDS_Shape &part, const TopoDS_Shape &curves) {
        if (TopExp_Explorer(curves, TopAbs_FACE).More())
            throw std::invalid_argument("Imprint: the curves are edges or wires; a shape with faces cuts as Split's cutter");
        const PartCut c = CutOf(part, curves);
        if (!c.splits) {
            Warning() << "Imprint: the curves split no face of the part; it comes back as it is";
            return part;
        }
        std::vector<TopoDS_Shape> bodies;
        for (size_t b = 0; b < c.bodies.size(); ++b)
            bodies.push_back(c.Whole(b));
        return bodies.size() == 1 ? bodies.front() : TopoDS_Shape(CompoundOf(bodies));
    }

}
