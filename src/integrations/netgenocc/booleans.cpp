// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/booleans.hpp"

#include <chrono>
#include <memory>
#include <stdexcept>
#include <type_traits>

#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRep_Builder.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS_Iterator.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/planarfaces.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"

namespace planex2d {

    namespace {

        // OCC's booleans need arguments that do not overlap themselves, so a compound gives what it holds, each an argument
        void AddPieces(const TopoDS_Shape &s, TopTools_ListOfShape &out) {
            if (s.ShapeType() != TopAbs_COMPOUND) {
                out.Append(s);
                return;
            }
            for (TopoDS_Iterator i(s); i.More(); i.Next())
                AddPieces(i.Value(), out);
        }

        TopTools_ListOfShape PiecesOf(const std::vector<TopoDS_Shape> &parts, size_t from, size_t to) {
            TopTools_ListOfShape out;
            for (size_t i = from; i < to; ++i)
                AddPieces(parts[i], out);
            return out;
        }

        // OCC's fuse leaves the solids it builds anew out of its history: each takes the properties and the id of the solids that one
        // of its faces, held by no other solid, came from, in the order of the parts
        template <class Builder>
        void CarrySolidProperties(Builder &builder, const TopoDS_Shape &result, const TopoDS_Shape &before) {
            TopTools_IndexedDataMapOfShapeListOfShape solidOf;
            TopExp::MapShapesAndUniqueAncestors(result, TopAbs_FACE, TopAbs_SOLID, solidOf);
            for (TopExp_Explorer s(before, TopAbs_SOLID); s.More(); s.Next()) {
                const std::string id = IdOf(s.Current());
                const bool props = netgen::OCCGeometry::HaveProperties(s.Current());
                if (id.empty() && !props)
                    continue;
                for (TopExp_Explorer f(s.Current(), TopAbs_FACE); f.More(); f.Next()) {
                    const TopTools_ListOfShape &images = builder.Modified(f.Current());
                    const TopoDS_Shape now = images.IsEmpty() ? f.Current() : images.First();
                    if (solidOf.Contains(now) && solidOf.FindFromKey(now).Extent() == 1) {
                        const TopoDS_Shape solid = solidOf.FindFromKey(now).First();
                        if (props) {
                            const netgen::ShapeProperties prop = netgen::OCCGeometry::GetProperties(s.Current());
                            netgen::OCCGeometry::GetProperties(solid).Merge(prop);
                        }
                        if (!id.empty())
                            PassId(id, solid);
                        break;
                    }
                }
            }
        }

        // faces on one surface merged by planex: OCC's merge (UnifySameDomain) broke results and changed the parts
        template <class Op>
        TopoDS_Shape Combined(const TopTools_ListOfShape &objects, const TopTools_ListOfShape &tools, const std::vector<TopoDS_Shape> &parts,
                              bool parallel) {
            const std::unique_ptr<Op> made = IsPlanarFacesTrial() ? std::make_unique<WithPlanarFaces<Op>>() : std::make_unique<Op>();
            Op &op = *made;
            TopTools_ListOfShape arguments = objects, others = tools;
            const bool split = config::state->occ_fuse_pre_split;
            const TopTools_DataMapOfShapeListOfShape images = split ? PreSplitTogether(arguments, others) : TopTools_DataMapOfShapeListOfShape();
            op.SetArguments(arguments);
            op.SetTools(others);
            op.SetRunParallel(parallel);
            op.Build();
            if (!op.IsDone())
                throw std::runtime_error("OCC's boolean failed");
            const auto start = std::chrono::steady_clock::now();
            ThroughPreSplit<Op> through(images, op);
            for (const TopoDS_Shape &p : parts) {
                split ? PropagateProperties(through, p) : PropagateProperties(op, p);
                if constexpr (std::is_same_v<Op, BRepAlgoAPI_Fuse>)
                    split ? CarrySolidProperties(through, op.Shape(), p) : CarrySolidProperties(op, op.Shape(), p);
            }
            if (split)
                PreSplitCounted().historySeconds += SecondsSince(start);
            return FacesMerged(op.Shape());
        }

    }

    TopoDS_Shape Unify(const std::vector<TopoDS_Shape> &given, bool parallel) {
        const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
        TopTools_ListOfShape tools = PiecesOf(parts, 0, parts.size());
        if (tools.Extent() == 1)
            return tools.First();
        TopTools_ListOfShape first;
        first.Append(tools.First());
        tools.RemoveFirst();
        return Combined<BRepAlgoAPI_Fuse>(first, tools, parts, parallel);
    }

    // an empty shape (the common part of parts apart) takes nothing away, and nothing loses nothing: OCC's cut fails on an
    // empty list of arguments
    TopoDS_Shape Subtract(const std::vector<TopoDS_Shape> &given, bool parallel) {
        const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
        const TopTools_ListOfShape objects = PiecesOf(parts, 0, 1), tools = PiecesOf(parts, 1, parts.size());
        if (objects.IsEmpty() || tools.IsEmpty())
            return parts.front();
        return Combined<BRepAlgoAPI_Cut>(objects, tools, parts, parallel);
    }

    // the common part with an empty shape is empty: OCC's common fails on an empty list of arguments
    TopoDS_Shape Intersect(const std::vector<TopoDS_Shape> &given, bool parallel) {
        const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
        TopoDS_Shape out = parts.front();
        for (size_t i = 1; i < parts.size(); ++i) {
            const std::vector<TopoDS_Shape> pair{out, parts[i]};
            const TopTools_ListOfShape objects = PiecesOf(pair, 0, 1), tools = PiecesOf(pair, 1, 2);
            if (objects.IsEmpty() || tools.IsEmpty())
                return CompoundOf({});
            out = Combined<BRepAlgoAPI_Common>(objects, tools, pair, parallel);
        }
        return out;
    }

    // empty shapes left out; OCC's glue fails on fewer than two arguments, and one part is glued as it is
    TopoDS_Shape Glue(const std::vector<TopoDS_Shape> &given, bool parallel) {
        const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
        TopTools_ListOfShape pieces = PiecesOf(parts, 0, parts.size());
        if (pieces.Extent() < 2)
            return pieces.IsEmpty() ? TopoDS_Shape(CompoundOf({})) : pieces.First();
        const std::unique_ptr<BRepAlgoAPI_BuilderAlgo> made = IsPlanarFacesTrial() ? std::make_unique<WithPlanarFaces<BRepAlgoAPI_BuilderAlgo>>()
                                                                                   : std::make_unique<BRepAlgoAPI_BuilderAlgo>();
        BRepAlgoAPI_BuilderAlgo &glue = *made;
        TopTools_ListOfShape none;
        const bool split = config::state->occ_fuse_pre_split;
        const TopTools_DataMapOfShapeListOfShape images = split ? PreSplitTogether(pieces, none) : TopTools_DataMapOfShapeListOfShape();
        glue.SetArguments(pieces);
        glue.SetRunParallel(parallel);
        glue.Build();
        if (!glue.IsDone())
            throw std::runtime_error("OCC's glue failed");
        const auto start = std::chrono::steady_clock::now();
        ThroughPreSplit<BRepAlgoAPI_BuilderAlgo> through(images, glue);
        for (const TopoDS_Shape &p : parts)
            split ? PropagateProperties(through, p) : PropagateProperties(glue, p);
        if (split)
            PreSplitCounted().historySeconds += SecondsSince(start);
        return glue.Shape();
    }

    TopoDS_Compound CompoundOf(const std::vector<TopoDS_Shape> &parts) {
        BRep_Builder builder;
        TopoDS_Compound compound;
        builder.MakeCompound(compound);
        for (const TopoDS_Shape &p : parts)
            builder.Add(compound, p);
        return compound;
    }

}
