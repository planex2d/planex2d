// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/booleans.hpp"

#include <chrono>
#include <stdexcept>
#include <type_traits>

#include <BRepAlgoAPI_BuilderAlgo.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>

#include "planex/integrations/netgenocc/flattenedboolean.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/pairfilter.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/nearsurfaces.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"
#include "planex/integrations/netgenocc/project.hpp"
#include "planex/integrations/netgenocc/slabs.hpp"
#include "planex/integrations/netgenocc/stack.hpp"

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
        void CarrySolidProperties(Builder &builder, const TopTools_IndexedDataMapOfShapeListOfShape &solidOf, const TopoDS_Shape &before) {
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

        // where OCC finds the solids' meeting line but does not cut their faces there, it leaves the line's edges inside a face
        // (OCC 1852, 1804, 1767); solids without such edges gain none from a Boolean that worked
        bool HasEdgeInsideAFace(const TopoDS_Shape &s) {
            for (TopExp_Explorer e(s, TopAbs_EDGE); e.More(); e.Next())
                if (e.Current().Orientation() == TopAbs_INTERNAL)
                    return true;
            return false;
        }

        bool AreSolidsOnly(const std::vector<TopoDS_Shape> &given) {
            for (const TopoDS_Shape &p : given)
                if (TopExp_Explorer(p, TopAbs_FACE, TopAbs_SOLID).More() || TopExp_Explorer(p, TopAbs_EDGE, TopAbs_FACE).More() || HasEdgeInsideAFace(p))
                    return false;
            return true;
        }

        // faces on one surface merged by planex: OCC's merge (UnifySameDomain) broke results and changed the parts
        template <class Op>
        TopoDS_Shape Combined(const TopTools_ListOfShape &objects, const TopTools_ListOfShape &tools, const std::vector<TopoDS_Shape> &parts,
                              bool parallel, bool split) {
            TopTools_ListOfShape arguments = objects, others = tools;
            const PreSplitParts preSplit = split ? PreSplitTogether(arguments, others) : PreSplitParts();
            const OCCOperation<Op> made = OCCOperation<Op>::Of(arguments, others, preSplit.planeOf, parallel);
            Op &op = *made.op;
            op.SetArguments(arguments);
            op.SetTools(others);
            op.SetRunParallel(parallel);
            op.Build();
            if (!op.IsDone())
                throw std::runtime_error("OCC's boolean failed");
            const auto start = std::chrono::steady_clock::now();
            ThroughPreSplit<Op> through(preSplit.images, op);
            TopTools_IndexedDataMapOfShapeListOfShape solidOf;
            if constexpr (std::is_same_v<Op, BRepAlgoAPI_Fuse>)
                TopExp::MapShapesAndUniqueAncestors(op.Shape(), TopAbs_FACE, TopAbs_SOLID, solidOf);
            for (const TopoDS_Shape &p : parts) {
                split ? PropagateProperties(through, p) : PropagateProperties(op, p);
                if constexpr (std::is_same_v<Op, BRepAlgoAPI_Fuse>)
                    split ? CarrySolidProperties(through, solidOf, p) : CarrySolidProperties(op, solidOf, p);
            }
            if (split)
                PreSplitCounted().historySeconds += SecondsSince(start);
            // a result with the meeting line left inside a face is refused (WithFacesCut): not merged first (a loft cut by a
            // cylinder, OCC 1659: 16 s of merging each time)
            if (HasEdgeInsideAFace(op.Shape()) && AreSolidsOnly(parts))
                return op.Shape();
            return FacesMerged(op.Shape());
        }

        // OCC's intersections take far longer where parts sharing faces with a solid come before it (the sheets the pre-split cut
        // from a board's prism, the copper first: 6 s against 0.05 s); the order changes nothing else, the history goes by shape
        TopTools_ListOfShape SolidsFirst(const TopTools_ListOfShape &pieces) {
            TopTools_ListOfShape solids, rest;
            for (const TopoDS_Shape &p : pieces)
                (TopExp_Explorer(p, TopAbs_SOLID).More() ? solids : rest).Append(p);
            solids.Append(rest);
            return solids;
        }

        std::string NameOf(const TopoDS_Face &f) {
            if (const std::string id = IdOf(f); !id.empty())
                return id;
            Bnd_Box box;
            BRepBndLib::Add(f, box);
            return "the face near " + PointText(gp_Pnt((box.CornerMin().XYZ() + box.CornerMax().XYZ()) * 0.5));
        }

        void RefuseNearlyCoincidentFaces(const char *call, const std::vector<TopoDS_Shape> &given) {
            if (!config::state->occ_refuse_nearly_coincident_faces)
                return;
            if (const std::optional<NearFaces> near = NearlyCoincidentFaces(given))
                throw std::invalid_argument(std::string(call) + ": " + NameOf(near->a) + " and " + NameOf(near->b) + " lie within " +
                                            NumberText(near->gap, 3) + " of one another over most of the first one's area: too close for OCC "
                                            "to intersect them, too far apart to be one surface; make them meet exactly or move them apart");
        }

        struct FacePoint {
            TopoDS_Face face;
            gp_Pnt point;
        };

        std::vector<FacePoint> PointsInBoxes(const TopoDS_Shape &part, const std::vector<Bnd_Box> &boxes) {
            const auto isInEveryBox = [&](const gp_Pnt &p) {
                for (const Bnd_Box &b : boxes)
                    if (b.IsOut(p))
                        return false;
                return true;
            };
            std::vector<FacePoint> out;
            for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next()) {
                const TopoDS_Face &face = TopoDS::Face(f.Current());
                const BRepAdaptor_Surface surface(face, false);
                for (const gp_Pnt2d &uv : PointsIn(face))
                    if (const gp_Pnt p = surface.Value(uv.X(), uv.Y()); isInEveryBox(p))
                        out.push_back({face, p});
            }
            return out;
        }

        std::vector<FacePoint> InsideOf(const TopoDS_Shape &part, const std::vector<FacePoint> &points, double tol) {
            std::vector<bool> isIn(points.size(), false);
            for (TopExp_Explorer s(part, TopAbs_SOLID); s.More(); s.Next()) {
                BRepClass3d_SolidClassifier classify(s.Current());
                for (size_t j = 0; j < points.size(); ++j)
                    if (!isIn[j]) {
                        classify.Perform(points[j].point, tol);
                        isIn[j] = classify.State() == TopAbs_IN;
                    }
            }
            std::vector<FacePoint> kept;
            for (size_t j = 0; j < points.size(); ++j)
                if (isIn[j])
                    kept.push_back(points[j]);
            return kept;
        }

        // a point of one part's boundary strictly inside every other part has that part's inside around it, so their common is
        // not empty (OCC 1852, 1643, 1659 return it empty); sampled, so an overlap between the samples goes unseen
        std::optional<TopoDS_Face> FaceInsideTheOthers(const std::vector<TopoDS_Shape> &given) {
            std::vector<Bnd_Box> boxes(given.size());
            for (size_t i = 0; i < given.size(); ++i)
                BRepBndLib::Add(given[i], boxes[i]);
            // ten times OCC's point tolerance: a sample closer to another part's boundary may lie on it
            const double tol = 10.0 * PointTolerance(CompoundOf(given));
            for (size_t k = 0; k < given.size(); ++k) {
                std::vector<FacePoint> points = PointsInBoxes(given[k], boxes);
                for (size_t i = 0; i < given.size() && !points.empty(); ++i)
                    if (i != k)
                        points = InsideOf(given[i], points, tol);
                if (!points.empty())
                    return points.front().face;
            }
            return std::nullopt;
        }

        // the prototype: two solids the check refuses go through px3's own intersection where it takes every pair of their faces;
        // 256 cells keep its spline edges within 1e-9 of the cut on spheres of radius 100
        std::optional<TopoDS_Shape> OwnIntersection(const std::vector<TopoDS_Shape> &given, BooleanOp op) {
            if (!config::state->occ_planex_intersects_analytic_faces || !config::state->occ_refuse_nearly_coincident_faces ||
                given.size() != 2 || !AreSolidsOnly(given) || !NearlyCoincidentFaces(given))
                return std::nullopt;
            return FlattenedBoolean(given[0], given[1], op, 256);
        }

        template <class Run, class Works>
        TopoDS_Shape WithFacesCut(const char *call, const std::vector<TopoDS_Shape> &given, Run run, Works works) {
            const bool isChecked = AreSolidsOnly(given);
            const auto isCut = [&](const TopoDS_Shape &out) { return !isChecked || !HasEdgeInsideAFace(out); };
            const TopoDS_Shape out = WithPreSplitOrWhole(run, [&](const TopoDS_Shape &s) { return works(s) && isCut(s); });
            if (!isCut(out))
                throw std::invalid_argument(std::string(call) +
                                            ": OCC found where the parts meet but did not cut their faces there (it left the meeting line inside a face)");
            return out;
        }

    }

    // solids united are never nothing: OCC's fuse without a solid is OCC failing
    TopoDS_Shape Unify(const std::vector<TopoDS_Shape> &given, bool parallel) {
        if (SlabBooleans())
            if (const std::optional<TopoDS_Shape> slabs = SlabBoolean(given, BooleanOp::Union))
                return *slabs;
        if (const std::optional<TopoDS_Shape> own = OwnIntersection(given, BooleanOp::Union))
            return *own;
        RefuseNearlyCoincidentFaces("Unify", given);
        const auto hasSolid = [&](const TopoDS_Shape &united) {
            return TopExp_Explorer(united, TopAbs_SOLID).More() || !TopExp_Explorer(CompoundOf(given), TopAbs_SOLID).More();
        };
        const TopoDS_Shape united = WithFacesCut("Unify", given, [&](bool split) {
            const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
            TopTools_ListOfShape tools = PiecesOf(parts, 0, parts.size());
            if (tools.Extent() < 2)
                return tools.IsEmpty() ? TopoDS_Shape(CompoundOf({})) : tools.First();
            TopTools_ListOfShape first;
            first.Append(tools.First());
            tools.RemoveFirst();
            return Combined<BRepAlgoAPI_Fuse>(first, tools, parts, parallel, split);
        }, hasSolid);
        if (!hasSolid(united))
            throw std::invalid_argument("Unify: OCC's union of the solids came back without a solid");
        return united;
    }

    // an empty shape (the common part of parts apart) takes nothing away, and nothing loses nothing: OCC's cut fails on an
    // empty list of arguments
    TopoDS_Shape Subtract(const std::vector<TopoDS_Shape> &given, bool parallel) {
        if (SlabBooleans())
            if (const std::optional<TopoDS_Shape> slabs = SlabBoolean(given, BooleanOp::Difference))
                return *slabs;
        if (const std::optional<TopoDS_Shape> own = OwnIntersection(given, BooleanOp::Difference))
            return *own;
        RefuseNearlyCoincidentFaces("Subtract", given);
        return WithFacesCut("Subtract", given, [&](bool split) {
            const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
            const TopTools_ListOfShape objects = PiecesOf(parts, 0, 1), tools = PiecesOf(parts, 1, parts.size());
            if (objects.IsEmpty() || tools.IsEmpty())
                return parts.front();
            return Combined<BRepAlgoAPI_Cut>(objects, tools, parts, parallel, split);
        }, [](const TopoDS_Shape &) { return true; });
    }

    // the common part with an empty shape is empty: OCC's common fails on an empty list of arguments
    TopoDS_Shape Intersect(const std::vector<TopoDS_Shape> &given, bool parallel) {
        if (SlabBooleans())
            if (const std::optional<TopoDS_Shape> slabs = SlabBoolean(given, BooleanOp::Intersection))
                return *slabs;
        if (const std::optional<TopoDS_Shape> own = OwnIntersection(given, BooleanOp::Intersection))
            return *own;
        RefuseNearlyCoincidentFaces("Intersect", given);
        std::optional<TopoDS_Face> inside;
        bool isLooked = false;
        const auto hasSolid = [&](const TopoDS_Shape &common) {
            if (TopExp_Explorer(common, TopAbs_SOLID).More() || !AreSolidsOnly(given))
                return true;
            if (!isLooked) {
                inside = FaceInsideTheOthers(given);
                isLooked = true;
            }
            return !inside;
        };
        const TopoDS_Shape common = WithFacesCut("Intersect", given, [&](bool split) {
            const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
            TopoDS_Shape out = parts.front();
            for (size_t i = 1; i < parts.size(); ++i) {
                const std::vector<TopoDS_Shape> pair{out, parts[i]};
                const TopTools_ListOfShape objects = PiecesOf(pair, 0, 1), tools = PiecesOf(pair, 1, 2);
                if (objects.IsEmpty() || tools.IsEmpty())
                    return TopoDS_Shape(CompoundOf({}));
                out = Combined<BRepAlgoAPI_Common>(objects, tools, pair, parallel, split);
            }
            return out;
        }, hasSolid);
        if (!hasSolid(common))
            throw std::invalid_argument("Intersect: OCC's common of the solids came back empty, but they overlap (" + NameOf(*inside) +
                                        " lies inside every other part)");
        return common;
    }

    // empty shapes left out; OCC's glue fails on fewer than two arguments, and one part is glued as it is
    TopoDS_Shape Glue(const std::vector<TopoDS_Shape> &given, bool parallel) {
        RefuseNearlyCoincidentFaces("Glue", given);
        return WithPreSplitOrWhole([&](bool split) {
            const std::vector<TopoDS_Shape> parts = CopiedForOCC(given);
            TopTools_ListOfShape pieces = PiecesOf(parts, 0, parts.size());
            if (pieces.Extent() < 2)
                return pieces.IsEmpty() ? TopoDS_Shape(CompoundOf({})) : pieces.First();
            TopTools_ListOfShape none;
            const PreSplitParts preSplit = split ? PreSplitTogether(pieces, none) : PreSplitParts();
            pieces = SolidsFirst(pieces);
            const OCCOperation<BRepAlgoAPI_BuilderAlgo> made = OCCOperation<BRepAlgoAPI_BuilderAlgo>::Of(pieces, none, preSplit.planeOf, parallel);
            BRepAlgoAPI_BuilderAlgo &glue = *made.op;
            glue.SetArguments(pieces);
            glue.SetRunParallel(parallel);
            glue.Build();
            if (!glue.IsDone())
                throw std::runtime_error("OCC's glue failed");
            const auto start = std::chrono::steady_clock::now();
            ThroughPreSplit<BRepAlgoAPI_BuilderAlgo> through(preSplit.images, glue);
            for (const TopoDS_Shape &p : parts)
                split ? PropagateProperties(through, p) : PropagateProperties(glue, p);
            if (split)
                PreSplitCounted().historySeconds += SecondsSince(start);
            return glue.Shape();
        });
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
