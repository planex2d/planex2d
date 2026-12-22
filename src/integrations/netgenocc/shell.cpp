// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/shell.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepLib.hxx>
#include <BRepOffsetAPI_MakeOffsetShape.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <BRep_Builder.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>

#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/prism.hpp"

namespace planex2d {

    namespace {

        // OCC lists an offset face as generated from its original, not modified
        TopoDS_Face ImageOf(BRepOffsetAPI_MakeOffsetShape &grown, const TopoDS_Face &face) {
            const TopTools_ListOfShape &images = grown.Generated(face);
            if (images.IsEmpty())
                throw std::invalid_argument("Shell(outside=): OCC lost a face while growing the part");
            return TopoDS::Face(images.First());
        }

        // OCC lists the offset faces as generated from the faces they offset
        template <class Builder>
        void CarryToOffsetFaces(Builder &builder, const TopoDS_Shape &original) {
            for (TopExp_Explorer f(original, TopAbs_FACE); f.More(); f.Next()) {
                if (const std::string id = IdOf(f.Current()); !id.empty())
                    PassId(id, builder.Generated(f.Current()));
                if (netgen::OCCGeometry::HaveProperties(f.Current()))
                    for (const TopoDS_Shape &made : builder.Generated(f.Current()))
                        netgen::OCCGeometry::GetProperties(made).Merge(netgen::OCCGeometry::GetProperties(f.Current()));
            }
        }

        std::string NameOfFace(const TopoDS_Face &f) {
            const std::string id = IdOf(f);
            return id.empty() ? "a face" : id;
        }

        // the faces OCC's offset gives the wall of face: those it reaches across tangent edges
        std::vector<TopoDS_Face> TangentChain(const TopoDS_Shape &solid, const TopoDS_Face &face) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_EDGE, TopAbs_FACE, owners);
            std::vector<TopoDS_Face> chain{face};
            for (size_t k = 0; k < chain.size(); ++k)
                for (TopExp_Explorer e(chain[k], TopAbs_EDGE); e.More(); e.Next())
                    for (const TopoDS_Shape &o : owners.FindFromKey(e.Current())) {
                        const TopoDS_Face &next = TopoDS::Face(o);
                        const bool seen = std::any_of(chain.begin(), chain.end(), [&](const TopoDS_Face &f) { return f.IsSame(next); });
                        if (!seen && BRepLib::ContinuityOfFaces(TopoDS::Edge(e.Current()), chain[k], next, Precision::Angular()) >= GeomAbs_G1)
                            chain.push_back(next);
                    }
            return chain;
        }

        void WarnSpreadWalls(const TopoDS_Shape &solid, const std::vector<FaceThickness> &walls, const std::vector<TopoDS_Face> &open,
                             double inside) {
            for (const FaceThickness &w : walls) {
                if (w.t == inside)
                    continue;
                std::string spread;
                for (const TopoDS_Face &f : TangentChain(solid, w.face)) {
                    const bool own = std::any_of(walls.begin(), walls.end(), [&](const FaceThickness &x) { return x.face.IsSame(f) && x.t == w.t; });
                    const bool removed = std::any_of(open.begin(), open.end(), [&](const TopoDS_Face &x) { return x.IsSame(f); });
                    if (!own && !removed)
                        spread += (spread.empty() ? "" : ", ") + NameOfFace(f);
                }
                if (!spread.empty())
                    Warning() << "Shell(others=): OCC gives faces that meet tangentially one wall: " << spread << " get "
                              << NameOfFace(w.face) << "'s " << NumberText(w.t) << ", not " << NumberText(inside);
            }
        }

        bool ShareAnEdge(const TopoDS_Face &a, const TopoDS_Face &b) {
            for (TopExp_Explorer e(a, TopAbs_EDGE); e.More(); e.Next())
                for (TopExp_Explorer o(b, TopAbs_EDGE); o.More(); o.Next())
                    if (e.Current().IsSame(o.Current()))
                        return true;
            return false;
        }

        // OCC thickens a connected shell only: the moved faces in groups that share edges
        std::vector<TopoDS_Shell> ConnectedShells(const std::vector<TopoDS_Face> &faces) {
            std::vector<int> group(faces.size(), -1);
            int groups = 0;
            for (size_t a = 0; a < faces.size(); ++a) {
                if (group[a] >= 0)
                    continue;
                group[a] = groups++;
                std::vector<size_t> todo{a};
                while (!todo.empty()) {
                    const size_t k = todo.back();
                    todo.pop_back();
                    for (size_t b = 0; b < faces.size(); ++b)
                        if (group[b] < 0 && ShareAnEdge(faces[k], faces[b])) {
                            group[b] = group[a];
                            todo.push_back(b);
                        }
                }
            }
            BRep_Builder builder;
            std::vector<TopoDS_Shell> shells(groups);
            for (TopoDS_Shell &shell : shells)
                builder.MakeShell(shell);
            for (size_t k = 0; k < faces.size(); ++k)
                builder.Add(shells[group[k]], faces[k]);
            return shells;
        }

        // a group of moved faces thickened by OCC into a slab; its offset faces take the faces' properties and ids, its
        // sides those of the faces' neighbours, so that they merge with them. OCC's slab holds the moved faces as they
        // are; a side is the slab's other face on a moved face's edge (OCC's Generated of the edge is not the side)
        TopoDS_Shape Slab(const TopoDS_Shell &shell, double t, GeomAbs_JoinType corners, const TopTools_IndexedDataMapOfShapeListOfShape &owners,
                          const TopTools_MapOfShape &moved) {
            const std::string cannot = std::string("Thickness: OCC cannot move the faces by this thickness") +
                                       (corners == GeomAbs_Arc ? "; corners=px.Sharp may fit where moved faces meet" : "");
            BRepOffset_MakeOffset thick;
            try {
                thick.Initialize(shell, t, Precision::Confusion(), BRepOffset_Skin, false, false, corners, true);
                thick.MakeOffsetShape();
            } catch (const Standard_Failure &) {
                throw std::invalid_argument(cannot);
            }
            if (!thick.IsDone() || !TopExp_Explorer(thick.Shape(), TopAbs_SOLID).More())
                throw std::invalid_argument(cannot);
            CarryToOffsetFaces(thick, shell);
            TopTools_IndexedDataMapOfShapeListOfShape slabOwners;
            TopExp::MapShapesAndUniqueAncestors(thick.Shape(), TopAbs_EDGE, TopAbs_FACE, slabOwners);
            const double size = LargestCoordinate(thick.Shape());
            for (TopExp_Explorer e(shell, TopAbs_EDGE); e.More(); e.Next())
                for (const TopoDS_Shape &next : owners.FindFromKey(e.Current()))
                    if (!moved.Contains(next) && slabOwners.Contains(e.Current()))
                        for (const TopoDS_Shape &side : slabOwners.FindFromKey(e.Current()))
                            if (!moved.Contains(side)) {
                                netgen::OCCGeometry::GetProperties(side) = NetgenPropertiesOf(next);
                                if (const std::string id = IdOf(next); !id.empty() && IsOnOneSurface(TopoDS::Face(next), TopoDS::Face(side), size))
                                    SetIdOf(side, id);
                            }
            return thick.Shape();
        }

        // a slab's side and the face it continues, one id on one surface, become one face: the faces around follow the moved
        // ones; where the merge does not hold they stay apart, with a warning
        TopoDS_Shape WithSidesMerged(const TopoDS_Shape &shape) {
            std::map<std::string, std::vector<TopoDS_Face>> byId;
            for (TopExp_Explorer f(shape, TopAbs_FACE); f.More(); f.Next())
                if (const std::string id = IdOf(f.Current()); !id.empty())
                    byId[id].push_back(TopoDS::Face(f.Current()));
            std::vector<std::vector<TopoDS_Face>> groups;
            for (auto &[id, faces] : byId)
                if (faces.size() > 1)
                    groups.push_back(std::move(faces));
            try {
                return MergedFaces(shape, groups);
            } catch (const std::exception &e) {
                Warning() << "Thickness: the faces beside the moved ones stay split: " << e.what();
                return shape;
            }
        }

        // a shell's inner walls in the order of the part's faces they offset
        void NumberWalls(BRepOffset_MakeOffset &thick, const TopoDS_Shape &base, const std::string &scope) {
            int n = 0;
            for (TopExp_Explorer f(base, TopAbs_FACE); f.More(); f.Next())
                for (const TopoDS_Shape &made : thick.Generated(f.Current()))
                    if (made.ShapeType() == TopAbs_FACE && IdOf(made).empty())
                        SetIdOf(made, scope + ".Face." + std::to_string(++n));
        }

    }

    // OCC's thick solid keeps the outer faces and offsets the walls by a negative value inward; an outside thickness
    // first grows the part, then the walls go in by both thicknesses
    TopoDS_Shape Shelled(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &open, double inside, double outside,
                         const std::vector<FaceThickness> &others, GeomAbs_JoinType corners, const std::string &scope) {
        // the grown part's round edges are outside's radius; walls going in further than that collapse them, and OCC
        // gives back the grown part without a hollow
        if (outside > 0.0 && corners == GeomAbs_Arc)
            throw std::invalid_argument("Shell(corners=px.Round, outside=): OCC rounds the grown part but then leaves no hollow; "
                                        "shell with corners=px.Sharp and round the outer edges with Filleted");
        TopoDS_Shape base = solid;
        std::vector<TopoDS_Face> removed = open;
        std::vector<FaceThickness> walls = others;
        if (outside > 0.0) {
            BRepOffsetAPI_MakeOffsetShape grown;
            grown.PerformByJoin(solid, outside, Precision::Confusion(), BRepOffset_Skin, false, false, corners);
            if (!grown.IsDone())
                throw std::invalid_argument("Shell(outside=): OCC cannot grow the part by the outside thickness");
            PropagateProperties(grown, solid);
            base = grown.Shape();
            for (TopoDS_Face &f : removed)
                f = ImageOf(grown, f);
            for (FaceThickness &w : walls)
                w.face = ImageOf(grown, w.face);
        }
        WarnSpreadWalls(base, walls, removed, inside);
        BRepOffset_MakeOffset thick;
        thick.Initialize(base, -(inside + outside), Precision::Confusion(), BRepOffset_Skin, false, false, corners);
        for (const TopoDS_Face &f : removed)
            thick.AddFace(f);
        for (const FaceThickness &w : walls)
            thick.SetOffsetOnFace(w.face, -(w.t + outside));
        // without a face to remove OCC's thick solid is the inner offset alone, so a closed hollow is the part minus it
        if (removed.empty()) {
            thick.MakeOffsetShape();
            if (!thick.IsDone())
                throw std::invalid_argument("Shell: OCC cannot make walls of this thickness; a thinner wall may fit");
            NumberWalls(thick, base, scope);
            const std::vector<TopoDS_Shape> both = CopiedForOCC({base, thick.Shape()});
            TopTools_ListOfShape part, inner;
            part.Append(both[0]);
            inner.Append(both[1]);
            BRepAlgoAPI_Cut hollow;
            hollow.SetArguments(part);
            hollow.SetTools(inner);
            hollow.Build();
            if (!hollow.IsDone() || hollow.HasErrors())
                throw std::runtime_error("Shell: OCC could not hollow the part");
            PropagateProperties(hollow, both[0]);
            PropagateProperties(hollow, both[1]);
            return hollow.Shape();
        }
        thick.MakeThickSolid();
        if (!thick.IsDone())
            throw std::invalid_argument("Shell: OCC cannot make walls of this thickness; a thinner wall may fit");
        PropagateProperties(thick, base);
        NumberWalls(thick, base, scope);
        return thick.Shape();
    }

    namespace {

        // a moved face and a face that stays, meeting tangentially: the slab's side there is a band, a step; whether the other
        // face moves too or the fillet between is set again is for the caller to say
        void WarnBands(const TopTools_IndexedDataMapOfShapeListOfShape &owners, const TopTools_MapOfShape &moved, double t) {
            std::vector<std::string> pairs;
            for (int i = 1; i <= owners.Extent(); ++i) {
                const TopTools_ListOfShape &two = owners(i);
                if (two.Extent() != 2 || moved.Contains(two.First()) == moved.Contains(two.Last()))
                    continue;
                const bool first = moved.Contains(two.First());
                const TopoDS_Face m = TopoDS::Face(first ? two.First() : two.Last()), n = TopoDS::Face(first ? two.Last() : two.First());
                const std::string pair = NameOfFace(m) + " and " + NameOfFace(n);
                if (BRepLib::ContinuityOfFaces(TopoDS::Edge(owners.FindKey(i)), m, n, Precision::Angular()) >= GeomAbs_G1 &&
                    std::find(pairs.begin(), pairs.end(), pair) == pairs.end())
                    pairs.push_back(pair);
            }
            if (pairs.empty())
                return;
            std::string list;
            for (const std::string &p : pairs)
                list += (list.empty() ? "" : ", ") + p;
            Warning() << "Thickness: " << list << " meet tangentially; the first of each moves by " << SolvedText(std::abs(t))
                      << ", the second stays, and a band joins them (a step). To move the second as well, give it too "
                         "(propagate=px.Tangent gives the whole tangent chain); to keep it where it is, thicken without the fillet "
                         "between them and adjust its radius afterwards";
        }

    }

    // the faces move by t along their outward normals as the slabs of them united with the solid or cut from it: OCC's
    // offset of some faces of a solid gives no solid where a moved face meets a face with a hole (a pipe's outside and
    // its ends) or a tangent neighbour, and a wrong one on a casting's outside
    TopoDS_Shape Thickened(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &faces, double t, GeomAbs_JoinType corners) {
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_EDGE, TopAbs_FACE, owners);
        TopTools_MapOfShape moved;
        for (const TopoDS_Face &f : faces)
            moved.Add(f);
        WarnBands(owners, moved, t);
        std::vector<TopoDS_Shape> parts{solid};
        for (const TopoDS_Shell &shell : ConnectedShells(faces))
            parts.push_back(Slab(shell, t, corners, owners, moved));
        return WithSidesMerged(t > 0.0 ? Unify(parts, false) : Subtract(parts, false));
    }

    // t along the surface's normals, t2 against them: the surface first moves by t2 against its normals, then OCC's
    // thickening adds t + t2 along them
    TopoDS_Shape ThickenedSurface(const TopoDS_Shape &surface, double t, double t2, GeomAbs_JoinType corners) {
        if (TopExp_Explorer(surface, TopAbs_SOLID).More())
            throw std::invalid_argument("ThickSurface: the part is a solid; thicken a surface (px3.Shell and px3.Thickness work on solids)");
        if (!TopExp_Explorer(surface, TopAbs_FACE).More())
            throw std::invalid_argument("ThickSurface: the part has no faces");
        TopoDS_Shape base = surface;
        if (t2 != 0.0) {
            BRepOffsetAPI_MakeOffsetShape moved;
            moved.PerformByJoin(surface, -t2, Precision::Confusion(), BRepOffset_Skin, false, false, corners);
            if (!moved.IsDone())
                throw std::invalid_argument("ThickSurface: OCC cannot offset the surface by t2");
            CarryToOffsetFaces(moved, surface);
            base = moved.Shape();
        }
        BRepOffset_MakeOffset thick;
        thick.Initialize(base, t + t2, Precision::Confusion(), BRepOffset_Skin, false, false, corners, true);
        thick.MakeOffsetShape();
        if (!thick.IsDone() || !TopExp_Explorer(thick.Shape(), TopAbs_SOLID).More())
            throw std::invalid_argument("ThickSurface: OCC cannot thicken the surface into a solid by this thickness");
        CarryToOffsetFaces(thick, base);
        if (thick.Shape().ShapeType() != TopAbs_SOLID)
            return thick.Shape();
        TopoDS_Solid solid = TopoDS::Solid(thick.Shape());
        BRepLib::OrientClosedSolid(solid);
        return solid;
    }

}
