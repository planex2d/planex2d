// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/joined.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <BRep_Tool.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <ShapeFix_Wire.hxx>
#include <TopExp_Explorer.hxx>
#include <TopExp.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>

#include "planex/core/config.hpp"
#include "planex/core/disjointsets.hpp"
#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    namespace {

        TopoDS_Shape OneOrCompound(const std::vector<TopoDS_Shape> &pieces) { return pieces.size() == 1 ? pieces.front() : CompoundOf(pieces); }

        // netgen keeps properties only on solids, faces, edges and vertices and warns for a compound, shell or wire: the
        // pieces of from's type in it take them, and its id numbered under it, as a split's pieces
        void CarryProperties(const TopoDS_Shape &from, const TopoDS_Shape &to) {
            if (from.IsSame(to))
                return;
            TopTools_ListOfShape pieces;
            for (TopExp_Explorer piece(to, from.ShapeType()); piece.More(); piece.Next())
                pieces.Append(piece.Current());
            if (netgen::OCCGeometry::HaveProperties(from))
                for (const TopoDS_Shape &piece : pieces)
                    netgen::OCCGeometry::GetProperties(piece).Merge(netgen::OCCGeometry::GetProperties(from));
            if (const std::string id = IdOf(from); !id.empty())
                PassId(id, pieces);
        }

    }

    TopoDS_Shape JoinedFaces(const std::vector<TopoDS_Shape> &faces) {
        TopTools_IndexedMapOfShape index;
        for (const TopoDS_Shape &f : faces)
            index.Add(f);
        BRep_Builder builder;
        TopoDS_Compound all;
        builder.MakeCompound(all);
        for (int i = 1; i <= index.Extent(); ++i)
            builder.Add(all, index(i));
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndUniqueAncestors(all, TopAbs_EDGE, TopAbs_FACE, owners);
        DisjointSets groups((size_t)index.Extent());
        for (int e = 1; e <= owners.Extent(); ++e)
            for (const TopoDS_Shape &f : owners(e))
                groups.Join((size_t)index.FindIndex(owners(e).First()) - 1, (size_t)index.FindIndex(f) - 1);
        std::vector<std::vector<TopoDS_Shape>> members((size_t)index.Extent());
        for (int i = 1; i <= index.Extent(); ++i)
            members[groups.Find((size_t)i - 1)].push_back(index(i));
        std::vector<TopoDS_Shape> pieces;
        for (const std::vector<TopoDS_Shape> &m : members) {
            if (m.size() < 2) {
                if (!m.empty())
                    pieces.push_back(m.front());
                continue;
            }
            TopoDS_Shell shell;
            builder.MakeShell(shell);
            for (const TopoDS_Shape &f : m)
                builder.Add(shell, f);
            pieces.push_back(shell);
        }
        return OneOrCompound(pieces);
    }

    TopoDS_Shape JoinedEdges(const std::vector<TopoDS_Shape> &edges) {
        Handle(TopTools_HSequenceOfShape) loose = new TopTools_HSequenceOfShape;
        TopTools_IndexedMapOfShape index;
        for (const TopoDS_Shape &e : edges)
            index.Add(e);
        for (int i = 1; i <= index.Extent(); ++i)
            loose->Append(index(i));
        Handle(TopTools_HSequenceOfShape) wires;
        ShapeAnalysis_FreeBounds::ConnectEdgesToWires(loose, Precision::Confusion(), true, wires);
        std::vector<TopoDS_Shape> pieces;
        for (int i = 1; i <= wires->Length(); ++i)
            pieces.push_back(wires->Value(i));
        return OneOrCompound(pieces);
    }

    // 1e-7 of the parts' size: a curve fitted to another (a blend's rim on a pipe's circle) stays within it, not within
    // the edges' own OCC tolerance
    double OwnTolerance(const std::vector<TopoDS_Shape> &shapes) {
        double tol = Precision::Confusion();
        Bnd_Box box;
        for (const TopoDS_Shape &s : shapes) {
            BRepBndLib::Add(s, box);
            for (TopExp_Explorer e(s, TopAbs_EDGE); e.More(); e.Next())
                tol = std::max(tol, BRep_Tool::Tolerance(TopoDS::Edge(e.Current())));
        }
        return box.IsVoid() ? tol : std::max(tol, 1e-7 * std::sqrt(box.SquareExtent()));
    }

    // surfaces that share their edges already leave OCC's sewing nothing to sew, yet make one shell
    TopoDS_Shape SewnFaces(const std::vector<TopoDS_Shape> &faces, double tol) {
        BRepBuilderAPI_Sewing sew(tol);
        for (const TopoDS_Shape &f : faces)
            sew.Add(f);
        sew.Perform();
        if (faces.size() > 1 && sew.NbContigousEdges() == 0 && Unwrapped(sew.SewedShape()).ShapeType() != TopAbs_SHELL)
            Warning() << "px3.Join: no edges of the surfaces meet within tol = " << NumberText(tol) << ", nothing is joined; a larger "
                      << "tol joins wider gaps";
        for (const TopoDS_Shape &f : faces)
            for (TopAbs_ShapeEnum type : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
                for (TopExp_Explorer e(f, type); e.More(); e.Next())
                    if (sew.IsModifiedSubShape(e.Current()))
                        CarryProperties(e.Current(), sew.ModifiedSubShape(e.Current()));
        return sew.SewedShape();
    }

    // OCC connects the edges within tol and then merges the ends, edge for edge in the same order
    TopoDS_Shape ConnectedEdges(const std::vector<TopoDS_Shape> &edges, double tol) {
        Handle(TopTools_HSequenceOfShape) loose = new TopTools_HSequenceOfShape;
        for (const TopoDS_Shape &e : edges)
            loose->Append(e);
        Handle(TopTools_HSequenceOfShape) wires;
        ShapeAnalysis_FreeBounds::ConnectEdgesToWires(loose, tol, false, wires);
        std::vector<TopoDS_Shape> pieces;
        for (int i = 1; i <= wires->Length(); ++i) {
            const TopoDS_Wire chain = TopoDS::Wire(wires->Value(i));
            ShapeFix_Wire fix;
            fix.Load(chain);
            fix.SetPrecision(tol);
            fix.FixConnected(tol);
            const TopoDS_Wire joined = fix.Wire();
            TopoDS_Iterator before(chain), after(joined);
            for (; before.More() && after.More(); before.Next(), after.Next())
                CarryProperties(before.Value(), after.Value());
            pieces.push_back(joined);
        }
        return OneOrCompound(pieces);
    }

    TopoDS_Shape Joined(const std::vector<TopoDS_Shape> &parts, const std::optional<double> &tol, const std::string &call) {
        std::vector<TopoDS_Shape> faces, edges;
        for (const TopoDS_Shape &p : parts) {
            if (TopExp_Explorer(p, TopAbs_SOLID).More())
                throw std::invalid_argument(call + ": joins surfaces and curves; a part is a solid (combine solids with px3.Unify or px3.Glue)");
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndAncestors(p, TopAbs_EDGE, TopAbs_FACE, owners);
            for (TopExp_Explorer f(p, TopAbs_FACE); f.More(); f.Next())
                faces.push_back(f.Current());
            for (int e = 1; e <= owners.Extent(); ++e)
                if (owners(e).IsEmpty())
                    edges.push_back(owners.FindKey(e));
        }
        if (!faces.empty() && !edges.empty())
            throw std::invalid_argument(call + ": surfaces and curves at once; join each in a call of its own");
        if (faces.empty() && edges.empty())
            throw std::invalid_argument(call + ": nothing to join");
        const double t = tol ? *tol : OwnTolerance(parts);
        return faces.empty() ? ConnectedEdges(edges, t) : SewnFaces(faces, t);
    }

}
