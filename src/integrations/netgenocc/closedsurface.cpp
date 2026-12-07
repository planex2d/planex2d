// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/closedsurface.hpp"

#include <optional>
#include <stdexcept>
#include <vector>

#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepCheck_Shell.hxx>
#include <BRepLib.hxx>
#include <BRepLib_FindSurface.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <Geom_Plane.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>

#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/boundaryface.hpp"
#include "planex/integrations/netgenocc/joined.hpp"

namespace planex2d {

    namespace {

        std::string CenterText(const TopoDS_Shape &s) {
            Bnd_Box box;
            BRepBndLib::Add(s, box, false);
            const gp_Pnt c = box.CornerMin().Translated(0.5 * gp_Vec(box.CornerMin(), box.CornerMax()));
            return "(" + NumberText(c.X()) + ", " + NumberText(c.Y()) + ", " + NumberText(c.Z()) + ")";
        }

        struct Cap {
            gp_Pln plane;
            std::vector<TopoDS_Wire> loops;
        };

        std::vector<Cap> Caps(const TopoDS_Compound &openings, double tol, const std::string &call) {
            std::vector<Cap> caps;
            for (TopoDS_Iterator w(openings); w.More(); w.Next()) {
                const TopoDS_Wire loop = TopoDS::Wire(BRepBuilderAPI_Copy(w.Value()).Shape());
                BRepLib_FindSurface found(loop, tol, true);
                if (!found.Found())
                    throw std::invalid_argument(call + ": the opening around " + CenterText(loop) + " is not planar; close it first with px3.Face "
                                                       "and px3.Join");
                const gp_Pln plane = Handle(Geom_Plane)::DownCast(found.Surface())->Pln();
                bool placed = false;
                for (Cap &c : caps)
                    if (!placed && c.plane.Axis().IsParallel(plane.Axis(), 1e-9) && c.plane.Distance(plane.Location()) <= tol) {
                        c.loops.push_back(loop);
                        placed = true;
                    }
                if (!placed)
                    caps.push_back({plane, {loop}});
            }
            return caps;
        }

    }

    TopoDS_Solid ClosedSurface(const TopoDS_Shape &surface, const std::string &call) {
        if (TopExp_Explorer(surface, TopAbs_SOLID).More())
            throw std::invalid_argument(call + ": the part is a solid already");
        std::vector<TopoDS_Shape> faces;
        for (TopExp_Explorer f(surface, TopAbs_FACE); f.More(); f.Next())
            faces.push_back(f.Current());
        if (faces.empty())
            throw std::invalid_argument(call + ": the part has no faces");
        const TopoDS_Shape joined = JoinedFaces(faces);
        if (joined.ShapeType() == TopAbs_COMPOUND)
            throw std::invalid_argument(call + ": the part is several separate surfaces; join them first with px3.Join(parts, tol)");
        const double tol = OwnTolerance({surface});
        ShapeAnalysis_FreeBounds free(joined, false, false);
        if (TopExp_Explorer(free.GetOpenWires(), TopAbs_EDGE).More())
            throw std::invalid_argument(call + ": the surface's free edges around " + CenterText(free.GetOpenWires()) + " form no closed loop");
        std::vector<TopoDS_Shape> all = faces;
        for (const Cap &c : Caps(free.GetClosedWires(), tol, call))
            for (const TopoDS_Face &f : NestedFaces(c.plane, c.loops))
                all.push_back(f);
        TopoDS_Shape sewn = SewnFaces(all, tol);
        // OCC's sewing gives a single face back as it is
        if (sewn.ShapeType() == TopAbs_FACE) {
            BRep_Builder builder;
            TopoDS_Shell shell;
            builder.MakeShell(shell);
            builder.Add(shell, sewn);
            sewn = shell;
        }
        if (sewn.ShapeType() != TopAbs_SHELL || BRepCheck_Shell(TopoDS::Shell(sewn)).Closed() != BRepCheck_NoError)
            throw std::runtime_error(call + ": OCC could not close the surface with its caps");
        TopoDS_Solid solid = BRepBuilderAPI_MakeSolid(TopoDS::Shell(sewn)).Solid();
        BRepLib::OrientClosedSolid(solid);
        return solid;
    }

}
