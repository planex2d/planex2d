// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/draft.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>

#include <BRepOffsetAPI_DraftAngle.hxx>
#include <BRepTools.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Wire.hxx>

#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/plane.hpp"

namespace planex2d {

    namespace {

        bool Holds(const std::vector<TopoDS_Face> &faces, const TopoDS_Shape &f) {
            return std::any_of(faces.begin(), faces.end(), [&](const TopoDS_Face &x) { return x.IsSame(f); });
        }

        // the faces beyond the edges of the face's holes: the walls of what is cut into it
        std::vector<TopoDS_Face> WallsOf(const TopoDS_Face &face, const TopTools_IndexedDataMapOfShapeListOfShape &owners) {
            const TopoDS_Wire outer = BRepTools::OuterWire(face);
            std::vector<TopoDS_Face> walls;
            for (TopoDS_Iterator w(face); w.More(); w.Next())
                if (!w.Value().IsSame(outer))
                    for (TopExp_Explorer e(w.Value(), TopAbs_EDGE); e.More(); e.Next())
                        for (const TopoDS_Shape &f : owners.FindFromKey(e.Current()))
                            if (!f.IsSame(face) && !Holds(walls, f))
                                walls.push_back(TopoDS::Face(f));
            return walls;
        }

        // the floors of recesses cut into a drafted face: beyond its holes' walls, flat and facing the same way, not drafted
        // themselves; OCC's draft does not reach them through the walls
        std::vector<TopoDS_Face> RecessFloors(const TopoDS_Face &face, const std::vector<TopoDS_Face> &drafted,
                                              const TopTools_IndexedDataMapOfShapeListOfShape &owners) {
            const std::optional<gp_Pln> plane = FlatPlaneOf(face);
            std::vector<TopoDS_Face> floors;
            if (!plane)
                return floors;
            for (const TopoDS_Face &wall : WallsOf(face, owners))
                for (TopExp_Explorer e(wall, TopAbs_EDGE); e.More(); e.Next())
                    for (const TopoDS_Shape &f : owners.FindFromKey(e.Current())) {
                        const std::optional<gp_Pln> p = FlatPlaneOf(TopoDS::Face(f));
                        if (p && !f.IsSame(face) && !Holds(drafted, f) && !Holds(floors, f) &&
                            p->Axis().Direction().IsParallel(plane->Axis().Direction(), Precision::Angular()) &&
                            p->Axis().Direction().Dot(plane->Axis().Direction()) > 0.0)
                            floors.push_back(TopoDS::Face(f));
                    }
            return floors;
        }

        std::string CannotDraft(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &faces, const std::vector<std::string> &ids) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_EDGE, TopAbs_FACE, owners);
            for (size_t k = 0; k < faces.size(); ++k) {
                std::string floors;
                for (const TopoDS_Face &f : RecessFloors(faces[k], faces, owners))
                    floors += (floors.empty() ? "" : ", ") + (IdOf(f).empty() ? std::string("a face") : IdOf(f));
                if (!floors.empty())
                    return "Draft: OCC could not draft " + ids[k] + " with the recess in it; give its floor " + floors +
                           " too (the recess then stays parallel to the drafted face), or draft before cutting the recess";
            }
            return "Draft: OCC could not draft the faces";
        }

    }

    // angle in radians; positive narrows the part along the pull direction away from the neutral plane
    TopoDS_Shape Drafted(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &faces, const std::vector<std::string> &ids, double angle,
                         const gp_Pln &neutral, const gp_Dir &pull) {
        BRepOffsetAPI_DraftAngle draft(solid);
        for (size_t k = 0; k < faces.size(); ++k) {
            draft.Add(faces[k], pull, angle, neutral);
            if (!draft.AddDone())
                throw std::invalid_argument("Draft: OCC cannot draft " + ids[k] + "; a smaller angle or another neutral may work");
        }
        draft.Build();
        if (!draft.IsDone())
            throw std::invalid_argument(CannotDraft(solid, faces, ids));
        PropagateProperties(draft, solid);
        PropagateToModifiedFaces(draft, solid);
        return draft.Shape();
    }

}
