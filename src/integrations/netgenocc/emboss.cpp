// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/emboss.hpp"

#include <stdexcept>

#include <BRepLib.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>

#include "planex/integrations/netgenocc/boundaryface.hpp"

namespace planex2d {

    // height along the face's outward normal, negative into the material
    std::vector<TopoDS_Solid> ThickenedRegions(const TopoDS_Face &face, const TopoDS_Shape &outline, double height, const std::string &call) {
        std::vector<TopoDS_Solid> out;
        for (const TopoDS_Face &region : InsideOutlines(face, outline, call, "profile")) {
            BRepOffsetAPI_MakeThickSolid thick;
            thick.MakeThickSolidBySimple(region, height);
            if (!thick.IsDone())
                throw std::runtime_error(call + ": OCC could not thicken the region along the face's normals");
            for (TopExp_Explorer s(thick.Shape(), TopAbs_SOLID); s.More(); s.Next()) {
                TopoDS_Solid solid = TopoDS::Solid(s.Current());
                BRepLib::OrientClosedSolid(solid);
                out.push_back(solid);
            }
        }
        return out;
    }

}
