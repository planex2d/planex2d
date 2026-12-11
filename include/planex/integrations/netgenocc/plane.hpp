// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>

#include <BRepAdaptor_Surface.hxx>
#include <BRepLib_FindSurface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>

#include "planex/core/axissystem.hpp"
#include "planex/integrations/netgenocc/convert.hpp"

namespace planex2d {

    gp_Pln PlaneOf(const TopoDS_Shape &shape, const std::string &call);

    // out of the face's solid: the surface's normal is X x Y, against the frame's axis where the frame is left-handed (a
    // mirrored plane), and the face's orientation turns it round
    inline gp_Dir OutwardNormalOf(const gp_Pln &surface, const TopoDS_Face &face) {
        const bool along = surface.Position().Direct() == (face.Orientation() != TopAbs_REVERSED);
        return along ? surface.Axis().Direction() : surface.Axis().Direction().Reversed();
    }

    // the normal points out of the face's solid; the adaptor without the face's (u, v) bounds, which would walk all its edges
    //
    inline std::optional<gp_Pln> FlatPlaneOf(const TopoDS_Face &face) {
        const BRepAdaptor_Surface s(face, false);
        if (s.GetType() != GeomAbs_Plane)
            return std::nullopt;
        const gp_Pln p = s.Plane();
        return p.Position().Direct() && face.Orientation() != TopAbs_REVERSED ? p : gp_Pln(p.Location(), OutwardNormalOf(p, face));
    }

    // the plane of a planar OCC shape, its origin the global origin projected onto it
    inline AxisSystem SketchAxes(const TopoDS_Shape &shape, const std::optional<Vector3> &origin, const std::optional<Vector3> &axis,
                                 const std::string &call) {
        const gp_Pln plane = PlaneOf(shape, call);
        return SketchAxes(AxesAlong(Vector3Of(plane.Location().XYZ()), Vector3Of(plane.Axis().Direction().XYZ())),
                          origin.value_or(Vector3{}), axis, call);
    }

}
