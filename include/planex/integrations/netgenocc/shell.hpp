// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <GeomAbs_JoinType.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>

namespace planex2d {

    struct FaceThickness {
        TopoDS_Face face;
        double t;
    };

    TopoDS_Shape Shelled(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &open, double inside, double outside,
                         const std::vector<FaceThickness> &others, GeomAbs_JoinType corners, const std::string &scope);
    TopoDS_Shape Thickened(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &faces, double t, GeomAbs_JoinType corners);
    TopoDS_Shape ThickenedSurface(const TopoDS_Shape &surface, double t, double t2, GeomAbs_JoinType corners);

}
