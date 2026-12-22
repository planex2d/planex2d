// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <vector>

#include <TopoDS_Face.hxx>
#include <gp_Pnt2d.hxx>
#include <TopoDS_Shape.hxx>

namespace planex2d {

    struct NearFaces {
        TopoDS_Face a, b;
        double gap;
    };

    std::vector<gp_Pnt2d> PointsIn(const TopoDS_Face &f);
    std::optional<NearFaces> NearlyCoincidentFaces(const std::vector<TopoDS_Shape> &parts);

}
