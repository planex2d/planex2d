// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include <BRepBuilderAPI_TransitionMode.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt2d.hxx>

namespace planex2d {

    struct SweepCall {
        std::string call;
        TopoDS_Wire spine;
        std::optional<gp_Dir> direction;
        std::optional<TopoDS_Shape> surface;
        std::vector<gp_Pnt2d> angles;
        bool fixed = false;
        // the profile's plane, when its origin goes onto the spine's start, its normal along the spine there
        std::optional<gp_Ax3> moveToPath;
        std::vector<TopoDS_Wire> guides;
        BRepBuilderAPI_TransitionMode corners = BRepBuilderAPI_RightCorner;
    };

    TopoDS_Shape SweepSolid(const TopoDS_Shape &profile, const SweepCall &c);
    TopoDS_Shape SweptSurface(const TopoDS_Shape &wires, const SweepCall &c);
    TopoDS_Shape SweptCutSolid(const TopoDS_Shape &target, const TopoDS_Shape &profile, const SweepCall &c, const std::string &scope);

}
