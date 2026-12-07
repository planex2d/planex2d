// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Ax1.hxx>

namespace planex2d {

    std::vector<TopoDS_Solid> RevolvedSolids(const TopoDS_Shape &profile, const gp_Ax1 &axis, double angle, double angle2, const char *call);

    TopoDS_Shape RevolveSolid(const TopoDS_Shape &profile, const gp_Ax1 &axis, double angle, double angle2);
    TopoDS_Shape RevolvedSurface(const TopoDS_Shape &wires, const gp_Ax1 &axis, double angle, double angle2);
    TopoDS_Shape RevolvedCutSolid(const TopoDS_Shape &target, const TopoDS_Shape &profile, const gp_Ax1 &axis, double angle, double angle2,
                                  const std::string &scope);

}
