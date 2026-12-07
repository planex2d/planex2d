// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Ax2.hxx>

#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    gp_Ax2 AxesAt(const AxisSystem &frame, const Vector3 &p);
    gp_Ax2 AxesBetween(const AxisSystem &frame, const Vector3 &a, const Vector3 &b);
    TopoDS_Shape BoxBetween(const AxisSystem &frame, const Vector3 &a, const Vector3 &b);

    TopoDS_Shape BoxSolid(const gp_Ax2 &a, double l, double w, double h);
    TopoDS_Shape CylinderSolid(const gp_Ax2 &a, double r, double h, double angle);
    TopoDS_Shape ConeSolid(const gp_Ax2 &a, double r1, double r2, double h, double angle);
    inline TopoDS_Shape SphereSolid(const gp_Ax2 &a, double r, double angle) { return BRepPrimAPI_MakeSphere(a, r, angle).Shape(); }
    inline TopoDS_Shape TorusSolid(const gp_Ax2 &a, double r1, double r2, double angle) {
        return BRepPrimAPI_MakeTorus(a, r1, r2, angle).Shape();
    }
    TopoDS_Shape WedgeSolid(const gp_Ax2 &a, double l, double w, double h, double top);
    TopoDS_Shape EllipsoidSolid(const gp_Ax2 &a, double r1, double r2, double r3);

}
