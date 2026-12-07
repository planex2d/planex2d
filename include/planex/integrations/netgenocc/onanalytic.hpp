// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <BRepAdaptor_Surface.hxx>
#include <Geom2d_Curve.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

namespace planex2d {

    bool IsAnalytic(const BRepAdaptor_Surface &s);
    gp_Vec NormalAtMiddle(const TopoDS_Face &face);
    double DistanceToAnalytic(const BRepAdaptor_Surface &s, const gp_Pnt &p);
    bool IsOnSurfaceOf(const TopoDS_Face &freeForm, const TopoDS_Face &analytic, double tol);
    bool IsSameSense(const TopoDS_Face &freeForm, const TopoDS_Face &analytic);
    Handle(Geom2d_Curve) CurveOnAnalytic(const TopoDS_Edge &edge, const BRepAdaptor_Surface &s, double tol);
    Handle(Geom2d_Curve) PoleCurveOnAnalytic(const TopoDS_Edge &edge, const TopoDS_Face &holder, const BRepAdaptor_Surface &s);

}
