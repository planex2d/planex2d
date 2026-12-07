// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/primitives.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <vector>

#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeWedge.hxx>
#include <BRepPrim_OneAxis.hxx>
#include <BRepPrim_Wedge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax3.hxx>
#include <gp_GTrsf.hxx>
#include <gp_Mat.hxx>
#include <gp_Trsf.hxx>

#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"

namespace planex2d {

    namespace {

        std::vector<TopoDS_Face> FacesOf(BRepPrim_Wedge &wedge, const std::vector<BRepPrim_Direction> &order) {
            std::vector<TopoDS_Face> out;
            for (BRepPrim_Direction d : order)
                if (wedge.HasFace(d))
                    out.push_back(wedge.Face(d));
            return out;
        }

        // a point given in the frame's (h, v, normal)
        Vector3 InFrame(const AxisSystem &frame, const Vector3 &p) {
            return frame.Origin() + frame.XDirection() * p.x + frame.YDirection() * p.y + frame.Normal() * p.z;
        }

        // a pad's order, a partial turn's two cut faces first and last as a revolve lists them
        std::vector<TopoDS_Face> TurnOrder(BRepPrim_OneAxis &p) {
            std::vector<TopoDS_Face> out;
            if (p.HasSides())
                out.push_back(p.StartFace());
            if (p.HasBottom())
                out.push_back(p.BottomFace());
            out.push_back(p.LateralFace());
            if (p.HasTop())
                out.push_back(p.TopFace());
            if (p.HasSides())
                out.push_back(p.EndFace());
            return out;
        }

    }

    gp_Ax2 AxesAt(const AxisSystem &frame, const Vector3 &p) {
        return {gp_Pnt(ToOCC(InFrame(frame, p))), gp_Dir(ToOCC(frame.Normal())), gp_Dir(ToOCC(frame.XDirection()))};
    }

    // a and b in the frame, not the same point: the axis from a towards b, the x direction the frame's h laid across it
    // (its v where h runs along it)
    gp_Ax2 AxesBetween(const AxisSystem &frame, const Vector3 &a, const Vector3 &b) {
        const Vector3 from = InFrame(frame, a), along = Normalized(InFrame(frame, b) - from);
        const Vector3 &x = InPlane(along, frame.XDirection()) ? frame.XDirection() : frame.YDirection();
        return {gp_Pnt(ToOCC(from)), gp_Dir(ToOCC(along)), gp_Dir(ToOCC(x))};
    }

    // corners a and b in the frame, apart along each of its directions: the box from its corner lowest along them
    TopoDS_Shape BoxBetween(const AxisSystem &frame, const Vector3 &a, const Vector3 &b) {
        const Vector3 low{std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
        return BoxSolid(AxesAt(frame, low), std::abs(b.x - a.x), std::abs(b.y - a.y), std::abs(b.z - a.z));
    }

    // a pad's order: bottom, -y, +x, +y, -x, top
    TopoDS_Shape BoxSolid(const gp_Ax2 &a, double l, double w, double h) {
        BRepPrimAPI_MakeBox box(a, l, w, h);
        const TopoDS_Shape solid = box.Shape();
        return InFaceOrder(solid, FacesOf(box.Wedge(), {BRepPrim_ZMin, BRepPrim_YMin, BRepPrim_XMax, BRepPrim_YMax, BRepPrim_XMin, BRepPrim_ZMax}));
    }

    TopoDS_Shape CylinderSolid(const gp_Ax2 &a, double r, double h, double angle) {
        BRepPrimAPI_MakeCylinder cylinder(a, r, h, angle);
        const TopoDS_Shape solid = cylinder.Shape();
        return InFaceOrder(solid, TurnOrder(cylinder.Cylinder()));
    }

    TopoDS_Shape ConeSolid(const gp_Ax2 &a, double r1, double r2, double h, double angle) {
        BRepPrimAPI_MakeCone cone(a, r1, r2, h, angle);
        const TopoDS_Shape solid = cone.Shape();
        return InFaceOrder(solid, TurnOrder(cone.Cone()));
    }

    // OCC's wedge rises along its frame's y axis and tapers in x; planex's along the plane's normal, its depth w along
    // the plane's v from the corner, so the frame's -z is the plane's v
    TopoDS_Shape WedgeSolid(const gp_Ax2 &a, double l, double w, double h, double top) {
        const gp_Ax2 frame(a.Location().Translated(gp_Vec(a.YDirection()) * w), a.YDirection().Reversed(), a.XDirection());
        BRepPrimAPI_MakeWedge wedge(frame, l, h, w, top);
        const TopoDS_Shape solid = wedge.Shape();
        return InFaceOrder(solid, FacesOf(wedge.Wedge(), {BRepPrim_YMin, BRepPrim_ZMax, BRepPrim_XMax, BRepPrim_ZMin, BRepPrim_XMin, BRepPrim_YMax}));
    }

    TopoDS_Shape EllipsoidSolid(const gp_Ax2 &a, double r1, double r2, double r3) {
        gp_GTrsf stretch;
        stretch.SetVectorialPart(gp_Mat(r1, 0.0, 0.0, 0.0, r2, 0.0, 0.0, 0.0, r3));
        const TopoDS_Shape unit = BRepBuilderAPI_GTransform(BRepPrimAPI_MakeSphere(1.0).Shape(), stretch, true).Shape();
        gp_Trsf place;
        place.SetDisplacement(gp_Ax3(), gp_Ax3(a));
        return BRepBuilderAPI_Transform(unit, place, true).Shape();
    }

}
