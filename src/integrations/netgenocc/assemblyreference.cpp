// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/assemblyreference.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRep_Tool.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Dir.hxx>
#include <gp_Vec.hxx>

#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/plane.hpp"

namespace planex2d {

    namespace {

        using assembly::Primitive, assembly::Reference;

        constexpr const char *taken = "an assembly takes a plane, cylinder, cone or sphere face, a line or circle edge, or a vertex";

        // on a convex face the outward normal points away from the axis (a sphere's: from its centre, axis zero)
        bool IsConvex(const TopoDS_Face &f, const Vector3 &onAxis, const Vector3 &axis) {
            const BRepAdaptor_Surface s(f);
            const double u = 0.5 * (s.FirstUParameter() + s.LastUParameter()), v = 0.5 * (s.FirstVParameter() + s.LastVParameter());
            BRepLProp_SLProps props(s, u, v, 1, Precision::Confusion());
            gp_Dir n = props.Normal();
            if (f.Orientation() == TopAbs_REVERSED)
                n.Reverse();
            const Vector3 r = Vector3Of(props.Value().XYZ()) - onAxis;
            return Dot(Vector3Of(n.XYZ()), r - axis * Dot(r, axis)) > 0.0;
        }

        Reference EdgeReference(const TopoDS_Edge &e) {
            const BRepAdaptor_Curve c(e);
            if (c.GetType() == GeomAbs_Line) {
                const gp_Pnt a = BRep_Tool::Pnt(TopExp::FirstVertex(e, true)), b = BRep_Tool::Pnt(TopExp::LastVertex(e, true));
                return {Primitive::Line, Vector3Of(a.XYZ()), Vector3Of(gp_Dir(gp_Vec(a, b)).XYZ())};
            }
            if (c.GetType() == GeomAbs_Circle) {
                const gp_Circ circle = c.Circle();
                return {Primitive::Circle, Vector3Of(circle.Location().XYZ()), Vector3Of(circle.Axis().Direction().XYZ()), circle.Radius()};
            }
            throw std::invalid_argument(std::string(taken) + "; this edge is a " + CurveKind(e));
        }

        Reference FaceReference(const TopoDS_Face &f) {
            const BRepAdaptor_Surface s(f, false);
            switch (s.GetType()) {
                case GeomAbs_Plane: {
                    const gp_Dir n = OutwardNormalOf(s.Plane(), f);
                    return {Primitive::Plane, Vector3Of(s.Plane().Location().XYZ()), Vector3Of(n.XYZ())};
                }
                case GeomAbs_Cylinder: {
                    const gp_Ax1 axis = s.Cylinder().Axis();
                    Reference r{Primitive::Cylinder, Vector3Of(axis.Location().XYZ()), Vector3Of(axis.Direction().XYZ()), s.Cylinder().Radius()};
                    r.convex = IsConvex(f, r.point, r.direction);
                    return r;
                }
                case GeomAbs_Cone: {
                    const gp_Cone cone = s.Cone();
                    const Vector3 axis = Vector3Of(cone.Axis().Direction().XYZ());
                    Reference r{Primitive::Cone, Vector3Of(cone.Apex().XYZ()), cone.SemiAngle() < 0.0 ? -axis : axis, 0.0, std::abs(cone.SemiAngle())};
                    r.convex = IsConvex(f, r.point, r.direction);
                    return r;
                }
                case GeomAbs_Sphere: {
                    Reference r{Primitive::Sphere, Vector3Of(s.Sphere().Location().XYZ()), Vector3{}, s.Sphere().Radius()};
                    r.convex = IsConvex(f, r.point, r.direction);
                    return r;
                }
                default:
                    throw std::invalid_argument(std::string(taken) + "; this face is a " + SurfaceKind(f));
            }
        }

    }

    assembly::Reference ReferenceOf(const TopoDS_Shape &s) {
        switch (s.ShapeType()) {
            case TopAbs_VERTEX:
                return {assembly::Primitive::Point, Vector3Of(BRep_Tool::Pnt(TopoDS::Vertex(s)).XYZ())};
            case TopAbs_EDGE:
                return EdgeReference(TopoDS::Edge(s));
            case TopAbs_FACE:
                return FaceReference(TopoDS::Face(s));
            default:
                throw std::invalid_argument(std::string(taken) + "; a solid is none of them");
        }
    }

}
