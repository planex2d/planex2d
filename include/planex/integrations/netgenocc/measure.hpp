// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>
#include <stdexcept>
#include <string>

#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>

#include "planex/core/vector3.hpp"
#include "planex/integrations/netgenocc/export.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d {

    TopoDS_Shape OCCOf(const Planar &s, const AxisSystem &axes);

    struct Nearest3 {
        double d;
        gp_Pnt a, b;
    };
    inline Nearest3 NearestOCC(const TopoDS_Shape &a, const TopoDS_Shape &b) {
        BRepExtrema_DistShapeShape dist(a, b);
        if (!dist.IsDone() || dist.NbSolution() == 0)
            throw std::runtime_error("the distance could not be computed");
        return {dist.Value(), dist.PointOnShape1(1), dist.PointOnShape2(1)};
    }
    inline TopoDS_Shape OCCPoint(const gp_Pnt &p) { return BRepBuilderAPI_MakeVertex(p).Vertex(); }

    struct Mass3 {
        double mass;
        Vector3 center;
    };
    Mass3 MassOf(const TopoDS_Shape &s);
    bool &PlanexIntegrals();
    double MassRelativeError(const TopoDS_Shape &s);
    bool IsSameMassByAdaptiveRule(const TopoDS_Shape &a, const TopoDS_Shape &b, double slack);
    std::array<Vector3, 2> BoundsOf(const TopoDS_Shape &s);
    int CountOf(const TopoDS_Shape &s, TopAbs_ShapeEnum kind);
    Vector3 MidpointOf(const TopoDS_Edge &e);
    const char *SurfaceKind(const TopoDS_Face &f);
    const char *CurveKind(const TopoDS_Edge &e);

    // the measures of a part, a solid, a face, an edge or a vertex; what its kind has none of stays empty
    struct Measured3 {
        std::string type;
        int solids = 0, faces = 0, edges = 0;
        double volume = 0.0, area = 0.0, length = 0.0;
        Vector3 center;
        Matrix3 inertia{};
        std::array<Vector3, 2> box;
        std::optional<Vector3> direction, normal;
        // a point on the axis and its direction
        std::optional<std::array<Vector3, 2>> axis;
        std::optional<double> radius, radius2, halfAngle, angle;
        std::optional<Section> section;
    };
    Measured3 MeasureOf(const TopoDS_Shape &s);
    std::optional<double> RadiusOf(const TopoDS_Edge &e);

    struct Between3 {
        double distance;
        Vector3 a, b;
        std::optional<double> angle, axisDistance;
    };
    Between3 BetweenOf(const TopoDS_Shape &a, const TopoDS_Shape &b);

}
