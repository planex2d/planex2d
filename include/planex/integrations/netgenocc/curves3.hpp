// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include "planex/core/config.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/interpolate.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    struct CurvePoint {
        gp_Pnt point;
        gp_Vec tangent;
    };

    Shape3 CurveOf(const TopoDS_Shape &s, const std::string &id);

    TopoDS_Edge LineEdge(const gp_Pnt &a, const gp_Pnt &b);
    TopoDS_Edge ArcThrough(const gp_Pnt &a, const gp_Pnt &through, const gp_Pnt &b);
    TopoDS_Edge ArcAround(const gp_Pnt &a, const gp_Pnt &b, const gp_Pnt &center, bool longWay);
    TopoDS_Edge ArcLeaving(const gp_Pnt &a, const gp_Vec &tangent, const gp_Pnt &b);
    TopoDS_Edge ArcOfRadius(const gp_Pnt &a, const gp_Pnt &b, double r, const gp_Dir &normal, bool longWay);
    TopoDS_Wire PolylineWire(const std::vector<gp_Pnt> &points, bool closed, const std::map<size_t, double> &radii);
    TopoDS_Edge SplineEdge(const Curve<double, Vector3> &c);
    TopoDS_Edge SplineThrough(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                              SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings);
    TopoDS_Edge ConnectEdge(const CurvePoint &from, const gp_Vec &k0, const CurvePoint &to, const gp_Vec &k1, bool curvature, double tension0,
                            double tension1);

    std::vector<TopoDS_Edge> CurveEdges(const TopoDS_Shape &curve);
    TopoDS_Shape CutCurve(const TopoDS_Shape &curve, const TopoDS_Shape &cutter, const std::string &call);
    TopoDS_Shape TrimmedCurve(const TopoDS_Shape &curve, const TopoDS_Shape &cutter, const gp_Pnt &near, bool reverse);
    TopoDS_Shape SectionOf(const TopoDS_Shape &a, const TopoDS_Shape &b, const std::string &call);
    TopoDS_Edge ExtendedEdge(const TopoDS_Edge &e, bool atEnd, double length, bool curvature);
    TopoDS_Edge ExtendedUntil(const TopoDS_Edge &e, bool atEnd, const TopoDS_Shape &target, bool curvature);

    struct FilletedCorner {
        TopoDS_Edge a, arc, b;
    };
    FilletedCorner FilletCorner(const TopoDS_Edge &a, const TopoDS_Edge &b, const gp_Pnt &corner, double r, bool curvature);
    TopoDS_Shape ReplacedEdges(const TopoDS_Shape &curve, const std::vector<std::pair<TopoDS_Shape, TopoDS_Edge>> &swaps);

    std::optional<gp_Pnt> FirstHit(const gp_Pnt &from, const gp_Dir &d, const TopoDS_Shape &target);
    std::optional<gp_Pnt> FirstHit(const gp_Pnt &from, const gp_Dir &d, const gp_Pln &plane);

    CurvePoint PointAlong(const TopoDS_Edge &e, double fraction);
    CurvePoint NearestOn(const TopoDS_Edge &e, const gp_Pnt &p);
    gp_Vec CurvatureAt(const TopoDS_Edge &e, double fraction);
    std::optional<gp_Pnt> CenterOf(const TopoDS_Edge &e);
    bool IsStraight(const TopoDS_Edge &e);
    gp_Dir NormalNear(const TopoDS_Face &f, const gp_Pnt &p);

}
