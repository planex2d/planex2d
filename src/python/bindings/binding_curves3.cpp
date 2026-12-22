// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_px3.hpp"
#include "bindingargs.hpp"

#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <BRepBuilderAPI_MakeVertex.hxx>
#include <TopoDS.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/curves3.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/partsplit.hpp"

namespace {

    gp_Pnt PointArg(const py::handle &h, const std::string &call) { return gp_Pnt(ToOCC(Point3Arg(h, call))); }

    TopoDS_Edge EdgeArg(const py::handle &h, const std::string &call) {
        const std::optional<TopoDS_Shape> s = OCCShapeOf(h);
        if (!s || Unwrapped(*s).ShapeType() != TopAbs_EDGE)
            throw py::type_error(call + ": " + py::repr(h).cast<std::string>() + " is no edge");
        return TopoDS::Edge(Unwrapped(*s));
    }

    py::tuple Tuple3(const gp_XYZ &p) { return py::make_tuple(p.X(), p.Y(), p.Z()); }

    std::optional<TopoDS_Shape> ShapesOf(const py::handle &h, const std::string &call) {
        if (!py::isinstance<py::list>(h))
            return OCCShapeOf(h);
        std::vector<TopoDS_Shape> all;
        for (const py::handle &x : h) {
            const std::optional<TopoDS_Shape> s = OCCShapeOf(x);
            if (!s)
                throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no shape");
            all.push_back(*s);
        }
        return TopoDS_Shape(CompoundOf(all));
    }

    TopoDS_Shape CutterOf(const py::handle &h, const TopoDS_Shape &near, const std::string &call) {
        if (IsOneXYZ(h))
            return BRepBuilderAPI_MakeVertex(PointArg(h, call)).Vertex();
        if (const std::optional<TopoDS_Shape> s = ShapesOf(h, call))
            return *s;
        const AxisSystem a = AxesArg(h, call);
        return PlaneCutter(gp_Pln(gp_Pnt(ToOCC(a.Origin())), gp_Dir(ToOCC(a.Normal()))), near);
    }

    py::tuple PointTuple(const CurvePoint &c) { return py::make_tuple(Tuple3(c.point.XYZ()), Tuple3(c.tangent.XYZ())); }

}

void BindCurves3(py::module_ &m) {
    m.def("_CurveVertex", [](const py::object &point, const std::string &id) {
        return CurveOf(BRepBuilderAPI_MakeVertex(PointArg(point, "Vertex")).Vertex(), id);
    }, py::arg("point"), py::arg("id"));
    m.def("_CurveLine", [](const py::object &a, const py::object &b, const std::string &id) {
        return CurveOf(LineEdge(PointArg(a, "Line"), PointArg(b, "Line")), id);
    }, py::arg("a"), py::arg("b"), py::arg("id"));
    m.def("_ArcThrough", [](const py::object &a, const py::object &through, const py::object &b, const std::string &id) {
        return CurveOf(ArcThrough(PointArg(a, "Arc"), PointArg(through, "Arc(through=)"), PointArg(b, "Arc")), id);
    }, py::arg("a"), py::arg("through"), py::arg("b"), py::arg("id"));
    m.def("_ArcAround", [](const py::object &a, const py::object &b, const py::object &center, bool longWay, const std::string &id) {
        return CurveOf(ArcAround(PointArg(a, "Arc"), PointArg(b, "Arc"), PointArg(center, "Arc(center=)"), longWay), id);
    }, py::arg("a"), py::arg("b"), py::arg("center"), py::arg("long_way"), py::arg("id"));
    m.def("_ArcLeaving", [](const py::object &a, const py::object &tangent, const py::object &b, const std::string &id) {
        return CurveOf(ArcLeaving(PointArg(a, "Arc"), gp_Vec(DirectionArg(tangent, "Arc(tangent=)")), PointArg(b, "Arc")), id);
    }, py::arg("a"), py::arg("tangent"), py::arg("b"), py::arg("id"));
    m.def("_ArcOfRadius", [](const py::object &a, const py::object &b, double r, const py::object &normal, bool longWay, const std::string &id) {
        if (r == 0.0)
            throw py::value_error("Arc: the radius is 0");
        return CurveOf(ArcOfRadius(PointArg(a, "Arc"), PointArg(b, "Arc"), r, DirectionArg(normal, "Arc(normal=)"), longWay), id);
    }, py::arg("a"), py::arg("b"), py::arg("r"), py::arg("normal"), py::arg("long_way"), py::arg("id"));
    m.def("_PolylineCurve", [](const py::list &points, bool closed, const std::map<size_t, double> &radii, const std::string &id) {
        std::vector<gp_Pnt> at;
        for (const py::handle &p : points)
            at.push_back(PointArg(p, "Polyline"));
        return CurveOf(PolylineWire(at, closed, radii), id);
    }, py::arg("points"), py::arg("closed"), py::arg("radii"), py::arg("id"));
    m.def("_SplineCurve", [](const py::list &points, bool periodic, double tol, const std::map<size_t, std::array<double, 3>> &tangents,
                             const py::object &style, const std::optional<std::map<size_t, double>> &tensions,
                             const std::optional<std::map<size_t, double>> &radii, const std::string &id) {
        std::vector<Vector3> at;
        for (const py::handle &p : points)
            at.push_back(Point3Arg(p, "Spline"));
        std::map<size_t, Vector3> given;
        for (const auto &[i, t] : tangents)
            given[i] = {t[0], t[1], t[2]};
        return CurveOf(SplineThrough(at, given, periodic, tol, StyleArg(style, "Spline"), TangentSettingsArg(tensions, radii, "Spline")), id);
    }, py::arg("points"), py::arg("periodic"), py::arg("tol"), py::arg("tangents"), py::arg("style"), py::arg("tensions"),
       py::arg("curvature_radii"), py::arg("id"));
    m.def("_ConnectCurve", [](const py::object &p0, const py::object &t0, const py::object &k0, const py::object &p1, const py::object &t1,
                              const py::object &k1, bool curvature, double tension0, double tension1, const std::string &id) {
        if (!(tension0 > 0.0) || !(tension1 > 0.0))
            throw py::value_error("Connect: a tension is positive");
        const CurvePoint from{PointArg(p0, "Connect"), gp_Vec(DirectionArg(t0, "Connect"))}, to{PointArg(p1, "Connect"), gp_Vec(DirectionArg(t1, "Connect"))};
        return CurveOf(ConnectEdge(from, gp_Vec(ToOCC(Point3Arg(k0, "Connect"))), to, gp_Vec(ToOCC(Point3Arg(k1, "Connect"))), curvature, tension0,
                                   tension1), id);
    }, py::arg("p0"), py::arg("t0"), py::arg("k0"), py::arg("p1"), py::arg("t1"), py::arg("k1"), py::arg("curvature"), py::arg("tension0"),
       py::arg("tension1"), py::arg("id"));
    m.def("_CurvatureAt", [](const py::object &edge, double fraction) { return Tuple3(CurvatureAt(EdgeArg(edge, "Connect"), fraction).XYZ()); },
          py::arg("edge"), py::arg("fraction"));
    m.def("_CutCurve", [](const Shape3 &curve, const py::object &cutter, const py::list &, const std::string &id) {
        return Shape3(CutCurve(curve.OCC(), CutterOf(cutter, curve.OCC(), "Split"), "Split"), id);
    }, py::arg("curve"), py::arg("cutter"), py::arg("through"), py::arg("id"));
    m.def("_TrimCurve", [](const Shape3 &curve, const py::object &cutter, const py::list &, const py::object &near, bool reverse, const std::string &id) {
        return Shape3(TrimmedCurve(curve.OCC(), CutterOf(cutter, curve.OCC(), "Trim"), PointArg(near, "Trim"), reverse), id);
    }, py::arg("curve"), py::arg("cutter"), py::arg("through"), py::arg("near"), py::arg("reverse"), py::arg("id"));
    m.def("_SectionCurve", [](const py::object &a, const py::object &b, const std::string &id) {
        const std::optional<TopoDS_Shape> sa = ShapesOf(a, "Intersection"), sb = ShapesOf(b, "Intersection");
        if (!sa && !sb)
            throw py::value_error("Intersection: two planes; give a face or a body for one of them");
        const TopoDS_Shape first = sa ? *sa : CutterOf(a, *sb, "Intersection");
        return CurveOf(SectionOf(first, sb ? *sb : CutterOf(b, first, "Intersection"), "Intersection"), id);
    }, py::arg("a"), py::arg("b"), py::arg("id"));
    m.def("_ExtendCurve", [](const Shape3 &curve, bool atEnd, const py::object &by, bool curvature, const std::string &id) {
        std::vector<TopoDS_Edge> edges = CurveEdges(curve.OCC());
        TopoDS_Edge &e = atEnd ? edges.back() : edges.front();
        const std::string edgeId = IdOf(e);
        if (IsNumber(by)) {
            const double length = by.cast<double>();
            if (!(length > 0.0))
                throw py::value_error("Extend: the length " + NumberText(length) + " is not above 0");
            e = ExtendedEdge(e, atEnd, length, curvature);
        } else {
            e = ExtendedUntil(e, atEnd, CutterOf(by, curve.OCC(), "Extend"), curvature);
        }
        SetIdOf(e, edgeId);
        return Shape3(edges.size() == 1 ? TopoDS_Shape(e) : JoinedEdges(std::vector<TopoDS_Shape>(edges.begin(), edges.end())), id);
    }, py::arg("curve"), py::arg("at_end"), py::arg("by"), py::arg("curvature"), py::arg("id"));
    m.def("_FilletCorner", [](const py::object &a, const py::object &b, const py::object &corner, double r, bool curvature, const std::string &id) {
        if (!(r > 0.0))
            throw py::value_error("Fillet: the radius " + NumberText(r) + " is not above 0");
        const FilletedCorner c = FilletCorner(EdgeArg(a, "Fillet"), EdgeArg(b, "Fillet"), PointArg(corner, "Fillet"), r, curvature);
        return py::make_tuple(CurveOf(c.arc, id), Shape3(c.a), Shape3(c.b));
    }, py::arg("a"), py::arg("b"), py::arg("corner"), py::arg("r"), py::arg("curvature"), py::arg("id"));
    m.def("_ReplaceEdges", [](const Shape3 &curve, const py::list &olds, const py::list &news, const std::string &id) {
        std::vector<std::pair<TopoDS_Shape, TopoDS_Edge>> swaps;
        for (size_t k = 0; k < olds.size(); ++k)
            swaps.emplace_back(EdgeArg(olds[k], "Fillet"), TopoDS::Edge(Unwrapped(news[k].cast<const Shape3 &>().OCC())));
        return Shape3(ReplacedEdges(curve.OCC(), swaps), id);
    }, py::arg("curve"), py::arg("olds"), py::arg("news"), py::arg("id"));
    m.def("_Curves", [](const py::list &curves) {
        std::vector<TopoDS_Shape> all;
        for (const py::handle &c : curves)
            all.push_back(c.cast<const Shape3 &>().OCC());
        return Shape3(CompoundOf(all));
    }, py::arg("curves"));
    m.def("_FirstHit", [](const py::object &from, const py::object &dir, const py::object &target) -> py::object {
        const gp_Pnt p = PointArg(from, "Line");
        const gp_Dir d = DirectionArg(dir, "Line");
        std::optional<gp_Pnt> hit;
        if (const std::optional<TopoDS_Shape> s = OCCShapeOf(target))
            hit = FirstHit(p, d, *s);
        else {
            const AxisSystem a = AxesArg(target, "Line(until=)");
            hit = FirstHit(p, d, gp_Pln(gp_Pnt(ToOCC(a.Origin())), gp_Dir(ToOCC(a.Normal()))));
        }
        return hit ? py::object(Tuple3(hit->XYZ())) : py::object(py::none());
    }, py::arg("point"), py::arg("dir"), py::arg("target"));
    m.def("_PointAlong", [](const py::object &edge, double fraction) { return PointTuple(PointAlong(EdgeArg(edge, "at="), fraction)); },
          py::arg("edge"), py::arg("fraction"));
    m.def("_NearestOn", [](const py::object &edge, const py::object &point) {
        return PointTuple(NearestOn(EdgeArg(edge, "at="), PointArg(point, "at=")));
    }, py::arg("edge"), py::arg("point"));
    m.def("_CenterOf", [](const py::object &edge) -> py::object {
        const std::optional<gp_Pnt> c = CenterOf(EdgeArg(edge, ".center"));
        return c ? py::object(Tuple3(c->XYZ())) : py::object(py::none());
    }, py::arg("edge"));
    m.def("_IsStraight", [](const py::object &edge) { return IsStraight(EdgeArg(edge, "a direction")); }, py::arg("edge"));
    m.def("_NormalNear", [](const py::object &face, const py::object &point) {
        return Tuple3(NormalNear(FaceArg(face, "px3.Normal"), PointArg(point, "px3.Normal")).XYZ());
    }, py::arg("face"), py::arg("point"));
}
