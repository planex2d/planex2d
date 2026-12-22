// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <utility>
#include <limits>
#include <type_traits>
#include <variant>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/ssi/polynomialbox.hpp"
#include "planex/brep/ssi/quadric.hpp"
#include "planex/brep/surfacemap.hpp"

namespace {

    AxisSystem FrameOf(const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x) {
        return AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x));
    }

    template <class Map>
    void AddMapMethods(py::class_<Map> &c) {
        c.def("ToXYZ", [](const Map &m, const std::array<double, 2> &uv) { return Tuple3(m.ToXYZ(Point2(uv))); }, py::arg("uv"),
              "ToXYZ(uv: Point) -> tuple[float, float, float]\n\ntest hook: the point at (u, v)")
            .def("ToUV", [](const Map &m, const std::array<double, 3> &p) { return Tuple2(m.ToUV(Pnt3(p))); }, py::arg("p"),
                 "ToUV(p: Point3) -> tuple[float, float]\n\ntest hook: (u, v) of p's foot on the surface")
            .def("Normal", [](const Map &m, const std::array<double, 2> &uv) { return Tuple3(m.Normal(Point2(uv))); }, py::arg("uv"),
                 "Normal(uv: Point) -> tuple[float, float, float]\n\ntest hook: the unit normal at (u, v)")
            .def("Seams", [](const Map &m) {
                py::list motions;
                for (const Affine2 &a : m.Seams())
                    motions.append(py::make_tuple(py::make_tuple(a.m[0], a.m[1], a.m[2], a.m[3]), Tuple2(a.t)));
                return motions;
            }, "Seams() -> list\n\ntest hook: each seam's motion ((m00, m01, m10, m11), (tx, ty))");
    }

    SurfaceMap MapOf(const py::handle &o) {
        if (py::isinstance<PlaneMap>(o))
            return o.cast<PlaneMap>();
        if (py::isinstance<CylinderMap>(o))
            return o.cast<CylinderMap>();
        if (py::isinstance<ConeMap>(o))
            return o.cast<ConeMap>();
        if (py::isinstance<SphereMap>(o))
            return o.cast<SphereMap>();
        return o.cast<TorusMap>();
    }

    Edge EdgeOf(const py::handle &o) {
        if (py::isinstance<Wire>(o))
            return o.cast<const Wire &>()[0];
        if (py::isinstance<Line>(o))
            return o.cast<Line>();
        if (py::isinstance<Arc>(o))
            return o.cast<Arc>();
        return o.cast<Circle>();
    }

    using MappedCurve = std::variant<Line3d, Arc3d, Circle3d, Spline3d>;

    MappedCurve CurveOf(const py::handle &map, const py::handle &edge) {
        const SurfaceMap m = MapOf(map);
        return std::visit([&](const auto &e) -> MappedCurve { return Mapped<std::decay_t<decltype(e)>>{m, e}; }, EdgeOf(edge));
    }

    const Wire &EdgesOf(const py::handle &o) {
        if (py::isinstance<Wire>(o))
            return o.cast<const Wire &>();
        if (py::isinstance<Face>(o))
            return o.cast<const Face &>().Edges();
        return o.cast<const Shape &>().Edges();
    }

    py::tuple FreeCurvePoints(const Curve3d &c, const std::vector<double> &fractions) {
        static const char *const kinds[] = {"Line3d", "Arc3d", "Circle3d", "Spline3d", "FreeSpline3d"};
        return std::visit([&](const auto &k) {
            py::list along;
            for (double t : fractions)
                along.append(Tuple3(k.PointAtFraction(t)));
            return py::make_tuple(kinds[c.index()], Tuple3(k.Start()), Tuple3(k.End()), along);
        }, c);
    }

    std::vector<Vector3> Points3(const std::vector<std::array<double, 3>> &points) {
        std::vector<Vector3> out;
        for (const auto &p : points)
            out.push_back(Pnt3(p));
        return out;
    }

}

void BindBrep(py::module_ &m) {
    py::options options;
    options.disable_function_signatures();
    using A3 = std::array<double, 3>;
    py::class_<PlaneMap> plane(m, "_PlaneMap", "test hook: the B-rep's map of a plane");
    plane.def(py::init([](const A3 &o, const A3 &n, const A3 &x) { return PlaneMap{FrameOf(o, n, x)}; }), py::arg("origin"),
              py::arg("normal"), py::arg("x"), "_PlaneMap(origin: Point3, normal: Point3, x: Point3)");
    AddMapMethods(plane);
    py::class_<CylinderMap> cylinder(m, "_CylinderMap", "test hook: the B-rep's map of a cylinder");
    cylinder.def(py::init([](const A3 &o, const A3 &n, const A3 &x, double r) { return CylinderMap{FrameOf(o, n, x), r}; }),
                 py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("radius"),
                 "_CylinderMap(origin: Point3, normal: Point3, x: Point3, radius: float)");
    AddMapMethods(cylinder);
    py::class_<ConeMap> cone(m, "_ConeMap", "test hook: the B-rep's map of a cone, its frame's origin at the tip");
    cone.def(py::init([](const A3 &o, const A3 &n, const A3 &x, double halfAngle, double windowMiddle) {
                 return ConeMap{FrameOf(o, n, x), halfAngle, windowMiddle};
             }),
             py::arg("tip"), py::arg("normal"), py::arg("x"), py::arg("half_angle"), py::arg("window_middle") = std::numbers::pi,
             "_ConeMap(tip: Point3, normal: Point3, x: Point3, half_angle: float, window_middle: float = 3.141592653589793)");
    AddMapMethods(cone);
    py::class_<SphereMap> sphere(m, "_SphereMap", "test hook: the B-rep's map of a sphere");
    sphere.def(py::init([](const A3 &o, const A3 &n, const A3 &x, double r) { return SphereMap{FrameOf(o, n, x), r}; }),
               py::arg("center"), py::arg("normal"), py::arg("x"), py::arg("radius"),
               "_SphereMap(center: Point3, normal: Point3, x: Point3, radius: float)");
    AddMapMethods(sphere);
    py::class_<TorusMap> torus(m, "_TorusMap", "test hook: the B-rep's map of a torus");
    torus.def(py::init([](const A3 &o, const A3 &n, const A3 &x, double major, double minor) { return TorusMap{FrameOf(o, n, x), major, minor}; }),
              py::arg("center"), py::arg("normal"), py::arg("x"), py::arg("major_radius"), py::arg("minor_radius"),
              "_TorusMap(center: Point3, normal: Point3, x: Point3, major_radius: float, minor_radius: float)");
    AddMapMethods(torus);
    m.def("_MappedPoints", [](const py::object &map, const py::object &edge, const std::vector<double> &fractions) {
        return std::visit([&](const auto &c) {
            py::list along;
            for (double t : fractions)
                along.append(py::make_tuple(Tuple2(c.curve.PointAtFraction(t)), Tuple3(c.PointAtFraction(t))));
            return py::make_tuple(py::make_tuple(Tuple2(c.curve.Start()), Tuple3(c.Start())), py::make_tuple(Tuple2(c.curve.End()), Tuple3(c.End())), along);
        }, CurveOf(map, edge));
    }, py::arg("map"), py::arg("edge"), py::arg("fractions"),
          "_MappedPoints(map: Any, edge: Any, fractions: list[float]) -> tuple\n\n"
          "test hook: the edge (a LineEdge, ArcEdge, CircleEdge or one-edge wire) on the map as a Line3d, Arc3d, Circle3d or "
          "Spline3d: ((uv, xyz) at its start, at its end, [(uv, xyz) at each fraction])");
    m.def("_Shape3dIndices", [](const py::object &map, const py::list &edges) {
        Shape3d shape;
        std::vector<uint32_t> indices;
        for (const py::handle &e : edges)
            indices.push_back(shape.Add(std::visit([](const auto &c) { return Edge3d{c}; }, CurveOf(map, e))));
        return indices;
    }, py::arg("map"), py::arg("edges"),
          "_Shape3dIndices(map: Any, edges: list) -> list[int]\n\ntest hook: the indices Shape3d.Add gives the edges on the map");
    m.def("_WithEdge3d", [](const Wire &wire, const std::array<double, 2> &near, uint32_t index) {
        Wire w = wire;
        const Vertex p = Point2(near);
        size_t best = 0;
        double bestDistance = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < w.Edges().size(); ++i)
            if (const double d = std::visit([&](const auto &e) { return e.Distance(p); }, w[i]); d < bestDistance) {
                best = i;
                bestDistance = d;
            }
        SetProps(w[best], ChangedProperties(PropsOf(w[best]), [&](ShapeProperties &q) { q.edge3d = index; }));
        return w;
    }, py::arg("wire"), py::arg("near"), py::arg("index"),
          "_WithEdge3d(wire: Wire, near: Point, index: int) -> Wire\n\ntest hook: a copy whose edge nearest to near links to the "
          "3D edge index");
    m.def("_Edge3dOf", [](const py::object &x) {
        py::list links;
        const Wire &w = EdgesOf(x);
        for (const Edge &e : w.Edges()) {
            const Properties &p = PropsOf(e);
            const Vertex mid = std::visit([](const auto &c) { return c.PointAtFraction(0.5); }, e);
            links.append(py::make_tuple(Tuple2(mid), p && p->edge3d ? py::cast(*p->edge3d) : py::none()));
        }
        return links;
    }, py::arg("x"),
          "_Edge3dOf(x: Wire | Face | Shape) -> list\n\ntest hook: (midpoint, 3D edge index or None) of each edge");
    m.def("_FreeLine", [](const std::array<double, 3> &a, const std::array<double, 3> &b, const std::vector<double> &fractions) {
        return FreeCurvePoints(FreeLine(Pnt3(a), Pnt3(b)), fractions);
    }, py::arg("a"), py::arg("b"), py::arg("fractions"),
          "_FreeLine(a: Point3, b: Point3, fractions: list[float]) -> tuple\n\ntest hook: (kind, start, end, [point at each fraction])");
    m.def("_FreeArc", [](const std::array<double, 3> &a, const std::array<double, 3> &through, const std::array<double, 3> &b,
                         const std::vector<double> &fractions) {
        return FreeCurvePoints(FreeArc(Pnt3(a), Pnt3(through), Pnt3(b)), fractions);
    }, py::arg("a"), py::arg("through"), py::arg("b"), py::arg("fractions"),
          "_FreeArc(a: Point3, through: Point3, b: Point3, fractions: list[float]) -> tuple\n\ntest hook: (kind, start, end, [point at "
          "each fraction])");
    m.def("_FreeCircle", [](const std::array<double, 3> &centre, const std::array<double, 3> &normal, double radius,
                            const std::vector<double> &fractions) {
        return FreeCurvePoints(FreeCircle(Pnt3(centre), Vec3(normal), radius), fractions);
    }, py::arg("centre"), py::arg("normal"), py::arg("radius"), py::arg("fractions"),
          "_FreeCircle(centre: Point3, normal: Point3, radius: float, fractions: list[float]) -> tuple\n\ntest hook: (kind, start, end, "
          "[point at each fraction])");
    m.def("_FreeSpline", [](const std::vector<std::array<double, 3>> &points, const std::vector<double> &fractions,
                            const std::map<size_t, std::array<double, 3>> &tangents, bool periodic) {
        std::map<size_t, Vector3> given;
        for (const auto &[i, v] : tangents)
            given[i] = Vec3(v);
        const Curve3d c = FreeSpline(Points3(points), given, periodic, 1e-8, config::state->spline_style, {});
        py::list through;
        if (const Spline3d *s = std::get_if<Spline3d>(&c))
            for (const Vertex &q : s->curve.Points())
                through.append(Tuple3(ToXYZ(s->map, s->curve.ExactNearestPoint(q))));
        if (const FreeSpline3d *s = std::get_if<FreeSpline3d>(&c))
            for (double u : s->curve.params)
                through.append(Tuple3(s->curve.At(u)));
        py::tuple out = FreeCurvePoints(c, fractions);
        return py::make_tuple(out[0], out[1], out[2], out[3], through);
    }, py::arg("points"), py::arg("fractions"), py::arg("tangents") = std::map<size_t, std::array<double, 3>>{}, py::arg("periodic") = false,
          "_FreeSpline(points: list[Point3], fractions: list[float], tangents: dict[int, Point3] = {}, periodic: bool = False) -> tuple\n\n"
          "test hook: (kind, start, end, [point at each fraction], [the exact curve at each given point, a closed one's start again])");
    m.def("_Chain", [](const std::vector<std::array<double, 3>> &points, const std::optional<std::vector<std::array<double, 3>>> &throughs,
                       bool closed) {
        Shape3d shape;
        for (const Vector3 &p : Points3(points))
            shape.AddVertex(p);
        const uint32_t n = (uint32_t)points.size();
        for (uint32_t k = 0; k < (closed ? n : n - 1); ++k) {
            const uint32_t b = (k + 1) % n;
            const Vector3 &from = shape.Vertices()[k].point, &to = shape.Vertices()[b].point;
            shape.Add(throughs ? Edge3d{FreeArc(from, Pnt3((*throughs)[k]), to), k, b} : Edge3d{FreeLine(from, to), k, b});
        }
        return ShapeOut(shape, {});
    }, py::arg("points"), py::arg("throughs") = py::none(), py::arg("closed") = false,
          "_Chain(points: list[Point3], throughs: list[Point3] | None = None, closed: bool = False) -> tuple\n\n"
          "test hook: a Shape3d of free lines (or arcs through throughs) between vertices at the points: ([vertex point], "
          "[(start vertex, end vertex, edge start, edge end, faces, [])], [], [], [])");
    m.def("_CircleShape", [](const std::array<double, 3> &centre, const std::array<double, 3> &normal, double radius) {
        Shape3d shape;
        const Circle3d c = FreeCircle(Pnt3(centre), Vec3(normal), radius);
        const uint32_t v = shape.AddVertex(c.Start());
        shape.Add(Edge3d{c, v, v});
        return ShapeOut(shape, {});
    }, py::arg("centre"), py::arg("normal"), py::arg("radius"),
          "_CircleShape(centre: Point3, normal: Point3, radius: float) -> tuple\n\n"
          "test hook: a Shape3d of one full circle on one vertex, as _Chain returns it");
    m.def("_CylinderShape", [](const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x,
                               double r, double h, const std::vector<double> &fractions, const std::optional<uint32_t> &leaveOut,
                               const std::vector<uint32_t> &flip, bool inSolid) {
        return ShapeOut(CylinderTestShape(FrameOf(origin, normal, x), r, h, leaveOut, flip, inSolid), fractions);
    }, py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("r"), py::arg("h"), py::arg("fractions"), py::arg("leave_out") = py::none(),
          py::arg("flip") = std::vector<uint32_t>{}, py::arg("in_solid") = true,
          "_CylinderShape(origin: Point3, normal: Point3, x: Point3, r: float, h: float, fractions: list[float], leave_out: int | None = "
          "None, flip: list[int] = [], in_solid: bool = True) -> tuple\n\n"
          "test hook: a closed cylinder built by hand (faces: bottom disk, top disk, side with its seam) as one shell, a solid's "
          "unless in_solid is False, a face left out of its shell or its use flipped: ([vertex point], [(start vertex, end vertex, "
          "edge start, edge end, faces, [edge point at each fraction])], [(Edges3d, [(link, uv start, uv end, [picture point at "
          "each fraction])])], [[(face, isReversed)] per shell], [[(shell, isReversed)] per solid], [problem])");
    m.def("_TriangleShape", [](const std::vector<std::array<double, 3>> &points, const std::vector<std::array<uint32_t, 3>> &triangles,
                               const std::vector<std::vector<uint32_t>> &shells, const std::optional<std::vector<std::vector<uint32_t>>> &solids,
                               const std::vector<std::pair<uint32_t, uint32_t>> &flip, const std::vector<double> &fractions) {
        return ShapeOut(TriangleTestShape(Points3(points), triangles, shells, solids, flip), fractions);
    }, py::arg("points"), py::arg("triangles"), py::arg("shells"), py::arg("solids") = py::none(),
          py::arg("flip") = std::vector<std::pair<uint32_t, uint32_t>>{}, py::arg("fractions") = std::vector<double>{},
          "_TriangleShape(points: list[Point3], triangles: list[tuple[int, int, int]], shells: list[list[int]], solids: "
          "list[list[int]] | None = None, flip: list[tuple[int, int]] = [], fractions: list[float] = []) -> tuple\n\n"
          "test hook: planar triangles built by hand, each edge made by its first triangle; each shell of the triangles listed, "
          "every use oriented outward from the shell's centroid, the (shell, triangle) uses in flip reversed; solids by their "
          "shells, the outer one first and the others linked reversed (voids), None: each shell its own solid; as "
          "_CylinderShape");
    m.def("_FreeEdgeTriangle", [](const std::array<double, 3> &a, const std::array<double, 3> &b, const std::array<double, 3> &c, double lift,
                                  const std::vector<double> &fractions) {
        return ShapeOut(FreeEdgeTestShape({Pnt3(a), Pnt3(b), Pnt3(c)}, lift), fractions);
    }, py::arg("a"), py::arg("b"), py::arg("c"), py::arg("lift"), py::arg("fractions") = std::vector<double>{},
          "_FreeEdgeTriangle(a: Point3, b: Point3, c: Point3, lift: float, fractions: list[float] = []) -> tuple\n\n"
          "test hook: one triangle face in one shell, its edge a to b a free cubic spline along the side (inner poles at 0.1 and "
          "0.7 of it) lifted off the face by lift at its middle, its picture the straight side; as _CylinderShape");
    m.def("_TriangleVolumes", [](const std::vector<std::array<double, 3>> &points, const std::vector<std::array<uint32_t, 3>> &triangles,
                                 const std::vector<std::vector<uint32_t>> &shells, const std::optional<std::vector<std::vector<uint32_t>>> &solids,
                                 const std::vector<std::pair<uint32_t, uint32_t>> &flip) {
        const Shape3d shape = TriangleTestShape(Points3(points), triangles, shells, solids, flip);
        py::list ofShells, ofSolids;
        for (uint32_t k = 0; k < (uint32_t)shape.Shells().size(); ++k) {
            const std::optional<double> v = shape.ShellVolume(k);
            ofShells.append(v ? py::cast(*v) : py::none());
        }
        for (uint32_t k = 0; k < (uint32_t)shape.Solids().size(); ++k) {
            const std::optional<double> v = shape.SolidVolume(k);
            ofSolids.append(v ? py::cast(*v) : py::none());
        }
        py::dict out;
        out["shells"] = ofShells;
        out["solids"] = ofSolids;
        return out;
    }, py::arg("points"), py::arg("triangles"), py::arg("shells"), py::arg("solids") = py::none(),
          py::arg("flip") = std::vector<std::pair<uint32_t, uint32_t>>{},
          "_TriangleVolumes(points: list[Point3], triangles: list[tuple[int, int, int]], shells: list[list[int]], solids: "
          "list[list[int]] | None = None, flip: list[tuple[int, int]] = []) -> dict\n\n"
          "test hook: _TriangleShape's shape's volumes: {shells: [volume by its flags, None if open], solids: [volume, None if a "
          "shell is open]}");
    m.def("_SsiChebyshevRoots", [](const std::vector<double> &values) { return ssi::ChebyshevRoots(ssi::ChebyshevOf(values)); }, py::arg("values"),
          "_SsiChebyshevRoots(values: list[float]) -> list\n\n"
          "test hook: the roots in [-1, 1] of the polynomial through the values at cos(pi j / d), j = 0 to d");
    m.def("_SsiQuadric", [](const py::object &map, const std::vector<std::array<double, 3>> &points, const std::array<double, 3> &p, const std::array<double, 3> &d) {
        const ssi::Quadric q = *ssi::QuadricOf(MapOf(map), Vector3{0.0, 0.0, 0.0});
        py::list values;
        for (const std::array<double, 3> &x : points)
            values.append(q.Value(Pnt3(x)));
        const ssi::Quadratic line = q.Along(Pnt3(p), Pnt3(d));
        py::list roots;
        if (line.Discriminant() >= 0.0)
            for (double t : line.Roots())
                roots.append(t);
        return py::make_tuple(values, roots);
    }, py::arg("map"), py::arg("points"), py::arg("p"), py::arg("d"),
          "_SsiQuadric(map: Any, points: list[Point3], p: Point3, d: Point3) -> tuple\n\n"
          "test hook: a plane's, cylinder's, cone's or sphere's quadric: (its value at each point, the roots t of the line p + t d)");
    m.def("_SsiCrossingPlanes", [](const py::object &a, const py::object &b) -> py::object {
        const ssi::Quadric qa = *ssi::QuadricOf(MapOf(a), Vector3{0.0, 0.0, 0.0}), qb = *ssi::QuadricOf(MapOf(b), Vector3{0.0, 0.0, 0.0});
        const std::optional<std::array<ssi::Quadric, 2>> planes = qa.Minus(qb).CrossingPlanes();
        if (!planes)
            return py::none();
        py::list out;
        for (const ssi::Quadric &plane : *planes)
            out.append(py::make_tuple(Tuple3(plane.b * 2.0), plane.k));
        return out;
    }, py::arg("a"), py::arg("b"),
          "_SsiCrossingPlanes(a: Any, b: Any) -> list | None\n\n"
          "test hook: the two planes (n, w), n.x + w = 0, the difference of the two surfaces' quadrics splits into, or None");
    m.def("_SsiCircleSearch", [](const std::array<double, 2> &centre, double r) {
        const auto value = [&](double u, double v) { return (u - centre[0]) * (u - centre[0]) + (v - centre[1]) * (v - centre[1]) - r * r; };
        const auto rounding = [&](double u, double v) {
            return 8.0 * std::numeric_limits<double>::epsilon() * ((u - centre[0]) * (u - centre[0]) + (v - centre[1]) * (v - centre[1]) + r * r);
        };
        const auto tolerance = [](double, double) { return 0.0; };
        const ssi::PolynomialBox box(value, rounding, tolerance, ssi::Across{2, false}, ssi::Across{2, false}, -1.0, 1.0, -1.0, 1.0);
        const auto folds = [](const ssi::Bounded &f) { return std::array<ssi::Bounded, 2>{f, f.AlongX()}; };
        const auto slopes = [](const ssi::Bounded &f) { return std::array<ssi::Bounded, 2>{f.AlongS(), f.AlongX()}; };
        const auto never = [](const ssi::Bounded &) { return false; };
        py::list out;
        if (const auto found = box.SolvedTogether(folds, never, slopes, never))
            for (const auto &list : *found) {
                py::list points;
                for (const auto &p : list)
                    points.append(py::make_tuple(p.u, p.v));
                out.append(points);
            }
        return out;
    }, py::arg("centre"), py::arg("r"),
          "_SsiCircleSearch(centre: tuple[float, float], r: float) -> list\n\n"
          "test hook: the box search on (u - cu)^2 + (v - cv)^2 - r^2 over [-1, 1]^2: [[(u, v)] of its folds (F, F_v), [(u, v)] of "
          "its slopes' zeros (F_u, F_v)], or [] past the budget");
    m.def("_CleanedPolygons", [](const std::vector<std::array<double, 3>> &points, const std::vector<std::vector<std::vector<uint32_t>>> &faces,
                                 const std::vector<double> &fractions) {
        const std::vector<Vector3> p = Points3(points);
        Shape3dBuilder builder("_CleanedPolygons");
        for (const Vector3 &q : p)
            builder.AddVertex(q);
        std::map<std::pair<uint32_t, uint32_t>, uint32_t> made;
        for (uint32_t f = 0; f < (uint32_t)faces.size(); ++f) {
            const std::vector<uint32_t> &outer = faces[f].front();
            const AxisSystem frame(p[outer[0]], Cross(p[outer[1]] - p[outer[0]], p[outer[2]] - p[outer[0]]), p[outer[1]] - p[outer[0]]);
            std::vector<Shape3dBuilder::Picture> pictures;
            for (const std::vector<uint32_t> &loop : faces[f])
                for (size_t k = 0; k < loop.size(); ++k) {
                    const auto [a, b] = std::minmax(loop[k], loop[(k + 1) % loop.size()]);
                    if (!made.count({a, b}))
                        made[{a, b}] = builder.AddEdge(a, b, f);
                    pictures.push_back({Line(frame.ToHV(p[a]), frame.ToHV(p[b])), made[{a, b}], a, b});
                }
            builder.AddFace(PlaneMap{frame}, std::move(pictures));
        }
        builder.Clean();
        return ShapeOut(builder.Build(), fractions);
    }, py::arg("points"), py::arg("faces"), py::arg("fractions") = std::vector<double>{},
          "_CleanedPolygons(points: list[Point3], faces: list[list[list[int]]], fractions: list[float] = []) -> tuple\n\n"
          "test hook: planar faces, each a list of loops of point indices, on the plane through its first loop's first three "
          "points, each edge made by its first face; then cleaned, a cut or a removed edge in one face made in every face of "
          "that edge; as _CylinderShape");
}
