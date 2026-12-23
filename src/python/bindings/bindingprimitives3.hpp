// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "bindingargs.hpp"
#include "bindingdocs.hpp"

inline double TurnArg(double degrees, const std::string &call) {
    if (!(degrees > 0.0 && degrees <= 360.0))
        throw py::value_error(call + ": angle = " + NumberText(degrees) + ", the angle is in (0, 360] degrees");
    return degrees;
}

// one form's arguments by name: the positional ones in the order of names, the keyword ones by theirs, id only by keyword
class FormArgs {
public:
    FormArgs(const py::args &args, const py::kwargs &kw, const std::vector<std::string> &names, const std::string &call) : call(call) {
        if (args.size() > names.size())
            throw py::type_error(call + ": at most " + std::to_string(names.size()) + " arguments by position, " + std::to_string(args.size()) + " given");
        for (size_t k = 0; k < args.size(); ++k)
            given[names[k]] = args[k];
        for (const auto &[key, value] : kw) {
            const std::string name = key.cast<std::string>();
            if (name != "id" && std::find(names.begin(), names.end(), name) == names.end())
                throw py::type_error(call + "() got an unexpected keyword argument '" + name + "'");
            if (!given.emplace(name, py::reinterpret_borrow<py::object>(value)).second)
                throw py::type_error(call + "() got multiple values for argument '" + name + "'");
        }
    }
    py::object Given(const std::string &name) const {
        const auto it = given.find(name);
        if (it == given.end())
            throw py::type_error(call + "() missing the argument '" + name + "'");
        return it->second;
    }
    py::object Optional(const std::string &name) const {
        const auto it = given.find(name);
        return it == given.end() ? py::object(py::none()) : it->second;
    }
    double Number(const std::string &name) const {
        const py::object v = Given(name);
        if (!IsNumber(v))
            throw py::type_error(call + "(" + name + "): a number, not " + py::repr(v).cast<std::string>());
        return v.cast<double>();
    }
    double Size(const char *name) const { return SizeArg(Number(name), name, call); }
    double Angle() const { return TurnArg(given.count("angle") ? Number("angle") : 360.0, call); }

private:
    std::string call;
    std::map<std::string, py::object> given;
};

// the second argument a point, or b by keyword: the form from one point to another
inline bool IsBetween(const py::args &args, const py::kwargs &kw) { return (args.size() > 1 && !IsNumber(args[1])) || kw.contains("b"); }

inline std::pair<Vector3, Vector3> TwoPoints(const FormArgs &a, const std::string &call) {
    const Vector3 from = Point3Arg(a.Given("a"), call + "(a)"), to = Point3Arg(a.Given("b"), call + "(b)");
    if (from == to)
        throw py::value_error(call + ": a and b are the same point");
    return {from, to};
}

// px3's primitives with their call forms on the kernel K: its axes at a point of a plane and along two of its points, its
// solids and its part
template <typename K>
void BindPrimitives(py::module_ &m) {
    const auto placed = [](const py::handle &point, const char *word, const py::handle &plane, const std::string &call) {
        return K::At(AxesArg(plane, call), Point3Arg(point, call + "(" + word + ")"));
    };
    m.def("Box", [placed](const py::args &args, const py::kwargs &kw) {
        if (IsBetween(args, kw)) {
            const FormArgs a(args, kw, {"a", "b", "plane"}, "Box");
            const auto [from, to] = TwoPoints(a, "Box");
            if (from.x == to.x || from.y == to.y || from.z == to.z)
                throw py::value_error("Box: the corners a and b lie level along the plane's h, v or normal; the box has no size there");
            const Vector3 low{std::min(from.x, to.x), std::min(from.y, to.y), std::min(from.z, to.z)};
            return K::Part(K::Box(K::At(AxesArg(a.Optional("plane"), "Box"), low), std::abs(to.x - from.x), std::abs(to.y - from.y), std::abs(to.z - from.z)),
                           a.Optional("id"), "Box");
        }
        const FormArgs a(args, kw, {"corner", "l", "w", "h", "plane"}, "Box");
        return K::Part(K::Box(placed(a.Given("corner"), "corner", a.Optional("plane"), "Box"), a.Size("l"), a.Size("w"), a.Size("h")),
                      a.Optional("id"), "Box");
    }, Doc("Box(corner: Point3, l: float, w: float, h: float, plane: PlaneLike | None = None, *, id: str | None = None) -> px3.Shape\n"
           "Box(a: Point3, b: Point3, plane: PlaneLike | None = None, *, id: str | None = None) -> px3.Shape\n\n"
           "A box from its corner: l along the plane's h, w along its v, h along its normal; or from corner a to the opposite "
           "corner b.\n\n"
           "Args:\n"
           "    corner: (x, y, z) in the plane's frame (h, v, normal).\n"
           "    l, w, h: the sizes.\n"
           "    a, b: two opposite corners, (x, y, z) in the plane's frame; apart along each of its directions.\n"
           "    plane: what the box is set on: anything with axes (px.XY by default, px.XZ, a px.Plane, a flat face).\n" + std::string(PART_ID_ARG) + "\n"
           "Examples:\n"
           "    px3.Box((0, 0, 0), 10, 20, 5)\n"
           "    px3.Box((0, 0, 0), 1, 1, 1, plane=px.XZ)\n"
           "    px3.Box((0, 0, 0), (40, 20, 5))"));
    m.def("Cylinder", [placed](const py::args &args, const py::kwargs &kw) {
        if (IsBetween(args, kw)) {
            const FormArgs a(args, kw, {"a", "b", "r", "plane", "angle"}, "Cylinder");
            const auto [from, to] = TwoPoints(a, "Cylinder");
            return K::Part(K::Cylinder(K::Between(AxesArg(a.Optional("plane"), "Cylinder"), from, to), a.Size("r"), Norm(to - from), a.Angle()),
                          a.Optional("id"), "Cylinder");
        }
        const FormArgs a(args, kw, {"base", "r", "h", "plane", "angle"}, "Cylinder");
        return K::Part(K::Cylinder(placed(a.Given("base"), "base", a.Optional("plane"), "Cylinder"), a.Size("r"), a.Size("h"), a.Angle()),
                      a.Optional("id"), "Cylinder");
    }, Doc("Cylinder(base: Point3, r: float, h: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n"
           "Cylinder(a: Point3, b: Point3, r: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
           "A cylinder from the center of its base along the plane's normal, or from the center a of one end to the center b "
           "of the other.\n\n"
           "Args:\n"
           "    base: the center of the base, (x, y, z) in the plane's frame.\n"
           "    a, b: the centers of its ends, (x, y, z) in the plane's frame.\n"
           "    r, h: radius and height.\n"
           "    plane: anything with axes, px.XY by default.\n"
           "    angle: a sector of this many degrees from the plane's h axis (from a to b: the plane's h laid across the "
           "axis, its v where h runs along it).\n" + std::string(PART_ID_ARG) + "\n"
           "Examples:\n"
           "    px3.Cylinder((0, 0, 0), 2, 10)\n"
           "    px3.Cylinder((0, 0, 0), 2, 10, plane=px.XZ)\n"
           "    px3.Cylinder((0, 0, 0), (40, 0, 0), 5)"));
    m.def("Cone", [placed](const py::args &args, const py::kwargs &kw) {
        const bool between = IsBetween(args, kw);
        const FormArgs a(args, kw, between ? std::vector<std::string>{"a", "b", "r1", "r2", "plane", "angle"}
                                           : std::vector<std::string>{"base", "r1", "r2", "h", "plane", "angle"}, "Cone");
        const double r1 = a.Number("r1"), r2 = a.Number("r2");
        if (!(r1 >= 0.0 && r2 >= 0.0 && r1 + r2 > 0.0 && std::isfinite(r1) && std::isfinite(r2)))
            throw py::value_error("Cone: r1 = " + NumberText(r1) + ", r2 = " + NumberText(r2) + ": radii at least 0, not both 0");
        if (between) {
            const auto [from, to] = TwoPoints(a, "Cone");
            return K::Part(K::Cone(K::Between(AxesArg(a.Optional("plane"), "Cone"), from, to), r1, r2, Norm(to - from), a.Angle()),
                          a.Optional("id"), "Cone");
        }
        return K::Part(K::Cone(placed(a.Given("base"), "base", a.Optional("plane"), "Cone"), r1, r2, a.Size("h"), a.Angle()),
                      a.Optional("id"), "Cone");
    }, Doc("Cone(base: Point3, r1: float, r2: float, h: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n"
           "Cone(a: Point3, b: Point3, r1: float, r2: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
           "A cone from the center of its base (radius r1) along the plane's normal to radius r2 at height h, or from the "
           "center a (radius r1) to the center b (radius r2); r2 = 0 gives a pointed cone.\n\n"
           "Args:\n" + std::string(PART_ID_ARG) + "\n"
           "Examples:\n"
           "    px3.Cone((0, 0, 0), 3, 1, 5)\n"
           "    px3.Cone((0, 0, 0), (0, 0, 5), 3, 1)"));
    m.def("Sphere", [placed](const py::object &center, double r, const py::object &plane, double angle, const py::object &id) {
        return K::Part(K::Sphere(placed(center, "center", plane, "Sphere"), SizeArg(r, "r", "Sphere"), TurnArg(angle, "Sphere")), id, "Sphere");
    }, py::arg("center"), py::arg("r"), py::arg("plane") = py::none(), py::arg("angle") = 360.0, py::kw_only(), py::arg("id") = py::none(),
          Doc("Sphere(center: Point3, r: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
              "A sphere about its center; angle cuts a wedge about the plane's normal.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Sphere((0, 0, 5), 3)"));
    m.def("Torus", [placed](const py::object &center, double r1, double r2, const py::object &plane, double angle, const py::object &id) {
        if (!(r2 < r1))
            throw py::value_error("Torus: r2 = " + NumberText(r2) + " is not below r1 = " + NumberText(r1));
        return K::Part(K::Torus(placed(center, "center", plane, "Torus"), SizeArg(r1, "r1", "Torus"), SizeArg(r2, "r2", "Torus"), TurnArg(angle, "Torus")), id, "Torus");
    }, py::arg("center"), py::arg("r1"), py::arg("r2"), py::arg("plane") = py::none(), py::arg("angle") = 360.0, py::kw_only(), py::arg("id") = py::none(),
          Doc("Torus(center: Point3, r1: float, r2: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
              "A torus about its center: r1 from the center to the tube's axis, around the plane's normal; r2 the tube's radius.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Torus((0, 0, 0), 10, 2)"));
    m.def("Wedge", [placed](const py::object &corner, double l, double w, double h, double lTop, const py::object &plane, const py::object &id) {
        if (!(lTop >= 0.0) || !std::isfinite(lTop))
            throw py::value_error("Wedge: l_top = " + NumberText(lTop) + ", the length at the top is at least 0");
        return K::Part(K::Wedge(placed(corner, "corner", plane, "Wedge"), SizeArg(l, "l", "Wedge"), SizeArg(w, "w", "Wedge"), SizeArg(h, "h", "Wedge"),
                                lTop), id, "Wedge");
    }, py::arg("corner"), py::arg("l"), py::arg("w"), py::arg("h"), py::arg("l_top"), py::arg("plane") = py::none(), py::kw_only(), py::arg("id") = py::none(),
          Doc("Wedge(corner: Point3, l: float, w: float, h: float, l_top: float, plane: PlaneLike | None = None, *, id: str | None = None) -> px3.Shape\n\n"
              "A box from its corner whose top (at height h) is only l_top long along the plane's h axis, from the same "
              "corner: l_top = 0 gives a ramp.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Wedge((0, 0, 0), 10, 4, 3, 0)"));
    m.def("Ellipsoid", [placed](const py::object &center, double r1, double r2, double r3, const py::object &plane, const py::object &id) {
        return K::Part(K::Ellipsoid(placed(center, "center", plane, "Ellipsoid"), SizeArg(r1, "r1", "Ellipsoid"), SizeArg(r2, "r2", "Ellipsoid"),
                                    SizeArg(r3, "r3", "Ellipsoid")), id, "Ellipsoid");
    }, py::arg("center"), py::arg("r1"), py::arg("r2"), py::arg("r3"), py::arg("plane") = py::none(), py::kw_only(), py::arg("id") = py::none(),
          Doc("Ellipsoid(center: Point3, r1: float, r2: float, r3: float, plane: PlaneLike | None = None, *, id: str | None = None) -> px3.Shape\n\n"
              "An ellipsoid about its center with the half axes r1 along the plane's h, r2 along its v, r3 along its normal. "
              "OCC makes it from a stretched sphere, so its face is a B-spline surface.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Ellipsoid((0, 0, 0), 3, 2, 1)"));
}
