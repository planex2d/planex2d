// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "bindingargs.hpp"

#include "planex/assembly/placements.hpp"
#include "planex/core/axissystem.hpp"

// once in both extension modules: they share one registry of types
inline void BindAssemblyKinds(py::module_ &m) {
    py::enum_<assembly::Kind>(m, "Constraint",
                              "The kinds of an assembly's constraints: px3.Concentric, px3.Coincident, px3.Contact, px3.Distance, "
                              "px3.Angle, px3.Parallel, px3.Perpendicular, px3.Fix, px3.FixX, px3.FixY, px3.FixZ.")
        .value("Concentric", assembly::Kind::Concentric)
        .value("Coincident", assembly::Kind::Coincident)
        .value("Contact", assembly::Kind::Contact)
        .value("Distance", assembly::Kind::Distance)
        .value("Angle", assembly::Kind::Angle)
        .value("Parallel", assembly::Kind::Parallel)
        .value("Perpendicular", assembly::Kind::Perpendicular)
        .value("Fix", assembly::Kind::Fix)
        .value("FixX", assembly::Kind::FixX)
        .value("FixY", assembly::Kind::FixY)
        .value("FixZ", assembly::Kind::FixZ);
    py::enum_<assembly::Orientation>(m, "Orientation", "How a constraint's two directions stand: px3.Same or px3.Opposite (px3.Auto: as they stand).")
        .value("Auto", assembly::Orientation::Auto)
        .value("Same", assembly::Orientation::Same)
        .value("Opposite", assembly::Orientation::Opposite);
}

// px3's assembly on the kernel K: its class, and how it reads a part or a sub-assembly and writes a file
template <typename K>
void BindAssemblyOf(py::module_ &m) {
    using A = typename K::Assembly;
    py::class_<A>(m, "_Assembly")
        .def(py::init<>())
        .def_property("id", [](A &a) { return a.Id(); }, [](A &a, const std::string &id) { a.SetId(id); })
        .def_property_readonly("_instances", [](const A &a) {
            std::vector<std::string> ids;
            for (const auto &i : a.Instances())
                ids.push_back(i.id);
            return ids;
        })
        .def_property_readonly("_constraints", &A::ConstraintIds)
        .def_property_readonly("_dof", &A::Dof)
        .def_property_readonly("_redundant", &A::Redundant)
        .def("_FreeMotions", [](A &a) {
            py::list out;
            for (const std::vector<assembly::InstanceMotion> &motion : a.FreeMotions()) {
                py::dict m;
                for (const assembly::InstanceMotion &i : motion) {
                    py::dict how;
                    if (i.slide)
                        how["slide"] = Tuple3(*i.slide);
                    if (i.turn) {
                        py::dict turn;
                        turn["point"] = Tuple3(i.turn->origin);
                        turn["axis"] = Tuple3(i.turn->direction);
                        how["turn"] = turn;
                    }
                    m[py::str(a.Instances()[i.instance].id)] = how;
                }
                out.append(m);
            }
            return out;
        })
        .def("_Add", [](A &a, const std::string &instance, const py::object &part, const AxisSystem &at, int like) {
            K::Add(a, instance, part, at, like);
        }, py::arg("instance"), py::arg("part"), py::arg("at"), py::arg("like") = -1)
        .def("_Constrain", [](A &asm3, const std::string &a, const std::string &b, assembly::Kind kind, double value,
                              assembly::Orientation orientation, const std::string &id, const py::object &along) {
            std::optional<Vector3> unit;
            if (!along.is_none()) {
                unit = Point3Arg(along, "Constrain(dir=)");
                if (unit->x == 0.0 && unit->y == 0.0 && unit->z == 0.0)
                    throw py::value_error("Constrain(dir=): the direction is (0, 0, 0)");
                unit = Normalized(*unit);
            }
            asm3.Constrain(a, b, kind, value, orientation, id, unit);
        }, py::arg("a"), py::arg("b"), py::arg("kind"), py::arg("value"), py::arg("orientation"), py::arg("id"), py::arg("along"))
        .def("_Update", [](A &a, const py::list &items, const std::map<std::string, double> &values, size_t steps) {
            K::Update(a, items, std::vector<std::pair<std::string, double>>(values.begin(), values.end()), steps);
        }, py::arg("parts"), py::arg("values"), py::arg("steps"))
        .def("_Replace", [](A &a, const std::vector<size_t> &replaced, const py::object &part) {
            K::Replace(a, replaced, part);
        }, py::arg("replaced"), py::arg("part"))
        .def("_Place", &A::Place, py::arg("moved"), py::arg("at"), py::arg("respect_constraints"))
        .def("_Translate", [](A &a, const std::vector<size_t> &moved, const std::array<double, 3> &d, bool respect) {
            a.Translate(moved, {d[0], d[1], d[2]}, respect);
        }, py::arg("moved"), py::arg("d"), py::arg("respect_constraints"))
        .def("_Rotate", [](A &a, const std::vector<size_t> &moved, const std::array<double, 3> &point, const std::array<double, 3> &dir,
                           double degrees, bool respect) {
            a.Rotate(moved, Axis{{point[0], point[1], point[2]}, {dir[0], dir[1], dir[2]}}, degrees, respect);
        }, py::arg("moved"), py::arg("point"), py::arg("dir"), py::arg("degrees"), py::arg("respect_constraints"))
        .def("_PlacementOf", &A::PlacementOf, py::arg("i"))
        .def("_Placed", &A::Placed, py::arg("i"))
        .def("_Exported", &A::Exported, py::arg("groups"))
        .def("_WriteStep", [](const A &a, const std::string &path, double scale) { K::WriteStep(a, path, scale); }, py::arg("path"), py::arg("scale"));
}
