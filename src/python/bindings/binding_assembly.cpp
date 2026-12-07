// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_px3.hpp"

#include <array>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/core/axissystem.hpp"
#include "planex/integrations/netgenocc/assembly3.hpp"
#include "planex/integrations/netgenocc/convert.hpp"

namespace {

// a part's shape, or a sub-assembly: its placed instances as one shape, and itself
std::pair<Shape3, const Assembly3 *> PartOrAssembly(const py::handle &h) {
    if (py::isinstance<Assembly3>(h)) {
        const Assembly3 &a = h.cast<const Assembly3 &>();
        return {a.Exported({}), &a};
    }
    return {h.cast<Shape3>(), nullptr};
}

}  // namespace

void BindAssembly(py::module_ &core) {
    py::module_ m = py::reinterpret_borrow<py::module_>(core.attr("_px3"));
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
    py::class_<Assembly3>(m, "_Assembly")
        .def(py::init<>())
        .def_property("id", [](Assembly3 &a) { return a.Id(); }, [](Assembly3 &a, const std::string &id) { a.SetId(id); })
        .def_property_readonly("_instances", [](const Assembly3 &a) {
            std::vector<std::string> ids;
            for (const Assembly3::Instance &i : a.Instances())
                ids.push_back(i.id);
            return ids;
        })
        .def_property_readonly("_constraints", &Assembly3::ConstraintIds)
        .def_property_readonly("_dof", &Assembly3::Dof)
        .def_property_readonly("_redundant", &Assembly3::Redundant)
        .def("_FreeMotions", [](Assembly3 &a) {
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
        .def("_Add", [](Assembly3 &a, const std::string &instance, const py::object &part, const AxisSystem &at) {
            const auto [shape, sub] = PartOrAssembly(part);
            a.Add(instance, shape, sub, at);
        }, py::arg("instance"), py::arg("part"), py::arg("at"))
        .def("_Constrain", [](Assembly3 &asm3, const std::string &a, const std::string &b, assembly::Kind kind, double value,
                              assembly::Orientation orientation, const std::string &id, const py::object &along) {
            const std::optional<Vector3> unit = along.is_none() ? std::nullopt : std::optional<Vector3>(Vector3Of(DirectionArg(along, "Constrain(dir=)").XYZ()));
            asm3.Constrain(a, b, kind, value, orientation, id, unit);
        }, py::arg("a"), py::arg("b"), py::arg("kind"), py::arg("value"), py::arg("orientation"), py::arg("id"), py::arg("along"))
        .def("_Update", [](Assembly3 &a, const py::list &items, const std::map<std::string, double> &values, size_t steps) {
            std::vector<Shape3> parts;
            std::vector<const Assembly3 *> subs;
            for (const py::handle &item : items) {
                const auto [shape, sub] = PartOrAssembly(item);
                parts.push_back(shape);
                subs.push_back(sub);
            }
            a.Update(parts, subs, std::vector<std::pair<std::string, double>>(values.begin(), values.end()), steps);
        }, py::arg("parts"), py::arg("values"), py::arg("steps"))
        .def("_Replace", [](Assembly3 &a, const std::vector<size_t> &replaced, const py::object &part) {
            const auto [shape, sub] = PartOrAssembly(part);
            a.Replace(replaced, shape, sub);
        }, py::arg("replaced"), py::arg("part"))
        .def("_Place", &Assembly3::Place, py::arg("moved"), py::arg("at"), py::arg("respect_constraints"))
        .def("_Translate", [](Assembly3 &a, const std::vector<size_t> &moved, const std::array<double, 3> &d, bool respect) {
            a.Translate(moved, {d[0], d[1], d[2]}, respect);
        }, py::arg("moved"), py::arg("d"), py::arg("respect_constraints"))
        .def("_Rotate", [](Assembly3 &a, const std::vector<size_t> &moved, const std::array<double, 3> &point, const std::array<double, 3> &dir,
                           double degrees, bool respect) {
            a.Rotate(moved, Axis{{point[0], point[1], point[2]}, {dir[0], dir[1], dir[2]}}, degrees, respect);
        }, py::arg("moved"), py::arg("point"), py::arg("dir"), py::arg("degrees"), py::arg("respect_constraints"))
        .def("_PlacementOf", &Assembly3::PlacementOf, py::arg("i"))
        .def("_Placed", &Assembly3::Placed, py::arg("i"))
        .def("_Exported", &Assembly3::Exported, py::arg("groups"))
        .def("_WriteStep", &Assembly3::WriteStep, py::arg("path"), py::arg("scale"));
}
