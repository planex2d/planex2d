// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_px3.hpp"
#include "bindingassembly.hpp"

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/part3d.hpp"
#include "planex/integrations/netgenocc/assembly3.hpp"
#include "planex/integrations/netgenocc/convert.hpp"

namespace {

struct OCCAssembly {
    using Assembly = Assembly3;

    // a part's shape, or a sub-assembly: its placed instances as one shape, and itself
    static std::pair<Shape3, const Assembly3 *> PartOrAssembly(const py::handle &h) {
        if (py::isinstance<Assembly3>(h)) {
            const Assembly3 &a = h.cast<const Assembly3 &>();
            return {a.Exported({}), &a};
        }
        return {h.cast<Shape3>(), nullptr};
    }

    // like: the shape says itself whether it is another instance's
    static void Add(Assembly3 &a, const std::string &instance, const py::object &part, const AxisSystem &at, int) {
        const auto [shape, sub] = PartOrAssembly(part);
        a.Add(instance, shape, sub, at);
    }
    static void Update(Assembly3 &a, const py::list &items, const std::vector<std::pair<std::string, double>> &values, size_t steps) {
        std::vector<Shape3> parts;
        std::vector<const Assembly3 *> subs;
        for (const py::handle &item : items) {
            const auto [shape, sub] = PartOrAssembly(item);
            parts.push_back(shape);
            subs.push_back(sub);
        }
        a.Update(parts, subs, values, steps);
    }
    static void Replace(Assembly3 &a, const std::vector<size_t> &replaced, const py::object &part) {
        const auto [shape, sub] = PartOrAssembly(part);
        a.Replace(replaced, shape, sub);
    }
    static void WriteStep(const Assembly3 &a, const std::string &path, double scale) { WriteProducts(a.Products(), path, scale); }
};

}  // namespace

void BindAssembly(py::module_ &core) {
    py::module_ m = py::reinterpret_borrow<py::module_>(core.attr("_px3"));
    for (const char *kinds : {"Constraint", "Orientation"})
        m.attr(kinds) = core.attr("_px3own").attr(kinds);
    BindAssemblyOf<OCCAssembly>(m);
    // products: per product its name, its part or none, and its components (the product's place in the list, the instance's id, its axes)
    core.def("_WriteProducts", [](const py::list &products, const std::string &path, double scale) {
        std::vector<Product3> out;
        for (const py::handle &p : products) {
            const py::tuple t = p.cast<py::tuple>();
            Product3 made{t[0].cast<std::string>(), std::nullopt, {}};
            if (!t[1].is_none())
                made.part = Shape3(*OCCShapeOf(t[1]));
            for (const py::handle &c : t[2]) {
                const py::tuple of = c.cast<py::tuple>();
                made.components.push_back({of[0].cast<size_t>(), of[1].cast<std::string>(), of[2].cast<AxisSystem>()});
            }
            out.push_back(std::move(made));
        }
        WriteProducts(out, path, scale);
    }, py::arg("products"), py::arg("path"), py::arg("scale"),
             "_WriteProducts(products: list, path: str, scale: float) -> None\n\nan assembly's products, each after those it is made of, as a STEP file "
             "with its structure");
}
