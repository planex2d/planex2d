// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding.hpp"
#include "bindingassembly.hpp"

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "planex/assembly/assembly3d.hpp"

namespace {

struct OwnAssembly {
    using Assembly = Assembly3d;

    // read: the parts and sub-assemblies of one call by their objects, each read once
    static Assembly3d::Item ItemOf(const py::handle &h, std::map<PyObject *, Assembly3d::Item> &read) {
        const auto it = read.find(h.ptr());
        if (it != read.end())
            return it->second;
        Assembly3d::Item item;
        if (py::isinstance<Assembly3d>(h)) {
            Assembly3d &a = h.cast<Assembly3d &>();
            // a copy has an id of its own: here it stands for the assembly itself
            const auto held = std::make_shared<Assembly3d>(a);
            held->SetId(a.Id());
            item = {std::make_shared<const Part3d>(a.Exported({})), held};
        } else
            item = {std::make_shared<const Part3d>(h.cast<const Part3d &>()), nullptr};
        return read.emplace(h.ptr(), std::move(item)).first->second;
    }

    // like: the instance that holds the same part, unchanged since it was read; -1 for none
    static void Add(Assembly3d &a, const std::string &instance, const py::object &part, const AxisSystem &at, int like) {
        std::map<PyObject *, Assembly3d::Item> read;
        a.Add(instance, like >= 0 ? a.Instances()[(size_t)like].item : ItemOf(part, read), at);
    }
    static void Update(Assembly3d &a, const py::list &items, const std::vector<std::pair<std::string, double>> &values, size_t steps) {
        std::map<PyObject *, Assembly3d::Item> read;
        std::vector<Assembly3d::Item> all;
        for (const py::handle &item : items)
            all.push_back(ItemOf(item, read));
        a.Update(all, values, steps);
    }
    static void Replace(Assembly3d &a, const std::vector<size_t> &replaced, const py::object &part) {
        std::map<PyObject *, Assembly3d::Item> read;
        a.Replace(replaced, ItemOf(part, read));
    }
    static void WriteStep(const Assembly3d &a, const std::string &path, double scale) {
        const py::module_ core = py::module_::import("planex._planex");
        if (!py::hasattr(core, "_WriteProducts"))
            NeedsOCC("an assembly's STEP file");
        py::list products;
        for (const Assembly3d::Product &p : a.Products()) {
            py::list components;
            for (const Assembly3d::Product::Component &c : p.components)
                components.append(py::make_tuple(c.product, c.name, c.at));
            products.append(py::make_tuple(p.name, p.part ? py::cast(*p.part) : py::object(py::none()), components));
        }
        core.attr("_WriteProducts")(products, path, scale);
    }
};

}  // namespace

void BindAssembly3d(py::module_ &core) {
    py::module_ m = py::reinterpret_borrow<py::module_>(core.attr("_px3own"));
    BindAssemblyKinds(m);
    BindAssemblyOf<OwnAssembly>(m);
}
