// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <pybind11/pybind11.h>

#include <TopAbs_ShapeEnum.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Dir.hxx>

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

// netgen's headers (through occprops.hpp) before bindingbase.hpp's using namespace planex2d: both have a Timer
#include "planex/core/vector3.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"
#include "planex/sketch/projection.hpp"

#include "bindingbase.hpp"

// a part gets its number when a call hands it to Python (bindingbase.hpp's rule for planex's objects)
namespace pybind11::detail {
    template <>
    struct type_caster<planex2d::Shape3> : type_caster_base<planex2d::Shape3> {
        using type_caster_base<planex2d::Shape3>::cast;
        static handle cast(planex2d::Shape3 &&src, return_value_policy policy, handle parent) {
            if (planex2d::config::state->id_pause == 0)
                src.Id();
            return type_caster_base<planex2d::Shape3>::cast(std::move(src), policy, parent);
        }
    };
}

// Python keeps the part alive while a view of it lives; a view holds while the part is not rebuilt (a move keeps it)
template <TopAbs_ShapeEnum K>
struct View3 {
    static constexpr const char *word = K == TopAbs_SOLID ? "solid" : K == TopAbs_FACE ? "face" : K == TopAbs_EDGE ? "edge" : "vertex";
    Shape3 *body;
    int i;
    uint64_t changes;

    View3(Shape3 *b, int i) : body(b), i(i), changes(b->Changes()) {}
    const TopoDS_Shape &Get() const {
        if (body->Changes() != changes)
            throw std::runtime_error(std::string("this ") + word + " view is stale: its part was rebuilt since it was taken, take it again from the part");
        return body->SubShape(K, i);
    }
    const Properties &Props() const {
        Get();
        return body->Props(K, i);
    }
    void SetProps(Properties p) {
        Get();
        body->SetProps(K, i, std::move(p));
    }
    TopoDS_Shape Exported() const {
        const TopoDS_Shape &s = Get();
        const Properties &p = body->Props(K, i);
        ReplaceProperties(s, p);
        if (p && p->id)
            SetIdOf(s, *p->id);
        return s;
    }
};
using SolidView3 = View3<TopAbs_SOLID>;
using FaceView3 = View3<TopAbs_FACE>;
using EdgeView3 = View3<TopAbs_EDGE>;
using VertexView3 = View3<TopAbs_VERTEX>;

std::optional<TopoDS_Shape> OCCShapeOf(const py::handle &h);
bool IsOCCShapeLike(const py::handle &h);
struct ProjectionInput {
    TopoDS_Shape shape;
    std::optional<ProjectionSource> source;
};
ProjectionInput ProjectionInputOf(const py::handle &h, const std::string &call);
double SizeArg(double v, const char *what, const std::string &call);
Vector3 Point3Arg(const py::handle &h, const std::string &call);
gp_Dir DirectionArg(const py::handle &h, const std::string &call);
TopoDS_Face FaceArg(const py::handle &h, const std::string &call);

extern const char *const PART_ID_ARG;
extern const char *const FEATURE_ID_ARG;
std::string ScopeOf(const py::object &id, const char *kind);

void BindPx3(py::module_ &core);
void BindAssembly(py::module_ &core);
void BindCurves3(py::module_ &px3);
