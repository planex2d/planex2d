// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <exception>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "bindingbase.hpp"
#include "bindingviews.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"

// a new reference that is never released: the category outlives every warning
inline PyObject *planexWarning = nullptr;
inline bool quickSketchDefault = true;
inline std::string drawingStandard = "DIN";
inline bool exportCurves = false;

int CallerStackLevel();

// called from any thread, also from taskflow workers while the caller released the GIL; an "error" filter turns the
// warning into the Python exception, unless a C++ exception is already unwinding
inline void WarnPython(const std::string &text) {
    py::gil_scoped_acquire gil;
    if (PyErr_WarnEx(planexWarning, text.c_str(), CallerStackLevel()) == 0)
        return;
    if (std::uncaught_exceptions() == 0)
        throw py::error_already_set();
    PyErr_Clear();
}

template <class T>
inline py::class_<T> CoreClass(const py::module_ &core, const char *name) {
    return py::reinterpret_borrow<py::class_<T>>(core.attr(name));
}

template <class F, class... Extra>
inline void AddMethod(py::module_ &m, const char *cls, const char *name, F f, const Extra &...extra) {
    py::object c = m.attr(cls);
    py::setattr(c, name, py::cpp_function(f, py::name(name), py::is_method(c), py::sibling(py::getattr(c, name, py::none())), extra...));
}

void BindConfig(py::module_ &m);
void BindVertex(py::module_ &m);
void BindEdgeGeometry(py::module_ &m);
void BindEdges(py::module_ &m);
void BindWire(py::module_ &m, py::class_<Wire> &wire);
void BindFace(py::class_<Face> &face);
void BindShape(py::module_ &m, py::class_<Shape> &shape, py::class_<Face> &face, py::class_<FaceView> &faceView,
               py::class_<FacesView> &facesView);
void BindDeformable(py::module_ &m);
void BindPlane(py::module_ &m);
void BindConstraintKinds(py::module_ &m);
void BindOffsetForms(py::module_ &m);
void BindSketch(py::module_ &m);
void BindSolver(py::module_ &m);
void BindConstraintSketch(py::module_ &m);
void BindIdentify(py::module_ &m);
void BindStep(py::module_ &m);
void BindBrep(py::module_ &m);
void BindPx3Own(py::module_ &core);
#ifdef PLANEX_CONSTRAINTS
void BindAssembly3d(py::module_ &core);
#endif

namespace planex2d {
    class Shape3d;
}
// the B-rep test hooks' result: ([vertex point], [(start vertex, end vertex, edge start, edge end, faces, [edge point at
// each fraction])], [(Edges3d, [(link, uv start, uv end, [picture point at each fraction])])], [[(face, isReversed)] per
// shell], [[(shell, isReversed)] per solid], [problem])
py::tuple ShapeOut(const planex2d::Shape3d &s, const std::vector<double> &fractions);
planex2d::Shape3d CylinderTestShape(const planex2d::AxisSystem &bottom, double r, double h, const std::optional<uint32_t> &leaveOut,
                                    const std::vector<uint32_t> &flip, bool isSolid);
planex2d::Shape3d TriangleTestShape(const std::vector<planex2d::Vector3> &p, const std::vector<std::array<uint32_t, 3>> &triangles,
                                    const std::vector<std::vector<uint32_t>> &shells,
                                    const std::optional<std::vector<std::vector<uint32_t>>> &solids,
                                    const std::vector<std::pair<uint32_t, uint32_t>> &flip);
planex2d::Shape3d FreeEdgeTestShape(const std::array<planex2d::Vector3, 3> &p, double lift);
