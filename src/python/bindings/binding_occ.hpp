// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <pybind11/pybind11.h>

#include <BRep_Builder.hxx>
#include <TopTools_HSequenceOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <optional>
#include <string>
#include <utility>
#include <vector>

// netgen's headers (through occprops.hpp) before bindingbase.hpp's using namespace planex2d: both have a Timer
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/project.hpp"
#include "planex/integrations/netgenocc/shapeexport.hpp"
#include "planex/integrations/netgenocc/silhouette.hpp"

#include "bindingbase.hpp"
#include "bindingargs.hpp"
#include "binding_px3.hpp"

inline TopoDS_Compound CompoundOf(const Handle(TopTools_HSequenceOfShape) &wires) {
    BRep_Builder builder;
    TopoDS_Compound compound;
    builder.MakeCompound(compound);
    for (int i = 1; i <= wires->Length(); ++i)
        builder.Add(compound, wires->Value(i));
    return compound;
}

inline TopoDS_Shape ShapeArg(const py::handle &h, const std::string &call) {
    const auto shape = [&](const py::handle &x) {
        if (std::optional<TopoDS_Shape> s = OCCShapeOf(x))
            return *s;
        throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no OCC shape; give a shape or a list of shapes");
    };
    if (!py::isinstance<py::list>(h) && !py::isinstance<py::tuple>(h))
        return shape(h);
    BRep_Builder builder;
    TopoDS_Compound compound;
    builder.MakeCompound(compound);
    for (const py::handle &x : h)
        builder.Add(compound, shape(x));
    return compound;
}

inline py::object TypedShape(const TopoDS_Shape &s) {
    if (s.ShapeType() == TopAbs_FACE)
        return py::cast(TopoDS::Face(s));
    if (s.ShapeType() == TopAbs_SOLID)
        return py::cast(TopoDS::Solid(s));
    if (s.ShapeType() == TopAbs_COMPOUND)
        return py::cast(TopoDS::Compound(s));
    return py::cast(s);
}

inline Wire ProjectedWire(const TopoDS_Shape &shape, const AxisSystem &axes) {
    Projection p = Project(shape, axes);
    if (!p.points.empty())
        Warning() << "Project: " << p.points.size() << " point" << (p.points.size() > 1 ? "s" : "")
                  << " left out (edges seen end-on, lone vertices); Sketch.Project keeps them as construction points";
    return p.wire;
}

inline WireList ShadowWires(const TopoDS_Shape &shape, const AxisSystem &axes) {
    WireList out;
    for (const Face &f : Shadow(shape, axes).Faces()) {
        out.push_back(f.Outer());
        for (Wire &hole : f.Holes())
            out.push_back(std::move(hole));
    }
    return out;
}

inline WireList ProjectedWires(const TopoDS_Shape &shape, const AxisSystem &axes, bool silhouette = false) {
    return silhouette ? ShadowWires(shape, axes) : ProjectedWire(shape, axes).OrderedChains();
}

inline const std::string silhouetteArg = "    silhouette: the outline of the shadow the shape casts along the normal instead of its edges: the outer boundary "
                                         "and the boundaries of the holes one sees through, px.Shape(...) of them the region. Fold lines of curved "
                                         "faces bound it where they do, exact where the surface allows (a cylinder or cone: lines, a sphere: a "
                                         "circle), a torus's as OCC's hidden-line algorithm traces them (within about 1e-7 of its size), other "
                                         "surfaces' splines through points on their exact fold.\n";

inline const char *ProjectDoc(const std::string &x) {
    return Doc("Project(shape: TopoDS_Shape | list[TopoDS_Shape], /, silhouette: bool = False) -> list[Wire]\n\n"
               "The edges of the OCC shape projected straight onto this plane, as a list of wires, as px.Project.\n\n"
               "Args:\n"
               "    shape: an OCC shape, or a list of them (projected as one compound).\n" + silhouetteArg + "\n"
               "Raises:\n"
               "    ValueError: silhouette=True for a shape without faces.\n\n"
               "Examples:\n"
               "    " + x + ".Project(box)\n"
               "    " + x + ".Project(shaft, silhouette=True)");
}

// the dim of netgen's OCCGeometry of faces in the plane: a dim=2 mesh keeps only x and y, so faces elsewhere than in
// the plane z = 0 get a surface mesh in 3d
inline int FaceDim(const AxisSystem &a) {
    const Vector3 &n = a.Normal();
    return n.x == 0.0 && n.y == 0.0 && a.Origin().z == 0.0 ? 2 : 3;
}

inline TopoDS_Shape TargetOCC(const py::handle &target) {
    if (std::optional<std::vector<double>> p = AsPoint(target)) {
        if (p->size() != 3)
            throw py::value_error("a point in another plane needs three coordinates");
        return OCCPoint(gp_Pnt((*p)[0], (*p)[1], (*p)[2]));
    }
    if (std::optional<Thing> t = AsThing(target))
        return OCCOf(t->AsPlanar(), t->axes);
    if (std::optional<TopoDS_Shape> s = OCCShapeOf(target))
        return *s;
    throw py::type_error("a target is a point, a Face, Shape, Wire, Edge, Vertex or an OCC shape");
}

inline std::optional<Vector3> OCCPointOf(const py::handle &h) {
    if (py::isinstance<gp_Pnt>(h))
        return Vector3Of(h.cast<gp_Pnt>().XYZ());
    return std::nullopt;
}
inline std::optional<Vector3> OCCDirectionOf(const py::handle &h) {
    if (py::isinstance<gp_Vec>(h))
        return Vector3Of(h.cast<gp_Vec>().XYZ());
    if (py::isinstance<gp_Dir>(h))
        return Vector3Of(h.cast<gp_Dir>().XYZ());
    return std::nullopt;
}
inline std::optional<AxisSystem> OCCAxesOf(const py::handle &h, const std::string &call) {
    if (py::isinstance<gp_Ax3>(h))
        return AxisSystemOf(h.cast<gp_Ax3>());
    if (std::optional<TopoDS_Shape> s = OCCShapeOf(h))
        return SketchAxes(*s, std::nullopt, std::nullopt, call);
    return std::nullopt;
}
// a selection of px3 elements stands for them
inline bool IsOCCShape(const py::handle &h) {
    if (!py::hasattr(h, "_items"))
        return IsOCCShapeLike(h);
    for (const py::handle &x : h)
        if (!IsOCCShapeLike(x))
            return false;
    return py::len(h) > 0;
}
inline bool IsOCCAxes(const py::handle &h) { return py::isinstance<gp_Ax3>(h); }
inline std::optional<Projection> OCCProjected(const py::handle &h, const AxisSystem &axes, bool ids) {
    if (!IsOCCShape(h))
        return std::nullopt;
    const ProjectionInput in = ProjectionInputOf(h, "Constrain");
    Projection p = Project(in.shape, axes, ids);
    p.source = in.source;
    return p;
}
inline Wire ProjectedAcross(const Planar &s, const AxisSystem &from, const AxisSystem &to) { return Project(OCCOf(s, from), to).wire; }
inline Pair3 NearestAcross(const Planar &s, const std::optional<Vertex> &point, const AxisSystem &axes, const py::handle &target) {
    const TopoDS_Shape mine = point ? OCCPoint(gp_Pnt(ToOCC(axes.ToXYZ(*point)))) : OCCOf(s, axes);
    const Nearest3 n = NearestOCC(mine, TargetOCC(target));
    return {n.d, Vector3Of(n.a.XYZ()), Vector3Of(n.b.XYZ())};
}

inline const OCCHooks netgenHooks{.point = OCCPointOf,
                                  .direction = OCCDirectionOf,
                                  .axes = OCCAxesOf,
                                  .isShape = IsOCCShape,
                                  .isAxes = IsOCCAxes,
                                  .projected = OCCProjected,
                                  .across = ProjectedAcross,
                                  .nearest = NearestAcross};

// m is the core module: the OCC module adds its functions there and its methods to the core's classes, so planex reads
// the same as with one module
void BindOCC(py::module_ &m);
void BindSection(py::module_ &m);
void BindSketchOCC(py::module_ &m);
void BindBrepImport(py::module_ &m);
