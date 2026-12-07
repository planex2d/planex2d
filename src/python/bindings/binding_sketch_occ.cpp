// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_occ.hpp"
#include "binding.hpp"
#include "bindingdocs.hpp"
#include "bindingargs.hpp"
#include "bindingsketchargs.hpp"
#include "bindingsketchread.hpp"
#include <gp_Ax2d.hxx>

#include "planex/integrations/netgenocc/section.hpp"
#ifdef PLANEX_CONSTRAINTS
#include "planex/constraint_sketch/constraintsketch.hpp"
#endif

namespace {

template <class S>
void BindOCCGeometry(py::module_ &m) {
    m.def("OCCGeometry", [](S &s, EXPORT_PARAMS) {
        s.RequireFull("OCCGeometry()");
        const Shape shape = s.Shape();
        return py::module_::import("netgen.occ").attr("OCCGeometry")(ToOCCShape(shape, EXPORT_OPTIONS),
                                                                      py::arg("dim") = shape.HasFaces() ? FaceDim(shape.Axes()) : 1);
    }, py::arg("sketch"), EXPORT_ARGS, "");
}

template <class S>
void AddSketchOCCMethods(py::class_<S> sketch) {
    const std::string sk = NameOf(sketch);
    const std::string exportSignature = ExportSignature();
    const std::string exportArgs = ExportArgs("None takes px.config.remove_free_edges, False for a wire export");
    sketch
        // the caller's own object back, not a new wrapper of it (the OCC bindings' registry may be another one)
        .def("Project", [](const py::object &self, const py::object &shape, bool construction, const std::optional<std::string> &name,
                           const std::optional<std::string> &id, bool silhouette) {
            S &s = self.cast<S &>();
            const ProjectionInput in = ProjectionInputOf(shape, "Project");
            Projection p = silhouette ? Projection{Shadow(in.shape, s.Axes(), true), {}} : Project(in.shape, s.Axes(), true);
            if (!silhouette)
                p.source = in.source;
            s.AddProjection(p, construction, name, "Projection", UserId(id));
            return self;
        }, py::arg("shape"), py::pos_only(), py::arg("construction") = true, py::arg("name") = py::none(), py::arg("id") = py::none(),
           py::arg("silhouette") = false,
             Doc("Project(shape: occ.TopoDS_Shape | list[occ.TopoDS_Shape], /, construction: bool = True, name: str | None = None, "
                 "id: str | None = None, silhouette: bool = False) -> " + sk + "\n\n"
                 "Add the edges and points of an OCC shape projected straight onto the sketch's plane, fixed where they are.\n\n"
                 "A curve becomes a spline through samples of it, within the spline tolerance. Its elements are "
                 "Projection.N.Edge.X, X the edge's index in shape.edges (the number the webgui shows), and "
                 "Projection.N.Vertex.X; an edge or a vertex with a px3 id has that instead (Projection.N.Pad.1.Edge.4); "
                 "pieces of one edge .1, .2. In a px3.Part's sketch the part's own faces and edges are projected again at "
                 "each rebuild, keeping their ids (not a silhouette).\n\n"
                 "Args:\n"
                 "    shape: the OCC shape, a px3 shape, part, face or edge, or a list of them (one compound: X numbers the "
                 "edges of the compound).\n"
                 "    construction: references; False adds drawn edges.\n"
                 "    name: the name of the drawn edges.\n"
                 "    id: replaces Projection.N.\n"
                 "    silhouette: only the outline of the shadow the shape casts along the sketch's normal: the edges that bound "
                 "it and the fold lines of curved faces where they do (Projection.N.Fold.K), exact where the surface allows (a "
                 "cylinder or cone: lines, a sphere: a circle), a torus's as OCC's hidden-line algorithm traces them (within "
                 "about 1e-7 of its size), other surfaces' splines through points on their exact fold; constraints onto them "
                 "hold to those splines.\n\n"
                 "Raises:\n"
                 "    ValueError: silhouette=True for a shape without faces.\n\n"
                 "Examples:\n"
                 "    sk.Project(box)\n"
                 "    sk.Project(shaft, silhouette=True)"))
        .def("ToOCCWire", [](S &s, bool approximation, EXPORT_PARAMS, bool unify) {
            s.RequireFull("ToOCCWire()");
            return ToOCCWire(OneSketchWire(s, unify, unify ? "ToOCCWire()" : "ToOCCWire(unify=False)"), approximation, WIRE_EXPORT_OPTIONS);
        }, py::arg("approximation") = false, EXPORT_ARGS, py::arg("unify") = true,
           Doc("ToOCCWire(approximation: bool = False, " + exportSignature + ", unify: bool = True) -> occ.Wire\n\n"
               "The one wire of the drawn edges, Wire(unify=unify), as an OCC wire, made from a cleaned copy.\n\n"
               "Args:\n"
               "    approximation: splines as their arcs.\n" + exportArgs +
               "    unify: as for Wire().\n\n"
               "Raises:\n"
               "    ValueError: as Wire().\n\n"
               "Examples:\n"
               "    sk.ToOCCWire()\n"
               "    sk.ToOCCWire(unify=False, fit_arcs=True)"))
        .def("ToOCCWires", [](S &s, bool approximation, EXPORT_PARAMS, bool unify) {
            s.RequireFull("ToOCCWires()");
            Wire all(s.Axes());
            for (const Wire &w : s.Wires(unify, unify ? "ToOCCWires()" : "ToOCCWires(unify=False)"))
                for (const Edge &e : w)
                    all.Add(e);
            return CompoundOf(ToOCCWires(all, approximation, WIRE_EXPORT_OPTIONS));
        }, py::arg("approximation") = false, EXPORT_ARGS, py::arg("unify") = true,
           Doc("ToOCCWires(approximation: bool = False, " + exportSignature + ", unify: bool = True) -> occ.Compound\n\n"
               "The compound of the OCC wires of Wires(unify=unify), made from a cleaned copy.\n\n"
               "Args:\n"
               "    approximation: splines as their arcs.\n" + exportArgs +
               "    unify: as for Wires().\n\n"
               "Raises:\n"
               "    ValueError: as Wires().\n\n"
               "Examples:\n"
               "    sk.ToOCCWires()\n"
               "    sk.ToOCCWires(unify=False)"))
        .def("ToOCCFace", [](S &s, EXPORT_PARAMS) {
            s.RequireFull("ToOCCFace()");
            return TypedShape(ToOCCShape(s.Shape(), EXPORT_OPTIONS));
        },
             EXPORT_ARGS,
             Doc("ToOCCFace(" + exportSignature + ") -> occ.Face | occ.Compound\n\n"
                 "The region of the drawn elements as an OCC face, a compound of faces if it has several parts, made "
                 "from a cleaned copy.\n\n"
                 "Args:\n" + exportArgs + "\n"
                 "Raises:\n"
                 "    ValueError: in mode='strict' while the sketch can still move.\n\n"
                 "Examples:\n"
                 "    sk.ToOCCFace()\n"
                 "    sk.ToOCCFace(fit_arcs=True)"))
        .def("ToOCCShape", [](S &s, EXPORT_PARAMS) {
            s.RequireFull("ToOCCShape()");
            return TypedShape(ToOCCShape(s.Shape(), EXPORT_OPTIONS));
        },
             EXPORT_ARGS,
             Doc("ToOCCShape(" + exportSignature + ") -> occ.Face | occ.Compound\n\n"
                 "The same as ToOCCFace: the region as an OCC face, a compound of faces if it has several parts.\n\n"
                 "Args:\n" + exportArgs + "\n"
                 "Raises:\n"
                 "    ValueError: in mode='strict' while the sketch can still move.\n\n"
                 "Examples:\n"
                 "    sk.ToOCCShape()\n"
                 "    sk.ToOCCShape(remove_faces_smaller=0.01)"))
        .def("Intersect3d", [](const py::object &self, const py::object &shape, bool construction, const std::optional<std::string> &name,
                               const std::optional<std::string> &id) {
            S &s = self.cast<S &>();
            PlaneSection section = SectionOf(s.Axes(), ShapeArg(shape, "Intersect3d"));
            s.AddProjection(Projection{section.shape.Edges(), std::move(section.points)}, construction, name, "Intersect3d", UserId(id));
            return self;
        }, py::arg("shape"), py::pos_only(), py::arg("construction") = true, py::arg("name") = py::none(), py::arg("id") = py::none(),
             Doc("Intersect3d(shape: occ.TopoDS_Shape | list[occ.TopoDS_Shape], /, construction: bool = True, name: str | None = None, "
                 "id: str | None = None) -> " + sk + "\n\n"
                 "Add where the sketch's plane meets an OCC shape, as px.Intersect3d, as fixed elements under "
                 "Intersect3d.N, with the points where 3d wires cross or touch the plane.\n\n"
                 "Args:\n"
                 "    shape: the OCC shape, or a list of them (one compound: X numbers the edges of the compound).\n"
                 "    construction: references; False adds drawn edges.\n"
                 "    name: the name of them all; default they keep the names of the shape's faces and edges.\n"
                 "    id: replaces Intersect3d.N.\n\n"
                 "Examples:\n"
                 "    sk.Intersect3d(box)\n"
                 "    sk.Intersect3d(box, construction=False, name=\"cut\")"))
        .def("_Reproject", [](S &s, const std::vector<std::pair<std::string, py::object>> &shapes, const std::string &call) {
            std::vector<std::pair<std::string, Projection>> projections;
            for (const auto &[scope, shape] : shapes)
                projections.push_back({scope, Project(ProjectionInputOf(shape, call).shape, s.Axes(), true)});
            s.Reproject(projections, call);
        }, py::arg("shapes"), py::arg("call"));
}

}  // namespace

void BindSketchOCC(py::module_ &m) {
    py::options options;
    options.disable_function_signatures();
    m.def("_Ax2d", [](const gp_Ax2d &a) {
        return py::make_tuple(py::make_tuple(a.Location().X(), a.Location().Y()), py::make_tuple(a.Direction().X(), a.Direction().Y()));
    }, py::arg("pos"), "for px.WorkPlane: the place and direction of netgen's gp_Ax2d");
    BindOCCGeometry<Sketch>(m);
    AddSketchOCCMethods(CoreClass<Sketch>(m, "QuickSketch"));
#ifdef PLANEX_CONSTRAINTS
    BindOCCGeometry<ConstraintSketch>(m);
    AddSketchOCCMethods(CoreClass<ConstraintSketch>(m, "Sketch"));
#endif
}
