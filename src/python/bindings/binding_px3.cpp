// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_px3.hpp"
#include "binding_occ.hpp"
#include "bindingargs.hpp"
#include "bindingdocs.hpp"
#include "bindingmeasure.hpp"
#include "bindingprops.hpp"

#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/core/objectid.hpp"
#include "planex/integrations/netgenocc/assemblyreference.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/closedsurface.hpp"
#include "planex/integrations/netgenocc/develop.hpp"
#include "planex/integrations/netgenocc/draft.hpp"
#include "planex/integrations/netgenocc/fillet.hpp"
#include "planex/integrations/netgenocc/flattenedboolean.hpp"
#include "planex/integrations/netgenocc/flattenedcut.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/partsplit.hpp"
#include "planex/integrations/netgenocc/planarfaces.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/primitives.hpp"
#include "planex/integrations/netgenocc/projection.hpp"
#include "planex/integrations/netgenocc/removefaces.hpp"
#include "planex/integrations/netgenocc/section.hpp"
#include "planex/integrations/netgenocc/shell.hpp"
#include "planex/integrations/netgenocc/slabs.hpp"

std::optional<TopoDS_Shape> OCCShapeOf(const py::handle &h) {
    if (py::isinstance<TopoDS_Shape>(h))
        return h.cast<TopoDS_Shape>();
    if (py::isinstance<Shape3>(h))
        return h.cast<const Shape3 &>().Exported();
    if (py::isinstance<SolidView3>(h))
        return h.cast<const SolidView3 &>().Exported();
    if (py::isinstance<FaceView3>(h))
        return h.cast<const FaceView3 &>().Exported();
    if (py::isinstance<EdgeView3>(h))
        return h.cast<const EdgeView3 &>().Exported();
    if (py::isinstance<VertexView3>(h))
        return h.cast<const VertexView3 &>().Exported();
    // a px3.Part stands for its body
    if (py::hasattr(h, "_shape3"))
        return OCCShapeOf(h.attr("_shape3"));
    // a selection of one element (Max, Min) stands for it
    if (py::hasattr(h, "_items")) {
        const py::list items = h.attr("_items");
        return items.size() == 1 ? OCCShapeOf(items[0]) : std::nullopt;
    }
    return std::nullopt;
}

bool IsOCCShapeLike(const py::handle &h) {
    return py::isinstance<TopoDS_Shape>(h) || py::isinstance<Shape3>(h) || py::isinstance<SolidView3>(h) || py::isinstance<FaceView3>(h) ||
           py::isinstance<EdgeView3>(h) || py::isinstance<VertexView3>(h) || py::hasattr(h, "_shape3");
}

namespace {

    // id empty: all of the body
    struct Px3Element {
        Shape3 *body;
        std::string id;
    };

    template <TopAbs_ShapeEnum K>
    std::optional<Px3Element> ViewElement(const py::handle &h) {
        if (!py::isinstance<View3<K>>(h))
            return std::nullopt;
        const View3<K> &v = h.cast<const View3<K> &>();
        v.Get();
        return Px3Element{v.body, v.body->IdAt(K, v.i)};
    }

    std::optional<Px3Element> Px3ElementOf(const py::handle &h) {
        if (py::isinstance<Shape3>(h))
            return Px3Element{&h.cast<Shape3 &>(), std::string()};
        if (std::optional<Px3Element> v = ViewElement<TopAbs_SOLID>(h))
            return v;
        if (std::optional<Px3Element> v = ViewElement<TopAbs_FACE>(h))
            return v;
        if (std::optional<Px3Element> v = ViewElement<TopAbs_EDGE>(h))
            return v;
        if (std::optional<Px3Element> v = ViewElement<TopAbs_VERTEX>(h))
            return v;
        if (py::hasattr(h, "_shape3"))
            return Px3ElementOf(h.attr("_shape3"));
        return std::nullopt;
    }

}

// a px3 shape's ids are all bound first, so that its edges and vertices are projected under them; only px3 objects of
// one shape carry a source
ProjectionInput ProjectionInputOf(const py::handle &h, const std::string &call) {
    const bool many = py::isinstance<py::list>(h) || py::isinstance<py::tuple>(h) || py::hasattr(h, "_items");
    py::list items;
    if (many)
        for (const py::handle &x : h)
            items.append(x);
    else
        items.append(h);
    std::optional<ProjectionSource> source;
    bool whole = false, mixed = false;
    for (const py::handle &x : items) {
        const std::optional<Px3Element> element = Px3ElementOf(x);
        if (!element) {
            mixed = true;
            continue;
        }
        Shape3 &body = *element->body;
        body.Exported();
        if (!source)
            source = ProjectionSource{body.Id(), {}};
        mixed = mixed || source->owner != body.Id();
        whole = whole || element->id.empty();
        source->ids.push_back(element->id);
    }
    if (mixed)
        source.reset();
    else if (whole)
        source->ids.clear();
    return {ShapeArg(many ? py::handle(items) : h, call), source};
}

const char *const PART_ID_ARG = "    id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's kind "
                                "and a number, counted across the session (Box.1); the part's own id is part.id (Shape.1).\n";
const char *const FEATURE_ID_ARG = "    id: the scope of the faces, edges and vertices the feature makes (id.Face.1, ...); default the call's kind and a "
                                   "number, counted across the session (Pocket.1); the faces it only changes keep their ids.\n";

std::string ScopeOf(const py::object &id, const char *kind) {
    if (id.is_none())
        return NextId(kind);
    const std::string given = py::cast<std::string>(id);
    CheckUserId(given);
    return given;
}

namespace {

// by TopAbs_ShapeEnum's order
const char *KindWord(TopAbs_ShapeEnum k) {
    constexpr const char *words[] = {"compound", "compsolid", "solid", "shell", "face", "wire", "edge", "vertex", "shape"};
    return words[k];
}

py::tuple Tuple3(const Vector3 &v) { return py::make_tuple(v.x, v.y, v.z); }
py::tuple Tuple3(const gp_Pnt &p) { return py::make_tuple(p.X(), p.Y(), p.Z()); }

py::dict MeasuredDict(const Measured3 &m) {
    py::dict d;
    d["type"] = m.type;
    if (m.solids) {
        d["solids"] = m.solids;
        d["volume"] = m.volume;
    }
    d["faces"] = m.faces;
    d["area"] = m.area;
    d["edges"] = m.edges;
    d["length"] = m.length;
    d["center"] = Tuple3(m.center);
    d["inertia"] = MatrixTuple(m.inertia);
    d["bounding_box"] = py::make_tuple(Tuple3(m.box[0]), Tuple3(m.box[1]));
    if (m.direction)
        d["direction"] = Tuple3(*m.direction);
    if (m.normal)
        d["normal"] = Tuple3(*m.normal);
    if (m.axis)
        d["axis"] = py::make_tuple(Tuple3((*m.axis)[0]), Tuple3((*m.axis)[1]));
    if (m.radius)
        d["radius"] = *m.radius;
    if (m.radius2)
        d["radius2"] = *m.radius2;
    if (m.halfAngle)
        d["half_angle"] = *m.halfAngle;
    if (m.angle)
        d["angle"] = *m.angle;
    if (m.section) {
        d["Ih"] = m.section->iu;
        d["Iv"] = m.section->iv;
        d["Ihv"] = m.section->iuv;
        d["I1"] = m.section->i1;
        d["I2"] = m.section->i2;
        d["principal_angle"] = m.section->angle;
    }
    return d;
}

py::dict BetweenDict(const Between3 &b) {
    py::dict d;
    d["type"] = "between";
    d["distance"] = b.distance;
    d["dx"] = b.b.x - b.a.x;
    d["dy"] = b.b.y - b.a.y;
    d["dz"] = b.b.z - b.a.z;
    d["points"] = py::make_tuple(Tuple3(b.a), Tuple3(b.b));
    if (b.angle)
        d["angle"] = *b.angle;
    if (b.axisDistance)
        d["axis_distance"] = *b.axisDistance;
    return d;
}


double AngleArg(double degrees, const std::string &call) {
    if (!(degrees > 0.0 && degrees <= 360.0))
        throw py::value_error(call + ": angle = " + NumberText(degrees) + ", the angle is in (0, 360] degrees");
    return degrees * std::numbers::pi / 180.0;
}

gp_Ax2 Placed(const py::handle &point, const char *word, const py::handle &plane, const std::string &call) {
    return AxesAt(AxesArg(plane, call), Point3Arg(point, call + "(" + word + ")"));
}

gp_Trsf Translation(const Vector3 &d) {
    gp_Trsf t;
    t.SetTranslation(gp_Vec(ToOCC(d)));
    return t;
}
gp_Trsf Rotation(const py::handle &point, const py::handle &dir, double angle) {
    gp_Trsf t;
    t.SetRotation(gp_Ax1(gp_Pnt(ToOCC(Point3Arg(point, "Rotate(point)"))), DirectionArg(dir, "Rotate(dir)")), angle * std::numbers::pi / 180.0);
    return t;
}
gp_Trsf Mirroring(const gp_Pnt &point, const gp_Dir &normal) {
    gp_Trsf t;
    t.SetMirror(gp_Ax2(point, normal));
    return t;
}
gp_Trsf Scaling(const py::handle &point, double factor) {
    if (!(factor > 0.0) || !std::isfinite(factor))
        throw py::value_error("Scale: factor = " + NumberText(factor) + ", a factor is positive and finite");
    gp_Trsf t;
    t.SetScale(gp_Pnt(ToOCC(Point3Arg(point, "Scale(point)"))), factor);
    return t;
}

std::vector<TopoDS_Shape> PartsArg(const py::handle &items, TopAbs_ShapeEnum kind, const std::string &call) {
    std::vector<TopoDS_Shape> out;
    const auto add = [&](const py::handle &x) {
        const std::optional<TopoDS_Shape> s = OCCShapeOf(x);
        if (!s || s->ShapeType() != kind)
            throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no " + KindWord(kind));
        out.push_back(*s);
    };
    if (IsOCCShapeLike(items))
        add(items);
    else
        for (const py::handle &x : py::iter(items))
            add(x);
    if (out.empty())
        throw py::value_error(call + ": nothing to join");
    return out;
}

std::vector<TopoDS_Shape> OCCShapesArg(const py::handle &items, const std::string &call) {
    std::vector<TopoDS_Shape> out;
    for (const py::handle &x : py::iter(items)) {
        const std::optional<TopoDS_Shape> s = OCCShapeOf(x);
        if (!s)
            throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no px3.Shape or OCC shape");
        out.push_back(*s);
    }
    if (out.empty())
        throw py::value_error(call + ": the list is empty");
    return out;
}

// the chamfer's first length lies on the edge's face that comes first in the part's face list, reverse= takes the other
std::vector<PickedEdge> EdgesArg(const Shape3 &part, const py::handle &edges, bool reverse, const std::string &call) {
    std::vector<PickedEdge> out;
    const auto add = [&](const py::handle &x) {
        if (!py::isinstance<EdgeView3>(x))
            throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no edge of a px3.Shape; give the part's edges or a "
                                 "selection of them, e.g. part.edges.Max(px.z)");
        const EdgeView3 &e = x.cast<const EdgeView3 &>();
        e.Get();
        const std::string id = e.body->IdAt(TopAbs_EDGE, e.i);
        if (e.body != &part)
            throw py::value_error(call + ": " + id + " is an edge of another part");
        const std::vector<int> faces = part.IndicesAround(TopAbs_FACE, e.Get());
        if (faces.empty())
            throw py::value_error(call + ": " + id + " bounds no face");
        const auto [low, high] = std::minmax_element(faces.begin(), faces.end());
        out.push_back({TopoDS::Edge(e.Get()), TopoDS::Face(part.SubShape(TopAbs_FACE, reverse ? *high : *low)), id});
    };
    if (py::isinstance<EdgeView3>(edges) || !py::isinstance<py::iterable>(edges))
        add(edges);
    else
        for (const py::handle &x : py::iter(edges))
            add(x);
    if (out.empty())
        throw py::value_error(call + ": no edges given");
    return out;
}

const FaceView3 &FaceOfPart(const Shape3 &part, const py::handle &x, const std::string &call) {
    if (!py::isinstance<FaceView3>(x))
        throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no face of a px3.Shape; give the part's faces or a "
                             "selection of them, e.g. part.faces.Max(px.z)");
    const FaceView3 &f = x.cast<const FaceView3 &>();
    if (f.body != &part)
        throw py::value_error(call + ": Face." + std::to_string(f.i + 1) + " is a face of another part");
    return f;
}

std::vector<const FaceView3 *> FacesArg(const Shape3 &part, const py::handle &faces, const std::string &call) {
    std::vector<const FaceView3 *> out;
    if (py::isinstance<FaceView3>(faces) || !py::isinstance<py::iterable>(faces))
        out.push_back(&FaceOfPart(part, faces, call));
    else
        for (const py::handle &x : py::iter(faces))
            out.push_back(&FaceOfPart(part, x, call));
    return out;
}

GeomAbs_JoinType CornersArg(const py::handle &corners, const std::string &call) {
    return Px3CornersArg(corners, call) == OffsetCorner::Sharp ? GeomAbs_Intersection : GeomAbs_Arc;
}

const Shape3 &PartArg(const py::handle &part, const std::string &call) {
    if (py::hasattr(part, "_shape3"))
        return PartArg(part.attr("_shape3"), call);
    if (!py::isinstance<Shape3>(part))
        throw py::type_error(call + "(part): " + py::repr(part).cast<std::string>() + " is no px3.Shape");
    return part.cast<const Shape3 &>();
}

// a face gives its plane with its outward normal
gp_Pln PlaneArg(const py::handle &h, const std::string &call) {
    if (py::isinstance<FaceView3>(h)) {
        const std::optional<gp_Pln> plane = FlatPlaneOf(TopoDS::Face(h.cast<const FaceView3 &>().Get()));
        if (!plane)
            throw py::value_error(call + ": the face is not flat; give a plane or a flat face");
        return *plane;
    }
    const AxisSystem axes = AxesArg(h, call);
    return gp_Pln(gp_Pnt(ToOCC(axes.Origin())), gp_Dir(ToOCC(axes.Normal())));
}

// a face of the part as the neutral pulls by default into the part, against its outward normal; a plane along its normal
std::pair<gp_Pln, gp_Dir> NeutralArg(const py::handle &neutral, const std::optional<Vector3> &direction, const std::string &call) {
    const gp_Pln plane = PlaneArg(neutral, call + "(neutral)");
    gp_Dir pull = py::isinstance<FaceView3>(neutral) ? plane.Axis().Direction().Reversed() : plane.Axis().Direction();
    if (direction) {
        if (direction->x == 0.0 && direction->y == 0.0 && direction->z == 0.0)
            throw py::value_error(call + "(direction=): the direction is (0, 0, 0)");
        pull = gp_Dir(ToOCC(*direction));
    }
    return {plane, pull};
}

TopoDS_Shape CutterArg(const Shape3 &part, const py::handle &cutter, const std::string &call) {
    if (!IsOCCShapeLike(cutter))
        return PlaneCutter(PlaneArg(cutter, call + "(cutter)"), part.OCC());
    const TopoDS_Shape s = *OCCShapeOf(cutter);
    if (s.ShapeType() == TopAbs_FACE)
        if (const std::optional<gp_Pln> plane = FlatPlaneOf(TopoDS::Face(s)))
            return PlaneCutter(*plane, part.OCC());
    return s;
}

PartRule PartRuleOf(const py::object &keepClosest, const py::object &removeClosest, bool largest, bool smallest, bool left, bool right) {
    if (!keepClosest.is_none() + !removeClosest.is_none() + largest + smallest + left + right != 1)
        throw py::value_error("Trim: give exactly one of keep_closest_to, remove_closest_to, keep_largest, keep_smallest, keep_left and "
                              "keep_right");
    if (!keepClosest.is_none())
        return {TrimRule::KeepClosest, gp_Pnt(ToOCC(Point3Arg(keepClosest, "Trim(keep_closest_to=)")))};
    if (!removeClosest.is_none())
        return {TrimRule::RemoveClosest, gp_Pnt(ToOCC(Point3Arg(removeClosest, "Trim(remove_closest_to=)")))};
    return {largest ? TrimRule::KeepLargest : smallest ? TrimRule::KeepSmallest : left ? TrimRule::KeepLeft : TrimRule::KeepRight, gp_Pnt()};
}

std::vector<int> FaceIndicesArg(const Shape3 &part, const py::handle &faces, const std::string &call) {
    std::vector<int> out;
    for (const FaceView3 *f : FacesArg(part, faces, call))
        out.push_back(f->i);
    return out;
}

std::vector<RadiusAt> RadiiArg(const py::handle &radii, const std::string &call) {
    std::vector<RadiusAt> out;
    for (const py::handle &pair : py::iter(radii)) {
        if (!py::isinstance<py::sequence>(pair) || py::isinstance<py::str>(pair) || py::len(pair) != 2)
            throw py::type_error(call + ": a varying radius is a list of (point, radius) pairs, e.g. [((0, 0, 5), 1), ((10, 0, 5), 3)]");
        const py::handle point = pair[py::int_(0)];
        const gp_Pnt at = py::isinstance<VertexView3>(point) ? BRep_Tool::Pnt(TopoDS::Vertex(point.cast<const VertexView3 &>().Get()))
                                                              : gp_Pnt(ToOCC(Point3Arg(point, call + "(r)")));
        out.push_back({at, SizeArg(pair[py::int_(1)].cast<double>(), "r", call)});
    }
    if (out.empty())
        throw py::value_error(call + ": the list of radii is empty");
    return out;
}

TopoDS_Shape FilletOf(const Shape3 &part, const py::object &edges, const py::object &r, const std::string &scope) {
    const std::vector<PickedEdge> picked = EdgesArg(part, edges, false, "Fillet");
    if (py::isinstance<py::iterable>(r)) {
        const std::vector<RadiusAt> radii = RadiiArg(r, "Fillet");
        py::gil_scoped_release release;
        return Filleted(part.Exported(), picked, radii, scope);
    }
    const double radius = SizeArg(r.cast<double>(), "r", "Fillet");
    py::gil_scoped_release release;
    return Filleted(part.Exported(), picked, radius, scope);
}

TopoDS_Shape ChamferOf(const Shape3 &part, const py::object &edges, double d, const std::optional<double> &d2, const std::optional<double> &angle,
                       bool reverse, const std::string &scope) {
    if (d2 && angle)
        throw py::type_error("Chamfer: give d2= or angle=, not both");
    SizeArg(d, "d", "Chamfer");
    if (d2)
        SizeArg(*d2, "d2", "Chamfer");
    if (angle && !(*angle > 0.0 && *angle < 90.0))
        throw py::value_error("Chamfer: angle = " + NumberText(*angle) + ", the angle is in (0, 90) degrees");
    const std::vector<PickedEdge> picked = EdgesArg(part, edges, reverse, "Chamfer");
    py::gil_scoped_release release;
    return Chamfered(part.Exported(), picked, d, d2, angle, scope);
}

std::optional<DevelopMode> DevelopModeArg(const std::string &mode) {
    if (mode.empty())
        return std::nullopt;
    if (mode == "H")
        return DevelopMode::H;
    if (mode == "V")
        return DevelopMode::V;
    if (mode == "HV")
        return DevelopMode::HV;
    return DevelopMode::VH;
}

template <TopAbs_ShapeEnum K>
py::list ViewsOf(const py::object &body, const std::vector<int> &indices) {
    Shape3 *part = body.cast<Shape3 *>();
    py::list out;
    for (int i : indices) {
        py::object v = py::cast(View3<K>(part, i));
        py::detail::keep_alive_impl(v, body);
        out.append(v);
    }
    return out;
}

template <TopAbs_ShapeEnum K>
py::list AllViews(const py::object &body) {
    std::vector<int> all((size_t)body.cast<const Shape3 &>().Count(K));
    std::iota(all.begin(), all.end(), 0);
    return ViewsOf<K>(body, all);
}

template <TopAbs_ShapeEnum K>
py::object BodyOf(const View3<K> &v) {
    return py::cast(v.body, py::return_value_policy::reference);
}

// a copy makes no faces of its own: id= names the new part
Shape3 NamedCopy(Shape3 copy, const py::object &id) {
    if (!id.is_none()) {
        const std::string given = id.cast<std::string>();
        CheckUserId(given);
        copy.SetId(given);
    }
    return copy;
}

template <TopAbs_ShapeEnum K, class Fields>
py::class_<View3<K>> BindView(py::module_ &m, const char *name, Fields fields, const char *doc) {
    using V = View3<K>;
    py::class_<V> c(m, name, doc);
    c.def_property("id", [](const V &v) {
         v.Get();
         return v.body->Id() + "." + v.body->IdAt(K, v.i);
     }, [](V &v, const std::string &id) {
         v.Get();
         v.body->SetIdAt(K, v.i, id);
     }, "id: str\n\nThe full id: the part's id, then the id given where it was made, under the call's scope "
        "(Shape.1.Box.1.Face.6); on its part the id after the part's chooses it (part.faces(\"Box.1.Face.6\")). Without one "
        "its place in the part's list, counted from 1 (Shape.1.Face.3). Set it to give the element an id of its own in its "
        "part (face.id = \"shaft\": Shape.1.shaft), as a name an assembly's constraints can rely on whatever made the part; "
        "it travels through later calls as the ids given where it was made do (a face cut in two: shaft.1, shaft.2).")
        .def_property_readonly("_local", [](const V &v) {
            v.Get();
            return v.body->IdAt(K, v.i);
        })
        .def_property_readonly("_reference", [](const V &v) {
            constexpr const char *names[] = {"point", "line", "circle", "plane", "cylinder", "cone", "sphere"};
            const assembly::Reference r = ReferenceOf(v.Get());
            py::dict out;
            out["primitive"] = names[(int)r.primitive];
            out["point"] = Tuple3(r.point);
            out["direction"] = Tuple3(r.direction);
            out["radius"] = r.radius;
            out["half_angle"] = Degrees(r.halfAngle);
            out["convex"] = r.convex;
            return out;
        })
        .def_property_readonly("_body", [](const V &v) { return BodyOf(v); })
        .def_property_readonly("_index", [](const V &v) {
            v.Get();
            return v.i;
        })
        .def_property_readonly("center", [](const V &v) { return Tuple3(MassOf(v.Get()).center); },
                               "center: tuple[float, float, float]\n\nThe center of mass (of a vertex its point).")
        .def_property_readonly("mass", [](const V &v) { return MassOf(v.Get()).mass; },
                               "mass: float\n\nThe area of a face, the length of an edge, 0 for a vertex.")
        .def_property_readonly("bounding_box", [](const V &v) {
            const std::array<Vector3, 2> b = BoundsOf(v.Get());
            return py::make_tuple(Tuple3(b[0]), Tuple3(b[1]));
        }, "bounding_box: tuple[tuple[float, float, float], tuple[float, float, float]]\n\nThe lowest and the highest corner.")
        .def("ToOCCShape", [](const V &v) { return TypedShape(v.Exported()); },
             "ToOCCShape() -> TopoDS_Shape\n\nIt as netgen's OCC shape, its properties in netgen's table.")
        .def("_Copy", [](const V &v, const py::object &id) { return NamedCopy(Shape3(v.Exported()), id); }, py::arg("id") = py::none())
        .def("__eq__", [](const V &a, const py::object &b) {
            return py::isinstance<V>(b) && a.body == b.cast<const V &>().body && a.i == b.cast<const V &>().i;
        })
        .def("__hash__", [](const V &v) { return py::hash(py::make_tuple((uintptr_t)v.body, v.i)); })
        .def("__repr__", [name](const V &v) {
            const Name n = PropsOrDefault(v.Props()).name;
            return std::string(name) + "(" + std::to_string(v.i + 1) + (n ? ", name='" + *n + "'" : "") + ")";
        });
    fields([&](const char *field, auto get, auto set) {
        using T = SetterValueOf<decltype(set)>;
        c.def_property(field, [get](const V &v) { return get(PropsOrDefault(v.Props())); },
                       [set](V &v, const T &x) { v.SetProps(ChangedProperties(v.Props(), [&](ShapeProperties &q) { set(q, x); })); },
                       FieldDoc(field, std::string(" of this ") + V::word + "; None if not set; set in the part."));
    });
    return c;
}

void BindPartFields(py::class_<Shape3> &part) {
    SharedFields([&](const char *field, auto get, auto set) {
        using T = SetterValueOf<decltype(set)>;
        part.def_property(field, [get](const Shape3 &s) -> py::object {
            if (s.Count(TopAbs_SOLID) == 0)
                return py::none();
            const auto first = get(PropsOrDefault(s.Props(TopAbs_SOLID, 0)));
            for (int i = 1; i < s.Count(TopAbs_SOLID); ++i)
                if (get(PropsOrDefault(s.Props(TopAbs_SOLID, i))) != first)
                    return py::none();
            return py::cast(first);
        }, [set, field](Shape3 &s, const T &x) {
            if (s.Count(TopAbs_SOLID) == 0)
                throw py::value_error(std::string(field) + ": the part has no solid; set it on its faces (part.faces." + field + " = ...)");
            for (int i = 0; i < s.Count(TopAbs_SOLID); ++i)
                s.SetProps(TopAbs_SOLID, i, ChangedProperties(s.Props(TopAbs_SOLID, i), [&](ShapeProperties &q) { set(q, x); }));
        }, FieldDoc(field, " of its solids (netgen's material for a name), None if they differ or it has none; set on all."));
    });
}

const char *const COPY_ID_ARG = "\n\nThe copy takes id=: the new part's id (part.id); default Shape and the next number.";

template <class Transform>
void BindTransform(py::class_<Shape3> &part, const char *verb, const char *copy, Transform t, const std::string &doc) {
    part.def(verb, [t](const py::object &self, const py::args &args) {
        self.cast<Shape3 &>().Transform(t(args));
        return self;
    }, Doc(doc));
    part.def(copy, [t](const Shape3 &s, const py::args &args, const py::object &id) { return NamedCopy(s.Transformed(t(args)), id); },
             py::arg("id") = py::none(), Doc(doc + COPY_ID_ARG));
}

gp_Trsf TranslationArgs(const py::args &a) {
    if (a.size() == 3)
        return Translation({a[0].cast<double>(), a[1].cast<double>(), a[2].cast<double>()});
    if (a.size() != 1)
        throw py::type_error("Translate: (dx, dy, dz) or dx, dy, dz");
    return Translation(Point3Arg(a[0], "Translate"));
}

void BindOffsets(py::module_ &m) {
    m.def("_Shell", [](const py::object &partObj, const py::object &faces, double t, double outside, const py::object &others,
                       const py::object &corners, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "Shell");
        SizeArg(t, "t", "Shell");
        if (!(outside >= 0.0) || !std::isfinite(outside))
            throw py::value_error("Shell(outside=): " + NumberText(outside) + ", the outside thickness is at least 0");
        std::vector<TopoDS_Face> open;
        for (const FaceView3 *f : FacesArg(part, faces, "Shell"))
            open.push_back(TopoDS::Face(f->Get()));
        std::vector<FaceThickness> walls;
        if (!others.is_none())
            for (const py::handle &pair : py::iter(others)) {
                if (!py::isinstance<py::sequence>(pair) || py::len(pair) != 2)
                    throw py::type_error("Shell(others=): (face, thickness) pairs, e.g. [(part.faces.Min(px.z), 4)]");
                walls.push_back({TopoDS::Face(FaceOfPart(part, pair[py::int_(0)], "Shell(others=)").Get()),
                                 SizeArg(pair[py::int_(1)].cast<double>(), "thickness", "Shell(others=)")});
            }
        const GeomAbs_JoinType join = CornersArg(corners, "Shell");
        const TopoDS_Shape solid = part.Exported();
        const std::string scope = ScopeOf(id, "Shell");
        TopoDS_Shape out;
        {
            py::gil_scoped_release release;
            out = Shelled(solid, open, t, outside, walls, join, scope);
        }
        return Shape3(out, scope);
    }, py::arg("part"), py::arg("faces"), py::arg("t"), py::arg("outside"), py::arg("others"), py::arg("corners"), py::arg("id"));
    m.def("_Thickness", [](const py::object &partObj, const py::object &faces, double t, const py::object &corners, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "Thickness");
        if (!(t != 0.0) || !std::isfinite(t))
            throw py::value_error("Thickness: t = " + NumberText(t) + ", a thickness is finite and not 0 (negative removes material)");
        std::vector<TopoDS_Face> moved;
        for (const FaceView3 *f : FacesArg(part, faces, "Thickness"))
            moved.push_back(TopoDS::Face(f->Get()));
        const GeomAbs_JoinType join = CornersArg(corners, "Thickness");
        const TopoDS_Shape solid = part.Exported();
        const std::string scope = ScopeOf(id, "Thickness");
        TopoDS_Shape out;
        {
            py::gil_scoped_release release;
            out = Thickened(solid, moved, t, join);
        }
        return Shape3(out, scope);
    }, py::arg("part"), py::arg("faces"), py::arg("t"), py::arg("corners"), py::arg("id"));
    // groups: lists of the part's faces; None, every set on one surface
    m.def("_MergeFaces", [](const py::object &partObj, const py::object &groups, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "MergeFaces");
        const TopoDS_Shape solid = part.Exported();
        std::vector<std::vector<TopoDS_Face>> faces;
        if (groups.is_none())
            faces = FacesOnOneSurface(solid);
        else
            for (const py::handle &g : py::iter(groups)) {
                faces.emplace_back();
                for (const FaceView3 *f : FacesArg(part, g, "MergeFaces"))
                    faces.back().push_back(TopoDS::Face(f->Get()));
            }
        const std::string scope = ScopeOf(id, "MergeFaces");
        py::gil_scoped_release release;
        return Shape3(MergedFaces(solid, faces), scope);
    }, py::arg("part"), py::arg("groups"), py::arg("id") = py::none());
    m.def("_MergedOnImport", [](const py::object &partObj, const std::string &scope, const std::string &call) {
        const TopoDS_Shape shape = PartArg(partObj, call).Exported();
        py::gil_scoped_release release;
        return Shape3(FacesMergedOnImport(shape, call), scope);
    }, py::arg("part"), py::arg("scope"), py::arg("call"));
    // the prototype's cut of two faces in the first one's (u, v): per curve its points as (u, v, x, y, z, s, t, gap), (s, t) on
    // the other face and gap the distance of the point there from (x, y, z); the tangent contacts' count apart; None where
    // a face is of a kind it does not take yet
    m.def("_FlattenedCut", [](const py::object &flat, const py::object &with, size_t cells) -> py::object {
        const std::optional<FlattenedCut> cut = FlattenedCut::Of(FaceArg(flat, "_FlattenedCut"), FaceArg(with, "_FlattenedCut"), cells);
        if (!cut)
            return py::none();
        py::list out;
        for (const std::vector<gp_Pnt2d> &line : cut->Curves()) {
            const std::vector<gp_Pnt2d> onOther = cut->OnOther(line);
            py::list points;
            for (size_t k = 0; k < line.size(); ++k) {
                const gp_XYZ x = cut->Point(line[k].X(), line[k].Y());
                const double gap = (cut->PointOnOther(onOther[k]) - x).Modulus();
                points.append(py::make_tuple(line[k].X(), line[k].Y(), x.X(), x.Y(), x.Z(), onOther[k].X(), onOther[k].Y(), gap));
            }
            out.append(points);
        }
        py::dict d;
        d["cuts"] = out;
        d["touches"] = cut->Touches().size();
        return d;
    }, py::arg("flat"), py::arg("with_"), py::arg("cells") = 64);
    // the prototype's cut edges alone, before any face is split with them; None where it does not take a pair
    m.def("_FlattenedCuts", [](const py::object &a, const py::object &b, size_t cells) -> py::object {
        const std::optional<TopoDS_Compound> out =
            FlattenedCuts(PartArg(a, "_FlattenedCuts").Exported(), PartArg(b, "_FlattenedCuts").Exported(), cells);
        if (!out)
            return py::none();
        return py::cast(Shape3(*out, ScopeOf(py::none(), "_FlattenedCuts")));
    }, py::arg("a"), py::arg("b"), py::arg("cells") = 256);
    // the prototype's cut edges and both solids with them imprinted, (edges, a, b); None where it does not take a pair
    m.def("_FlattenedImprints", [](const py::object &a, const py::object &b, size_t cells) -> py::object {
        const std::optional<Imprints> out =
            FlattenedImprints(PartArg(a, "_FlattenedImprints").Exported(), PartArg(b, "_FlattenedImprints").Exported(), cells);
        if (!out)
            return py::none();
        const auto shape = [](const TopoDS_Shape &s) { return py::cast(Shape3(s, ScopeOf(py::none(), "_FlattenedImprints"))); };
        return py::make_tuple(shape(out->edges), shape(out->a), shape(out->b));
    }, py::arg("a"), py::arg("b"), py::arg("cells") = 256);
    // the prototype's Boolean of two solids through the flattened faces' cuts, op "+", "*" or "-"; None where a pair of faces
    // is of a kind it does not take yet
    m.def("_FlattenedBoolean", [](const py::object &a, const py::object &b, const std::string &op, size_t cells) -> py::object {
        const BooleanOp kind = op == "+" ? BooleanOp::Union : op == "*" ? BooleanOp::Intersection : BooleanOp::Difference;
        const std::optional<TopoDS_Shape> out =
            FlattenedBoolean(PartArg(a, "_FlattenedBoolean").Exported(), PartArg(b, "_FlattenedBoolean").Exported(), kind, cells);
        if (!out)
            return py::none();
        return py::cast(Shape3(*out, ScopeOf(py::none(), "_FlattenedBoolean")));
    }, py::arg("a"), py::arg("b"), py::arg("op"), py::arg("cells") = 256);
    // the probes' measure: the prototype's Booleans of (a, b, op) triples at once, each on a thread of its own; None for one not
    // taken
    m.def("_FlattenedBooleans", [](const py::list &calls, size_t cells) -> py::list {
        std::vector<FlattenedCall> given;
        for (const py::handle &c : calls) {
            const py::tuple t = c.cast<py::tuple>();
            const std::string op = t[2].cast<std::string>();
            given.push_back({PartArg(t[0], "_FlattenedBooleans").Exported(), PartArg(t[1], "_FlattenedBooleans").Exported(),
                             op == "+" ? BooleanOp::Union : op == "*" ? BooleanOp::Intersection : BooleanOp::Difference});
        }
        const std::vector<std::optional<TopoDS_Shape>> made = FlattenedBooleans(given, cells);
        py::list out;
        for (const std::optional<TopoDS_Shape> &s : made)
            out.append(s ? py::cast(Shape3(*s, ScopeOf(py::none(), "_FlattenedBooleans"))) : py::none());
        return out;
    }, py::arg("calls"), py::arg("cells") = 256);
    // the trial's counts of planar faces since the last call (planex's pieces as OCC's, other than OCC's, left to OCC) and
    // the seconds of its stages: OCC's intersections, OCC's faces, planex's faces, the result built after the intersections
    m.def("_PlanarFacesCounts", []() {
        PlanarFacesCounts &counts = PlanarFacesCounted();
        py::dict out;
        out["on"] = IsPlanarFacesTrial();
        out["as_occ"] = counts.asOCC;
        out["other_than_occ"] = counts.otherThanOCC;
        out["left_to_occ"] = counts.leftToOCC;
        out["intersect_seconds"] = counts.intersectSeconds;
        out["occ_faces_seconds"] = counts.occFacesSeconds;
        out["planex_faces_seconds"] = counts.planexFacesSeconds;
        out["build_seconds"] = counts.buildSeconds;
        counts = {};
        return out;
    });
    // the pre-split trial's counts since the last call: planes split, faces replaced, pieces made, planes left to OCC, seconds
    // the parts as the pre-split hands them to OCC
    m.def("_PreSplit", [](const py::list &parts) {
        std::vector<TopoDS_Shape> shapes;
        for (const py::handle &p : parts)
            shapes.push_back(ShapeArg(p, "_PreSplit"));
        py::list out;
        for (const TopoDS_Shape &s : PreSplit(shapes).parts)
            out.append(Shape3(s, ScopeOf(py::none(), "PreSplit")));
        return out;
    });
    m.def("_MapSizes", []() { return py::make_tuple(IdCount(), PropertyCount()); });
    m.def("_BoundsOf", [](const py::object &shape) {
        const std::array<Vector3, 2> b = BoundsOf(ShapeArg(shape, "_BoundsOf"));
        return py::make_tuple(Tuple3(b[0]), Tuple3(b[1]));
    });
    m.def("_PreSplitCurvedSurfaces", [](bool on) { PreSplitCurvedSurfaces() = on; });
    m.def("_PreSplitCheckParts", [](bool on) { PreSplitCheckParts() = on; });
    m.def("_SlabBooleans", [](bool on) { SlabBooleans() = on; });
    m.def("_SlabCheckFull", [](bool on) { SlabCheckFull() = on; });
    m.def("_RoundingCheckFull", [](bool on) { RoundingCheckFull() = on; });
    m.def("_PlanexIntegrals", [](bool on) { PlanexIntegrals() = on; });
    m.def("_SlabCounts", []() {
        SlabCounts &counts = SlabCounted();
        py::dict out;
        out["built"] = counts.built;
        out["left_to_occ"] = counts.leftToOCC;
        out["why"] = counts.why;
        out["read_seconds"] = counts.readSeconds;
        out["project_seconds"] = counts.projectSeconds;
        out["clean_seconds"] = counts.cleanSeconds;
        out["sections_seconds"] = counts.sectionsSeconds;
        out["local"] = counts.local;
        out["local_why"] = counts.localWhy;
        out["local_seconds"] = counts.localSeconds;
        out["combine_seconds"] = counts.combineSeconds;
        out["stack_seconds"] = counts.stackSeconds;
        out["solids_seconds"] = counts.solidsSeconds;
        out["merge_seconds"] = counts.mergeSeconds;
        out["check_seconds"] = counts.checkSeconds;
        counts = SlabCounts();
        return out;
    });
    m.def("_PreSplitCounts", []() {
        PreSplitCounts &counts = PreSplitCounted();
        py::dict out;
        out["on"] = config::state->occ_fuse_pre_split;
        out["planes"] = counts.planes;
        out["faces"] = counts.faces;
        out["pieces"] = counts.pieces;
        out["left_to_occ"] = counts.leftToOCC;
        out["seconds"] = counts.seconds;
        out["surfaces_seconds"] = counts.surfacesSeconds;
        out["split_seconds"] = counts.splitSeconds;
        out["reshape_seconds"] = counts.reshapeSeconds;
        out["apply_seconds"] = counts.applySeconds;
        out["step_seconds"] = counts.stepSeconds;
        out["follow_seconds"] = counts.followSeconds;
        out["curves_seconds"] = counts.curvesSeconds;
        out["history_seconds"] = counts.historySeconds;
        out["why"] = counts.why;
        out["reasons"] = counts.reasons;
        counts = {};
        return out;
    });
    m.def("_ThickSurface", [](const py::object &surface, double t, double t2, const py::object &corners, const py::object &id) {
        if (!(t >= 0.0) || !(t2 >= 0.0) || !std::isfinite(t + t2) || t + t2 == 0.0)
            throw py::value_error("ThickSurface: t = " + NumberText(t) + ", t2 = " + NumberText(t2) + "; each is at least 0, not both 0 (swap "
                                  "them to thicken the other side)");
        const GeomAbs_JoinType join = CornersArg(corners, "ThickSurface");
        const TopoDS_Shape s = ShapeArg(surface, "ThickSurface");
        const std::string scope = ScopeOf(id, "ThickSurface");
        py::gil_scoped_release release;
        return Shape3(ThickenedSurface(s, t, t2, join), scope);
    }, py::arg("surface"), py::arg("t"), py::arg("t2"), py::arg("corners"), py::arg("id") = py::none());
    m.def("_Draft", [](const py::object &partObj, const py::object &faces, double angle, const py::object &neutral, const py::object &direction, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "Draft");
        if (!(std::abs(angle) < 90.0) || angle == 0.0)
            throw py::value_error("Draft: angle = " + NumberText(angle) + ", the angle is in (-90, 90) degrees and not 0");
        std::vector<TopoDS_Face> drafted;
        std::vector<std::string> ids;
        for (const FaceView3 *f : FacesArg(part, faces, "Draft")) {
            drafted.push_back(TopoDS::Face(f->Get()));
            ids.push_back(part.IdAt(TopAbs_FACE, f->i));
        }
        const auto [plane, pull] = NeutralArg(neutral, direction.is_none() ? std::nullopt : XYZArg(direction, "Draft(direction=)"), "Draft");
        const TopoDS_Shape solid = part.Exported();
        const std::string scope = ScopeOf(id, "Draft");
        TopoDS_Shape out;
        {
            py::gil_scoped_release release;
            out = Drafted(solid, drafted, ids, angle * std::numbers::pi / 180.0, plane, pull);
        }
        return Shape3(out, scope);
    }, py::arg("part"), py::arg("faces"), py::arg("angle"), py::arg("neutral"), py::arg("direction"), py::arg("id"));
}

void BindRoundings(py::class_<Shape3> &part) {
    const std::string roundOrder = "The faces only shortened keep their ids; the new faces are numbered under the call's "
                                   "scope (Fillet.1.Face.1, ...) in the order the edges were given, each chain along its run.\n\n"
                                   "Between flat faces, an edge whose fillet or chamfer reaches a hole, a boss, a slot or a face's "
                                   "far side is made as if that feature came after it: a hole runs through the new material, a boss "
                                   "stays whole, a face taken up exactly is made to its far edge; one wider than a face beside it "
                                   "raises.\n\n";
    const std::string filletArgs = "Args:\n"
                                   "    edges: edges of this part, a selection of them or a list; each takes the chain of edges that "
                                   "continue it tangentially, as part.edges(e, propagate=px.Tangent) shows it.\n"
                                   "    r: the radius, or (point, radius) pairs along a chain with a smooth change between them (a point "
                                   "is (x, y, z) or a vertex view).\n" + std::string(FEATURE_ID_ARG) + "\n"
                                   "Raises:\n"
                                   "    TypeError: edges or r has another form.\n"
                                   "    ValueError: an edge of another part, a radius not positive, a point on no chain, a chain without "
                                   "a radius, chains OCC cannot round (named), or a rounding that reaches a feature beside a curved "
                                   "face or runs past the faces beside it.\n\n";
    part.def("Fillet", [](const py::object &self, const py::object &edges, const py::object &r, const py::object &id, bool curvature) {
        if (curvature)
            throw py::type_error("Fillet: continuity = px.Curvature on a body's edges is built on the own kernel only; px3 on OCC rounds with px.Tangent");
        Shape3 &s = self.cast<Shape3 &>();
        const std::string scope = ScopeOf(id, "Fillet");
        s.Replace(FilletOf(s, edges, r, scope));
        s.Number(scope);
        return self;
    }, py::arg("edges"), py::arg("r"), py::pos_only(), py::kw_only(), py::arg("id") = py::none(), py::arg("curvature") = false,
             Doc("Fillet(edges: EdgeView | Selection | list[EdgeView], r: float | list[tuple[Point3 | VertexView, float]], /, *, id: str | None = None) "
                 "-> px3.Shape\n\n"
                 "A fillet: rounds the edges in place; views taken before go stale.\n\n" + roundOrder + filletArgs +
                 "Examples:\n"
                 "    part.Fillet(part.edges.Max(px.z), 1)\n"
                 "    part.Fillet(edge, [((0, 0, 5), 1), ((10, 0, 5), 3)])"));
    part.def("Filleted", [](const py::object &self, const py::object &edges, const py::object &r, const py::object &id, bool curvature) {
        if (curvature)
            throw py::type_error("Fillet: continuity = px.Curvature on a body's edges is built on the own kernel only; px3 on OCC rounds with px.Tangent");
        const std::string scope = ScopeOf(id, "Fillet");
        return Shape3(FilletOf(self.cast<const Shape3 &>(), edges, r, scope), scope);
    }, py::arg("edges"), py::arg("r"), py::pos_only(), py::kw_only(), py::arg("id") = py::none(), py::arg("curvature") = false,
             Doc("Filleted(edges: EdgeView | Selection | list[EdgeView], r: float | list[tuple[Point3 | VertexView, float]], /, *, id: str | None = None) "
                 "-> px3.Shape\n\n"
                 "A fillet: a copy with the edges rounded; the part stays as it is.\n\n" + roundOrder + filletArgs +
                 "Examples:\n"
                 "    rounded = part.Filleted(part.edges, 0.5)"));
    const std::string chamferArgs = "Args:\n"
                                    "    edges: edges of this part, a selection of them or a list; each takes the chain of edges that "
                                    "continue it tangentially.\n"
                                    "    d: the length from the edge on its first face (of its two faces the one that comes first in "
                                    "part.faces).\n"
                                    "    d2: the length on the other face; default d.\n"
                                    "    angle: instead of d2, the angle in degrees between the first face and the chamfer.\n"
                                    "    reverse: True measures d (and the angle) on the other face.\n" + std::string(FEATURE_ID_ARG) + "\n"
                                    "Raises:\n"
                                    "    TypeError: edges has another form, or d2 and angle both given.\n"
                                    "    ValueError: an edge of another part, a length not positive, an angle outside (0, 90), chains "
                                    "OCC cannot cut (named), or a cut that reaches a feature beside a curved face or runs past the "
                                    "faces beside it.\n\n";
    part.def("Chamfer", [](const py::object &self, const py::object &edges, double d, const std::optional<double> &d2,
                           const std::optional<double> &angle, bool reverse, const py::object &id) {
        Shape3 &s = self.cast<Shape3 &>();
        const std::string scope = ScopeOf(id, "Chamfer");
        s.Replace(ChamferOf(s, edges, d, d2, angle, reverse, scope));
        s.Number(scope);
        return self;
    }, py::arg("edges"), py::arg("d"), py::pos_only(), py::arg("d2") = py::none(), py::arg("angle") = py::none(), py::arg("reverse") = false,
             py::kw_only(), py::arg("id") = py::none(),
             Doc("Chamfer(edges: EdgeView | Selection | list[EdgeView], d: float, /, d2: float | None = None, angle: float | None = None, "
                 "reverse: bool = False, *, id: str | None = None) -> px3.Shape\n\n"
                 "A chamfer: bevels the edges in place; views taken before go stale.\n\n" + roundOrder + chamferArgs +
                 "Examples:\n"
                 "    part.Chamfer(part.edges.Max(px.z), 1)\n"
                 "    part.Chamfer(edge, 1, angle=30, reverse=True)"));
    part.def("Chamfered", [](const py::object &self, const py::object &edges, double d, const std::optional<double> &d2,
                             const std::optional<double> &angle, bool reverse, const py::object &id) {
        const std::string scope = ScopeOf(id, "Chamfer");
        return Shape3(ChamferOf(self.cast<const Shape3 &>(), edges, d, d2, angle, reverse, scope), scope);
    }, py::arg("edges"), py::arg("d"), py::pos_only(), py::arg("d2") = py::none(), py::arg("angle") = py::none(), py::arg("reverse") = false,
             py::kw_only(), py::arg("id") = py::none(),
             Doc("Chamfered(edges: EdgeView | Selection | list[EdgeView], d: float, /, d2: float | None = None, angle: float | None = None, "
                 "reverse: bool = False, *, id: str | None = None) -> px3.Shape\n\n"
                 "A chamfer: a copy with the edges bevelled; the part stays as it is.\n\n" + roundOrder + chamferArgs +
                 "Examples:\n"
                 "    cut = part.Chamfered(part.edges, 0.5, d2=1)"));
}

void BindPart(py::module_ &m) {
    py::class_<Shape3> part(m, "Shape",
                           "A 3D part: a solid, several solids, a shell, or wires off one plane, as px3's calls give it.\n\n"
                           "Its faces, edges and vertices are views that know the part (part.faces, part.edges, "
                           "part.vertices); a name set on one is the part's. ToOCCShape() hands it to netgen.\n\n"
                           "Examples:\n"
                           "    box = px3.Box((0, 0, 0), 10, 20, 5)\n"
                           "    box.faces.Max(px.z).name = \"top\"");
    part.def_property("id", [](Shape3 &s) { return s.Id(); }, [](Shape3 &s, const std::string &id) {
        CheckUserId(id);
        s.SetId(id);
    }, "id: str\n\nThe part's id: Shape and a number, given when the call that makes it hands it back (Shape.1), or set (an "
       "ASCII letter, then "
       "letters, digits, _ and single inner spaces); the full ids of its solids, faces, edges and vertices follow it "
       "(Shape.1.Box.1.Face.6).")
        .def_property_readonly("kind", [](const Shape3 &s) { return KindWord(s.Kind()); },
                               "kind: str\n\nWhat the part is in OCC: 'solid', 'compound', 'shell', 'face', 'wire', ...; a "
                               "compound of one shape (a Boolean's one solid) is that shape's kind.")
        .def_property_readonly("_solids", [](const py::object &self) { return AllViews<TopAbs_SOLID>(self); })
        .def_property_readonly("_faces", [](const py::object &self) { return AllViews<TopAbs_FACE>(self); })
        .def_property_readonly("_edges", [](const py::object &self) { return AllViews<TopAbs_EDGE>(self); })
        .def_property_readonly("_vertices", [](const py::object &self) { return AllViews<TopAbs_VERTEX>(self); })
        .def("ToOCCShape", [](const Shape3 &s) { return TypedShape(s.Exported()); },
             "ToOCCShape() -> TopoDS_Shape\n\n"
             "The part as netgen's OCC shape, with the names, maxh and colors of its parts in netgen's table, for netgen's "
             "own calls and its mesher.\n\n"
             "Examples:\n"
             "    occ.OCCGeometry(part.ToOCCShape())")
        .def_property_readonly("mass", [](const Shape3 &s) { return MassOf(s.OCC()).mass; },
                               "mass: float\n\nThe volume of its solids; without solids the area of its faces, without faces "
                               "the length of its edges; 0 for an empty shape (the common part of parts apart).")
        .def_property_readonly("center", [](const Shape3 &s) { return Tuple3(MassOf(s.OCC()).center); },
                               "center: tuple[float, float, float]\n\nThe center of mass, as mass measures it.")
        .def_property_readonly("bounding_box", [](const Shape3 &s) {
            const std::array<Vector3, 2> b = BoundsOf(s.OCC());
            return py::make_tuple(Tuple3(b[0]), Tuple3(b[1]));
        }, "bounding_box: tuple[tuple[float, float, float], tuple[float, float, float]]\n\nThe lowest and the highest corner; "
           "an empty shape's (the common part of parts apart) ((0, 0, 0), (0, 0, 0)).")
        // a pattern's copies as OCC's shapes: made inside the pattern, they are no parts of their own and take no number
        .def("_TranslatedInstance", [](const Shape3 &s, const std::string &place, const py::object &d) {
            Shape3 instance = s.Prefixed(place);
            instance.Transform(Translation(Point3Arg(d, "LinearPattern")));
            return TypedShape(instance.Exported());
        }, py::arg("place"), py::arg("d"))
        .def("_RotatedInstance", [](const Shape3 &s, const std::string &place, const py::object &point, const py::object &dir, double angle) {
            Shape3 instance = s.Prefixed(place);
            instance.Transform(Rotation(point, dir, angle));
            return TypedShape(instance.Exported());
        }, py::arg("place"), py::arg("point"), py::arg("dir"), py::arg("angle"))
        // for px3.Part: its body's ids under the part's numbers, and the part's id as the body's
        .def("_RenameScope", &Shape3::RenameScope, py::arg("scope"), py::arg("to"))
        .def("_SetOwnId", [](Shape3 &s, const std::string &id) { s.SetId(id); }, py::arg("id"))
        .def_property_readonly("_changes", &Shape3::Changes)
        .def("_SetId", [](Shape3 &s, const std::string &id) {
            CheckUserId(id);
            s.Rename(id);
        }, py::arg("id"))
        .def("Copy", [](const Shape3 &s, const py::object &id) { return NamedCopy(Shape3(s), id); }, py::kw_only(), py::arg("id") = py::none(),
             "Copy(*, id: str | None = None) -> px3.Shape\n\nAn independent copy, a part of its own with the same ids in it "
             "(Shape.2.Box.1.Face.6): a name set on it is not the original's; id= names the new part.")
        .def("__copy__", [](const Shape3 &s) { return Shape3(s); })
        .def("__deepcopy__", [](const Shape3 &s, const py::dict &) { return Shape3(s); }, py::arg("memo"))
        .def("__add__", [](const Shape3 &a, const py::object &b) { return a.Fused(ShapeArg(b, "+"), NextId("Unify")); },
             "a + b: the union; each part keeps its properties.")
        .def("__sub__", [](const Shape3 &a, const py::object &b) { return a.Subtracted(ShapeArg(b, "-"), NextId("Subtract")); }, "a - b: a without b.")
        .def("__mul__", [](const Shape3 &a, const py::object &b) { return a.Intersected(ShapeArg(b, "*"), NextId("Intersect")); }, "a * b: the common part.")
        .def("_Propagated", [](const Shape3 &s, const std::string &kind, const std::vector<int> &seeds, const py::object &propagate,
                               const std::vector<int> &among) {
            const std::optional<Continuity> c = PropagationOf(propagate, "selection");
            if (!c)
                return seeds;
            py::gil_scoped_release release;
            return s.Propagated(kind == "face" ? TopAbs_FACE : TopAbs_EDGE, seeds, *c, among);
        })
        .def("_IsPlanar", [](const Shape3 &s) { return IsPlanar(s.OCC()); })
        .def("__repr__", [](const Shape3 &s) {
            return std::string("px3.Shape(") + KindWord(s.OCC().ShapeType()) + ", " + std::to_string(s.Count(TopAbs_FACE)) + " faces, " +
                   std::to_string(s.Count(TopAbs_EDGE)) + " edges)";
        });
    BindPartFields(part);
    BindTransform(part, "Translate", "Translated", TranslationArgs,
                  "Translate(d: tuple[float, float, float]) -> px3.Shape\nTranslate(dx: float, dy: float, dz: float) -> px3.Shape\n\n"
                  "Moves the part in place by d; Translated returns a moved copy. Views taken before stay valid.\n\n"
                  "Examples:\n"
                  "    part.Translate((0, 0, 5))");
    BindTransform(part, "Rotate", "Rotated", [](const py::args &a) {
        if (a.size() != 3)
            throw py::type_error("Rotate: point, dir, angle");
        return Rotation(a[0], a[1], a[2].cast<double>());
    }, "Rotate(point: tuple[float, float, float], dir: tuple[float, float, float], angle: float) -> px3.Shape\n\n"
       "Turns the part in place about the axis through point along dir by angle degrees; Rotated returns a turned copy.\n\n"
       "Examples:\n"
       "    part.Rotate((0, 0, 0), (0, 0, 1), 90)");
    BindTransform(part, "Mirror", "Mirrored", [](const py::args &a) {
        if (a.size() == 2)
            return Mirroring(gp_Pnt(ToOCC(Point3Arg(a[0], "Mirror(point)"))), DirectionArg(a[1], "Mirror(normal)"));
        if (a.size() != 1)
            throw py::type_error("Mirror: a plane (px.Plane, px.XY, a flat face of a part) or point, normal");
        const gp_Pln plane = PlaneArg(a[0], "Mirror(plane)");
        return Mirroring(plane.Location(), plane.Axis().Direction());
    }, "Mirror(plane: Plane | FaceView) -> px3.Shape\nMirror(point: tuple[float, float, float], normal: tuple[float, float, float]) -> px3.Shape\n\n"
       "Mirrors the part in place in a plane (a px.Plane, px.XY, ..., a flat face of a part, or the plane through point with "
       "this normal); Mirrored returns the mirrored copy alone.\n\n"
       "The part and its mirror image as one part (a mirror feature) is px3.Unify([part, part.Mirrored(plane)]).\n\n"
       "Examples:\n"
       "    part.Mirrored((0, 0, 0), (1, 0, 0))\n"
       "    whole = px3.Unify([half, half.Mirrored(px.YZ)])");
    part.def("Scale", [](const py::object &self, const py::object &point, double factor, bool maxh, bool minh) {
        Shape3 &s = self.cast<Shape3 &>();
        s.Transform(Scaling(point, factor));
        s.ScaleSizes(factor, maxh, minh);
        return self;
    }, py::arg("point"), py::pos_only(), py::arg("factor"), py::arg("scale_maxh") = false, py::arg("scale_minh") = false,
             Doc("Scale(point: tuple[float, float, float], /, factor: float, scale_maxh: bool = False, scale_minh: bool = False) -> px3.Shape\n\n"
                 "Scales the part in place about point. Views taken before stay valid.\n\n"
                 "Args:\n"
                 "    point: the fixed point.\n"
                 "    factor: the scale, positive.\n"
                 "    scale_maxh: True also scales the maxh of its solids, faces, edges and vertices.\n"
                 "    scale_minh: True also scales their minh.\n\n"
                 "Examples:\n"
                 "    part.Scale((0, 0, 0), 0.001)\n"
                 "    part.Scale((0, 0, 0), 0.001, scale_maxh=True)"));
    part.def("Scaled", [](const Shape3 &s, const py::object &point, double factor, bool maxh, bool minh, const py::object &id) {
        Shape3 out = s.Transformed(Scaling(point, factor));
        out.ScaleSizes(factor, maxh, minh);
        return NamedCopy(std::move(out), id);
    }, py::arg("point"), py::pos_only(), py::arg("factor"), py::arg("scale_maxh") = false, py::arg("scale_minh") = false,
             py::kw_only(), py::arg("id") = py::none(),
             Doc("Scaled(point: tuple[float, float, float], /, factor: float, scale_maxh: bool = False, scale_minh: bool = False, *, "
                 "id: str | None = None) -> px3.Shape\n\n"
                 "A copy scaled about point; the part stays as it is.\n\n"
                 "Args:\n"
                 "    point: the fixed point.\n"
                 "    factor: the scale, positive.\n"
                 "    scale_maxh: True also scales the maxh of its solids, faces, edges and vertices.\n"
                 "    scale_minh: True also scales their minh.\n"
                 "    id: the new part's id (part.id); default Shape and the next number.\n\n"
                 "Examples:\n"
                 "    part.Scaled((0, 0, 0), 2)"));

    BindRoundings(part);

    py::class_<SolidView3> solid = BindView<TopAbs_SOLID>(m, "SolidView", [](auto bind) { SharedFields(bind); },
                                                           "A solid of a px3.Shape: its properties are the part's (its name is netgen's "
                                                           "material).");
    solid.def_property_readonly("kind", [](const SolidView3 &v) {
             v.Get();
             return "solid";
         }, "kind: str\n\n'solid'.")
        .def_property_readonly("_faces", [](const SolidView3 &v) {
            return ViewsOf<TopAbs_FACE>(BodyOf(v), v.body->IndicesWithin(TopAbs_FACE, v.Get()));
        })
        .def_property_readonly("_edges", [](const SolidView3 &v) {
            return ViewsOf<TopAbs_EDGE>(BodyOf(v), v.body->IndicesWithin(TopAbs_EDGE, v.Get()));
        })
        .def_property_readonly("_vertices", [](const SolidView3 &v) {
            return ViewsOf<TopAbs_VERTEX>(BodyOf(v), v.body->IndicesWithin(TopAbs_VERTEX, v.Get()));
        });
    py::class_<FaceView3> face = BindView<TopAbs_FACE>(m, "FaceView", [](auto bind) { FaceFields(bind); },
                                                       "A face of a px3.Shape: its properties are the part's.");
    face.def_property_readonly("kind", [](const FaceView3 &v) { return SurfaceKind(TopoDS::Face(v.Get())); },
                               "kind: str\n\nThe surface: 'plane', 'cylinder', 'cone', 'sphere', 'torus', 'bspline', ...")
        .def_property_readonly("_edges", [](const FaceView3 &v) {
            return ViewsOf<TopAbs_EDGE>(BodyOf(v), v.body->IndicesWithin(TopAbs_EDGE, v.Get()));
        })
        .def_property_readonly("_outer_edges", [](const FaceView3 &v) {
            return ViewsOf<TopAbs_EDGE>(BodyOf(v), v.body->IndicesWithin(TopAbs_EDGE, BRepTools::OuterWire(TopoDS::Face(v.Get()))));
        })
        .def_property_readonly("_vertices", [](const FaceView3 &v) {
            return ViewsOf<TopAbs_VERTEX>(BodyOf(v), v.body->IndicesWithin(TopAbs_VERTEX, v.Get()));
        })
        .def("ToOCCFace", [](const FaceView3 &v) { return TypedShape(v.Exported()); },
             "ToOCCFace() -> TopoDS_Shape\n\nThe face as netgen's OCC face, its properties in netgen's table.");
    py::class_<EdgeView3> edge = BindView<TopAbs_EDGE>(m, "EdgeView", [](auto bind) { SharedFields(bind); },
                                                       "An edge of a px3.Shape: its properties are the part's.");
    edge.def_property_readonly("kind", [](const EdgeView3 &v) { return CurveKind(TopoDS::Edge(v.Get())); },
                               "kind: str\n\nThe curve: 'line', 'circle', 'arc', 'ellipse', 'bspline', ...")
        .def_property_readonly("start", [](const EdgeView3 &v) {
            TopoDS_Vertex a, b;
            TopExp::Vertices(TopoDS::Edge(v.Get()), a, b, true);
            return Tuple3(BRep_Tool::Pnt(a));
        }, "start: tuple[float, float, float]\n\nThe edge's first point.")
        .def_property_readonly("end", [](const EdgeView3 &v) {
            TopoDS_Vertex a, b;
            TopExp::Vertices(TopoDS::Edge(v.Get()), a, b, true);
            return Tuple3(BRep_Tool::Pnt(b));
        }, "end: tuple[float, float, float]\n\nThe edge's last point.")
        .def_property_readonly("midpoint", [](const EdgeView3 &v) { return Tuple3(MidpointOf(TopoDS::Edge(v.Get()))); },
                               "midpoint: tuple[float, float, float]\n\nThe point halfway along the edge.")
        .def_property_readonly("radius", [](const EdgeView3 &v) {
            const TopoDS_Edge e = TopoDS::Edge(v.Get());
            const std::optional<double> r = RadiusOf(e);
            if (!r)
                throw py::value_error(std::string("radius: a ") + CurveKind(e) + " edge has no radius; arcs and circles have one");
            return *r;
        }, "radius: float\n\nThe radius of an arc or circle; another edge raises ValueError.")
        .def_property_readonly("_faces", [](const EdgeView3 &v) {
            return ViewsOf<TopAbs_FACE>(BodyOf(v), v.body->IndicesAround(TopAbs_FACE, v.Get()));
        })
        .def_property_readonly("_vertices", [](const EdgeView3 &v) {
            return ViewsOf<TopAbs_VERTEX>(BodyOf(v), v.body->IndicesWithin(TopAbs_VERTEX, v.Get()));
        });
    py::class_<VertexView3> vertex = BindView<TopAbs_VERTEX>(m, "VertexView", [](auto bind) { VertexFields(bind); },
                                                             "A vertex of a px3.Shape: its properties are the part's.");
    const auto point = [](const VertexView3 &v) { return BRep_Tool::Pnt(TopoDS::Vertex(v.Get())); };
    vertex.def_property_readonly("kind", [](const VertexView3 &v) {
              v.Get();
              return "vertex";
          }, "kind: str\n\n'vertex'.")
        .def_property_readonly("x", [point](const VertexView3 &v) { return point(v).X(); }, "x: float")
        .def_property_readonly("y", [point](const VertexView3 &v) { return point(v).Y(); }, "y: float")
        .def_property_readonly("z", [point](const VertexView3 &v) { return point(v).Z(); }, "z: float")
        .def_property_readonly("p", [point](const VertexView3 &v) { return Tuple3(point(v)); }, "p: tuple[float, float, float]\n\nThe point.")
        .def("__len__", [](const VertexView3 &) { return 3; })
        .def("__getitem__", [point](const VertexView3 &v, int k) {
            if (k < -3 || k > 2)
                throw py::index_error("a vertex has 3 coordinates");
            return point(v).Coord(k < 0 ? k + 4 : k + 1);
        })
        .def_property_readonly("_edges", [](const VertexView3 &v) {
            return ViewsOf<TopAbs_EDGE>(BodyOf(v), v.body->IndicesAround(TopAbs_EDGE, v.Get()));
        });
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
    double Angle() const { return AngleArg(given.count("angle") ? Number("angle") : 360.0, call); }

private:
    std::string call;
    std::map<std::string, py::object> given;
};

// the second argument a point, or b by keyword: the form from one point to another
bool Between(const py::args &args, const py::kwargs &kw) { return (args.size() > 1 && !IsNumber(args[1])) || kw.contains("b"); }

std::pair<Vector3, Vector3> Ends(const FormArgs &a, const std::string &call) {
    const Vector3 from = Point3Arg(a.Given("a"), call + "(a)"), to = Point3Arg(a.Given("b"), call + "(b)");
    if (from == to)
        throw py::value_error(call + ": a and b are the same point");
    return {from, to};
}

void BindPrimitives(py::module_ &m) {
    m.def("Box", [](const py::args &args, const py::kwargs &kw) {
        if (Between(args, kw)) {
            const FormArgs a(args, kw, {"a", "b", "plane"}, "Box");
            const auto [from, to] = Ends(a, "Box");
            if (from.x == to.x || from.y == to.y || from.z == to.z)
                throw py::value_error("Box: the corners a and b lie level along the plane's h, v or normal; the box has no size there");
            return Shape3(BoxBetween(AxesArg(a.Optional("plane"), "Box"), from, to), ScopeOf(a.Optional("id"), "Box"));
        }
        const FormArgs a(args, kw, {"corner", "l", "w", "h", "plane"}, "Box");
        return Shape3(BoxSolid(Placed(a.Given("corner"), "corner", a.Optional("plane"), "Box"), a.Size("l"), a.Size("w"), a.Size("h")),
                      ScopeOf(a.Optional("id"), "Box"));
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
    m.def("Cylinder", [](const py::args &args, const py::kwargs &kw) {
        if (Between(args, kw)) {
            const FormArgs a(args, kw, {"a", "b", "r", "plane", "angle"}, "Cylinder");
            const auto [from, to] = Ends(a, "Cylinder");
            return Shape3(CylinderSolid(AxesBetween(AxesArg(a.Optional("plane"), "Cylinder"), from, to), a.Size("r"), Norm(to - from), a.Angle()),
                          ScopeOf(a.Optional("id"), "Cylinder"));
        }
        const FormArgs a(args, kw, {"base", "r", "h", "plane", "angle"}, "Cylinder");
        return Shape3(CylinderSolid(Placed(a.Given("base"), "base", a.Optional("plane"), "Cylinder"), a.Size("r"), a.Size("h"), a.Angle()),
                      ScopeOf(a.Optional("id"), "Cylinder"));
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
    m.def("Cone", [](const py::args &args, const py::kwargs &kw) {
        const bool between = Between(args, kw);
        const FormArgs a(args, kw, between ? std::vector<std::string>{"a", "b", "r1", "r2", "plane", "angle"}
                                           : std::vector<std::string>{"base", "r1", "r2", "h", "plane", "angle"}, "Cone");
        const double r1 = a.Number("r1"), r2 = a.Number("r2");
        if (!(r1 >= 0.0 && r2 >= 0.0 && r1 + r2 > 0.0 && std::isfinite(r1) && std::isfinite(r2)))
            throw py::value_error("Cone: r1 = " + NumberText(r1) + ", r2 = " + NumberText(r2) + ": radii at least 0, not both 0");
        if (between) {
            const auto [from, to] = Ends(a, "Cone");
            return Shape3(ConeSolid(AxesBetween(AxesArg(a.Optional("plane"), "Cone"), from, to), r1, r2, Norm(to - from), a.Angle()),
                          ScopeOf(a.Optional("id"), "Cone"));
        }
        return Shape3(ConeSolid(Placed(a.Given("base"), "base", a.Optional("plane"), "Cone"), r1, r2, a.Size("h"), a.Angle()),
                      ScopeOf(a.Optional("id"), "Cone"));
    }, Doc("Cone(base: Point3, r1: float, r2: float, h: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n"
           "Cone(a: Point3, b: Point3, r1: float, r2: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
           "A cone from the center of its base (radius r1) along the plane's normal to radius r2 at height h, or from the "
           "center a (radius r1) to the center b (radius r2); r2 = 0 gives a pointed cone.\n\n"
           "Args:\n" + std::string(PART_ID_ARG) + "\n"
           "Examples:\n"
           "    px3.Cone((0, 0, 0), 3, 1, 5)\n"
           "    px3.Cone((0, 0, 0), (0, 0, 5), 3, 1)"));
    m.def("Sphere", [](const py::object &center, double r, const py::object &plane, double angle, const py::object &id) {
        return Shape3(SphereSolid(Placed(center, "center", plane, "Sphere"), SizeArg(r, "r", "Sphere"), AngleArg(angle, "Sphere")), ScopeOf(id, "Sphere"));
    }, py::arg("center"), py::arg("r"), py::arg("plane") = py::none(), py::arg("angle") = 360.0, py::kw_only(), py::arg("id") = py::none(),
          Doc("Sphere(center: Point3, r: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
              "A sphere about its center; angle cuts a wedge about the plane's normal.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Sphere((0, 0, 5), 3)"));
    m.def("Torus", [](const py::object &center, double r1, double r2, const py::object &plane, double angle, const py::object &id) {
        if (!(r2 < r1))
            throw py::value_error("Torus: r2 = " + NumberText(r2) + " is not below r1 = " + NumberText(r1));
        return Shape3(TorusSolid(Placed(center, "center", plane, "Torus"), SizeArg(r1, "r1", "Torus"), SizeArg(r2, "r2", "Torus"), AngleArg(angle, "Torus")), ScopeOf(id, "Torus"));
    }, py::arg("center"), py::arg("r1"), py::arg("r2"), py::arg("plane") = py::none(), py::arg("angle") = 360.0, py::kw_only(), py::arg("id") = py::none(),
          Doc("Torus(center: Point3, r1: float, r2: float, plane: PlaneLike | None = None, angle: float = 360, *, id: str | None = None) -> px3.Shape\n\n"
              "A torus about its center: r1 from the center to the tube's axis, around the plane's normal; r2 the tube's radius.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Torus((0, 0, 0), 10, 2)"));
    m.def("Wedge", [](const py::object &corner, double l, double w, double h, double lTop, const py::object &plane, const py::object &id) {
        if (!(lTop >= 0.0) || !std::isfinite(lTop))
            throw py::value_error("Wedge: l_top = " + NumberText(lTop) + ", the length at the top is at least 0");
        return Shape3(WedgeSolid(Placed(corner, "corner", plane, "Wedge"), SizeArg(l, "l", "Wedge"), SizeArg(w, "w", "Wedge"), SizeArg(h, "h", "Wedge"),
                                lTop), ScopeOf(id, "Wedge"));
    }, py::arg("corner"), py::arg("l"), py::arg("w"), py::arg("h"), py::arg("l_top"), py::arg("plane") = py::none(), py::kw_only(), py::arg("id") = py::none(),
          Doc("Wedge(corner: Point3, l: float, w: float, h: float, l_top: float, plane: PlaneLike | None = None, *, id: str | None = None) -> px3.Shape\n\n"
              "A box from its corner whose top (at height h) is only l_top long along the plane's h axis, from the same "
              "corner: l_top = 0 gives a ramp.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Wedge((0, 0, 0), 10, 4, 3, 0)"));
    m.def("Ellipsoid", [](const py::object &center, double r1, double r2, double r3, const py::object &plane, const py::object &id) {
        return Shape3(EllipsoidSolid(Placed(center, "center", plane, "Ellipsoid"), SizeArg(r1, "r1", "Ellipsoid"), SizeArg(r2, "r2", "Ellipsoid"),
                                    SizeArg(r3, "r3", "Ellipsoid")), ScopeOf(id, "Ellipsoid"));
    }, py::arg("center"), py::arg("r1"), py::arg("r2"), py::arg("r3"), py::arg("plane") = py::none(), py::kw_only(), py::arg("id") = py::none(),
          Doc("Ellipsoid(center: Point3, r1: float, r2: float, r3: float, plane: PlaneLike | None = None, *, id: str | None = None) -> px3.Shape\n\n"
              "An ellipsoid about its center with the half axes r1 along the plane's h, r2 along its v, r3 along its normal. "
              "OCC makes it from a stretched sphere, so its face is a B-spline surface.\n\n"
              "Args:\n" + std::string(PART_ID_ARG) + "\n"
              "Examples:\n"
              "    px3.Ellipsoid((0, 0, 0), 3, 2, 1)"));
}

}  // namespace

Vector3 Point3Arg(const py::handle &h, const std::string &call) {
    if (h.is_none())
        throw py::type_error(call + ": expected a 3d point or direction, e.g. (x, y, z)");
    return *XYZArg(h, call);
}

gp_Dir DirectionArg(const py::handle &h, const std::string &call) {
    const Vector3 d = Point3Arg(h, call);
    if (d.x == 0.0 && d.y == 0.0 && d.z == 0.0)
        throw py::value_error(call + ": the direction is (0, 0, 0)");
    return gp_Dir(ToOCC(d));
}

TopoDS_Face FaceArg(const py::handle &h, const std::string &call) {
    const std::optional<TopoDS_Shape> s = OCCShapeOf(h);
    if (!s || s->ShapeType() != TopAbs_FACE)
        throw py::type_error(call + ": " + py::repr(h).cast<std::string>() + " is no face; give a face of a px3.Shape or netgen's face");
    return TopoDS::Face(*s);
}

void BindPx3(py::module_ &core) {
    py::options options;
    options.disable_function_signatures();
    py::module_ m = core.def_submodule("_px3", "planex's 3D parts; planex.px3 shows them");
    BindPart(m);
    BindPrimitives(m);
    BindOffsets(m);
    BindCurves3(m);
    m.def("_Measure", [](const py::object &what, const py::object &to) {
        const TopoDS_Shape s = py::isinstance<py::list>(what) ? TopoDS_Shape(CompoundOf(OCCShapesArg(what, "Measure"))) : ShapeArg(what, "Measure");
        if (to.is_none()) {
            Measured3 m;
            {
                py::gil_scoped_release release;
                m = MeasureOf(s);
            }
            return MeasuredDict(m);
        }
        const TopoDS_Shape target = IsOneXYZ(to) ? OCCPoint(gp_Pnt(ToOCC(*XYZArg(to, "Measure(to=)")))) : ShapeArg(to, "Measure(to=)");
        Between3 b;
        {
            py::gil_scoped_release release;
            b = BetweenOf(s, target);
        }
        return BetweenDict(b);
    }, py::arg("what"), py::arg("to"));
    m.def("_Part", [](const py::object &shape, const std::string &scope) {
        return scope.empty() ? Shape3(ShapeArg(shape, "px3")) : Shape3(ShapeArg(shape, "px3"), scope);
    }, py::arg("shape"), py::arg("scope") = "");
    m.def("_Faces", [](const py::object &faces, OptDouble tol, const py::object &id) {
        CheckJoinTol(tol, "px3.Faces");
        const std::string scope = ScopeOf(id, "Faces");
        const std::vector<TopoDS_Shape> all = WithIdsApart(PartsArg(faces, TopAbs_FACE, "px3.Faces"), scope);
        return Shape3(tol ? SewnFaces(all, *tol) : JoinedFaces(all), scope);
    }, py::arg("faces"), py::arg("tol") = py::none(), py::arg("id") = py::none());
    m.def("_Wires", [](const py::object &edges, OptDouble tol, const py::object &id) {
        CheckJoinTol(tol, "px3.Wires");
        const std::string scope = ScopeOf(id, "Wires");
        const std::vector<TopoDS_Shape> all = WithIdsApart(PartsArg(edges, TopAbs_EDGE, "px3.Wires"), scope);
        return Shape3(tol ? ConnectedEdges(all, *tol) : JoinedEdges(all), scope);
    }, py::arg("edges"), py::arg("tol") = py::none(), py::arg("id") = py::none());
    m.def("_Join", [](const py::object &parts, OptDouble tol, const py::object &id) {
        CheckJoinTol(tol, "px3.Join");
        const std::string scope = ScopeOf(id, "Join");
        const std::vector<TopoDS_Shape> all = WithIdsApart(OCCShapesArg(parts, "px3.Join"), scope);
        py::gil_scoped_release release;
        return Shape3(Joined(all, tol, "px3.Join"), scope);
    }, py::arg("parts"), py::arg("tol"), py::arg("id") = py::none());
    m.def("_CloseSurface", [](const py::object &surface, const py::object &id) {
        const TopoDS_Shape s = ShapeArg(surface, "CloseSurface");
        const std::string scope = ScopeOf(id, "CloseSurface");
        py::gil_scoped_release release;
        return Shape3(ClosedSurface(s, "CloseSurface"), scope);
    }, py::arg("surface"), py::arg("id") = py::none());
    m.def("_Unify", [](const py::object &parts, bool parallel, const py::object &id, const std::string &scope) {
        const std::string s = scope.empty() ? ScopeOf(id, "Unify") : scope;
        return Shape3(Unify(WithIdsApart(OCCShapesArg(parts, "px3.Unify"), s), parallel), s);
    }, py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none(), py::arg("scope") = "");
    m.def("_Intersect", [](const py::object &parts, bool parallel, const py::object &id) {
        const std::string scope = ScopeOf(id, "Intersect");
        return Shape3(Intersect(WithIdsApart(OCCShapesArg(parts, "px3.Intersect"), scope), parallel), scope);
    }, py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none());
    m.def("_Subtract", [](const py::object &parts, bool parallel, const py::object &id) {
        const std::string scope = ScopeOf(id, "Subtract");
        return Shape3(Subtract(WithIdsApart(OCCShapesArg(parts, "px3.Subtract"), scope), parallel), scope);
    }, py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none());
    m.def("_Glue", [](const py::object &parts, bool parallel, const py::object &id) {
        const std::string scope = ScopeOf(id, "Glue");
        return Shape3(Glue(WithIdsApart(OCCShapesArg(parts, "px3.Glue"), scope), parallel), scope);
    }, py::arg("parts"), py::arg("multithreaded"), py::arg("id") = py::none());
    m.def("_Develop", [](const py::object &planar, const py::object &plane, const py::object &face, const std::string &mode,
                         const py::object &origin, const py::object &id) {
        const std::optional<Vector3> o = origin.is_none() ? std::nullopt : std::optional<Vector3>(Point3Arg(origin, "Develop(origin=)"));
        const Development d(FaceArg(face, "Develop"), AxesArg(plane, "Develop"), o, DevelopModeArg(mode));
        return Shape3(d.Developed(ShapeArg(planar, "Develop")), ScopeOf(id, "Develop"));
    }, py::arg("planar"), py::arg("plane"), py::arg("face"), py::arg("mode"), py::arg("origin"), py::arg("id") = py::none());
    m.def("_Projection", [](const py::object &planar, const py::object &plane, const py::object &face, const py::object &direction, bool normals,
                            bool nearest, const py::object &id) {
        const TopoDS_Face f = FaceArg(face, "Projection");
        const std::string scope = ScopeOf(id, "Projection");
        if (normals)
            return Shape3(ProjectedAlongNormals(ShapeArg(planar, "Projection"), f), scope);
        const std::optional<gp_Dir> d = direction.is_none() ? std::nullopt : std::optional<gp_Dir>(DirectionArg(direction, "Projection(direction=)"));
        return Shape3(ProjectedAlong(ShapeArg(planar, "Projection"), AxesArg(plane, "Projection"), f, d, nearest), scope);
    }, py::arg("planar"), py::arg("plane"), py::arg("face"), py::arg("direction"), py::arg("normals"), py::arg("nearest"), py::arg("id") = py::none());
    m.def("_Compound", [](const py::object &parts, const py::object &id, const std::string &scope) {
        const std::string s = scope.empty() ? ScopeOf(id, "Compound") : scope;
        return Shape3(CompoundOf(WithIdsApart(OCCShapesArg(parts, "px3.Compound"), s)), s);
    }, py::arg("parts"), py::arg("id") = py::none(), py::arg("scope") = "");
    m.def("_Split", [](const py::object &partObj, const py::object &cutter, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "Split");
        const TopoDS_Shape c = CutterArg(part, cutter, "Split"), shape = part.Exported();
        const std::string scope = ScopeOf(id, "Split");
        std::vector<TopoDS_Shape> pieces;
        {
            py::gil_scoped_release release;
            pieces = SplitPieces(shape, c);
        }
        std::vector<Shape3> out;
        for (const TopoDS_Shape &p : pieces)
            out.emplace_back(p, scope);
        return out;
    }, py::arg("part"), py::arg("cutter"), py::arg("id"));
    m.def("_Trim", [](const py::object &partObj, const py::object &cutter, const py::object &kc, const py::object &rc, bool kl, bool ks,
                      bool kleft, bool kright, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "Trim");
        const PartRule rule = PartRuleOf(kc, rc, kl, ks, kleft, kright);
        const TopoDS_Shape c = CutterArg(part, cutter, "Trim"), shape = part.Exported();
        const std::string scope = ScopeOf(id, "Trim");
        TopoDS_Shape out;
        {
            py::gil_scoped_release release;
            out = TrimmedPart(shape, c, rule);
        }
        return Shape3(out, scope);
    }, py::arg("part"), py::arg("cutter"), py::arg("keep_closest_to"), py::arg("remove_closest_to"), py::arg("keep_largest"),
          py::arg("keep_smallest"), py::arg("keep_left"), py::arg("keep_right"), py::arg("id"));
    m.def("_Imprint", [](const py::object &partObj, const py::object &curves, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "Imprint");
        const TopoDS_Shape c = ShapeArg(curves, "Imprint"), shape = part.Exported();
        const std::string scope = ScopeOf(id, "Imprint");
        TopoDS_Shape out;
        {
            py::gil_scoped_release release;
            out = Imprinted(shape, c);
        }
        return Shape3(out, scope);
    }, py::arg("part"), py::arg("curves"), py::arg("id"));
    m.def("_RemoveFaces", [](const py::object &partObj, const py::object &faces, const py::object &keep, const py::object &id) {
        const Shape3 &part = PartArg(partObj, "RemoveFaces");
        if (part.Count(TopAbs_SOLID) == 0)
            throw py::value_error("RemoveFaces: the part has no solid; removing faces heals a solid");
        const std::vector<int> removed = FaceIndicesArg(part, faces, "RemoveFaces"), kept = FaceIndicesArg(part, keep, "RemoveFaces(keep=)");
        for (int k : kept)
            if (std::find(removed.begin(), removed.end(), k) != removed.end())
                throw py::value_error("RemoveFaces: " + part.IdAt(TopAbs_FACE, k) + " is both to remove and to keep");
        const std::string scope = ScopeOf(id, "RemoveFaces");
        TopoDS_Shape out;
        {
            py::gil_scoped_release release;
            out = FacesRemoved(part, removed, kept);
        }
        return Shape3(out, scope);
    }, py::arg("part"), py::arg("faces"), py::arg("keep"), py::arg("id"));
}
