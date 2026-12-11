// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_occ.hpp"
#include "binding.hpp"
#include "bindingdocs.hpp"
#include "bindingviews.hpp"
#include "bindingargs.hpp"
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <TopAbs.hxx>
#include <TopExp_Explorer.hxx>
#include <gp_Ax1.hxx>

#include <algorithm>
#include <array>
#include <numbers>

#include "planex/integrations/netgenocc/blendsurface.hpp"
#include "planex/integrations/netgenocc/boundaryface.hpp"
#include "planex/integrations/netgenocc/chamfers.hpp"
#include "planex/integrations/netgenocc/emboss.hpp"
#include "planex/integrations/netgenocc/featureorder.hpp"
#include "planex/integrations/netgenocc/hole.hpp"
#include "planex/integrations/netgenocc/joined.hpp"
#include "planex/integrations/netgenocc/multisections.hpp"
#include "planex/integrations/netgenocc/occfiles.hpp"
#include "planex/integrations/netgenocc/prism.hpp"
#include "planex/integrations/netgenocc/revolve.hpp"
#include "planex/integrations/netgenocc/section.hpp"
#include "planex/integrations/netgenocc/shapecheck.hpp"
#include "planex/integrations/netgenocc/splinefit.hpp"
#include "planex/integrations/netgenocc/stack.hpp"
#include "planex/integrations/netgenocc/sweep.hpp"


namespace {

bool IsProfile(const py::handle &h) {
    return IsA<Face>(h) || IsA<Shape>(h) || (py::hasattr(h, "_axes") && !IsA<AxisSystem>(h));
}

TopoDS_Shape ProfileOCC(const py::object &profile, const std::string &call) {
    if (!IsProfile(profile))
        throw py::type_error(call + "(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
    return profile.attr("ToOCCShape")().cast<TopoDS_Shape>();
}

// a flat px3.Shape, face, or selection of one, read as its ToPX() reads it: exactly, so that a profile's edges on a part's
// edges stay where they are; anything else as it is
py::object PlanexProfile(const py::object &profile, const std::string &call) {
    const std::optional<TopoDS_Shape> shape = IsProfile(profile) ? std::nullopt : OCCShapeOf(profile);
    return shape ? ToCore("Shape", FromOCC(*shape, call + "(profile)")) : profile;
}

PrismEnd PlanexEnd(const py::object &object, const std::string &call) {
    PrismEnd end;
    const AxisSystem axes = AxesArg(object, call);
    end.plane = gp_Pln(gp_Pnt(ToOCC(axes.Origin())), gp_Dir(ToOCC(axes.Normal())));
    return end;
}

PrismEnd FaceEnd(const TopoDS_Shape &shape, const std::string &call) {
    if (shape.ShapeType() != TopAbs_FACE)
        throw py::value_error(call + "(until=): an OCC " + TopAbs::ShapeTypeToString(shape.ShapeType()) +
                              " is no end; until= takes flat faces, a px.Plane or a planex object, not solids");
    PrismEnd end;
    if (BRepAdaptor_Surface(TopoDS::Face(shape)).GetType() != GeomAbs_Plane) {
        end.face = TopoDS::Face(shape);
        return end;
    }
    end.plane = PlaneOf(shape, call);
    return end;
}

PrismEnd PrismEndArg(const py::object &until, const std::string &call) {
    if (until.is_none())
        return {};
    if (IsA<Until>(until)) {
        PrismEnd end;
        end.reach = until.cast<Until>();
        return end;
    }
    if (IsA<AxisSystem>(until)) {
        const AxisSystem &axes = until.cast<const AxisSystem &>();
        PrismEnd end;
        end.plane = gp_Pln(gp_Pnt(ToOCC(axes.Origin())), gp_Dir(ToOCC(axes.Normal())));
        return end;
    }
    if (std::optional<TopoDS_Shape> s = OCCShapeOf(until))
        return FaceEnd(*s, call);
    // a selection of one face (netgen's faces["name"]) is that face
    if (!py::isinstance<py::str>(until) && py::hasattr(until, "__len__") && py::len(until) == 1)
        if (std::optional<TopoDS_Shape> s = OCCShapeOf(until[py::int_(0)]))
            return FaceEnd(*s, call);
    if (IsProfile(until))
        return PlanexEnd(until, call);
    throw py::type_error(call + "(until=): until is px.first, px.last (a Pocket), a px.Plane, a flat OCC face or a selection of one, or "
                                "a planex Face, Shape or Sketch");
}

gp_Ax1 AxisOf(const py::object &point, const py::object &dir, const std::string &call) {
    const std::optional<Vector3> p = XYZArg(point, call + "(axis)"), d = XYZArg(dir, call + "(axis)");
    if (!p || !d)
        throw py::type_error(call + "(axis): the axis is a point and a direction, e.g. ((0, 0, 0), (0, 0, 1))");
    if (d->x == 0.0 && d->y == 0.0 && d->z == 0.0)
        throw py::value_error(call + "(axis): the axis's direction is (0, 0, 0)");
    return gp_Ax1(gp_Pnt(ToOCC(*p)), gp_Dir(ToOCC(*d)));
}

TopoDS_Wire WireArg(const py::handle &h, const std::string &call) {
    const std::optional<TopoDS_Shape> s = OCCShapeOf(h);
    if (s && s->ShapeType() == TopAbs_WIRE)
        return TopoDS::Wire(*s);
    if (s && s->ShapeType() == TopAbs_EDGE)
        return BRepBuilderAPI_MakeWire(TopoDS::Edge(*s)).Wire();
    if (s && s->ShapeType() == TopAbs_COMPOUND) {
        TopExp_Explorer w(*s, TopAbs_WIRE);
        if (w.More()) {
            const TopoDS_Wire wire = TopoDS::Wire(w.Current());
            w.Next();
            if (!w.More())
                return wire;
        }
    }
    throw py::type_error(call + ": one chain of edges: a px.Wire, a sketch's wire, edges of a px3.Shape that join to one wire, or "
                                "netgen's wire");
}

SweepCall SweepCallOf(const std::string &call, const py::object &profile, const py::object &spine, const py::object &direction,
                      const py::object &surface, bool fixed, const py::object &angle, bool moveToPath, const py::object &guides,
                      const py::object &corners) {
    SweepCall c;
    c.call = call;
    c.spine = WireArg(spine, call + "(spine)");
    if (!direction.is_none()) {
        const Vector3 d = *XYZArg(direction, call + "(direction=)");
        if (d.x == 0.0 && d.y == 0.0 && d.z == 0.0)
            throw py::value_error(call + "(direction=): the direction is (0, 0, 0)");
        c.direction = gp_Dir(ToOCC(d));
    }
    if (!surface.is_none()) {
        const std::optional<TopoDS_Shape> f = OCCShapeOf(surface);
        if (!f)
            throw py::type_error(call + "(surface=): a face of a px3.Shape, a px3.Shape or netgen's shape");
        c.surface = *f;
    }
    c.fixed = fixed;
    if ((int)c.direction.has_value() + (int)c.surface.has_value() + (int)fixed > 1)
        throw py::value_error(call + ": give one of direction=, surface= and fixed=, which each say how the profile turns");
    if (!angle.is_none()) {
        if (!c.surface)
            throw py::value_error(call + "(angle=): the angle is to the reference surface; give surface= with it");
        if (py::isinstance<py::iterable>(angle))
            for (const py::handle &pair : py::iter(angle)) {
                const auto [at, degrees] = pair.cast<std::pair<double, double>>();
                if (!(at >= 0.0 && at <= 1.0))
                    throw py::value_error(call + "(angle=): a place along the spine is a fraction in [0, 1], got " + NumberText(at));
                c.angles.emplace_back(at, degrees);
            }
        else
            c.angles = {gp_Pnt2d(0.0, angle.cast<double>()), gp_Pnt2d(1.0, angle.cast<double>())};
        if (c.angles.size() < 2)
            throw py::value_error(call + "(angle=): give a number or two or more (fraction, degrees) pairs");
        std::sort(c.angles.begin(), c.angles.end(), [](const gp_Pnt2d &a, const gp_Pnt2d &b) { return a.X() < b.X(); });
    }
    if (moveToPath)
        c.moveToPath = ToOCC(AxesArg(profile, call + "(profile)"));
    if (!guides.is_none()) {
        if (IsOCCShapeLike(guides) || !py::isinstance<py::iterable>(guides))
            c.guides.push_back(WireArg(guides, call + "(guides=)"));
        else
            for (const py::handle &g : py::iter(guides))
                c.guides.push_back(WireArg(g, call + "(guides=)"));
        if (c.direction || c.surface || fixed || !c.angles.empty())
            throw py::value_error(call + "(guides=): a guide says how the profile turns; leave direction=, surface=, angle= and fixed= "
                                         "out");
    }
    if (!IsA<OffsetForm>(corners) || (corners.cast<OffsetForm>() != OffsetForm::Sharp && corners.cast<OffsetForm>() != OffsetForm::Round))
        throw py::type_error(call + "(corners=): px.Sharp or px.Round");
    c.corners = corners.cast<OffsetForm>() == OffsetForm::Sharp ? BRepBuilderAPI_RightCorner : BRepBuilderAPI_RoundCorner;
    return c;
}

GeomAbs_Shape OrderArg(const py::handle &h, const std::string &call) {
    if (py::isinstance<sketch::Kind>(h))
        switch (h.cast<sketch::Kind>()) {
            case sketch::Kind::Coincident:
                return GeomAbs_C0;
            case sketch::Kind::Tangent:
                return GeomAbs_G1;
            case sketch::Kind::Curvature:
                return GeomAbs_G2;
            default:
                break;
        }
    throw py::type_error(call + ": the continuity is px.Coincident, px.Tangent or px.Curvature, not " + py::repr(h).cast<std::string>());
}

TopoDS_Face SupportArg(const py::handle &h, const std::string &call) {
    if (const std::optional<TopoDS_Shape> s = OCCShapeOf(h)) {
        TopExp_Explorer f(*s, TopAbs_FACE);
        if (f.More()) {
            const TopoDS_Face face = TopoDS::Face(f.Current());
            f.Next();
            if (!f.More())
                return face;
        }
    }
    throw py::type_error(call + ": " + py::repr(h).cast<std::string>() + " is no face; a face is a face of a px3.Shape, a part of one face or "
                         "netgen's face");
}

std::vector<TopoDS_Edge> CurveEdges(const py::handle &h, const std::string &call) {
    std::vector<TopoDS_Edge> out;
    const auto add = [&](const py::handle &x) {
        const std::optional<TopoDS_Shape> s = OCCShapeOf(x);
        if (!s)
            throw py::type_error(call + ": " + py::repr(x).cast<std::string>() + " is no curve; a curve is a px.Wire, a sketch, edges of a "
                                 "px3.Shape, or netgen's wire or edge");
        if (!TopExp_Explorer(*s, TopAbs_WIRE).More())
            for (TopExp_Explorer e(*s, TopAbs_EDGE); e.More(); e.Next())
                out.push_back(TopoDS::Edge(e.Current()));
        for (TopExp_Explorer w(*s, TopAbs_WIRE); w.More(); w.Next())
            for (BRepTools_WireExplorer e(TopoDS::Wire(w.Current())); e.More(); e.Next())
                out.push_back(e.Current());
    };
    if (IsOCCShapeLike(h) || !py::isinstance<py::iterable>(h))
        add(h);
    else
        for (const py::handle &x : py::iter(h))
            add(x);
    if (out.empty())
        throw py::value_error(call + ": the curve has no edges");
    return out;
}

// edges of a px3.Shape with the one face each bounds there, for a continuity given without its face
std::vector<std::pair<TopoDS_Edge, TopoDS_Face>> OwnFaces(const py::handle &h, const std::string &call) {
    std::vector<std::pair<TopoDS_Edge, TopoDS_Face>> out;
    const auto add = [&](const py::handle &x) {
        if (!py::isinstance<EdgeView3>(x))
            throw py::value_error(call + ": a continuity without a face needs edges of a px3.Shape that bound one face each; give the face: "
                                  "(curve, face, continuity)");
        const EdgeView3 &e = x.cast<const EdgeView3 &>();
        const std::vector<int> faces = e.body->IndicesAround(TopAbs_FACE, e.Get());
        if (faces.size() != 1)
            throw py::value_error(call + ": Edge." + std::to_string(e.i + 1) + " bounds " + std::to_string(faces.size()) +
                                  " faces; give the face: (edge, face, continuity)");
        out.emplace_back(TopoDS::Edge(e.Exported()), TopoDS::Face(e.body->SubShape(TopAbs_FACE, faces.front())));
    };
    if (py::isinstance<EdgeView3>(h) || !py::isinstance<py::iterable>(h))
        add(h);
    else
        for (const py::handle &x : py::iter(h))
            add(x);
    return out;
}

// a curve, (curve, face) or (curve, face, continuity) as Python's px3.Face and px3.Blend pass them, each a tuple: the face
// as given (None without one) and the continuity
std::pair<py::object, std::optional<GeomAbs_Shape>> SupportOf(const py::tuple &piece, const std::string &call) {
    if (piece.size() < 1 || piece.size() > 3)
        throw py::type_error(call + ": a piece is a curve, (curve, face) or (curve, face, continuity)");
    py::object face = py::none();
    std::optional<GeomAbs_Shape> order;
    for (size_t i = 1; i < piece.size(); ++i)
        if (py::isinstance<sketch::Kind>(piece[i]))
            order = OrderArg(piece[i], call);
        else
            face = py::reinterpret_borrow<py::object>(piece[i]);
    return {face, order};
}

// one face or several: a face, a selection or list of faces, or a shape's faces
std::vector<TopoDS_Face> FacesArg(const py::handle &h, const std::string &call) {
    std::vector<TopoDS_Face> out;
    const auto add = [&](const py::handle &x) {
        if (const std::optional<TopoDS_Shape> s = OCCShapeOf(x))
            for (TopExp_Explorer f(*s, TopAbs_FACE); f.More(); f.Next())
                out.push_back(TopoDS::Face(f.Current()));
    };
    if (py::hasattr(h, "_items"))
        for (const py::handle &x : h.attr("_items"))
            add(x);
    else if (py::isinstance<py::list>(h) || py::isinstance<py::tuple>(h))
        for (const py::handle &x : h)
            add(x);
    else
        add(h);
    if (out.empty())
        throw py::type_error(call + ": " + py::repr(h).cast<std::string>() + " is no face; faces of a px3.Shape, a selection of them or "
                             "netgen's faces");
    return out;
}

std::vector<BoundaryPiece> PiecesArg(const py::handle &items, const std::string &call) {
    std::vector<BoundaryPiece> out;
    size_t k = 0;
    for (const py::handle &item : py::iter(items)) {
        const py::tuple piece = py::reinterpret_borrow<py::tuple>(item);
        const std::string what = "piece " + std::to_string(++k);
        const auto [given, order] = SupportOf(piece, call);
        const std::optional<TopoDS_Face> face = given.is_none() ? std::nullopt : std::optional(SupportArg(given, call));
        if (order && !face && *order != GeomAbs_C0) {
            for (const auto &[edge, own] : OwnFaces(piece[0], call))
                out.push_back({{edge}, own, *order, what});
            continue;
        }
        out.push_back({CurveEdges(piece[0], call), face, order.value_or(face ? GeomAbs_G1 : GeomAbs_C0), what});
    }
    if (out.empty())
        throw py::value_error(call + ": no curves given");
    return out;
}

gp_Pnt PointArg(const py::handle &h, const std::string &call) {
    if (py::isinstance<VertexView3>(h))
        return BRep_Tool::Pnt(TopoDS::Vertex(h.cast<const VertexView3 &>().Get()));
    return gp_Pnt(ToOCC(*XYZArg(h, call)));
}

BlendSide BlendSideArg(const py::tuple &piece, const std::string &call) {
    BlendSide side;
    const auto [given, order] = SupportOf(piece, call);
    std::vector<TopoDS_Shape> edges;
    if (order && given.is_none() && *order != GeomAbs_C0) {
        for (const auto &[edge, own] : OwnFaces(piece[0], call)) {
            if (std::none_of(side.supports.begin(), side.supports.end(), [&](const TopoDS_Face &f) { return f.IsSame(own); }))
                side.supports.push_back(own);
            edges.push_back(edge);
        }
    } else {
        for (const TopoDS_Edge &e : CurveEdges(piece[0], call))
            edges.push_back(e);
        if (!given.is_none())
            side.supports = FacesArg(given, call);
    }
    side.order = order.value_or(side.supports.empty() ? GeomAbs_C0 : GeomAbs_G1);
    const TopoDS_Shape wire = JoinedEdges(edges);
    if (wire.ShapeType() != TopAbs_WIRE)
        throw py::value_error(call + ": the curve is one chain of edges");
    side.curve = TopoDS::Wire(wire);
    return side;
}

// one value for both sides, or a pair (first, second)
std::array<py::object, 2> PerSide(const py::handle &h, bool single, const std::string &call) {
    if (single)
        return {py::reinterpret_borrow<py::object>(h), py::reinterpret_borrow<py::object>(h)};
    if (!py::isinstance<py::sequence>(h) || py::len(h) != 2)
        throw py::type_error(call + ": one value for both curves or a pair (first, second), not " + py::repr(h).cast<std::string>());
    return {h[py::int_(0)], h[py::int_(1)]};
}

std::vector<gp_Pnt2d> TensionsArg(const py::handle &h, const std::string &call) {
    if (IsNumber(h)) {
        const double v = SizeArg(h.cast<double>(), "tension", call);
        return {{0.0, v}, {1.0, v}};
    }
    std::vector<gp_Pnt2d> law;
    for (const py::handle &pair : py::iter(h)) {
        const auto [at, v] = pair.cast<std::pair<double, double>>();
        if (!(at >= 0.0 && at <= 1.0))
            throw py::value_error(call + ": a place along the curve is a fraction in [0, 1], got " + NumberText(at));
        law.emplace_back(at, SizeArg(v, "tension", call));
    }
    if (law.size() < 2)
        throw py::value_error(call + ": a curve's tension is a number or two or more (fraction, tension) pairs");
    std::sort(law.begin(), law.end(), [](const gp_Pnt2d &a, const gp_Pnt2d &b) { return a.X() < b.X(); });
    return law;
}

void CheckRevolution(double angle, double angle2, const std::string &call) {
    if (!(angle >= 0.0) || !(angle2 >= 0.0) || !(angle + angle2 > 0.0 && angle + angle2 <= 360.0))
        throw py::value_error(call + ": angle = " + NumberText(angle) + ", angle2 = " + NumberText(angle2) + ", each at least 0 and "
                              "together in (0, 360] degrees");
}

PrismCall PrismCallOf(const std::string &call, const py::object &profile, const std::optional<double> &length, double length2,
                      const py::object &dir, bool reverse, const py::object &until, double offset, double draft, const TopoDS_Shape &target) {
    if (!IsProfile(profile))
        throw py::type_error(call + "(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
    PrismCall c;
    c.call = call;
    const Vector3 normal = AxesArg(profile, call).Normal();
    c.normal = gp_Dir(ToOCC(normal));
    c.dir = PrismDirection(normal, IsPlainAuto(dir, call, "dir") ? std::nullopt : XYZArg(dir, call + "(dir)"), reverse, !target.IsNull(), call);
    c.length = length;
    c.length2 = length2;
    c.until = PrismEndArg(until, call);
    c.offset = offset;
    c.draft = draft * std::numbers::pi / 180.0;
    c.target = target;
    return c;
}

bool IsNormalFlag(const py::handle &h) { return h.is(py::module_::import("planex._part").attr("Normal")); }

// an outline on a curved face, raised along its normals (a Pad) or cut into it (a Pocket)
std::vector<TopoDS_Solid> AlongNormals(const std::string &call, const py::object &profile, const std::optional<double> &length, double length2,
                                       bool reverse, const py::object &until, double draft, const py::object &face, bool pocket) {
    if (face.is_none())
        throw py::type_error(call + "(dir=px3.Normal): give face=, the face the outline lies on");
    if (length2 != 0.0 || !until.is_none() || draft != 0.0)
        throw py::value_error(call + "(dir=px3.Normal): length2=, until= and draft= do not go with px3.Normal");
    if (!length || !(*length > 0.0) || !std::isfinite(*length))
        throw py::value_error(call + "(dir=px3.Normal): give the length along the normals, positive and finite");
    const std::optional<TopoDS_Shape> f = OCCShapeOf(face);
    if (!f || f->ShapeType() != TopAbs_FACE)
        throw py::type_error(call + "(face=): " + py::repr(face).cast<std::string>() + " is no face; give a face of a px3.Shape or netgen's face");
    const TopoDS_Shape outline = ShapeArg(profile, call);
    const double height = (pocket != reverse ? -1.0 : 1.0) * *length;
    py::gil_scoped_release release;
    return ThickenedRegions(TopoDS::Face(*f), outline, height, call);
}

const char *prismArgs =
    "    profile: a closed planar profile: a Face, a Shape with faces, a Sketch or QuickSketch (the faces its ToOCCShape() "
    "gives, on its plane), or a flat px3.Shape, face or selection of one face (read exactly, as its ToPX() reads it); with dir=px3.Normal closed outlines lying on face= (a px3.Shape of wires, as px3.Develop and "
    "px3.Projection give them).\n"
    "    length: the extent along dir from the profile's plane; None with until=.\n"
    "    length2: the extent against dir, so the solid reaches across the plane; default 0.\n"
    "    dir: the direction of the extrusion, e.g. (0, 0, 1), any direction that leaves the profile's plane (it may be tilted); "
    "px.Auto: the plane's normal, for a Pocket its negative; px3.Normal: along the normals of face=, outward for a Pad, inward "
    "for a Pocket.\n"
    "    reverse: True turns dir around.\n"
    "    until: instead of length: a px.Plane, a flat OCC face or a selection of one (block.faces[\"top\"]), or a planex "
    "Face, Shape or Sketch: the prism ends on its plane, wherever the profile lies; a Pocket also px.first or px.last "
    "(the first or last flat face of the target the prism crosses along dir; faces along dir, as side walls and bores, "
    "are passed). A curved face ends the prism where it first crosses it. Solids are not allowed.\n"
    "    offset: with until=: the end this far from the plane along its normal, past it if positive, short of it if "
    "negative; the end face stays parallel to the plane.\n"
    "    draft: degrees; positive narrows the solid away from the profile's plane on each side (a Pocket's cut towards its "
    "bottom), for mould release; needs dir along the profile's normal.\n"
    "    face: with dir=px3.Normal, the face the outline lies on.\n";

const char *prismProperties =
    "The solid has the name, maxh and color of the profile's face; each side face the properties of its profile edge; "
    "both end faces the color and maxh of the face, no name; the edges along dir the properties of the profile vertex they "
    "start at.";

const char *featureOrder =
    "The faces are listed and numbered under the call's scope in the order start cap, the sides in the profile's edge order "
    "(the outer loop from its start, then the holes), end cap; the edges and vertices in the order OCC lists them.";


void AddOCCMethods(const py::module_ &m) {
    py::class_<Face> face = CoreClass<Face>(m, "Face");
    face
        .def("ToOCCShape", [](const Face &face, EXPORT_PARAMS) { return TypedShape(ToOCCFace(face, EXPORT_OPTIONS)); }, EXPORT_ARGS,
             ExportDoc("ToOCCShape", "TopoDS_Shape", "The face as an OCC face, or a compound if the export gives "
                                                    "several, as ToOCCFace().", "face", false))
        .def("ToOCCWire", [](const Face &face, bool approximation, EXPORT_PARAMS) { return ToOCCWire(face.Edges(), approximation, EXPORT_OPTIONS); },
             py::arg("approximation") = false, EXPORT_ARGS, ExportDoc("ToOCCWire", "TopoDS_Shape", "The edges as a single OCC wire.", "face", false, true))
        .def("ToOCCWires", [](const Face &face, bool approximation, EXPORT_PARAMS) {
            return CompoundOf(ToOCCWires(face.Edges(), approximation, EXPORT_OPTIONS));
        }, py::arg("approximation") = false, EXPORT_ARGS,
           ExportDoc("ToOCCWires", "TopoDS_Shape", "The loops as an OCC compound of wires.", "face", false, true))
        .def("ToOCCFace", [](const Face &face, EXPORT_PARAMS) { return TypedShape(ToOCCFace(face, EXPORT_OPTIONS)); }, EXPORT_ARGS,
             ExportDoc("ToOCCFace", "TopoDS_Shape", "The face as an OCC face, or a compound if the export gives several.", "face", false));
    face.def("Project", [](const Face &x, const py::object &shape, bool silhouette) {
        return ToCore("WireList", ProjectedWires(ShapeArg(shape, "Project"), x.Axes(), silhouette));
    }, py::arg("shape"), py::pos_only(), py::arg("silhouette") = false, ProjectDoc("face"));
    py::class_<Shape> shape = CoreClass<Shape>(m, "Shape");
    shape
        .def("ToOCCShape", [](const Shape &s, EXPORT_PARAMS) { return TypedShape(ToOCCShape(s, EXPORT_OPTIONS)); }, EXPORT_ARGS,
             ExportDoc("ToOCCShape", "TopoDS_Shape",
                       "The faces and wires as OCC shapes sharing their vertices: a single face as itself, else a compound.",
                       "shape", false))
        .def("ToOCCFace", [](const Shape &s, EXPORT_PARAMS) {
            return TypedShape(ToOCCShape(s, EXPORT_OPTIONS, false));
        }, EXPORT_ARGS,
           ExportDoc("ToOCCFace", "TopoDS_Shape", "The faces as OCC faces: a single face as itself, else a compound.", "shape", false))
        .def("ToOCCWires", [](const Shape &s, bool approximation, EXPORT_PARAMS) {
            return CompoundOf(ToOCCWires(s.Edges(), approximation, EXPORT_OPTIONS));
        }, py::arg("approximation") = false, EXPORT_ARGS,
           ExportDoc("ToOCCWires", "TopoDS_Shape", "The connected wires of all edges as an OCC compound.", "shape", false, true));
    shape.def("Project", [](const Shape &x, const py::object &shp, bool silhouette) {
        return ToCore("WireList", ProjectedWires(ShapeArg(shp, "Project"), x.Axes(), silhouette));
    }, py::arg("shape"), py::pos_only(), py::arg("silhouette") = false, ProjectDoc("shape"));
    py::class_<Wire> wire = CoreClass<Wire>(m, "Wire");
    wire
        .def("ToOCCShape", [](const Wire &w, EXPORT_PARAMS) { return CompoundOf(ToOCCWires(w, false, WIRE_EXPORT_OPTIONS)); },
             EXPORT_ARGS, ExportDoc("ToOCCShape", "TopoDS_Shape", "The wires of the edges as an OCC compound, as ToOCCWires().", "wire", true))
        .def("ToOCCWire", [](const Wire &w, bool approximation, EXPORT_PARAMS) { return ToOCCWire(w, approximation, WIRE_EXPORT_OPTIONS); },
             py::arg("approximation") = false, EXPORT_ARGS,
             ExportDoc("ToOCCWire", "TopoDS_Shape", "The edges as a single OCC wire.", "wire", true, true))
        .def("ToOCCWires", [](const Wire &w, bool approximation, EXPORT_PARAMS) {
            return CompoundOf(ToOCCWires(w, approximation, WIRE_EXPORT_OPTIONS));
        }, py::arg("approximation") = false, EXPORT_ARGS,
           ExportDoc("ToOCCWires", "TopoDS_Shape", "The wires of the edges as an OCC compound.", "wire", true, true))
        .def("ToOCCFace", [](const Wire &w, EXPORT_PARAMS) { return TypedShape(ToOCCFace(w, EXPORT_OPTIONS)); }, EXPORT_ARGS,
             ExportDoc("ToOCCFace", "TopoDS_Shape",
                       "The faces of the closed wires of the edges, without removing internal edges: an OCC face, or a "
                       "compound of several.", "wire", true));
    wire.def("Project", [](const Wire &x, const py::object &shape, bool silhouette) {
        return ToCore("WireList", ProjectedWires(ShapeArg(shape, "Project"), x.Axes(), silhouette));
    }, py::arg("shape"), py::pos_only(), py::arg("silhouette") = false, ProjectDoc("wire"));
    py::class_<AxisSystem> plane = CoreClass<AxisSystem>(m, "Plane");
    plane
        .def("ToOCCAxes", [](const AxisSystem &a) { return ToOCC(a); }, "ToOCCAxes() -> occ.Axes\n\n"
             "The plane as netgen Axes, e.g. for occ.WorkPlane.\n\n"
             "Examples:\n"
             "    plane.ToOCCAxes()");
}

}  // namespace

void BindOCC(py::module_ &m) {
    py::options options;
    options.disable_function_signatures();
    const std::string exportSignature = ExportSignature();
    const std::string exportArgs = ExportArgs("None takes px.config.remove_free_edges, False for a wire");
    *occHooks = netgenHooks;
    config::state->spline_fitter = planex2d::OccFittedCurve;
    AddOCCMethods(m);
    m.def("_OccBSpline", [](const std::vector<Vertex> &poles, const std::vector<double> &knots, int degree, const std::vector<double> &weights,
                            bool periodic) {
        const Curve<double, Vertex> c = CurveOf(MakeBSpline(BSplineData{poles, knots, weights, degree}, periodic));
        // the poles as (h, v): a Vertex made here would be the OCC bindings' own class when their registry is another one
        std::vector<std::array<double, 2>> hv;
        for (const Vertex &p : c.poles)
            hv.push_back({p.x, p.y});
        return py::dict(py::arg("poles") = hv, py::arg("knots") = c.knots, py::arg("weights") = c.weights);
    }, py::arg("poles"), py::arg("knots"), py::arg("degree"), py::arg("weights"), py::arg("periodic"),
       "test hook: OCC's own b-spline of this data, in its clamped form (the reference for px.BSpline)");
    m.def("_UseSplineFit", [](bool on) {
        const bool was = config::state->spline_fitter != nullptr;
        config::state->spline_fitter = on ? planex2d::OccFittedCurve : nullptr;
        return was;
    }, py::arg("on"), "test hook: the core without (False) or with OCC's spline fit; returns whether it was on");
    m.def("CheckShape", [](const py::object &shape) {
        planex2d::ShapeCheck c = planex2d::CheckShape(ShapeArg(shape, "CheckShape"));
        py::dict d;
        d["valid"] = c.valid;
        d["closed"] = c.closed;
        d["free_edges"] = c.freeEdges;
        return d;
    }, py::arg("shape"), py::pos_only(),
          "CheckShape(shape: px3.Shape | TopoDS_Shape, /) -> dict\n\n"
          "The OCC shape's BRepCheck validity, closedness and free edges, as a dict.\n\n"
          "Args:\n"
          "    shape: a px3.Shape or netgen's OCC shape.\n\n"
          "Returns:\n"
          "    {valid: BRepCheck's verdict, closed: every edge used twice with opposite orientations, free_edges: the "
          "number of edges with fewer than two faces, a sphere's pole and a cone's apex not counted}.\n\n"
          "Examples:\n"
          "    px._planex.CheckShape(occ_shape)");

    m.def("_StackedPrisms", [](const ShapeList &interfaces, const Shape &region, const std::vector<double> &z,
                               const std::vector<std::string> &names, EXPORT_PARAMS) {
        // the options are Python objects (fit_arcs= a dict): read while the GIL is held
        const ArcFit arcs = FitOf(fa, config::state->arc_fit, "fit_arcs");
        const SplineFit fit = FitOf(fs, config::state->spline_fit, "fit_splines");
        const Cleanup cleanup = Cleaning(re, cg, rf, mc, rfs, msf, rhs, mst);
        TopoDS_Shape stack;
        {
            py::gil_scoped_release release;
            stack = StackedPrisms(interfaces, region, z, names, arcs, fit, cleanup);
        }
        return TypedShape(stack);
    }, py::arg("interfaces"), py::arg("region"), py::arg("z"), py::arg("names"), EXPORT_ARGS,
          "the region extruded between the interfaces at heights z (from the top), the interfaces' faces as the caps");

    m.def("Project", [](const py::object &shape, const py::object &axes, bool silhouette) {
        return ToCore("WireList", ProjectedWires(ShapeArg(shape, "Project"), AxesArg(axes, "Project"), silhouette));
    },
          py::arg("shape"), py::pos_only(), py::arg("plane") = py::none(), py::arg("silhouette") = false,
          Doc("Project(shape: TopoDS_Shape | list[TopoDS_Shape], /, plane: Plane | None = None, silhouette: bool = False) -> list[Wire]\n\n"
          "The edges of the OCC shape projected straight onto the plane, as a list of clean wires.\n\n"
          "Lines stay lines, circles parallel to the plane stay arcs, other curves become exact splines; points (edges "
          "seen end-on, lone vertices) are left out with a warning, Sketch.Project keeps them.\n\n"
          "Args:\n"
          "    shape: an OCC shape, or a list of them (projected as one compound).\n"
          "    plane: the plane projected onto: a Plane, netgen Axes, a sketch, Shape, Face, Wire, Compound or planar OCC "
          "shape; default the xy plane.\n" + silhouetteArg + "\n"
          "Raises:\n"
          "    TypeError: plane has another form.\n"
          "    ValueError: silhouette=True for a shape without faces.\n\n"
          "Examples:\n"
          "    px.Project(occ_shape)\n"
          "    px.Shape(px.Project(shaft, plane=px.XZ, silhouette=True))"));

    m.def("_DrawableShape", [](const py::object &shape) { return TypedShape(DrawableShape(ShapeArg(shape, "Drawing"))); }, py::arg("shape"),
          "for px.Drawing: the OCC shape without the faces OCC's check refuses, a Warning naming them");
    m.def("_ViewLines", [](const py::object &shape, const py::object &axes) {
        const TopoDS_Shape s = ShapeArg(shape, "Drawing");
        const AxisSystem a = AxesArg(axes, "Drawing");
        ViewEdges v;
        {
            py::gil_scoped_release release;
            v = ViewLines(s, a);
        }
        py::dict out;
        out["visible"] = ToCore("WireList", WireList{v.visible});
        out["hidden"] = ToCore("WireList", WireList{v.hidden});
        out["smooth"] = ToCore("WireList", WireList{v.smooth});
        py::list folds;
        for (size_t k = 0; k < v.folds.Size(); ++k) {
            const FoldAxis &f = v.foldAxes[k];
            const gp_Pnt p = f.axis.Location();
            const gp_Dir d = f.axis.Direction();
            const py::object axis = !f.round ? py::object(py::none())
                                             : py::make_tuple(py::make_tuple(p.X(), p.Y(), p.Z()),
                                                              f.anyAxis ? py::object(py::none()) : py::object(py::make_tuple(d.X(), d.Y(), d.Z())),
                                                              f.convex, f.face);
            folds.append(py::make_tuple(Tuple2(v.folds.Endpoint(2 * k)), Tuple2(v.folds.Endpoint(2 * k + 1)), axis));
        }
        out["folds"] = folds;
        return out;
    }, py::arg("shape"), py::arg("plane"),
          "px.Drawing's view of a solid: its visible, hidden and smooth edges on the plane, and its visible "
          "fold lines as (start, end, axis), axis the (point, direction, convex, face) its face (an index) is round about, "
          "direction None for a sphere, or None");
    m.def("_Chamfers", [](const py::object &shape, double floor) {
        const TopoDS_Shape s = ShapeArg(shape, "Drawing");
        std::vector<Chamfer> found;
        {
            py::gil_scoped_release release;
            found = ChamferFinder(s, floor).Chains();
        }
        const auto points = [](const std::vector<std::vector<gp_Pnt>> &lines) {
            py::list out;
            for (const std::vector<gp_Pnt> &line : lines) {
                py::list pts;
                for (const gp_Pnt &p : line)
                    pts.append(py::make_tuple(p.X(), p.Y(), p.Z()));
                out.append(pts);
            }
            return out;
        };
        py::list out;
        for (const Chamfer &c : found) {
            py::dict d;
            d["legs"] = py::make_tuple(c.legA, c.legB);
            d["lines"] = points(c.lines);
            d["sharp"] = points(c.sharp);
            out.append(d);
        }
        return out;
    }, py::arg("shape"), py::arg("floor"),
          "px.Drawing's chamfers of a solid: per chain of chamfer faces its legs, its edges and the sharp edge it cuts "
          "off, as points in 3d");
    m.def("_Shading", [](const py::object &shape, const py::object &axes, double deflection) {
        const TopoDS_Shape s = ShapeArg(shape, "Drawing");
        const AxisSystem a = AxesArg(axes, "Drawing");
        Shading sh;
        {
            py::gil_scoped_release release;
            sh = ShadedTriangles(s, a, deflection, false);
        }
        py::list triangles, cols;
        for (const std::array<Vertex, 3> &t : sh.triangles)
            triangles.append(py::make_tuple(Tuple2(t[0]), Tuple2(t[1]), Tuple2(t[2])));
        for (const std::optional<std::array<double, 4>> &c : sh.col)
            cols.append(c ? py::make_tuple((*c)[0], (*c)[1], (*c)[2]) : py::object(py::none()));
        return py::make_tuple(triangles, py::cast(sh.light), cols);
    }, py::arg("shape"), py::arg("plane"), py::arg("deflection"),
          "px.Drawing's pictorial of a solid: the triangles facing the viewer, back to front, their light and their color "
          "(a surface's, None for a face of a solid; decisions 0241, 0406)");
    m.def("_ShadedImage", [](const py::object &shape, const py::object &axes, double deflection, double pixel, bool colors) {
        const TopoDS_Shape s = ShapeArg(shape, "Drawing");
        const AxisSystem a = AxesArg(axes, "Drawing");
        ShadedImage im;
        {
            py::gil_scoped_release release;
            im = Rasterized(ShadedTriangles(s, a, deflection, colors), pixel);
        }
        py::array_t<double> light({(py::ssize_t)im.height, (py::ssize_t)im.width});
        std::copy(im.light.begin(), im.light.end(), light.mutable_data());
        py::array_t<double> col({(py::ssize_t)im.height, (py::ssize_t)im.width, (py::ssize_t)3});
        double *to = col.mutable_data();
        for (const std::array<double, 3> &c : im.col)
            to = std::copy(c.begin(), c.end(), to);
        return py::make_tuple(light, col, Tuple2(im.low));
    }, py::arg("shape"), py::arg("plane"), py::arg("deflection"), py::arg("pixel"), py::arg("colors") = false,
          "px.Drawing's pictorial of a solid as an image: per pixel of size pixel the light of the nearest face (NaN for "
          "none) and its color (its own col with colors, else a surface's, NaN for a face of a solid without one), its "
          "rows from the top, and the lower left corner");
    m.attr("_SURFACE") = py::make_tuple(surfaceColor[0], surfaceColor[1], surfaceColor[2], surfaceColor[3]);
    m.def("_ColoredEdges", [](const py::object &shape, const py::object &axes) {
        const TopoDS_Shape s = ShapeArg(shape, "Drawing");
        const AxisSystem a = AxesArg(axes, "Drawing");
        std::vector<ColoredWire> edges;
        {
            py::gil_scoped_release release;
            edges = ColoredEdges(s, a);
        }
        WireList wires;
        py::list cols;
        for (ColoredWire &e : edges) {
            wires.push_back(std::move(e.wire));
            cols.append(py::make_tuple(e.col[0], e.col[1], e.col[2]));
        }
        return py::make_tuple(ToCore("WireList", wires), cols);
    }, py::arg("shape"), py::arg("plane"),
          "px.Drawing's colored edges of a solid: those with a color, projected along the plane, and their colors");

    auto geometry = [](const TopoDS_Shape &shape, int dim) {
        return py::module_::import("netgen.occ").attr("OCCGeometry")(shape, py::arg("dim") = dim);
    };
    m.def("OCCGeometry", [geometry](const Face &face, EXPORT_PARAMS) {
        return geometry(ToOCCFace(face, EXPORT_OPTIONS), FaceDim(face.Axes()));
    }, py::arg("face"), EXPORT_ARGS,
          Doc("OCCGeometry(face: Face, " + exportSignature + ") -> occ.OCCGeometry\n"
              "OCCGeometry(wire: Wire, " + exportSignature + ") -> occ.OCCGeometry\n"
              "OCCGeometry(shape: Shape, /, " + exportSignature + ") -> occ.OCCGeometry\n"
              "OCCGeometry(sketch: Sketch | QuickSketch, " + exportSignature + ") -> occ.OCCGeometry\n\n"
              "The netgen OCCGeometry of a face, wire, shape or sketch, exported with the given cleanup and fits.\n\n"
              "A face: dim=2 in the xy plane (z = 0), else dim=3 (a surface mesh). A wire: dim=1, a mesh of segments "
              "along the edges, also of a closed wire; px.OCCGeometry(px.Face([wire])) meshes the region inside it. A "
              "shape: its faces and wires, dim=2 in the xy plane (z = 0), else dim=3 (a surface mesh); dim=1 without "
              "faces. A sketch: netgen OCCGeometry of the region: dim=2 in the xy plane (z = 0), else dim=3 (a surface "
              "mesh); dim=1 without faces.\n\n"
              "Args:\n"
              "    face: a Face.\n"
              "    wire: a Wire.\n"
              "    shape: a Shape.\n"
              "    sketch: a Sketch or QuickSketch.\n" + exportArgs + "\n"
              "Raises:\n"
              "    ValueError: a sketch in mode='strict' while it can still move.\n"
              "    TypeError: fit_splines or fit_arcs has another form or names an unknown option.\n\n"
              "Examples:\n"
              "    px.OCCGeometry(face)\n"
              "    px.OCCGeometry(shape, fit_arcs=True, remove_edges_smaller=1e-6)"));
    // a face view (shape.faces[0]): the core converts it to a Face implicitly, which pybind11 cannot do for the core's
    // objects when the OCC bindings keep another type registry
    m.def("OCCGeometry", [geometry](const FaceView &v, EXPORT_PARAMS) {
        const Face face = v.Copy();
        return geometry(ToOCCFace(face, EXPORT_OPTIONS), FaceDim(face.Axes()));
    }, py::arg("face"), EXPORT_ARGS, "");
    m.def("OCCGeometry", [geometry](const Wire &w, EXPORT_PARAMS) {
        return geometry(CompoundOf(ToOCCWires(w, false, WIRE_EXPORT_OPTIONS)), 1);
    }, py::arg("wire"), EXPORT_ARGS, "");
    m.def("OCCGeometry", [geometry](const Shape &s, EXPORT_PARAMS) {
        return geometry(ToOCCShape(s, EXPORT_OPTIONS), s.HasFaces() ? FaceDim(s.Axes()) : 1);
    }, py::arg("shape"), py::pos_only(), EXPORT_ARGS, "");
    m.def("OCCGeometry", [geometry](const Shape3 &s) {
        return geometry(s.Exported(), s.Count(TopAbs_SOLID) > 0 ? 3 : s.Count(TopAbs_FACE) > 0 ? 2 : 1);
    }, py::arg("shape"), py::pos_only(), "");
    py::module_ px3 = m.attr("_px3").cast<py::module_>();
    px3.def("_StackedPrismsOfSections", [](const ShapeList &sections, const std::vector<std::string> &names, const std::optional<Shape> &region,
                                           const std::vector<double> &heights, const py::object &id, EXPORT_PARAMS) {
        const ArcFit arcs = FitOf(fa, config::state->arc_fit, "fit_arcs");
        const SplineFit fit = FitOf(fs, config::state->spline_fit, "fit_splines");
        const Cleanup cleanup = Cleaning(re, cg, rf, mc, rfs, msf, rhs, mst);
        const std::string scope = ScopeOf(id, "StackedPrisms");
        TopoDS_Shape stack;
        {
            py::gil_scoped_release release;
            stack = StackedPrismsOfSections(sections, region, heights, names, arcs, fit, cleanup);
        }
        return Shape3(stack, scope);
    }, py::arg("sections"), py::arg("names"), py::arg("region"), py::arg("heights"), py::arg("id"), EXPORT_ARGS, "");
    px3.def("Pad", [](const py::object &profile, const std::optional<double> &length, double length2, const py::object &dir, bool reverse,
                    const py::object &until, double offset, double draft, const py::object &face, const py::object &id) {
        if (IsNormalFlag(dir))
            return Shape3(InSweptOrder(OneOrCompound(AlongNormals("Pad", profile, length, length2, reverse, until, draft, face, false))),
                         ScopeOf(id, "Pad"));
        if (!face.is_none())
            throw py::type_error("Pad(face=): face= goes with dir=px3.Normal");
        const py::object planar = PlanexProfile(profile, "Pad");
        const PrismCall c = PrismCallOf("Pad", planar, length, length2, dir, reverse, until, offset, draft, TopoDS_Shape());
        const TopoDS_Shape faces = ProfileOCC(planar, "Pad");
        TopoDS_Shape solid;
        {
            py::gil_scoped_release release;
            solid = InSweptOrder(PadSolid(faces, c));
        }
        return Shape3(solid, ScopeOf(id, "Pad"));
    }, py::arg("profile"), py::arg("length") = py::none(), py::arg("length2") = 0.0, py::arg("dir") = PlainAuto(),
          py::arg("reverse") = false, py::arg("until") = py::none(), py::arg("offset") = 0.0, py::arg("draft") = 0.0, py::arg("face") = py::none(),
          py::kw_only(), py::arg("id") = py::none(),
          Doc(std::string("Pad(profile: Face | Shape | Sketch | QuickSketch | px3.Shape, length: float | None = None, length2: float = 0.0, "
              "dir: Point3 | Auto | px3.Normal = px.Auto, reverse: bool = False, until: Plane | Face | Shape | Sketch | QuickSketch | "
              "px3.Shape | TopoDS_Shape | Sequence[TopoDS_Shape] | None = None, offset: float = 0.0, draft: float = 0.0, "
              "face: FaceView | TopoDS_Shape | None = None, *, id: str | None = None) -> px3.Shape\n\n"
              "An extrusion: the profile extruded into a solid.\n\n") + prismProperties + "\n\n" + featureOrder + "\n\n"
              "Args:\n" + prismArgs + PART_ID_ARG + "\n" +
              "Raises:\n"
              "    TypeError: profile, until or face has another form; face= without dir=px3.Normal or px3.Normal without face=.\n"
              "    ValueError: neither length nor until, or both; a negative or infinite length; dir zero or parallel to the "
              "profile's plane; until=px.first or px.last (a Pad has no target); until a solid, a plane that does not lie ahead "
              "of the whole profile, or a curved face that the prism does not cross everywhere; offset without until, or an "
              "offset that puts the end behind the profile, or with a curved face; a draft with a tilted dir or outside (-90, "
              "90); with px3.Normal length2=, until= or draft=, or an outline that encloses nothing.\n\n"
              "Examples:\n"
              "    px3.Pad(face, 3)\n"
              "    px3.Pad(face, 10, draft=3)\n"
              "    px3.Pad(mark, 0.5, dir=px3.Normal, face=cylinder_face)\n"
              "    px3.Pad(sketch, 2, length2=1, dir=(0, 0, 1), reverse=True)\n"
              "    px3.Pad(face, until=px.Plane(origin=(0, 0, 5)), offset=-0.5)"));

    px3.def("_Profile", [](const py::object &profile, const std::string &call) { return PlanexProfile(profile, call); },
            py::arg("profile"), py::arg("call"), "");
    px3.def("_Revolve", [](const py::object &profile, const py::object &point, const py::object &dir, double angle, double angle2, const py::object &id) {
        if (!IsProfile(profile))
            throw py::type_error("Revolve(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
        CheckRevolution(angle, angle2, "Revolve");
        const gp_Ax1 axis = AxisOf(point, dir, "Revolve");
        const TopoDS_Shape faces = ProfileOCC(profile, "Revolve");
        TopoDS_Shape solid;
        {
            py::gil_scoped_release release;
            solid = InSweptOrder(RevolveSolid(faces, axis, angle * std::numbers::pi / 180.0, angle2 * std::numbers::pi / 180.0));
        }
        return Shape3(solid, ScopeOf(id, "Revolve"));
    }, py::arg("profile"), py::arg("point"), py::arg("dir"), py::arg("angle"), py::arg("angle2"), py::arg("id"));
    px3.def("_MultiSections", [](const py::list &sections, const py::list &starts, const py::list &reverse, bool ruled, const std::string &coupling,
                                 const py::object &spine, const py::object &guides, const py::object &id) {
        MultiSectionsCall c;
        for (const py::handle &s : sections) {
            const std::optional<TopoDS_Shape> shape = OCCShapeOf(s);
            if (!shape || (shape->ShapeType() != TopAbs_FACE && shape->ShapeType() != TopAbs_WIRE && shape->ShapeType() != TopAbs_VERTEX))
                throw py::type_error("MultiSections(sections): " + py::repr(s).cast<std::string>() + " is no face, wire or point");
            c.sections.push_back(*shape);
        }
        for (const py::handle &p : starts)
            c.starts.push_back(p.is_none() ? std::nullopt : std::optional<gp_Pnt>(gp_Pnt(ToOCC(*XYZArg(p, "MultiSections(starts=)")))));
        for (const py::handle &r : reverse)
            c.reversed.push_back(r.cast<bool>());
        c.ruled = ruled;
        c.coupling = coupling == "ratio" ? Coupling::Ratio : coupling == "vertices" ? Coupling::Vertices : Coupling::Auto;
        if (!spine.is_none())
            c.spine = WireArg(spine, "MultiSections(spine=)");
        if (!guides.is_none()) {
            if (IsOCCShapeLike(guides) || !py::isinstance<py::iterable>(guides))
                c.guides.push_back(WireArg(guides, "MultiSections(guides=)"));
            else
                for (const py::handle &g : py::iter(guides))
                    c.guides.push_back(WireArg(g, "MultiSections(guides=)"));
        }
        const std::string scope = ScopeOf(id, "MultiSections");
        py::gil_scoped_release release;
        return Shape3(InSweptOrder(MultiSectionsShape(c)), scope);
    }, py::arg("sections"), py::arg("starts"), py::arg("reverse"), py::arg("ruled"), py::arg("coupling"), py::arg("spine"), py::arg("guides"),
          py::arg("id"));
    px3.def("_Face", [](const py::list &boundary, const py::object &surface, const py::list &points, const py::list &curves, OptDouble tol,
                        const py::object &id) {
        FaceCall c;
        c.call = "Face";
        c.pieces = PiecesArg(boundary, "Face(boundary)");
        if (!surface.is_none())
            c.surface = SupportArg(surface, "Face(surface=)");
        for (const py::handle &p : points)
            c.points.push_back(PointArg(p, "Face(through=)"));
        for (const py::handle &x : curves)
            for (const TopoDS_Edge &e : CurveEdges(x, "Face(through=)"))
                c.curves.push_back(e);
        if (tol)
            c.tol = SizeArg(*tol, "tol", "Face");
        const std::string scope = ScopeOf(id, "Face");
        py::gil_scoped_release release;
        return Shape3(BoundaryFace(c), scope);
    }, py::arg("boundary"), py::arg("surface"), py::arg("points"), py::arg("curves"), py::arg("tol"), py::arg("id") = py::none());
    px3.def("_Blend", [](const py::tuple &first, const py::tuple &second, const py::object &tensions, const py::object &trim,
                         const py::object &borders, const std::string &coupling, const py::object &starts, const py::object &reverse, OptDouble tol,
                         const py::object &id) {
        BlendCall c;
        c.call = "Blend";
        c.sides = {BlendSideArg(first, "Blend(first)"), BlendSideArg(second, "Blend(second)")};
        const std::array<py::object, 2> t = PerSide(tensions, IsNumber(tensions), "Blend(tensions=)");
        const std::array<py::object, 2> cut = PerSide(trim, py::isinstance<py::bool_>(trim), "Blend(trim=)");
        const std::array<py::object, 2> b = PerSide(borders, py::isinstance<py::bool_>(borders), "Blend(borders=)");
        for (size_t k = 0; k < 2; ++k) {
            c.sides[k].tensions = TensionsArg(t[k], "Blend(tensions=)");
            if (!py::isinstance<py::bool_>(cut[k]))
                throw py::type_error("Blend(trim=): True or False per curve");
            c.sides[k].trim = cut[k].cast<bool>();
            const std::array<py::object, 2> ends = PerSide(b[k], py::isinstance<py::bool_>(b[k]), "Blend(borders=)");
            for (size_t e = 0; e < 2; ++e) {
                if (!py::isinstance<py::bool_>(ends[e]))
                    throw py::type_error("Blend(borders=): True or False per curve, or a pair (start, end) of them");
                c.sides[k].borders[e] = ends[e].cast<bool>();
            }
        }
        c.coupling = coupling == "ratio" ? Coupling::Ratio : coupling == "vertices" ? Coupling::Vertices : Coupling::Auto;
        if (!starts.is_none()) {
            const std::array<py::object, 2> s = PerSide(starts, false, "Blend(starts=)");
            for (size_t k = 0; k < 2; ++k)
                if (!s[k].is_none())
                    c.sides[k].start = PointArg(s[k], "Blend(starts=)");
        }
        if (!reverse.is_none()) {
            const std::array<py::object, 2> r = PerSide(reverse, py::isinstance<py::bool_>(reverse), "Blend(reverse=)");
            for (size_t k = 0; k < 2; ++k) {
                if (!py::isinstance<py::bool_>(r[k]))
                    throw py::type_error("Blend(reverse=): True or False for both curves, or a pair (first, second) of them");
                c.sides[k].reverse = r[k].cast<bool>();
            }
        }
        if (tol)
            c.tol = SizeArg(*tol, "tol", "Blend");
        const std::string scope = ScopeOf(id, "Blend");
        py::gil_scoped_release release;
        return Shape3(BlendSurface(c), scope);
    }, py::arg("first"), py::arg("second"), py::arg("tensions"), py::arg("trim"), py::arg("borders"), py::arg("coupling"), py::arg("starts"),
          py::arg("reverse"), py::arg("tol"), py::arg("id") = py::none());
    px3.def("_Sweep", [](const py::object &profile, const py::object &spine, const py::object &direction, const py::object &surface, bool fixed,
                         const py::object &angle, bool moveToPath, const py::object &guides, const py::object &corners, const py::object &id) {
        if (!IsProfile(profile))
            throw py::type_error("Sweep(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
        const SweepCall c = SweepCallOf("Sweep", profile, spine, direction, surface, fixed, angle, moveToPath, guides, corners);
        const TopoDS_Shape faces = ProfileOCC(profile, "Sweep");
        const std::string scope = ScopeOf(id, "Sweep");
        py::gil_scoped_release release;
        return Shape3(InSweptOrder(SweepSolid(faces, c)), scope);
    }, py::arg("profile"), py::arg("spine"), py::arg("direction"), py::arg("surface"), py::arg("fixed"), py::arg("angle"),
          py::arg("move_to_path"), py::arg("guides"), py::arg("corners"), py::arg("id"));
    px3.def("_SweptSurface", [](const py::object &wires, const py::object &spine, const py::object &direction, const py::object &surface,
                                bool fixed, const py::object &angle, bool moveToPath, const py::object &guides, const py::object &corners, const py::object &id) {
        const SweepCall c = SweepCallOf("Sweep", wires, spine, direction, surface, fixed, angle, moveToPath, guides, corners);
        const TopoDS_Shape w = ShapeArg(wires, "Sweep");
        const std::string scope = ScopeOf(id, "Sweep");
        py::gil_scoped_release release;
        return Shape3(InSweptOrder(SweptSurface(w, c)), scope);
    }, py::arg("wires"), py::arg("spine"), py::arg("direction"), py::arg("surface"), py::arg("fixed"), py::arg("angle"),
          py::arg("move_to_path"), py::arg("guides"), py::arg("corners"), py::arg("id"));
    px3.def("_SweptCut", [](const py::object &shape, const py::object &profile, const py::object &spine, const py::object &direction,
                            const py::object &surface, bool fixed, const py::object &angle, bool moveToPath, const py::object &guides,
                            const py::object &corners, const py::object &id) {
        const TopoDS_Shape target = ShapeArg(shape, "SweptCut");
        if (!IsProfile(profile))
            throw py::type_error("SweptCut(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
        const SweepCall c = SweepCallOf("SweptCut", profile, spine, direction, surface, fixed, angle, moveToPath, guides, corners);
        const TopoDS_Shape faces = ProfileOCC(profile, "SweptCut");
        const std::string scope = ScopeOf(id, "SweptCut");
        TopoDS_Shape cut;
        {
            py::gil_scoped_release release;
            cut = SweptCutSolid(target, faces, c, scope);
        }
        return Shape3(cut, scope);
    }, py::arg("target"), py::arg("profile"), py::arg("spine"), py::arg("direction"), py::arg("surface"), py::arg("fixed"), py::arg("angle"),
          py::arg("move_to_path"), py::arg("guides"), py::arg("corners"), py::arg("id"));
    px3.def("_RevolvedSurface", [](const py::object &wires, const py::object &point, const py::object &dir, double angle, double angle2, const py::object &id) {
        CheckRevolution(angle, angle2, "Revolve");
        const gp_Ax1 axis = AxisOf(point, dir, "Revolve");
        const TopoDS_Shape w = ShapeArg(wires, "Revolve");
        TopoDS_Shape surface;
        {
            py::gil_scoped_release release;
            surface = RevolvedSurface(w, axis, angle * std::numbers::pi / 180.0, angle2 * std::numbers::pi / 180.0);
        }
        return Shape3(InSweptOrder(surface), ScopeOf(id, "Revolve"));
    }, py::arg("wires"), py::arg("point"), py::arg("dir"), py::arg("angle"), py::arg("angle2"), py::arg("id"));
    px3.def("_RevolvedCut", [](const py::object &shape, const py::object &profile, const py::object &point, const py::object &dir, double angle,
                          double angle2, const py::object &id) {
        const TopoDS_Shape target = ShapeArg(shape, "RevolvedCut");
        const std::string scope = ScopeOf(id, "RevolvedCut");
        if (!IsProfile(profile))
            throw py::type_error("RevolvedCut(profile): the profile is a Face, Shape, Sketch or QuickSketch, or a flat px3.Shape or face");
        CheckRevolution(angle, angle2, "RevolvedCut");
        const gp_Ax1 axis = AxisOf(point, dir, "RevolvedCut");
        const TopoDS_Shape faces = ProfileOCC(profile, "RevolvedCut");
        TopoDS_Shape solid;
        {
            py::gil_scoped_release release;
            solid = RevolvedCutSolid(target, faces, axis, angle * std::numbers::pi / 180.0, angle2 * std::numbers::pi / 180.0, scope);
        }
        return Shape3(solid, scope);
    }, py::arg("target"), py::arg("profile"), py::arg("point"), py::arg("dir"), py::arg("angle"), py::arg("angle2"), py::arg("id"));

    m.def("_StepWriteUnit", [](const std::string &unit) { return SetStepWriteUnit(unit); }, py::arg("unit"));
    m.def("_StepWriteScale", [](double unit) { return StepWriteScale(unit); }, py::arg("unit"));
    m.def("_IgesMillimetresPerUnit", [](const std::string &path) { return IgesMillimetresPerUnit(path); }, py::arg("path"));
    m.def("_WriteIges", [](const py::object &shape, const std::string &path, const std::string &unit, double scale) {
        const TopoDS_Shape s = ShapeArg(shape, "WriteIges");
        py::gil_scoped_release release;
        WriteIgesFile(s, path, unit, scale);
    }, py::arg("shape"), py::arg("path"), py::arg("unit"), py::arg("scale"));

    px3.def("_Hole", [](const py::object &shape, const std::vector<std::array<double, 3>> &centers, const std::vector<double> &diameters,
                        const std::array<double, 3> &normal, const py::object &dir, bool reverse, const std::optional<double> &length,
                        const py::object &until, double offset, const std::optional<double> &pointAngle, const py::object &counterbore,
                        const py::object &countersink, const py::object &id) {
        const TopoDS_Shape target = ShapeArg(shape, "Hole");
        HoleCall c;
        c.dir = PrismDirection({normal[0], normal[1], normal[2]}, IsPlainAuto(dir, "Hole", "dir") ? std::nullopt : XYZArg(dir, "Hole(dir)"),
                               reverse, true, "Hole");
        c.until = PrismEndArg(until, "Hole");
        if (length && c.until.IsGiven())
            throw py::value_error("Hole: give a length or until=, not both");
        if (length && !(*length > 0.0 && std::isfinite(*length)))
            throw py::value_error("Hole: length = " + NumberText(*length) + ", a length is positive and finite");
        if (offset != 0.0 && !c.until.IsGiven())
            throw py::value_error("Hole(offset=): offset= moves the end given by until=");
        c.length = length;
        c.offset = offset;
        if (pointAngle) {
            if (!(*pointAngle > 0.0 && *pointAngle < 180.0))
                throw py::value_error("Hole(point_angle=): " + NumberText(*pointAngle) + ", the drill point's angle is in (0, 180) degrees");
            c.pointAngle = *pointAngle * std::numbers::pi / 180.0;
        }
        if (!counterbore.is_none() && !countersink.is_none())
            throw py::type_error("Hole: give counterbore= or countersink=, not both");
        if (!counterbore.is_none()) {
            const auto [d, depth] = counterbore.cast<std::pair<double, double>>();
            c.counterbore = Counterbore{SizeArg(d, "counterbore d", "Hole"), SizeArg(depth, "counterbore depth", "Hole")};
        }
        if (!countersink.is_none()) {
            const auto [d, angle] = countersink.cast<std::pair<double, double>>();
            if (!(angle > 0.0 && angle < 180.0))
                throw py::value_error("Hole(countersink=): the angle " + NumberText(angle) + " is in (0, 180) degrees");
            c.countersink = Countersink{SizeArg(d, "countersink d", "Hole"), angle * std::numbers::pi / 180.0};
        }
        std::vector<HoleAt> holes;
        for (size_t k = 0; k < centers.size(); ++k)
            holes.push_back({gp_Pnt(centers[k][0], centers[k][1], centers[k][2]), SizeArg(diameters[k], "d", "Hole")});
        const std::string scope = ScopeOf(id, "Hole");
        TopoDS_Shape cut;
        {
            py::gil_scoped_release release;
            cut = HoleSolid(target, holes, c, scope);
        }
        return Shape3(cut, scope);
    }, py::arg("target"), py::arg("centers"), py::arg("diameters"), py::arg("normal"), py::arg("dir"), py::arg("reverse"), py::arg("length"),
          py::arg("until"), py::arg("offset"), py::arg("point_angle"), py::arg("counterbore"), py::arg("countersink"), py::arg("id"));

    px3.def("Pocket", [](const py::object &shape, const py::object &profile, const std::optional<double> &length, double length2,
                       const py::object &dir, bool reverse, const py::object &until, double offset, double draft, const py::object &face,
                       const py::object &id) {
        const TopoDS_Shape target = ShapeArg(shape, "Pocket");
        const std::string scope = ScopeOf(id, "Pocket");
        if (IsNormalFlag(dir)) {
            const std::vector<TopoDS_Solid> tools = AlongNormals("Pocket", profile, length, length2, reverse, until, draft, face, true);
            TopoDS_Shape cut;
            {
                py::gil_scoped_release release;
                cut = CutFrom(target, tools,
                              {"Pocket: OCC could not cut the engraving from the target",
                               "Pocket(profile): the engraving removes the whole target; give a smaller length",
                               "Pocket(profile): the engraving removes nothing from the target; check the face and reverse"},
                              scope);
            }
            return Shape3(cut, scope);
        }
        if (!face.is_none())
            throw py::type_error("Pocket(face=): face= goes with dir=px3.Normal");
        const py::object planar = PlanexProfile(profile, "Pocket");
        const PrismCall c = PrismCallOf("Pocket", planar, length, length2, dir, reverse, until, offset, draft, target);
        const TopoDS_Shape faces = ProfileOCC(planar, "Pocket");
        TopoDS_Shape solid;
        {
            py::gil_scoped_release release;
            solid = PocketSolid(faces, c, scope);
        }
        return Shape3(solid, scope);
    }, py::arg("target"), py::arg("profile"), py::arg("length") = py::none(), py::arg("length2") = 0.0, py::arg("dir") = PlainAuto(),
          py::arg("reverse") = false, py::arg("until") = py::none(), py::arg("offset") = 0.0, py::arg("draft") = 0.0, py::arg("face") = py::none(),
          py::kw_only(), py::arg("id") = py::none(),
          Doc(std::string("Pocket(target: px3.Shape | TopoDS_Shape, profile: Face | Shape | Sketch | QuickSketch | px3.Shape, length: float | None = None, "
              "length2: float = 0.0, dir: Point3 | Auto | px3.Normal = px.Auto, reverse: bool = False, until: SketchUntil | Plane | Face | "
              "Shape | Sketch | QuickSketch | px3.Shape | TopoDS_Shape | Sequence[TopoDS_Shape] | None = None, offset: float = 0.0, "
              "draft: float = 0.0, face: FaceView | TopoDS_Shape | None = None, *, id: str | None = None) -> px3.Shape\n\n"
              "An extruded cut: the target solid minus the profile's prism.\n\n"
              "The prism is the one px3.Pad makes, by default against the profile's normal, into the material. The target's faces "
              "keep their properties; the prism's walls, floor and edges bring those of the profile as in px3.Pad.\n\n"
              "Args:\n"
              "    target: a px3.Shape or netgen's OCC solid.\n") + prismArgs + FEATURE_ID_ARG + "\n"
              "Raises:\n"
              "    TypeError: profile, until or face has another form; face= without dir=px3.Normal or px3.Normal without face=.\n"
              "    ValueError: the target has no solid; neither length nor until, or both; a negative or infinite length; dir zero or "
              "parallel to the profile's plane; until a solid, a plane that does not lie ahead of the whole profile, or a curved face "
              "the prism does not cross everywhere; px.first or px.last reaching no face; a prism that "
              "removes nothing or everything; offset without until, or an offset that puts the end behind the profile, or with a "
              "curved face; a draft with a tilted dir or outside (-90, 90); with px3.Normal length2=, until= or draft=, or an outline "
              "that encloses nothing.\n\n"
              "Examples:\n"
              "    px3.Pocket(box, circle_face, 2)\n"
              "    px3.Pocket(part, mark, 0.3, dir=px3.Normal, face=cylinder_face)\n"
              "    px3.Pocket(box, circle_face, until=px.last, offset=-1)"));
}
