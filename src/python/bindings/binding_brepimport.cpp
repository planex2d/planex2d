// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "binding_occ.hpp"

#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBndLib.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <Geom_BSplineCurve.hxx>
#include <GeomLProp_SLProps.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <gp_Ax1.hxx>
#include <gp_Trsf.hxx>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <type_traits>
#include <variant>
#include <vector>

#include "binding.hpp"
#include "planex/brep/boolean3d.hpp"
#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/fillet3d.hpp"
#include "planex/brep/curve3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/offset3d.hpp"
#include "planex/brep/part3d.hpp"
#include "planex/brep/readbody.hpp"
#include "planex/brep/setbackpatch.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/shape3dbuilder.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/flatcut.hpp"
#include "planex/brep/ssi/intersection.hpp"
#include "planex/brep/exactsplines.hpp"
#include "planex/brep/ssi/ballcrossings.hpp"
#include "planex/brep/ssi/ballcut.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/bbox.hpp"
#include "planex/integrations/netgenocc/brepexport.hpp"
#include "planex/integrations/netgenocc/brepimport.hpp"
#include "planex/integrations/netgenocc/flattenedboolean.hpp"
#include "planex/integrations/netgenocc/occbsplinesurface.hpp"
#include "planex/shape/hull.hpp"

namespace {

    // a spline's PointAtFraction lies on its approximation (within spline_tol): the checks measure its exact curve
    Vertex ExactAtFraction(const Edge &e, double t) {
        return std::visit([&](const auto &c) -> Vertex {
            if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline>)
                return c.ExactNearestPoint(c.PointAtFraction(t));
            else
                return c.PointAtFraction(t);
        }, e);
    }

    py::dict OccChecks(const TopoDS_Shape &shape, const std::vector<double> &fractions) {
        GProp_GProps volume, area;
        BRepGProp::VolumeProperties(shape, volume);
        BRepGProp::SurfaceProperties(shape, area);
        TopTools_IndexedMapOfShape vertices, edges;
        TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
        TopExp::MapShapes(shape, TopAbs_EDGE, edges);
        py::list vertexTolerances, edgeTolerances, curves;
        for (int i = 1; i <= vertices.Extent(); ++i)
            vertexTolerances.append(BRep_Tool::Tolerance(TopoDS::Vertex(vertices(i))));
        for (int i = 1; i <= edges.Extent(); ++i) {
            const TopoDS_Edge &e = TopoDS::Edge(edges(i));
            edgeTolerances.append(BRep_Tool::Tolerance(e));
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            if (c.IsNull()) {
                curves.append(py::none());
                continue;
            }
            py::list along;
            for (double t : fractions)
                along.append(Tuple3(Vector3Of(c->Value(f + t * (l - f)).XYZ())));
            py::object weights = py::none();
            if (const Handle(Geom_BSplineCurve) b = Handle(Geom_BSplineCurve)::DownCast(c); !b.IsNull() && b->IsRational()) {
                py::list w;
                for (int k = 1; k <= b->NbPoles(); ++k)
                    w.append(b->Weight(k));
                weights = w;
            }
            curves.append(py::make_tuple(std::string(c->DynamicType()->Name()), c->IsPeriodic(), weights, along));
        }
        py::dict out;
        out["valid"] = BRepCheck_Analyzer(shape).IsValid();
        out["volume"] = volume.Mass();
        out["area"] = area.Mass();
        out["vertex_tolerances"] = vertexTolerances;
        out["edge_tolerances"] = edgeTolerances;
        out["curves"] = curves;
        return out;
    }

    Curve3d FreeCurveOf(const py::tuple &spec) {
        const std::string kind = spec[0].cast<std::string>();
        const auto point = [&](size_t k) { return Pnt3(spec[k].cast<std::array<double, 3>>()); };
        if (kind == "line")
            return FreeLine(point(1), point(2));
        if (kind == "arc")
            return FreeArc(point(1), point(2), point(3));
        if (kind == "circle")
            return FreeCircle(point(1), Vec3(spec[2].cast<std::array<double, 3>>()), spec[3].cast<double>());
        Curve<double, Vector3> c;
        for (const std::array<double, 3> &q : spec[1].cast<std::vector<std::array<double, 3>>>())
            c.poles.push_back(Pnt3(q));
        c.weights = spec[2].cast<std::vector<double>>();
        c.knots = spec[3].cast<std::vector<double>>();
        c.degree = spec[4].cast<size_t>();
        c.closed = spec[5].cast<bool>();
        return FreeSpline3d{c};
    }

    py::dict ShapeFacts(const TopoDS_Shape &shape) {
        GProp_GProps volume, fixedOrder, area;
        // OCC's two volume integrations each miss on some shapes: the adaptive one a cone framed at its tip by 5e-9
        // relative (its own error estimate 1e-16), the fixed-order one a torus cut by a cylinder by 1e-6 relative
        BRepGProp::VolumeProperties(shape, volume, 1e-10);
        BRepGProp::VolumeProperties(shape, fixedOrder);
        BRepGProp::SurfaceProperties(shape, area, 1e-10);
        TopTools_IndexedMapOfShape solids, shells, faces, edges, vertices;
        TopExp::MapShapes(shape, TopAbs_SOLID, solids);
        TopExp::MapShapes(shape, TopAbs_SHELL, shells);
        // a face in no shell counts as the one-face shell px3 makes of it
        for (TopExp_Explorer f(shape, TopAbs_FACE, TopAbs_SHELL); f.More(); f.Next())
            shells.Add(f.Current());
        TopExp::MapShapes(shape, TopAbs_FACE, faces);
        TopExp::MapShapes(shape, TopAbs_EDGE, edges);
        int real = 0;
        for (int i = 1; i <= edges.Extent(); ++i) {
            real += BRep_Tool::Degenerated(TopoDS::Edge(edges(i))) ? 0 : 1;
            TopExp::MapShapes(edges(i), TopAbs_VERTEX, vertices);
        }
        py::dict out;
        out["valid"] = BRepCheck_Analyzer(shape).IsValid();
        out["volume"] = volume.Mass();
        out["volume_fixed_order"] = fixedOrder.Mass();
        out["area"] = area.Mass();
        out["counts"] = py::make_tuple(solids.Extent(), shells.Extent(), faces.Extent(), real, vertices.Extent());
        return out;
    }

    py::dict RoundTripFacts(const TopoDS_Shape &original, const TopoDS_Shape &exported, const std::vector<double> &fractions) {
        TopTools_IndexedMapOfShape edges, vertices, faces;
        TopExp::MapShapes(original, TopAbs_EDGE, edges);
        TopExp::MapShapes(original, TopAbs_VERTEX, vertices);
        TopExp::MapShapes(original, TopAbs_FACE, faces);
        double largest = 0.0;
        std::vector<std::pair<TopoDS_Edge, Bnd_Box>> near;
        for (int i = 1; i <= edges.Extent(); ++i) {
            const TopoDS_Edge &e = TopoDS::Edge(edges(i));
            largest = std::max(largest, BRep_Tool::Tolerance(e));
            if (BRep_Tool::Degenerated(e))
                continue;
            Bnd_Box box;
            BRepBndLib::Add(e, box);
            box.Enlarge(std::max(Precision::Confusion(), BRep_Tool::Tolerance(e)));
            near.emplace_back(e, box);
        }
        for (int i = 1; i <= vertices.Extent(); ++i)
            largest = std::max(largest, BRep_Tool::Tolerance(TopoDS::Vertex(vertices(i))));
        for (int i = 1; i <= faces.Extent(); ++i)
            largest = std::max(largest, BRep_Tool::Tolerance(TopoDS::Face(faces(i))));
        const auto distance = [](const gp_Pnt &p, const TopoDS_Shape &s) { return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), s).Value(); };
        TopTools_IndexedMapOfShape outEdges, outVertices;
        TopExp::MapShapes(exported, TopAbs_EDGE, outEdges);
        TopExp::MapShapes(exported, TopAbs_VERTEX, outVertices);
        py::list edgeFacts, vertexFacts;
        for (int i = 1; i <= outEdges.Extent(); ++i) {
            const TopoDS_Edge &e = TopoDS::Edge(outEdges(i));
            if (BRep_Tool::Degenerated(e))
                continue;
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            const gp_Pnt middle = c->Value(0.5 * (f + l));
            const TopoDS_Edge *nearest = nullptr;
            double best = std::numeric_limits<double>::infinity();
            for (const auto &[o, box] : near)
                if (!box.IsOut(middle))
                    if (const double d = distance(middle, o); d < best) {
                        best = d;
                        nearest = &o;
                    }
            double farthest = std::numeric_limits<double>::infinity(), bound = Precision::Confusion();
            if (nearest) {
                bound = std::max(bound, BRep_Tool::Tolerance(*nearest));
                farthest = best;
                for (double t : fractions)
                    farthest = std::max(farthest, distance(c->Value(f + t * (l - f)), *nearest));
            }
            edgeFacts.append(py::make_tuple(farthest, bound, BRep_Tool::Tolerance(e)));
        }
        for (int i = 1; i <= outVertices.Extent(); ++i) {
            const TopoDS_Vertex &v = TopoDS::Vertex(outVertices(i));
            const gp_Pnt p = BRep_Tool::Pnt(v);
            double best = std::numeric_limits<double>::infinity(), bound = Precision::Confusion();
            for (int k = 1; k <= vertices.Extent(); ++k)
                if (const double d = p.Distance(BRep_Tool::Pnt(TopoDS::Vertex(vertices(k)))); d < best) {
                    best = d;
                    bound = std::max(Precision::Confusion(), BRep_Tool::Tolerance(TopoDS::Vertex(vertices(k))));
                }
            vertexFacts.append(py::make_tuple(best, bound, BRep_Tool::Tolerance(v)));
        }
        py::dict out;
        out["original"] = ShapeFacts(original);
        out["exported"] = ShapeFacts(exported);
        out["largest_tolerance"] = largest;
        out["edges"] = edgeFacts;
        out["vertices"] = vertexFacts;
        return out;
    }

    // test solids with a B-spline face built directly: "flat", the unit cube whose top is a bilinear patch; "quarter",
    // the quarter of the cylinder of radius 1 and height 1 about z in x, y >= 0, its side an exact rational quadratic
    // B-spline. Planar faces' maps face out of the solid
    Shape3d BSplineTestSolid(const std::string &name) {
        const bool isFlat = name == "flat";
        if (!isFlat && name != "quarter")
            throw std::invalid_argument("_BSplineTestSolid: \"flat\" or \"quarter\"");
        const std::vector<Vector3> points = isFlat ? std::vector<Vector3>{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}
                                                   : std::vector<Vector3>{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}};
        const std::vector<std::array<uint32_t, 3>> edges =
            isFlat ? std::vector<std::array<uint32_t, 3>>{{0, 1, 0}, {1, 2, 0}, {2, 3, 0}, {3, 0, 0}, {4, 5, 1}, {5, 6, 2}, {6, 7, 3}, {7, 4, 4}, {0, 4, 1}, {1, 5, 1}, {2, 6, 2}, {3, 7, 3}}
                   : std::vector<std::array<uint32_t, 3>>{{0, 1, 3}, {1, 2, 0}, {2, 0, 0}, {3, 4, 3}, {4, 5, 1}, {5, 3, 1}, {0, 3, 2}, {1, 4, 3}, {2, 5, 2}};
        Shape3dBuilder builder("_BSplineTestSolid");
        for (const Vector3 &p : points)
            builder.AddVertex(p);
        for (const auto &[a, b, creator] : edges)
            builder.AddEdge(a, b, creator);
        const auto planar = [&](const Vector3 &origin, const Vector3 &normal, const Vector3 &x, const std::vector<uint32_t> &on, const std::vector<std::optional<Vector3>> &centres) {
            const PlaneMap map{AxisSystem(origin, normal, x)};
            std::vector<Shape3dBuilder::Picture> pictures;
            for (size_t k = 0; k < on.size(); ++k) {
                const auto &[a, b, creator] = edges[on[k]];
                const Vertex from = map.ToUV(points[a]), to = map.ToUV(points[b]);
                if (centres[k])
                    pictures.push_back({Arc(from, to, map.ToUV(*centres[k]), Cross(from - map.ToUV(*centres[k]), to - map.ToUV(*centres[k])) > 0.0), on[k], a, b});
                else
                    pictures.push_back({Line(from, to), on[k], a, b});
            }
            builder.AddFace(map, std::move(pictures));
        };
        const std::optional<Vector3> none;
        Shell3d shell;
        if (isFlat) {
            planar({0, 0, 0}, {0, 0, -1}, {1, 0, 0}, {0, 1, 2, 3}, {none, none, none, none});
            planar({0, 0, 0}, {0, -1, 0}, {1, 0, 0}, {0, 9, 4, 8}, {none, none, none, none});
            planar({1, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 10, 5, 9}, {none, none, none, none});
            planar({0, 1, 0}, {0, 1, 0}, {1, 0, 0}, {2, 11, 6, 10}, {none, none, none, none});
            planar({0, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {3, 8, 7, 11}, {none, none, none, none});
            const BSplineMap top(1, 1, {0, 0, 1, 1}, {0, 0, 1, 1}, {{0, 0, 1}, {0, 1, 1}, {1, 0, 1}, {1, 1, 1}}, {}, false, false);
            const auto uv = [&](uint32_t v) { return Vertex{points[v].x * top.uScale, points[v].y * top.vScale}; };
            std::vector<Shape3dBuilder::Picture> pictures;
            for (const uint32_t e : {4u, 5u, 6u, 7u})
                pictures.push_back({Line(uv(edges[e][0]), uv(edges[e][1])), e, edges[e][0], edges[e][1]});
            builder.AddFace(top, std::move(pictures));
            for (uint32_t f = 0; f < 6; ++f)
                shell.faces.push_back({f, false});
        } else {
            planar({0, 0, 0}, {0, 0, -1}, {1, 0, 0}, {0, 1, 2}, {none, Vector3{0, 0, 0}, none});
            planar({0, 0, 1}, {0, 0, 1}, {1, 0, 0}, {3, 4, 5}, {none, Vector3{0, 0, 1}, none});
            planar({0, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {2, 8, 5, 6}, {none, none, none, none});
            planar({0, 0, 0}, {0, -1, 0}, {1, 0, 0}, {0, 7, 3, 6}, {none, none, none, none});
            const double w = std::numbers::sqrt2 / 2.0;
            const BSplineMap side(2, 1, {0, 0, 0, 1, 1, 1}, {0, 0, 1, 1}, {{1, 0, 0}, {1, 0, 1}, {1, 1, 0}, {1, 1, 1}, {0, 1, 0}, {0, 1, 1}}, {1, 1, w, w, 1, 1}, false, false);
            const double us = side.uScale, vs = side.vScale;
            builder.AddFace(side, {{Line({0, 0}, {us, 0}), 1u, 1u, 2u}, {Line({0, vs}, {us, vs}), 4u, 4u, 5u}, {Line({0, 0}, {0, vs}), 7u, 1u, 4u}, {Line({us, 0}, {us, vs}), 8u, 2u, 5u}});
            for (uint32_t f = 0; f < 5; ++f)
                shell.faces.push_back({f, false});
        }
        builder.AddSolid(Solid3d{{{builder.AddShell(std::move(shell)), false}}});
        return builder.Build();
    }

}

namespace {

    py::object PropsTuple(const Properties &p) {
        if (!p)
            return py::none();
        return py::make_tuple(py::cast(p->name), py::cast(p->id), py::cast(p->maxh), py::cast(p->minh), py::cast(p->hpref), py::cast(p->layer),
                              py::cast(p->col), py::cast(p->quad_dominated), py::cast(p->partition));
    }

    gp_Pnt CenterOf(const TopoDS_Shape &sub) {
        if (sub.ShapeType() == TopAbs_VERTEX)
            return BRep_Tool::Pnt(TopoDS::Vertex(sub));
        GProp_GProps g;
        if (sub.ShapeType() == TopAbs_EDGE)
            BRepGProp::LinearProperties(sub, g);
        else if (sub.ShapeType() == TopAbs_FACE)
            BRepGProp::SurfaceProperties(sub, g);
        else
            BRepGProp::VolumeProperties(sub, g);
        return g.CentreOfMass();
    }

    py::list SubshapeProps(const Shape3 &s, const gp_Trsf &t) {
        py::list out;
        for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX}) {
            py::list all;
            for (int i = 0; i < s.Count(kind); ++i) {
                const TopoDS_Shape &sub = s.SubShape(kind, i);
                const bool isDegenerated = kind == TopAbs_EDGE && BRep_Tool::Degenerated(TopoDS::Edge(sub));
                const gp_Pnt c = CenterOf(sub).Transformed(t);
                all.append(py::make_tuple(PropsTuple(s.Props(kind, i)), py::make_tuple(c.X(), c.Y(), c.Z()), isDegenerated));
            }
            out.append(all);
        }
        return out;
    }

}

void BindBrepImport(py::module_ &m) {
    py::options options;
    options.disable_function_signatures();
    // a body written down by hand, as a file without pictures gives it: vertices (x, y, z); edges (kind, start, end, origin, normal, x, radius,
    // first, last); faces (kind, origin, normal, x, radius, minor radius, half angle, loops of (edge, isReversed), isReversed); all one solid
    m.def("_ReadShape3d", [](const std::vector<std::array<double, 3>> &vertices, const std::vector<py::tuple> &edges, const std::vector<py::tuple> &faces) {
        const auto frameOf = [](const py::handle &origin, const py::handle &normal, const py::handle &x) {
            const Vector3 n = Vec3(normal.cast<std::array<double, 3>>()), u = Vec3(x.cast<std::array<double, 3>>());
            return ReadFrame{Pnt3(origin.cast<std::array<double, 3>>()), n, u, Cross(n, u)};
        };
        ReadBody body;
        for (const std::array<double, 3> &p : vertices)
            body.vertices.push_back({Pnt3(p), 0.0, nullptr});
        for (const py::tuple &t : edges) {
            ReadEdge e;
            e.start = t[1].cast<uint32_t>();
            e.end = t[2].cast<uint32_t>();
            if (t[0].cast<std::string>() == "circle") {
                e.curve.kind = ReadCurve::Kind::Circle;
                e.curve.frame = frameOf(t[3], t[4], t[5]);
                e.curve.radius = t[6].cast<double>();
                e.curve.first = t[7].cast<double>();
                e.curve.last = t[8].cast<double>();
            }
            body.edges.push_back(std::move(e));
        }
        static const std::map<std::string, ReadSurface::Kind> kinds{{"plane", ReadSurface::Kind::Plane}, {"cylinder", ReadSurface::Kind::Cylinder}, {"cone", ReadSurface::Kind::Cone},
                                                                    {"sphere", ReadSurface::Kind::Sphere}, {"torus", ReadSurface::Kind::Torus}};
        body.shells.emplace_back();
        for (const py::tuple &t : faces) {
            ReadFace f;
            f.surface.kind = kinds.at(t[0].cast<std::string>());
            f.surface.frame = frameOf(t[1], t[2], t[3]);
            f.surface.radius = t[4].cast<double>();
            f.surface.minorRadius = t[5].cast<double>();
            f.surface.halfAngle = t[6].cast<double>();
            for (const std::vector<std::pair<uint32_t, bool>> &loop : t[7].cast<std::vector<std::vector<std::pair<uint32_t, bool>>>>()) {
                f.loops.emplace_back();
                for (const auto &[edge, isReversed] : loop)
                    f.loops.back().push_back({edge, isReversed ? body.edges[edge].end : body.edges[edge].start, isReversed, std::nullopt});
            }
            body.shells.back().push_back({(uint32_t)body.faces.size(), t[8].cast<bool>()});
            body.faces.push_back(std::move(f));
        }
        body.solids.push_back({{0}, nullptr});
        return Shape3dOf(body, "ReadBody");
    }, py::arg("vertices"), py::arg("edges"), py::arg("faces"));
    m.def("_ImportedShape3d", [](const TopoDS_Shape &shape, bool pictures) { return Shape3dOf(shape, pictures); }, py::arg("shape"), py::arg("pictures") = true,
          "_ImportedShape3d(shape: TopoDS_Shape, pictures: bool = True) -> _Shape3d\n\ntest hook: the shape read into the own model, with or without its edges' stored pictures");
    m.def("_Shape3dOf", [](const TopoDS_Shape &shape, const std::vector<double> &fractions) {
        const Shape3d s = Shape3dOf(shape);
        TopTools_IndexedMapOfShape vertices, edges, faces;
        TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
        TopExp::MapShapes(shape, TopAbs_EDGE, edges);
        TopExp::MapShapes(shape, TopAbs_FACE, faces);
        std::vector<TopoDS_Edge> occEdges;
        py::list edgeTolerances, edgeKinds;
        static constexpr const char *maps[] = {"plane", "cylinder", "cone", "sphere", "torus", "fillet face", "B-spline", "offset", "normal sweep"};
        static constexpr const char *curves[] = {"Line3d", "Arc3d", "Circle3d", "Spline3d", "FreeSpline3d"};
        TopTools_IndexedDataMapOfShapeListOfShape edgeFaces;
        TopExp::MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, edgeFaces);
        for (const bool isFree : {false, true})
            for (int i = 1; i <= edges.Extent(); ++i)
                if (!BRep_Tool::Degenerated(TopoDS::Edge(edges(i))) && edgeFaces.FindFromKey(edges(i)).IsEmpty() == isFree) {
                    occEdges.push_back(TopoDS::Edge(edges(i)));
                    edgeTolerances.append(BRep_Tool::Tolerance(occEdges.back()));
                }
        for (const Edge3d &e : s.Edges())
            std::visit([&](const auto &c) {
                if constexpr (requires { c.map; })
                    edgeKinds.append(py::make_tuple(curves[e.curve.index()], maps[c.map.index()]));
                else
                    edgeKinds.append(py::make_tuple(curves[e.curve.index()], py::none()));
            }, e.curve);
        py::list faceTolerances, faceMaps, distances, gaps, occReversed(faces.Extent());
        for (size_t f = 0; f < s.Faces().size(); ++f) {
            const TopoDS_Face face = TopoDS::Face(faces((int)f + 1));
            faceTolerances.append(BRep_Tool::Tolerance(face));
            faceMaps.append(maps[s.Faces()[f].Map().index()]);
            const Handle(Geom_Surface) surface = BRep_Tool::Surface(face);
            py::list perFace, gapsHere;
            for (const Edge &e : s.Faces()[f].Domain().Edges().Edges()) {
                const Properties &p = PropsOf(e);
                double gap = 0.0;
                for (double t : fractions)
                    if (p && p->edge3d) {
                        const Vector3 x = ToXYZ(s.Faces()[f].Map(), ExactAtFraction(e, t));
                        for (uint32_t g : s.Edges()[*p->edge3d].faces) {
                            const SurfaceMap &m = s.Faces()[g].Map();
                            gap = std::max(gap, Norm(ToXYZ(m, ToUV(m, x)) - x));
                        }
                    }
                gapsHere.append(p && p->edge3d ? py::cast(gap) : py::none());
                py::list points;
                for (double t : fractions) {
                    const gp_Pnt x(ToOCC(ToXYZ(s.Faces()[f].Map(), ExactAtFraction(e, t))));
                    const GeomAPI_ProjectPointOnSurf onSurface(x, surface);
                    const double toSurface = onSurface.NbPoints() > 0 ? onSurface.LowerDistance() : std::numeric_limits<double>::infinity();
                    py::object toEdge = py::none();
                    if (p && p->edge3d)
                        toEdge = py::cast(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(x).Vertex(), occEdges[*p->edge3d]).Value());
                    points.append(py::make_tuple(toEdge, toSurface));
                }
                perFace.append(points);
            }
            distances.append(perFace);
            gaps.append(gapsHere);
        }
        for (TopExp_Explorer e(shape, TopAbs_FACE); e.More(); e.Next())
            occReversed[faces.FindIndex(e.Current()) - 1] = e.Current().Orientation() == TopAbs_REVERSED;
        py::list freePoints;
        for (size_t k = 0; k < s.Edges().size(); ++k)
            if (s.Edges()[k].faces.empty()) {
                double f, l;
                const Handle(Geom_Curve) c = BRep_Tool::Curve(occEdges[k], f, l);
                py::list along;
                for (double t : fractions)
                    along.append(Tuple3(Vector3Of(c->Value(f + t * (l - f)).XYZ())));
                freePoints.append(along);
            }
        py::dict occ;
        occ["counts"] = py::make_tuple(vertices.Extent(), occEdges.size(), faces.Extent());
        occ["edge_tolerances"] = edgeTolerances;
        occ["edge_kinds"] = edgeKinds;
        occ["face_tolerances"] = faceTolerances;
        occ["face_maps"] = faceMaps;
        occ["distances"] = distances;
        occ["gaps"] = gaps;
        occ["reversed"] = occReversed;
        occ["free_points"] = freePoints;
        return py::make_tuple(ShapeOut(s, fractions), occ);
    }, py::arg("shape"), py::arg("fractions"),
          "_Shape3dOf(shape: TopoDS_Shape, fractions: list[float]) -> tuple\n\n"
          "test hook: px3's own B-rep of an OCC shape, as _CylinderShape returns it, and what OCC says of it: {counts: "
          "(vertices, edges without the degenerated ones, faces), edge_tolerances (the edges on faces first, then the free "
          "ones, as px3 orders them), edge_kinds: [(curve kind, map kind)], "
          "face_tolerances, face_maps, distances: [[[(to the OCC edge or None, to the OCC surface)] per picture point] per "
          "picture] per face, gaps: [the largest distance of a picture's points from the surfaces of its edge's faces, None "
          "unlinked, per picture] per face, reversed: OCC's orientation of each face's first use, free_points: [[OCC's point at each fraction of its "
          "range] per edge on no face]}");
    m.def("_Integrals", [](const TopoDS_Shape &shape) {
        const Shape3d s = Shape3dOf(shape);
        TopTools_IndexedMapOfShape faces, solids;
        TopExp::MapShapes(shape, TopAbs_FACE, faces);
        TopExp::MapShapes(shape, TopAbs_SOLID, solids);
        py::list ours, theirs, volumes, occVolumes;
        for (size_t f = 0; f < s.Faces().size(); ++f) {
            const Face3d &face = s.Faces()[f];
            ours.append(py::make_tuple(face.Area(), face.Integrate([](const Vector3 &p, const Vector3 &) { return p.x; }),
                                       face.Integrate([](const Vector3 &p, const Vector3 &) { return p.y; }),
                                       face.Integrate([](const Vector3 &p, const Vector3 &) { return p.z; })));
            GProp_GProps g;
            BRepGProp::SurfaceProperties(faces((int)f + 1), g, 1e-10);
            const gp_Pnt c = g.CentreOfMass();
            theirs.append(py::make_tuple(g.Mass(), g.Mass() * c.X(), g.Mass() * c.Y(), g.Mass() * c.Z()));
        }
        for (uint32_t k = 0; k < (uint32_t)s.Solids().size(); ++k) {
            const std::optional<double> v = s.SolidVolume(k);
            volumes.append(v ? py::cast(*v) : py::none());
        }
        for (int k = 1; k <= solids.Extent(); ++k) {
            GProp_GProps g;
            BRepGProp::VolumeProperties(solids(k), g, 1e-10);
            occVolumes.append(g.Mass());
        }
        py::dict out;
        out["faces"] = ours;
        out["occ_faces"] = theirs;
        out["volumes"] = volumes;
        out["occ_volumes"] = occVolumes;
        return out;
    }, py::arg("shape"),
          "_Integrals(shape: TopoDS_Shape) -> dict\n\n"
          "test hook: an OCC shape's integrals on px3's own B-rep and OCC's: {faces: [(area, integral of x, of y, of z)] per "
          "face, occ_faces: the same by OCC's adaptive rule (1e-10), volumes: [volume or None if open] per solid, "
          "occ_volumes: OCC's per solid}");
    m.def("_FaceQueries", [](const TopoDS_Shape &shape, uint32_t face, const std::vector<std::array<double, 2>> &uvs,
                             const std::vector<std::array<double, 3>> &points) {
        const Shape3d s = Shape3dOf(shape);
        const Face3d &f = s.Faces()[face];
        static constexpr const char *wheres[] = {"outside", "inside", "boundary"};
        py::list at, normals, found, where;
        for (const std::array<double, 2> &uv : uvs) {
            at.append(Tuple3(f.PointAt({uv[0], uv[1]})));
            normals.append(Tuple3(f.NormalAt({uv[0], uv[1]})));
        }
        for (const std::array<double, 3> &q : points) {
            found.append(Tuple2(f.UVOf(Pnt3(q))));
            where.append(wheres[(int)f.Locate(Pnt3(q))]);
        }
        const BBox box = f.Domain().Box();
        py::dict out;
        out["points"] = at;
        out["normals"] = normals;
        out["uvs"] = found;
        out["where"] = where;
        out["box"] = py::make_tuple(box.x0, box.y0, box.x1, box.y1);
        return out;
    }, py::arg("shape"), py::arg("face"), py::arg("uvs"), py::arg("points"),
          "_FaceQueries(shape: TopoDS_Shape, face: int, uvs: list[tuple[float, float]], points: list[Point3]) -> dict\n\n"
          "test hook: one face of an OCC shape's own B-rep: {points: PointAt per uv, normals: NormalAt per uv, uvs: UVOf per "
          "point, where: Locate per point (outside, inside or boundary), box: the domain's (u0, v0, u1, v1)}");
    m.def("_EdgeCenters", [](const TopoDS_Shape &shape) {
        const Shape3d s = Shape3dOf(shape);
        py::list out;
        for (const Edge3d &e : s.Edges()) {
            const std::optional<Vector3> c = e.Center();
            const auto at = [&](double t) { return std::visit([&](const auto &x) { return x.PointAtFraction(t); }, e.curve); };
            out.append(py::make_tuple(c ? py::object(Tuple3(*c)) : py::object(py::none()), Tuple3(at(0.0)), Tuple3(at(0.5))));
        }
        return out;
    }, py::arg("shape"),
          "_EdgeCenters(shape: TopoDS_Shape) -> list\n\n"
          "test hook: the edges of an OCC shape's own B-rep: [(Center() or None, the edge's start, its middle)]");
    m.def("_MovedRoundTrip", [](const TopoDS_Shape &shape, const TopoDS_Shape &moved, const std::array<double, 3> &origin,
                                const std::array<double, 3> &direction, double degrees, const std::array<double, 3> &shift,
                                const std::vector<double> &fractions) {
        const Shape3d s = Shape3dOf(shape).Rotated(Axis{Pnt3(origin), Vec3(direction)}, degrees).Translated(Vec3(shift));
        return RoundTripFacts(moved, OccShapeOf(s), fractions);
    }, py::arg("shape"), py::arg("moved"), py::arg("origin"), py::arg("direction"), py::arg("degrees"), py::arg("shift"),
          py::arg("fractions"),
          "_MovedRoundTrip(shape: TopoDS_Shape, moved: TopoDS_Shape, origin: Point3, direction: Point3, degrees: float, shift: "
          "Point3, fractions: list[float]) -> dict\n\n"
          "test hook: an OCC shape's own B-rep rotated about the axis, then shifted, exported, and measured against moved "
          "(OCC's own move of it) as _RoundTrip measures the original");
    m.def("_PropsRoundTrip", [](const Shape3 &shape, const std::array<double, 3> &origin, const std::array<double, 3> &direction, double degrees,
                                const std::array<double, 3> &shift) {
        const Shape3d s = Shape3dOf(shape);
        const Shape3d moved = s.Rotated(Axis{Pnt3(origin), Vec3(direction)}, degrees).Translated(Vec3(shift));
        gp_Trsf turn, move;
        turn.SetRotation(gp_Ax1(gp_Pnt(origin[0], origin[1], origin[2]), gp_Dir(direction[0], direction[1], direction[2])), degrees * std::numbers::pi / 180.0);
        move.SetTranslation(gp_Vec(shift[0], shift[1], shift[2]));
        py::list own, solids, faces, edges, vertices;
        for (const Solid3d &x : moved.Solids())
            solids.append(PropsTuple(x.props));
        for (const Face3d &x : moved.Faces())
            faces.append(PropsTuple(x.Domain().Props()));
        for (const Edge3d &x : moved.Edges())
            edges.append(PropsTuple(x.props));
        for (const Vertex3d &x : moved.Vertices())
            vertices.append(py::make_tuple(PropsTuple(x.props), Tuple3(x.point)));
        for (const py::list &l : {solids, faces, edges, vertices})
            own.append(l);
        py::dict out;
        out["original"] = SubshapeProps(shape, move * turn);
        out["own"] = own;
        out["exported"] = SubshapeProps(Shape3Of(moved), gp_Trsf());
        return out;
    }, py::arg("shape"), py::arg("origin"), py::arg("direction"), py::arg("degrees"), py::arg("shift"),
          "_PropsRoundTrip(shape: px3.Shape, origin: Point3, direction: Point3, degrees: float, shift: Point3) -> dict\n\n"
          "test hook: a px3 shape read into the own model with its properties, rotated about the axis, then shifted, and "
          "written back: {'original': the px3 shape's, moved alike, 'own': the own entities', 'exported': the written "
          "shape's}; per kind (solids, faces, edges, vertices) a list of (props or None, center, is degenerated); props is "
          "(name, id, maxh, minh, hpref, layer, col, quad_dominated, partition); the own vertices' are (props, point)");
    m.def("_PropsOperation", [](const Shape3 &a, const std::string &op, const py::object &b, const std::vector<uint32_t> &edges, double size) {
        const Shape3d sa = Shape3dOf(a);
        const auto other = [&] { return Shape3dOf(b.cast<const Shape3 &>()); };
        Shape3d s;
        if (op == "move")
            s = sa.Translated(Vector3{1.0, 2.0, 3.0});
        else if (op == "turn")
            s = sa.Rotated(Axis{Vector3{1.0, 2.0, 3.0}, Vector3{1.0, -2.0, 2.0}}, 37.0);
        else if (op == "+")
            s = Unite(sa, other());
        else if (op == "*")
            s = Intersect(sa, other());
        else if (op == "-")
            s = Subtract(sa, other());
        else if (op == "g")
            s = Glue(sa, other());
        else if (op == "fillet")
            s = Filleted(sa, edges, size);
        else if (op == "chamfer")
            s = Chamfered(sa, edges, size, size);
        else if (op == "offset" || op == "offset round")
            s = Offset(sa, size, op == "offset" ? OffsetCorner::Sharp : OffsetCorner::Round);
        else if (op == "thick" || op == "thick round")
            s = ThickSurface(sa, size, 0.0, op == "thick" ? OffsetCorner::Sharp : OffsetCorner::Round);
        else if (op == "shell")
            s = Shell(sa, size, 0.0, edges, OffsetCorner::Sharp);
        else
            throw std::invalid_argument("_PropsOperation: no operation " + op);
        py::list own, solids, faces, edgeProps, vertices;
        for (const Solid3d &x : s.Solids())
            solids.append(PropsTuple(x.props));
        for (const Face3d &x : s.Faces())
            faces.append(PropsTuple(x.Domain().Props()));
        for (const Edge3d &x : s.Edges())
            edgeProps.append(PropsTuple(x.props));
        for (const Vertex3d &x : s.Vertices())
            vertices.append(PropsTuple(x.props));
        for (const py::list &l : {solids, faces, edgeProps, vertices})
            own.append(l);
        py::dict out;
        out["own"] = own;
        out["exported"] = SubshapeProps(Shape3Of(s), gp_Trsf());
        return out;
    }, py::arg("a"), py::arg("op"), py::arg("b") = py::none(), py::arg("edges") = std::vector<uint32_t>{}, py::arg("size") = 0.0,
          "_PropsOperation(a: px3.Shape, op: str, b: px3.Shape | None = None, edges: list[int] = [], size: float = 0) -> dict\n\n"
          "test hook: a px3 shape read into the own model with its properties, through one own operation: 'move' by (1, 2, 3), "
          "'turn' 37 degrees about the axis through (1, 2, 3) along (1, -2, 2), '+', '*', '-' or 'g' with b, 'fillet' or "
          "'chamfer' of the own edges by size, 'offset' or 'offset round' by size, 'thick' or 'thick round' (ThickSurface "
          "size thick), 'shell' size thick inward with the own faces given as edges opened; {'own': per kind (solids, faces, edges, vertices) the own entities' props, "
          "'exported': the written shape's, as _PropsRoundTrip}");
    m.def("_SubshapeProps", [](const Shape3 &shape) { return SubshapeProps(shape, gp_Trsf()); }, py::arg("shape"),
          "_SubshapeProps(shape: px3.Shape) -> list\n\n"
          "test hook: per kind (solids, faces, edges, vertices) a list of (props or None, center, is degenerated), as "
          "_PropsRoundTrip's");
    m.def("_Cut", [](const TopoDS_Shape &shape, const std::vector<py::tuple> &cuts, const std::string &how, const std::string &rule,
                     const std::array<double, 3> &point) {
        Shape3d s = Shape3dOf(shape);
        std::vector<FaceCurve> curves;
        for (const py::tuple &t : cuts) {
            const uint32_t f = t[0].cast<uint32_t>();
            const Vertex a{t[2].cast<double>(), t[3].cast<double>()};
            if (t[1].cast<std::string>() == "line")
                curves.push_back({f, Line(a, {t[4].cast<double>(), t[5].cast<double>()})});
            else
                curves.push_back({f, Circle(a, t[4].cast<double>())});
        }
        static const std::map<std::string, TrimRule::Kind> kinds{{"keep_closest", TrimRule::KeepClosest}, {"remove_closest", TrimRule::RemoveClosest},
                                                                  {"keep_largest", TrimRule::KeepLargest}, {"keep_smallest", TrimRule::KeepSmallest},
                                                                  {"keep_left", TrimRule::KeepLeft}, {"keep_right", TrimRule::KeepRight}};
        std::vector<uint32_t> made;
        if (how == "imprint")
            made = s.Imprint(curves);
        else if (how == "split")
            s.Split(curves);
        else
            s.Trim(curves, TrimRule3d{kinds.at(rule), Pnt3(point)});
        py::list areas, boxes, shells, solids;
        for (const Face3d &f : s.Faces()) {
            areas.append(f.Area());
            const BBox3 b = f.TightBox();
            boxes.append(py::make_tuple(Tuple3(b.lo), Tuple3(b.hi)));
        }
        for (uint32_t k = 0; k < (uint32_t)s.Shells().size(); ++k) {
            const std::optional<double> v = s.ShellVolume(k);
            shells.append(v ? py::cast(*v) : py::none());
        }
        for (uint32_t k = 0; k < (uint32_t)s.Solids().size(); ++k) {
            const std::optional<double> v = s.SolidVolume(k);
            solids.append(v ? py::cast(*v) : py::none());
        }
        py::dict out;
        out["shape"] = ShapeOut(s, {});
        out["made"] = made;
        out["areas"] = areas;
        out["boxes"] = boxes;
        out["shell_volumes"] = shells;
        out["solid_volumes"] = solids;
        out["occ"] = ShapeFacts(OccShapeOf(s));
        return out;
    }, py::arg("shape"), py::arg("cuts"), py::arg("how"), py::arg("rule") = "keep_closest", py::arg("point") = std::array<double, 3>{0.0, 0.0, 0.0},
          "_Cut(shape: TopoDS_Shape, cuts: list[tuple], how: str, rule: str = 'keep_closest', point: Point3 = (0, 0, 0)) -> dict\n\n"
          "test hook: an OCC shape's own B-rep cut by (face, 'line', u0, v0, u1, v1) or (face, 'circle', u, v, r) in the faces' "
          "(u, v): how 'imprint', 'split' or 'trim' (rule: keep_closest, remove_closest, keep_largest, keep_smallest, keep_left, "
          "keep_right, point in 3D); {shape: as _CylinderShape, made: the edges an imprint made, areas: per face, boxes: (lo, "
          "hi) per face, shell_volumes, solid_volumes: volume or None, occ: the exported shape as _RoundTrip tells the original}");
    m.def("_SsiCutPieces", [](const TopoDS_Shape &a, uint32_t fa, const TopoDS_Shape &b, uint32_t fb) {
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const Face3d &faceA = sa.Faces()[fa], &faceB = sb.Faces()[fb];
        py::dict out;
        const std::optional<ssi::FlatCut> cut = ssi::FlatCut::Of(faceA, faceB, 256);
        if (!cut)
            return out;
        out["flat"] = &cut->FlatFace() == &faceA ? "a" : "b";
        const std::optional<ssi::SpecialPoints> special = cut->SpecialPointsOf();
        out["special"] = special.has_value();
        if (!special)
            return out;
        const ssi::SeededCut seeded = cut->SeededPieces({}, special->folds, {});
        out["unplaced"] = seeded.unplacedAt ? py::object(Tuple3(*seeded.unplacedAt)) : py::object(py::none());
        if (!seeded.pieces)
            return out;
        py::list pieces;
        for (const ssi::SeededPiece &piece : *seeded.pieces) {
            py::list points;
            for (const Vertex &uv : piece.uv)
                points.append(Tuple3(cut->Point(uv.x, uv.y)));
            pieces.append(py::make_tuple(points, piece.start == ssi::SeededPiece::none && piece.end == ssi::SeededPiece::none));
        }
        out["pieces"] = pieces;
        out["forks"] = special->forks.size();
        out["touches"] = special->touches.size();
        return out;
    }, py::arg("a"), py::arg("face_a"), py::arg("b"), py::arg("face_b"),
          "_SsiCutPieces(a: TopoDS_Shape, face_a: int, b: TopoDS_Shape, face_b: int) -> dict\n\n"
          "test hook: the flat cut of a face of each OCC shape's own B-rep, without seeds (only cuts closed inside both faces): "
          "{flat: 'a' or 'b', special: the special points found, unplaced: a point off the band or None, pieces: [([3D point], "
          "closed)], forks, touches}");
    m.def("_SsiContacts", [](const TopoDS_Shape &a, uint32_t fa, const TopoDS_Shape &b, uint32_t fb) {
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const Face3d &faceA = sa.Faces()[fa], &faceB = sb.Faces()[fb];
        py::dict out;
        const std::optional<ssi::FlatCut> cut = ssi::FlatCut::Of(faceA, faceB, 256);
        if (!cut)
            return out;
        out["flat"] = &cut->FlatFace() == &faceA ? "a" : "b";
        py::list curves, folds;
        for (const ssi::ContactCurve &c : cut->Contacts()) {
            py::list points;
            for (const Vector3 &p : c.points)
                points.append(Tuple3(p));
            curves.append(points);
            folds.append(py::make_tuple(c.ends[0].fold ? py::cast(*c.ends[0].fold) : py::none(), c.ends[1].fold ? py::cast(*c.ends[1].fold) : py::none(),
                                        c.isClosed));
        }
        out["contacts"] = curves;
        out["folds"] = folds;
        py::list points;
        if (const std::optional<ssi::SpecialPoints> special = cut->SpecialPointsOf())
            for (const Vector3 &p : cut->ContactPointsOf(*special))
                points.append(Tuple3(p));
        out["points"] = points;
        return out;
    }, py::arg("a"), py::arg("face_a"), py::arg("b"), py::arg("face_b"),
          "_SsiContacts(a: TopoDS_Shape, face_a: int, b: TopoDS_Shape, face_b: int) -> dict\n\n"
          "test hook: the contact curves of a face of each OCC shape's own B-rep where the two touch along a curve (decision "
          "0576 units E1 to E3): {flat: 'a' or 'b', contacts: [[3D point]], each kept inside both faces, folds: per contact "
          "(the fold its start meets, the fold its end meets, closed): a contact's runs joined at their folds, the ends left "
          "open; points: the isolated contact points inside both faces}");
    m.def("_SsiCutContacts", [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const ssi::Cuts cuts = ssi::CutsOf(sa, sb, ssi::Contacts::every);
        py::dict out;
        out["refused"] = cuts.refused ? py::cast(*cuts.refused) : py::none();
        py::list pairs;
        for (const ssi::PairContacts &p : cuts.contacts) {
            py::list curves, points;
            for (const ssi::ContactCurve &c : p.curves) {
                py::list at;
                for (const Vector3 &x : c.points)
                    at.append(Tuple3(x));
                curves.append(py::make_tuple(at, c.isClosed, c.ends[0].junction ? py::cast(*c.ends[0].junction) : py::none(),
                                             c.ends[1].junction ? py::cast(*c.ends[1].junction) : py::none()));
            }
            for (const Vector3 &x : p.points)
                points.append(Tuple3(x));
            pairs.append(py::make_tuple(p.a, p.b, curves, points));
        }
        out["contacts"] = pairs;
        py::list points;
        for (const Vector3 &x : cuts.junctions)
            points.append(Tuple3(x));
        out["junctions"] = points;
        return out;
    }, py::arg("a"), py::arg("b"),
          "_SsiCutContacts(a: TopoDS_Shape, b: TopoDS_Shape) -> dict\n\n"
          "test hook: the own intersection's contacts of two OCC shapes' own B-reps: {refused, "
          "contacts: [(a's face, b's face, [([3D point], closed, start junction, end junction)], [3D contact point])], "
          "junctions: [3D point]}");
    m.def("_SsiCuts", [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const ssi::Cuts cuts = ssi::CutsOf(sa, sb);
        py::dict out;
        out["refused"] = cuts.refused ? py::object(py::str(*cuts.refused)) : py::object(py::none());
        py::list junctions, pairs;
        for (const Vector3 &x : cuts.junctions)
            junctions.append(Tuple3(x));
        const auto end = [](size_t k) { return k == ssi::none ? py::object(py::none()) : py::object(py::int_(k)); };
        for (const ssi::PairCut &pair : cuts.pairs) {
            py::list pieces;
            for (const ssi::SeededPiece &piece : pair.pieces) {
                py::list points;
                for (const Vertex &uv : piece.uv)
                    points.append(Tuple3(pair.cut.Point(uv.x, uv.y)));
                pieces.append(py::make_tuple(points, end(piece.start), end(piece.end)));
            }
            pairs.append(py::make_tuple(pair.a, pair.b, &pair.cut.FlatFace() == &sa.Faces()[pair.a] ? "a" : "b", pieces));
        }
        out["junctions"] = junctions;
        out["pairs"] = pairs;
        out["one_surface"] = cuts.onOneSurface;
        return out;
    }, py::arg("a"), py::arg("b"),
          "_SsiCuts(a: TopoDS_Shape, b: TopoDS_Shape) -> dict\n\n"
          "test hook: the cut of two OCC shapes' own B-reps: {refused: the reason or None, junctions: [3D point], pairs: [(face "
          "of a, face of b, flat 'a' or 'b', [([3D point], start junction or None, end junction or None)])], one_surface: "
          "[(face of a, face of b)]}");
    m.def("_BSplinePierces", [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        py::list out;
        for (uint32_t f = 0; f < (uint32_t)sb.Faces().size(); ++f)
            if (const BSplineMap *m = std::get_if<BSplineMap>(&sb.Faces()[f].Map()))
                for (uint32_t e = 0; e < (uint32_t)sa.Edges().size(); ++e)
                    for (const BSplineMap::Crossing &c : ssi::BSplinePiercesAlong(sa.Edges()[e], *m))
                        out.append(py::make_tuple(e, f, c.t, Tuple3(sa.Edges()[e].PointAtFraction(c.t))));
        return out;
    }, py::arg("a"), py::arg("b"),
          "_BSplinePierces(a: TopoDS_Shape, b: TopoDS_Shape) -> list\n\n"
          "test hook: where each edge of a's own B-rep crosses the surface of each B-spline face of b's: [(edge, face, t, "
          "3D point)]");
    m.def("_FaceRayHits", [](const TopoDS_Shape &shape, uint32_t face, const std::array<double, 3> &origin, const std::array<double, 3> &direction,
                             double far) {
        static constexpr const char *wheres[] = {"outside", "inside", "boundary"};
        const Shape3d s = Shape3dOf(shape);
        py::list out;
        for (const RayHit &hit : s.Faces()[face].Hits(Pnt3(origin), Vec3(direction), far))
            out.append(py::make_tuple(hit.t, wheres[(int)hit.where], hit.isGrazing));
        return out;
    }, py::arg("shape"), py::arg("face"), py::arg("origin"), py::arg("direction"), py::arg("far"),
          "_FaceRayHits(shape: TopoDS_Shape, face: int, origin: Point3, direction: Point3, far: float) -> list\n\n"
          "test hook: one face of an OCC shape's own B-rep against the ray origin + t direction, 0 <= t <= far: [(t, where, "
          "is grazing)]");
    m.def("_SsiIntersection", [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const ssi::CutEdges cuts = ssi::Intersection(sa, sb);
        static constexpr const char *kinds[] = {"Line3d", "Arc3d", "Circle3d", "Spline3d", "FreeSpline3d"};
        py::dict out;
        out["refused"] = cuts.refused ? py::object(py::str(*cuts.refused)) : py::object(py::none());
        py::list points, edges;
        for (const Vector3 &x : cuts.points)
            points.append(Tuple3(x));
        for (const ssi::CutEdge &e : cuts.edges) {
            py::list along;
            for (int k = 0; k <= 10; ++k)
                along.append(Tuple3(std::visit([&](const auto &c) -> Vector3 {
                    if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                        return ToXYZ(c.map, c.curve.ExactPointAtFraction((double)k / 10.0));
                    else
                        return c.PointAtFraction((double)k / 10.0);
                }, e.curve)));
            edges.append(py::make_tuple(kinds[e.curve.index()], e.a, e.b, e.isOnA, e.start, e.end, along));
        }
        out["points"] = points;
        out["edges"] = edges;
        out["one_surface"] = cuts.onOneSurface;
        return out;
    }, py::arg("a"), py::arg("b"),
          "_SsiIntersection(a: TopoDS_Shape, b: TopoDS_Shape) -> dict\n\n"
          "test hook: the cut edges of two OCC shapes' own B-reps: {refused: the reason or None, points: [3D point], edges: "
          "[(kind, face of a, face of b, traced on a, start point, end point, [3D point at each tenth])], one_surface: [(face of "
          "a, face of b)]}");
    m.def("_SsiImprinted", [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const ssi::CutEdges cuts = ssi::Intersection(sa, sb);
        py::dict out;
        out["refused"] = cuts.refused ? py::object(py::str(*cuts.refused)) : py::object(py::none());
        if (cuts.refused)
            return out;
        const std::optional<std::array<std::vector<FaceCurve>, 2>> curves = ssi::FaceCurvesOf(sa, sb, cuts);
        if (!curves) {
            out["refused"] = "a picture not within the fit tolerance";
            return out;
        }
        const std::vector<uint32_t> madeA = sa.Imprint((*curves)[0], cuts.points), madeB = sb.Imprint((*curves)[1], cuts.points);
        out["cut_edges"] = cuts.edges.size();
        for (const auto &[name, s, made] : {std::tuple{"a", &sa, &madeA}, std::tuple{"b", &sb, &madeB}}) {
            py::dict d;
            d["counts"] = py::make_tuple(s->Vertices().size(), s->Edges().size(), s->Faces().size());
            d["imprinted"] = made->size();
            d["problems"] = s->Check();
            py::list volumes;
            for (uint32_t k = 0; k < (uint32_t)s->Solids().size(); ++k) {
                const std::optional<double> v = s->SolidVolume(k);
                volumes.append(v ? py::cast(*v) : py::none());
            }
            d["volumes"] = volumes;
            d["occ"] = ShapeFacts(OccShapeOf(*s));
            out[name] = d;
        }
        return out;
    }, py::arg("a"), py::arg("b"),
          "_SsiImprinted(a: TopoDS_Shape, b: TopoDS_Shape) -> dict\n\n"
          "test hook: two OCC shapes' own B-reps each imprinted with their cut: {refused, cut_edges, a, b: {counts: (vertices, "
          "edges, faces), imprinted: the cut edges the shape received, problems, volumes: per solid, occ: the export as "
          "_RoundTrip tells it}}");
    m.def("_BooleanSides", [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        static constexpr const char *names[] = {"outside", "inside", "boundary"};
        const auto name = [](const std::optional<Where> &w) { return w ? py::object(py::str(names[(int)*w])) : py::object(py::none()); };
        Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const ssi::CutEdges cuts = ssi::Intersection(sa, sb);
        py::dict out;
        out["refused"] = cuts.refused ? py::object(py::str(*cuts.refused)) : py::object(py::none());
        if (cuts.refused)
            return out;
        const std::optional<std::array<std::vector<FaceCurve>, 2>> curves = ssi::FaceCurvesOf(sa, sb, cuts);
        if (!curves) {
            out["refused"] = "a picture not within the fit tolerance";
            return out;
        }
        const std::vector<uint32_t> madeA = sa.Imprint((*curves)[0], cuts.points), madeB = sb.Imprint((*curves)[1], cuts.points);
        for (const auto &[label, s, made, other, otherOcc] :
             {std::tuple{"a", &sa, &madeA, &sb, &b}, std::tuple{"b", &sb, &madeB, &sa, &a}}) {
            py::list pieces;
            for (const Shell3d &shell : s->Shells()) {
                const std::vector<Shell3d> parts = s->Pieces(shell, *made);
                const std::vector<std::optional<Where>> sides = s->Sides(parts, *other);
                for (size_t k = 0; k < parts.size(); ++k) {
                    py::dict d;
                    py::list faces, faceSides, occSides;
                    for (const OrientedFace &o : parts[k].faces) {
                        faces.append(o.face);
                        const std::vector<std::optional<Where>> one = s->Sides({Shell3d{{o}}}, *other);
                        faceSides.append(name(one[0]));
                        const std::optional<Vertex> uv = s->Faces()[o.face].Domain().Edges().InteriorPoint();
                        if (uv) {
                            const Vector3 q = s->Faces()[o.face].PointAt(*uv);
                            BRepClass3d_SolidClassifier classifier(*otherOcc, gp_Pnt(q.x, q.y, q.z), 1e-7);
                            const TopAbs_State state = classifier.State();
                            occSides.append(py::str(state == TopAbs_IN ? "inside" : state == TopAbs_OUT ? "outside" : state == TopAbs_ON ? "boundary" : "unknown"));
                        } else
                            occSides.append(py::none());
                    }
                    d["faces"] = faces;
                    d["side"] = name(sides[k]);
                    d["face_sides"] = faceSides;
                    d["occ_sides"] = occSides;
                    pieces.append(d);
                }
            }
            out[label] = pieces;
        }
        return out;
    }, py::arg("a"), py::arg("b"),
          "_BooleanSides(a: TopoDS_Shape, b: TopoDS_Shape) -> dict\n\n"
          "test hook: both shapes' own B-reps imprinted with their cut, each shell's pieces (faces joined through non-cut edges) "
          "and their side of the other shape: {refused, a, b: [{faces, side, face_sides: each face's own, occ_sides: OCC's "
          "classifier at each face's point}]}");
    m.def("_Boolean3d", [](const TopoDS_Shape &a, const TopoDS_Shape &b, const std::string &op) {
        const auto now = [] { return std::chrono::steady_clock::now(); };
        const auto seconds = [](auto from, auto to) { return std::chrono::duration<double>(to - from).count(); };
        static Timer whole("planex brep hook"), measuring("planex brep hook OCC's volume of ours"), others("planex brep hook OCC's own Boolean"),
            theirs("planex brep hook OCC's volumes of its own");
        Region timedWhole(whole);
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        py::dict out, ours, occ;
        auto t = now();
        try {
            const Shape3d s = op == "+" ? Unite(sa, sb) : op == "*" ? Intersect(sa, sb) : op == "g" ? Glue(sa, sb) : Subtract(sa, sb);
            ours["seconds"] = seconds(t, now());
            ours["refused"] = py::none();
            ours["counts"] = py::make_tuple(s.Vertices().size(), s.Edges().size(), s.Faces().size(), s.Shells().size(), s.Solids().size());
            ours["problems"] = s.Check();
            ours["shape"] = ShapeOut(s, {0.0, 0.5, 1.0});
            py::list volumes;
            for (uint32_t k = 0; k < (uint32_t)s.Solids().size(); ++k) {
                const std::optional<double> v = s.SolidVolume(k);
                volumes.append(v ? py::cast(*v) : py::none());
            }
            ours["volumes"] = volumes;
            GProp_GProps exported;
            const TopoDS_Shape occShape = OccShapeOf(s);
            Region measured(measuring);
            BRepGProp::VolumeProperties(occShape, exported, 1e-10);
            ours["occ_adaptive_volume"] = exported.Mass();
        } catch (const std::invalid_argument &e) {
            ours["seconds"] = seconds(t, now());
            ours["refused"] = py::str(e.what());
        }
        t = now();
        TopoDS_Shape result;
        bool isDone = false;
        {
            Region other(others);
            if (op == "+" || op == "g") {
                BRepAlgoAPI_Fuse f(a, b);
                isDone = f.IsDone();
                result = isDone ? f.Shape() : TopoDS_Shape();
            } else if (op == "*") {
                BRepAlgoAPI_Common f(a, b);
                isDone = f.IsDone();
                result = isDone ? f.Shape() : TopoDS_Shape();
            } else {
                BRepAlgoAPI_Cut f(a, b);
                isDone = f.IsDone();
                result = isDone ? f.Shape() : TopoDS_Shape();
            }
        }
        occ["seconds"] = seconds(t, now());
        if (isDone) {
            Region their(theirs);
            GProp_GProps props;
            BRepGProp::VolumeProperties(result, props);
            occ["volume"] = props.Mass();
            GProp_GProps adaptive;
            BRepGProp::VolumeProperties(result, adaptive, 1e-10);
            occ["adaptive_volume"] = adaptive.Mass();
            occ["valid"] = BRepCheck_Analyzer(result).IsValid();
        } else {
            occ["volume"] = py::none();
            occ["valid"] = false;
        }
        out["ours"] = ours;
        out["occ"] = occ;
        return out;
    }, py::arg("a"), py::arg("b"), py::arg("op"),
          "_Boolean3d(a: TopoDS_Shape, b: TopoDS_Shape, op: str) -> dict\n\n"
          "test hook: our own B-reps' Boolean (op: '+' unite, '*' intersect, '-' subtract, 'g' glue) and OCC's on the same shapes "
          "(for a glue OCC's union, which its solids' volumes sum to): "
          "{ours: {seconds, refused, counts: (vertices, edges, faces, shells, solids), problems, shape: as _CylinderShape "
          "returns it (fractions 0, 1/2, 1), volumes: per solid}, occ: "
          "{seconds, volume, valid: OCC's checker}}");
    m.def("_ExtrudedSolid", [](const Face &profile, const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x,
                               double length) {
        return ExtrudedSolid(profile, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), length);
    }, py::arg("profile"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("length"),
          "_ExtrudedSolid(profile: Face, origin: Point3, normal: Point3, x: Point3, length: float) -> _Shape3d\n\n"
          "test hook: px3's own solid of a face of lines, arcs and circles on the plane (origin, normal, x) extruded along the "
          "normal by length");
    m.def("_ExtrudedSurface", [](const Wire &wire, const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x,
                                 double length) {
        return ExtrudedSurface(wire, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), length, 0.0, "ExtrudedSurface");
    }, py::arg("wire"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("length"),
          "_ExtrudedSurface(wire: Wire, origin: Point3, normal: Point3, x: Point3, length: float) -> _Shape3d\n\n"
          "test hook: px3's own open surface of a wire on the plane (origin, normal, x) extruded along the normal by length");
    m.def("_ExtrudedEdge", [](const std::array<double, 2> &point, const std::string &name, double maxh, const std::array<double, 3> &origin,
                              const std::array<double, 3> &normal, const std::array<double, 3> &x, double length) {
        const Properties props = ChangedProperties(nullptr, [&](ShapeProperties &q) {
            q.name = name;
            q.maxh = maxh;
        });
        return ExtrudedEdge(Vertex{point[0], point[1]}, props, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), length, 0.0, "ExtrudedEdge");
    }, py::arg("point"), py::arg("name"), py::arg("maxh"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("length"),
          "_ExtrudedEdge(point: (h, v), name: str, maxh: float, origin: Point3, normal: Point3, x: Point3, length: float) -> _Shape3d\n\n"
          "test hook: px3's own line edge of a point named name with maxh on the plane (origin, normal, x), extruded along the normal");
    m.def("_RevolvedEdge", [](const std::array<double, 2> &point, const std::string &name, double maxh, const std::array<double, 3> &origin,
                              const std::array<double, 3> &normal, const std::array<double, 3> &x, const std::array<double, 2> &axisPoint,
                              const std::array<double, 2> &axisDirection, double degrees) {
        const Properties props = ChangedProperties(nullptr, [&](ShapeProperties &q) {
            q.name = name;
            q.maxh = maxh;
        });
        return RevolvedEdge(Vertex{point[0], point[1]}, props, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), Vertex{axisPoint[0], axisPoint[1]},
                            Vertex{axisDirection[0], axisDirection[1]}, degrees, "RevolvedEdge");
    }, py::arg("point"), py::arg("name"), py::arg("maxh"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("axis_point"), py::arg("axis_direction"),
          py::arg("degrees"),
          "_RevolvedEdge(point: (h, v), name: str, maxh: float, origin: Point3, normal: Point3, x: Point3, axis_point: (h, v), axis_direction: (h, v), "
          "degrees: float) -> _Shape3d\n\ntest hook: px3's own circle or arc edge of a point named name with maxh on the plane (origin, normal, x), turned "
          "about the axis in the plane");
    m.def("_SweptEdge", [](const std::array<double, 2> &point, const std::string &name, double maxh, const std::array<double, 3> &origin,
                           const std::array<double, 3> &normal, const std::array<double, 3> &x, const Wire &spine, bool fixed) {
        const Properties props = ChangedProperties(nullptr, [&](ShapeProperties &q) {
            q.name = name;
            q.maxh = maxh;
        });
        return SweptEdge(Vertex{point[0], point[1]}, props, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), spine, SweepTurn{fixed, std::nullopt, {}, false}, "SweptEdge");
    }, py::arg("point"), py::arg("name"), py::arg("maxh"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("spine"), py::arg("fixed"),
          "_SweptEdge(point: (h, v), name: str, maxh: float, origin: Point3, normal: Point3, x: Point3, spine: Wire, fixed: bool) -> _Shape3d\n\n"
          "test hook: px3's own rail of a point named name with maxh on the plane (origin, normal, x), swept along the spine");
    m.def("_CurveElevated", [](size_t degree, const std::vector<double> &knots, const std::vector<std::array<double, 3>> &poles, const std::vector<double> &weights,
                               size_t by, const std::vector<double> &at) {
        Curve<double, Vector3> c;
        c.degree = degree;
        c.knots = knots;
        for (const std::array<double, 3> &p : poles)
            c.poles.push_back(Vec3(p));
        c.weights = weights;
        const Curve<double, Vector3> e = c.Elevated(by);
        py::list before, after;
        for (const double u : at) {
            before.append(Tuple3(c.At(u)));
            after.append(Tuple3(e.At(u)));
        }
        py::dict out;
        out["degree"] = e.degree;
        out["knots"] = e.knots;
        out["weights"] = e.weights;
        out["poles"] = e.poles.size();
        out["before"] = before;
        out["after"] = after;
        return out;
    }, py::arg("degree"), py::arg("knots"), py::arg("poles"), py::arg("weights"), py::arg("by"), py::arg("at"),
          "_CurveElevated(degree: int, knots: list, poles: list[Point3], weights: list, by: int, at: list) -> dict\n\n"
          "test hook: the curve's degree raised by by: {degree, knots, weights, poles: their count, before, after: the points at at}");
    m.def("_RuledSurface", [](const Wire &a, const std::array<double, 3> &originA, const std::array<double, 3> &normalA, const std::array<double, 3> &xA,
                              const Wire &b, const std::array<double, 3> &originB, const std::array<double, 3> &normalB, const std::array<double, 3> &xB) {
        if (a.Edges().size() != 1 || b.Edges().size() != 1)
            throw py::value_error("_RuledSurface: one edge per wire");
        return RuledSurface(a.Edges()[0], AxisSystem(Pnt3(originA), Vec3(normalA), Vec3(xA)), b.Edges()[0], AxisSystem(Pnt3(originB), Vec3(normalB), Vec3(xB)),
                            "RuledSurface");
    }, py::arg("a"), py::arg("origin_a"), py::arg("normal_a"), py::arg("x_a"), py::arg("b"), py::arg("origin_b"), py::arg("normal_b"), py::arg("x_b"),
          "_RuledSurface(a: Wire, origin_a: Point3, normal_a: Point3, x_a: Point3, b: Wire, origin_b: Point3, normal_b: Point3, x_b: Point3) -> _Shape3d\n\n"
          "test hook: px3's own ruled surface between the one edge of wire a on its plane and that of wire b on its plane");
    m.def("_FaceNormalsAt", [](const Shape3d &shape, size_t face, const std::vector<std::array<double, 2>> &fractions) {
        const Face3d &f = shape.Faces().at(face);
        double u0 = std::numeric_limits<double>::infinity(), v0 = u0, u1 = -u0, v1 = -u0;
        for (const Wire &loop : f.Domain().Loops())
            for (const Edge &e : loop.Edges())
                for (const Vertex &p : {StartOf(e), EndOf(e)}) {
                    u0 = std::min(u0, p.x);
                    u1 = std::max(u1, p.x);
                    v0 = std::min(v0, p.y);
                    v1 = std::max(v1, p.y);
                }
        py::list out;
        for (const std::array<double, 2> &s : fractions) {
            const Vertex uv{u0 + (u1 - u0) * s[0], v0 + (v1 - v0) * s[1]};
            out.append(py::make_tuple(Tuple3(f.PointAt(uv)), Tuple3(f.NormalAt(uv))));
        }
        return out;
    }, py::arg("shape"), py::arg("face"), py::arg("fractions"),
          "_FaceNormalsAt(shape: _Shape3d, face: int, fractions: list) -> list\n\n"
          "test hook: (point, normal of the face's map) at fractions (s, t) of the box of the face's picture");
    m.def("_BoxSolid", [](const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x, double l, double w, double h) {
        return BoxSolid(AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), l, w, h);
    }, py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("l"), py::arg("w"), py::arg("h"),
          "_BoxSolid(origin: Point3, normal: Point3, x: Point3, l: float, w: float, h: float) -> _Shape3d\n\n"
          "test hook: px3's own box from the corner origin, l along x, w across it in the plane, h along the normal");
    m.def("_CylinderSolid", [](const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x, double radius,
                               double height) {
        return CylinderSolid(AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), radius, height);
    }, py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("radius"), py::arg("height"),
          "_CylinderSolid(origin: Point3, normal: Point3, x: Point3, radius: float, height: float) -> _Shape3d\n\n"
          "test hook: px3's own cylinder on the plane (origin, normal, x), its seam towards x, height along the normal");
    m.def("_SphereSolid", [](const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x, double radius) {
        return SphereSolid(AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), radius);
    }, py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("radius"),
          "_SphereSolid(origin: Point3, normal: Point3, x: Point3, radius: float) -> _Shape3d\n\n"
          "test hook: px3's own solid sphere about origin, its poles along normal and its seam towards x");
    m.def("_ConeSolid", [](const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x, double baseRadius,
                           double topRadius, double height) {
        return ConeSolid(AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), baseRadius, topRadius, height);
    }, py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("base_radius"), py::arg("top_radius"), py::arg("height"),
          "_ConeSolid(origin: Point3, normal: Point3, x: Point3, base_radius: float, top_radius: float, height: float) -> _Shape3d\n\n"
          "test hook: px3's own cone frustum on the plane (origin, normal, x) from base_radius to top_radius over height; a radius "
          "0 is the apex");
    m.def("_RevolvedSolid", [](const Face &profile, const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x,
                               const std::array<double, 2> &axisPoint, const std::array<double, 2> &axisDirection, double degrees) {
        return RevolvedSolid(profile, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), Vertex{axisPoint[0], axisPoint[1]}, Vertex{axisDirection[0], axisDirection[1]},
                             degrees);
    }, py::arg("profile"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("axis_point"), py::arg("axis_direction"), py::arg("degrees"),
          "_RevolvedSolid(profile: Face, origin: Point3, normal: Point3, x: Point3, axis_point: (h, v), axis_direction: (h, v), degrees: float) -> _Shape3d\n\n"
          "test hook: px3's own solid of a face of lines, arcs and circles on the plane (origin, normal, x) turned right-handed "
          "about the axis through axis_point along axis_direction in the plane by degrees (0 < degrees <= 360)");
    m.def("_SkewRevolvedSolid", [](const Face &profile, const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x,
                                   const std::array<double, 3> &axisPoint, const std::array<double, 3> &axisDirection, double degrees) {
        return RevolvedSolid(profile, AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), Axis{Pnt3(axisPoint), Vec3(axisDirection)}, degrees, false, "RevolvedSolid");
    }, py::arg("profile"), py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("axis_point"), py::arg("axis_direction"), py::arg("degrees"),
          "_SkewRevolvedSolid(profile: Face, origin: Point3, normal: Point3, x: Point3, axis_point: Point3, axis_direction: Point3, degrees: float) -> "
          "_Shape3d\n\ntest hook: px3's own solid of a face on the plane (origin, normal, x) turned right-handed by degrees about a 3D axis, off the "
          "plane or in it");
    m.def("_SolidMoved", [](const Shape3d &s, const std::array<double, 3> &by) { return s.Translated(Vec3(by)); }, py::arg("shape"), py::arg("by"),
          "_SolidMoved(shape: _Shape3d, by: Point3) -> _Shape3d\n\ntest hook: the shape moved");
    m.def("_SolidTurned", [](const Shape3d &s, const std::array<double, 3> &point, const std::array<double, 3> &direction, double degrees) {
        return s.Rotated(Axis{Pnt3(point), Vec3(direction)}, degrees);
    }, py::arg("shape"), py::arg("point"), py::arg("direction"), py::arg("degrees"),
          "_SolidTurned(shape: _Shape3d, point: Point3, direction: Point3, degrees: float) -> _Shape3d\n\n"
          "test hook: the shape turned about the axis through point along direction");
    m.def("_SolidOut", [](const Shape3d &s, const std::vector<double> &fractions) {
        py::dict out;
        py::list volumes;
        for (uint32_t k = 0; k < (uint32_t)s.Solids().size(); ++k) {
            const std::optional<double> v = s.SolidVolume(k);
            volumes.append(v ? py::cast(*v) : py::none());
        }
        out["counts"] = py::make_tuple(s.Vertices().size(), s.Edges().size(), s.Faces().size(), s.Shells().size(), s.Solids().size());
        out["problems"] = s.Check();
        out["volumes"] = volumes;
        out["shape"] = ShapeOut(s, fractions);
        py::list inner;
        for (const Face3d &f : s.Faces())
            inner.append(py::make_tuple(f.InnerEdges3d(), f.InnerVertices()));
        out["inner"] = inner;
        return out;
    }, py::arg("shape"), py::arg("fractions") = std::vector<double>{},
          "_SolidOut(shape: _Shape3d, fractions: list[float] = []) -> dict\n\n"
          "test hook: {counts: (vertices, edges, faces, shells, solids), problems: Check's, volumes: per solid, shape: as "
          "_CylinderShape returns it, inner: per face its inner edges and vertices}");
    m.def("_SolidFillet", [](const Shape3d &s, const std::vector<uint32_t> &edges, double radius) { return Filleted(s, edges, radius); }, py::arg("shape"),
          py::arg("edges"), py::arg("radius"), "_SolidFillet(shape: _Shape3d, edges: list[int], radius: float) -> _Shape3d\n\ntest hook: the own fillet of own edges");
    m.def("_RecognisesPlainKinds", [](bool on) { ssi::RecognisesPlainKinds() = on; }, py::arg("on"),
          "_RecognisesPlainKinds(on: bool) -> None\n\ntest hook: off, a fillet's ball keeps a flat or round B-spline face as a B-spline face");
    m.def("_MitresSingleChains", [](bool on) { MitresSingleChains() = on; }, py::arg("on"),
          "_MitresSingleChains(on: bool) -> None\n\ntest hook: on, two rounded edges meeting at an angle mitred as two tangent chains of several faces are");
    m.def("_ChamfersByBorders", [](bool on) { ChamfersByBorders() = on; }, py::arg("on"),
          "_ChamfersByBorders(on: bool) -> None\n\ntest hook: on, every chamfer by its borders along the edge, a plane or a cone too");
    m.def("_SolidWithVertices", [](const Shape3d &s, uint32_t edge, const std::vector<double> &fractions) {
        std::vector<std::pair<uint32_t, Vector3>> through;
        for (const double t : fractions)
            through.push_back({edge, std::visit([&](const auto &c) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, s.Edges()[edge].curve)});
        Shape3dBuilder builder(s, "_SolidWithVertices");
        builder.SplitEdges(through);
        return builder.Build();
    }, py::arg("shape"), py::arg("edge"), py::arg("fractions"),
          "_SolidWithVertices(shape: _Shape3d, edge: int, fractions: list[float]) -> _Shape3d\n\ntest hook: the edge split by vertices at the fractions");
    m.def("_SolidSetback", [](const Shape3d &s, const std::vector<uint32_t> &edges, double radius, const std::map<uint32_t, std::map<uint32_t, double>> &setbacks) {
        return Filleted(s, edges, radius, setbacks);
    }, py::arg("shape"), py::arg("edges"), py::arg("radius"), py::arg("setbacks"),
          "_SolidSetback(shape: _Shape3d, edges: list[int], radius: float, setbacks: dict[int, dict[int, float]]) -> _Shape3d\n\n"
          "test hook: the own fillet with setbacks: per vertex, per edge ending there, the distance along the edge");
    m.def("_SolidChamfer", [](const Shape3d &s, const std::vector<uint32_t> &edges, double d, double d2) { return Chamfered(s, edges, d, d2); }, py::arg("shape"),
          py::arg("edges"), py::arg("d"), py::arg("d2"), "_SolidChamfer(shape: _Shape3d, edges: list[int], d: float, d2: float) -> _Shape3d\n\ntest hook: the own chamfer of own edges");
    m.def("_SolidOcc", [](const Shape3d &s) { return TypedShape(OccShapeOf(s)); }, py::arg("shape"),
          "_SolidOcc(shape: _Shape3d) -> TopoDS_Shape\n\ntest hook: the shape exported to OCC");
    // px3's own part to netgen: its properties in netgen's table, its lists' order kept; kind -1 the whole part, else the
    // solid, face, edge or vertex index
    // the part's export made once and kept with the part until it changes (`Part3d::ExportCache`): each element's export
    // picks from it
    m.def("_OwnOcc", [](const Part3d &part, int kind, uint32_t index) {
        struct Export {
            Shape3 s;
            TopoDS_Shape whole;
        };
        std::shared_ptr<const void> &cache = part.ExportCache();
        if (!cache) {
            Shape3 made = Shape3Of(part.Shape());
            const TopoDS_Shape whole = made.Exported();
            cache = std::make_shared<const Export>(Export{std::move(made), whole});
        }
        const Export &kept = *std::static_pointer_cast<const Export>(cache);
        const Shape3 &s = kept.s;
        const TopoDS_Shape &whole = kept.whole;
        if (kind < 0)
            return TypedShape(whole);
        constexpr TopAbs_ShapeEnum kinds[] = {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX};
        if (s.Count(kinds[kind]) != (int)part.Count((Kind3d)kind))
            throw std::runtime_error("ToOCCShape: the export lists " + std::to_string(s.Count(kinds[kind])) + " of this kind, the part " +
                                     std::to_string(part.Count((Kind3d)kind)));
        return TypedShape(s.SubShape(kinds[kind], (int)index));
    }, py::arg("part"), py::arg("kind"), py::arg("index"),
          "_OwnOcc(part: object, kind: int, index: int) -> TopoDS_Shape\n\nfor px3's own parts: the part or one of its "
          "elements as netgen's shape");
    m.def("_FromOccShape", [](const py::object &shape, const std::string &scope) { return Part3d(Shape3dOf(Shape3(ShapeArg(shape, "px3"))), scope); },
          py::arg("shape"), py::arg("scope"),
          "_FromOccShape(shape: object, scope: str) -> object\n\nnetgen's shape as a part of px3's own kernel, its elements numbered under scope");
    m.def("_SolidOf", [](const Shape3 &s) { return Shape3dOf(s); }, py::arg("shape"),
          "_SolidOf(shape: px3.Shape) -> _Shape3d\n\ntest hook: a px3 shape read into the own model");
    m.def("_OwnBoolean", [](const Shape3d &a, const Shape3d &b, const std::string &op) -> py::object {
        try {
            return py::cast(op == "+" ? Unite(a, b) : op == "*" ? Intersect(a, b) : op == "g" ? Glue(a, b) : Subtract(a, b));
        } catch (const std::invalid_argument &e) {
            return py::str(e.what());
        }
    }, py::arg("a"), py::arg("b"), py::arg("op"),
          "_OwnBoolean(a: _Shape3d, b: _Shape3d, op: str) -> _Shape3d | str\n\ntest hook: the own Boolean alone (+, *, -, g), "
          "its refusal's message where it refuses");
    // each face's picture of the edge at samples + 1 fractions against the edge's own curve (the nearest point near the
    // same fraction) and against the faces' equations (|F| / |grad F|, not a number for a B-spline face)
    m.def("_PictureCourse", [](const Shape3d &s, uint32_t edge, int samples) {
        const Edge3d &e = s.Edges()[edge];
        const auto pieces = [](const Edge &x) -> int {
            if (const Spline *sp = std::get_if<Spline>(&x)) {
                const Curve<double, Vertex> c = sp->Segment();
                std::vector<double> k;
                for (double u : c.knots)
                    if (u >= c.First() && u <= c.Last() && (k.empty() || u != k.back()))
                        k.push_back(u);
                return (int)k.size() - 1;
            }
            return 1;
        };
        const auto offSurface = [](const SurfaceMap &map, const Vector3 &x) {
            try {
                const ssi::Implicit f = ssi::ImplicitOf(map, x);
                return std::abs(f.value) / Norm(f.gradient);
            } catch (const std::exception &) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        };
        const auto crossing = [&](const Vector3 &x) {
            try {
                const ssi::Implicit fa = ssi::ImplicitOf(s.Faces()[e.faces[0]].Map(), x), fb = ssi::ImplicitOf(s.Faces()[e.faces.back()].Map(), x);
                return Norm(Cross(fa.gradient, fb.gradient)) / (Norm(fa.gradient) * Norm(fb.gradient));
            } catch (const std::exception &) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        };
        py::dict out;
        out["faces"] = e.faces;
        py::list pics;
        std::visit([&](const auto &c) {
            if constexpr (!std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>) {
                const Edge course = c.curve;
                out["edge_pieces"] = pieces(course);
                const auto onEdge = [&](double t) { return ToXYZ(c.map, ExactPointAtFraction(course, t)); };
                for (const uint32_t f : e.faces) {
                    std::vector<Edge> pictures = s.Faces()[f].Domain().Edges().Edges();
                    pictures.insert(pictures.end(), s.Faces()[f].Inner().begin(), s.Faces()[f].Inner().end());
                    for (const Edge &p : pictures) {
                        const Properties &props = PropsOf(p);
                        if (!props || !props->edge3d || *props->edge3d != edge)
                            continue;
                        const auto at = [&](double t) { return ToXYZ(s.Faces()[f].Map(), ExactPointAtFraction(p, t)); };
                        const bool isAlong = Norm(at(0.0) - onEdge(0.0)) <= Norm(at(1.0) - onEdge(0.0));
                        py::list rows;
                        for (int k = 0; k <= samples; ++k) {
                            const double t = (double)k / samples, g = isAlong ? t : 1.0 - t;
                            const Vector3 x = at(t), y = onEdge(g);
                            const auto off = [&](double u) { return Norm(onEdge(u) - x); };
                            const double near = off(LeastAt(std::max(g - 2.0 / samples, 0.0), std::min(g + 2.0 / samples, 1.0), off));
                            py::list ps, es;
                            for (const uint32_t g2 : e.faces) {
                                ps.append(offSurface(s.Faces()[g2].Map(), x));
                                es.append(offSurface(s.Faces()[g2].Map(), y));
                            }
                            rows.append(py::make_tuple(t, near, ps, es, crossing(y)));
                        }
                        py::dict d;
                        d["face"] = f;
                        d["kind"] = p.index();
                        d["pieces"] = pieces(p);
                        d["is_creator"] = ExactPointAtFraction(p, 0.5) == ExactPointAtFraction(course, 0.5) && ToXYZ(s.Faces()[f].Map(), ExactPointAtFraction(p, 0.5)) == onEdge(0.5);
                        d["rows"] = rows;
                        pics.append(d);
                    }
                }
            }
        }, e.curve);
        out["pictures"] = pics;
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("samples"),
          "_PictureCourse(shape: _Shape3d, edge: int, samples: int) -> dict\n\ntest hook: {faces, edge_pieces: the edge's spline "
          "pieces, pictures: per face {face, kind, pieces, is_creator, rows: (fraction, off the edge, off each face's surface, the edge's "
          "point off each face's surface, the sine of the faces' angle there)}}");
    m.def("_SolidBoolean", [](const Shape3d &a, const Shape3d &b, const std::string &op) {
        py::dict out, occ;
        try {
            const Shape3d s = op == "+" ? Unite(a, b) : op == "*" ? Intersect(a, b) : op == "g" ? Glue(a, b) : Subtract(a, b);
            out["refused"] = py::none();
            out["result"] = s;
        } catch (const std::invalid_argument &e) {
            out["refused"] = py::str(e.what());
            out["result"] = py::none();
        }
        const TopoDS_Shape oa = OccShapeOf(a), ob = OccShapeOf(b);
        TopoDS_Shape result;
        bool isDone = false;
        if (op == "+" || op == "g") {
            BRepAlgoAPI_Fuse f(oa, ob);
            isDone = f.IsDone();
            result = isDone ? f.Shape() : TopoDS_Shape();
        } else if (op == "*") {
            BRepAlgoAPI_Common f(oa, ob);
            isDone = f.IsDone();
            result = isDone ? f.Shape() : TopoDS_Shape();
        } else {
            BRepAlgoAPI_Cut f(oa, ob);
            isDone = f.IsDone();
            result = isDone ? f.Shape() : TopoDS_Shape();
        }
        if (isDone) {
            GProp_GProps adaptive;
            BRepGProp::VolumeProperties(result, adaptive, 1e-10);
            occ["volume"] = adaptive.Mass();
            occ["valid"] = BRepCheck_Analyzer(result).IsValid();
        } else {
            occ["volume"] = py::none();
            occ["valid"] = false;
        }
        out["occ"] = occ;
        return out;
    }, py::arg("a"), py::arg("b"), py::arg("op"),
          "_SolidBoolean(a: _Shape3d, b: _Shape3d, op: str) -> dict\n\n"
          "test hook: px3's own Boolean of two of its own shapes (op: '+' unite, '*' intersect, '-' subtract, 'g' glue) and "
          "OCC's Boolean of the two exported: {refused, result: the _Shape3d or None, occ: {volume: by the adaptive rule "
          "(1e-10), valid: OCC's checker}}");
    m.def("_RollingBall", [](const TopoDS_Shape &shape, uint32_t edge, double radius, int samples, const TopoDS_Shape &filleted) {
        const Shape3d s = Shape3dOf(shape);
        const ssi::EdgeBall at = ssi::RollingBallAt(s, edge, radius);
        const SurfaceMap &mapA = s.Faces()[at.a].Map(), &mapB = s.Faces()[at.b].Map();
        const auto onEdge = [&](double t) {
            return std::visit([&](const auto &c) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, s.Edges()[edge].curve);
        };
        const auto offSurface = [](const SurfaceMap &map, const Vector3 &x) {
            const ssi::Implicit f = ssi::ImplicitOf(map, x);
            return std::abs(f.value) / Norm(f.gradient);
        };
        double onA = 0.0, onB = 0.0, reach = 0.0, tangent = 0.0, equation = 0.0, slope = 0.0, centre = 0.0;
        double fromOcc = 0.0;
        int unsolved = 0, offOcc = 0;
        py::list points;
        for (int k = 0; k < samples; ++k) {
            const double t = ((double)k + 0.5) / (double)samples;
            const Vector3 p = onEdge(t);
            const std::optional<ssi::CutPoint> c = at.ball.CentreNear(p, onEdge(t + 0.25 / (double)samples) - p);
            if (!c) {
                ++unsolved;
                continue;
            }
            const Vector3 a = at.ball.OnA(c->x), b = at.ball.OnB(c->x), x = at.ball.PointAt(c->x, 0.5 * at.ball.Opening(c->x));
            onA = std::max(onA, offSurface(mapA, a));
            onB = std::max(onB, offSurface(mapB, b));
            reach = std::max({reach, std::abs(Norm(a - c->x) - radius), std::abs(Norm(b - c->x) - radius)});
            tangent = std::max({tangent, Norm(Cross(Normalized(a - c->x), Normal(mapA, ToUV(mapA, a)))), Norm(Cross(Normalized(b - c->x), Normal(mapB, ToUV(mapB, b))))});
            const std::optional<ssi::Implicit> f = at.ball.EquationAt(x, c->x + c->tangent * (0.1 * radius));
            const std::optional<ssi::CutPoint> back = at.ball.CentreOf(x, c->x + c->tangent * (0.1 * radius));
            if (!f || !back)
                ++unsolved;
            else {
                equation = std::max(equation, std::abs(f->value) / (2.0 * radius));
                slope = std::max(slope, Norm(Cross(Normalized(f->gradient), Normalized(x - c->x))));
                centre = std::max(centre, Norm(back->x - c->x));
            }
            std::string state = "none";
            if (!filleted.IsNull()) {
                BRepClass3d_SolidClassifier classifier(filleted, gp_Pnt(x.x, x.y, x.z), 1e-7);
                state = classifier.State() == TopAbs_ON ? "boundary" : classifier.State() == TopAbs_IN ? "inside" : classifier.State() == TopAbs_OUT ? "outside" : "unknown";
                if (state != "boundary")
                    ++offOcc;
                const BRepExtrema_DistShapeShape distance(BRepBuilderAPI_MakeVertex(gp_Pnt(x.x, x.y, x.z)).Vertex(), TopExp_Explorer(filleted, TopAbs_SHELL).Current());
                if (distance.IsDone())
                    fromOcc = std::max(fromOcc, distance.Value());
            }
            points.append(py::make_tuple(Tuple3(p), Tuple3(c->x), Tuple3(a), Tuple3(b), Tuple3(x), at.ball.Opening(c->x), state));
        }
        py::dict worst, out;
        worst["contact off A"] = onA;
        worst["contact off B"] = onB;
        worst["centre to contact less r"] = reach;
        worst["not along the normal"] = tangent;
        worst["equation at the mid point"] = equation;
        worst["gradient off the radius"] = slope;
        worst["centre found again"] = centre;
        out["outer"] = at.isOuter;
        out["faces"] = py::make_tuple(at.a, at.b);
        out["worst"] = worst;
        out["unsolved"] = unsolved;
        out["off occ"] = offOcc;
        out["from occ"] = fromOcc;
        out["points"] = points;
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"), py::arg("samples") = 9, py::arg("filleted") = TopoDS_Shape(),
          "_RollingBall(shape: TopoDS_Shape, edge: int, radius: float, samples: int = 9, filleted: TopoDS_Shape = None) -> dict\n\n"
          "test hook: the ball of the radius rolling along an edge of the shape's own B-rep: {outer: the edge is an outer one, "
          "faces: its two faces, worst: the largest deviations over the samples (the contact points off their faces, the "
          "centre's distance to them less the radius, the contact directions off the faces' normals, the ball surface's "
          "equation and its gradient at the mid point of the arc, the centre found again from that point), unsolved, off occ: "
          "the mid points OCC's classifier does not put on the filleted solid's boundary (tolerance 1e-7), from occ: their largest "
          "distance from the filleted solid's outer shell, points: [(on the "
          "edge, centre, contact on a, contact on b, mid point of the arc, opening angle, OCC's state)]}");
    m.def("_RollingBallSurface", [](const TopoDS_Shape &shape, uint32_t edge, double radius, int pieces, int samples, const TopoDS_Shape &filleted) {
        const Shape3d s = Shape3dOf(shape);
        const ssi::EdgeBall at = ssi::RollingBallAt(s, edge, radius);
        const auto surface = std::make_shared<const ssi::RollingBallSurface>(ssi::RollingBallSurfaceAlong(s, edge, radius, pieces));
        const SurfaceMap map = RollingBallMap{surface};
        const SurfaceMap &mapA = s.Faces()[at.a].Map(), &mapB = s.Faces()[at.b].Map();
        const auto offSurface = [](const SurfaceMap &of, const Vector3 &x) {
            const ssi::Implicit f = ssi::ImplicitOf(of, x);
            return std::abs(f.value) / Norm(f.gradient);
        };
        const double length = surface->Length(), across = surface->Across();
        double onBall = 0.0, back = 0.0, onA = 0.0, onB = 0.0, slope = 0.0, inPlane = 0.0, alongU = 0.0, alongV = 0.0, alongT = 0.0, fromOcc = 0.0, area = 0.0;
        py::list points;
        for (int i = 0; i < samples; ++i)
            for (int j = 0; j <= 4; ++j) {
                const Vertex uv{length * ((double)i + 0.37) / (double)samples, across * (double)j / 4.0};
                const Vector3 x = ToXYZ(map, uv), n = Normal(map, uv);
                const ssi::Implicit f = ssi::ImplicitOf(map, x);
                const SurfacePartials p = Partials(map, uv);
                const Vertex again = ToUV(map, x);
                onBall = std::max(onBall, std::abs(f.value) / (2.0 * radius));
                slope = std::max(slope, Norm(Cross(Normalized(f.gradient), n)));
                back = std::max(back, Norm(again - uv));
                inPlane = std::max({inPlane, std::abs(Dot(n, p.u)) / Norm(p.u), std::abs(Dot(n, p.v)) / Norm(p.v)});
                const double h = 1e-5 * length, k = 1e-5 * across;
                alongU = std::max(alongU, Norm((ToXYZ(map, {uv.x + h, uv.y}) - ToXYZ(map, {uv.x - h, uv.y})) * (0.5 / h) - p.u) / Norm(p.u));
                if (j > 0 && j < 4)
                    alongV = std::max(alongV, Norm((ToXYZ(map, {uv.x, uv.y + k}) - ToXYZ(map, {uv.x, uv.y - k})) * (0.5 / k) - p.v) / Norm(p.v));
                const Vector3 t = Normalized(p.u * 0.6 + p.v * 0.8 + n * 0.3);
                const double e = 1e-4 * radius;
                const auto second = [&](const Vector3 &at) { return Dot(t, ssi::ImplicitOf(map, at).hessian.Times(t)); };
                alongT = std::max(alongT, std::abs((second(x + t * e) - second(x - t * e)) * (0.5 / e) - surface->ThirdAlong(x, t)) * radius);
                if (j == 0)
                    onA = std::max(onA, offSurface(mapA, x));
                if (j == 4)
                    onB = std::max(onB, offSurface(mapB, x));
                area += AreaElement(map, uv);
                if (!filleted.IsNull() && j > 0 && j < 4) {
                    const BRepExtrema_DistShapeShape distance(BRepBuilderAPI_MakeVertex(gp_Pnt(x.x, x.y, x.z)).Vertex(), TopExp_Explorer(filleted, TopAbs_SHELL).Current());
                    if (distance.IsDone())
                        fromOcc = std::max(fromOcc, distance.Value());
                }
                points.append(Tuple3(x));
            }
        py::dict worst, out;
        worst["off the ball"] = onBall;
        worst["gradient off the normal"] = slope;
        worst["(u, v) found again"] = back;
        worst["normal off the partials"] = inPlane;
        worst["v = 0 off face a"] = onA;
        worst["v = across off face b"] = onB;
        out["worst"] = worst;
        out["partial along u against differences"] = alongU;
        out["partial along v against differences"] = alongV;
        out["third along a direction against differences"] = alongT;
        out["from occ"] = fromOcc;
        out["length"] = length;
        out["across"] = across;
        out["slack"] = surface->Slack();
        out["closed"] = surface->IsClosed();
        out["outer"] = at.isOuter;
        out["mean area element"] = area / (double)(5 * samples);
        out["points"] = points;
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"), py::arg("pieces") = 16, py::arg("samples") = 9, py::arg("filleted") = TopoDS_Shape(),
          "_RollingBallSurface(shape: TopoDS_Shape, edge: int, radius: float, pieces: int = 16, samples: int = 9, filleted: TopoDS_Shape = "
          "None) -> dict\n\n"
          "test hook: the rolling ball's surface along an edge of the shape's own B-rep as a surface kind of the kernel, sampled "
          "on a grid of its (u, v): {worst: the largest deviations (its points off the ball's equation, the equation's gradient "
          "off the normal, a point's (u, v) found again, the normal off the first partials, the line v = 0 off the first face, "
          "v = across off the second), the first partials against central differences (relative), from occ: the inner grid "
          "points' largest distance from the filleted solid's shell, length, across, slack: the guide's largest distance from "
          "the centre line, closed, outer, mean area element, points}");
    m.def("_BSplineSurfaceCheck", [](const TopoDS_Shape &shape, int samples) {
        const TopoDS_Face face = TopoDS::Face(TopExp_Explorer(shape, TopAbs_FACE).Current());
        double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
        BRepTools::UVBounds(face, u0, u1, v0, v1);
        const Handle(Geom_Surface) occ = BRep_Tool::Surface(face);
        const Handle(Geom_Surface) source = occ->IsKind(STANDARD_TYPE(Geom_SurfaceOfLinearExtrusion))
                                                ? Handle(Geom_Surface)(new Geom_RectangularTrimmedSurface(occ, v0, v1, Standard_False))
                                                : occ;
        py::dict out;
        BSplineMap map;
        try {
            map = BSplineMapOf(source);
        } catch (const std::invalid_argument &e) {
            out["refused"] = std::string(e.what());
            return out;
        } catch (const Standard_Failure &e) {
            out["refused"] = std::string("OCC: ") + e.GetMessageString();
            return out;
        }
        out["refused"] = py::none();
        const BBox3 box = map.Box();
        const double size = Norm(box.hi - box.lo), su = map.uScale, sv = map.vScale;
        const double step = std::min(su * (u1 - u0), sv * (v1 - v0)) / (double)(samples - 1), h = 1e-4 * size;
        std::vector<Vertex> shifts{{0.0, 0.0}};
        for (const Affine2 &seam : map.Seams()) {
            shifts.push_back(seam.t);
            shifts.push_back(Vertex{0.0, 0.0} - seam.t);
        }
        const auto vectorOf = [](const gp_XYZ &q) { return Vector3{q.X(), q.Y(), q.Z()}; };
        const auto miss = [](const Vector3 &difference, const Vector3 &exact, double scale) { return Norm(difference - exact) / std::max(Norm(exact), scale); };
        double ub0 = 0.0, ub1 = 0.0, vb0 = 0.0, vb1 = 0.0;
        occ->Bounds(ub0, ub1, vb0, vb1);
        double xyz = 0.0, onto = 0.0, normal = 0.0, back = 0.0, first = 0.0, second = 0.0, third = 0.0, stretch = 0.0;
        py::list points;
        for (int i = 0; i < samples; ++i)
            for (int j = 0; j < samples; ++j) {
                const double U = u0 + (u1 - u0) * (double)i / (double)(samples - 1), V = v0 + (v1 - v0) * (double)j / (double)(samples - 1);
                const Vertex uv{su * U, sv * V};
                const Vector3 x = map.ToXYZ(uv);
                xyz = std::max(xyz, Norm(x - vectorOf(occ->Value(U, V).XYZ())));
                points.append(Tuple3(x));
                GeomAPI_ProjectPointOnSurf projection(gp_Pnt(x.x, x.y, x.z), occ, std::max(ub0, u0 - (u1 - u0)), std::min(ub1, u1 + (u1 - u0)),
                                                      std::max(vb0, v0 - (v1 - v0)), std::min(vb1, v1 + (v1 - v0)));
                if (projection.NbPoints() > 0) {
                    double a = 0.0, b = 0.0;
                    projection.LowerDistanceParameters(a, b);
                    for (int k = 0; k < 8; ++k) {
                        gp_Pnt q;
                        gp_Vec du, dv, duu, dvv, duv;
                        occ->D2(a, b, q, du, dv, duu, dvv, duv);
                        const Vector3 r = vectorOf(q.XYZ()) - x, su1 = vectorOf(du.XYZ()), sv1 = vectorOf(dv.XYZ());
                        const double f = Dot(r, su1), g = Dot(r, sv1);
                        const double e = Dot(su1, su1) + Dot(r, vectorOf(duu.XYZ())), c = Dot(su1, sv1) + Dot(r, vectorOf(duv.XYZ())),
                                     w = Dot(sv1, sv1) + Dot(r, vectorOf(dvv.XYZ()));
                        const double det = e * w - c * c;
                        a -= (w * f - c * g) / det;
                        b -= (e * g - c * f) / det;
                    }
                    onto = std::max(onto, Norm(vectorOf(occ->Value(a, b).XYZ()) - x));
                }
                GeomLProp_SLProps props(occ, U, V, 1, 1e-12);
                if (props.IsNormalDefined()) {
                    const Vector3 n = map.Normal(uv), o = vectorOf(props.Normal().XYZ());
                    normal = std::max(normal, std::atan2(Norm(Cross(n, o)), std::abs(Dot(n, o))));
                }
                const Vertex again = map.ToUV(x);
                double nearest = std::numeric_limits<double>::infinity();
                for (const Vertex &shift : shifts)
                    nearest = std::min(nearest, Norm(again - uv - shift));
                back = std::max(back, nearest / step);
                const Vertex at{su * (u0 + (u1 - u0) * ((double)i + 0.37) / (double)samples), sv * (v0 + (v1 - v0) * ((double)j + 0.37) / (double)samples)};
                const SurfacePartials p = map.Partials(at);
                const auto point = [&](double du, double dv) { return map.ToXYZ({at.x + du, at.y + dv}); };
                const Vector3 o = point(0.0, 0.0);
                first = std::max({first, miss((point(h, 0.0) - point(-h, 0.0)) / (2.0 * h), p.u, 1.0), miss((point(0.0, h) - point(0.0, -h)) / (2.0 * h), p.v, 1.0)});
                second = std::max({second, miss((point(h, 0.0) - o * 2.0 + point(-h, 0.0)) / (h * h), p.uu, 1.0 / size),
                                   miss((point(h, h) - point(h, -h) - point(-h, h) + point(-h, -h)) / (4.0 * h * h), p.uv, 1.0 / size),
                                   miss((point(0.0, h) - o * 2.0 + point(0.0, -h)) / (h * h), p.vv, 1.0 / size)});
                const SurfacePartials pu = map.Partials({at.x + h, at.y}), qu = map.Partials({at.x - h, at.y});
                const SurfacePartials pv = map.Partials({at.x, at.y + h}), qv = map.Partials({at.x, at.y - h});
                const double scale = 1.0 / (size * size);
                third = std::max({third, miss((pu.uu - qu.uu) / (2.0 * h), p.uuu, scale), miss((pv.uu - qv.uu) / (2.0 * h), p.uuv, scale),
                                  miss((pu.vv - qu.vv) / (2.0 * h), p.uvv, scale), miss((pv.vv - qv.vv) / (2.0 * h), p.vvv, scale)});
                const double e = Dot(p.u, p.u), f = Dot(p.u, p.v), g = Dot(p.v, p.v);
                stretch = std::max(stretch, std::sqrt(0.5 * (e + g) + std::sqrt(0.25 * (e - g) * (e - g) + f * f)));
            }
        static constexpr std::array<double, 5> gx{0.14887433898163121, 0.43339539412924719, 0.67940956829902441, 0.86506336668898451, 0.97390652851717172};
        static constexpr std::array<double, 5> gw{0.29552422471475287, 0.26926671930999636, 0.21908636251598204, 0.14945134915058059, 0.066671344308688138};
        const auto nodesOf = [&](const std::vector<double> &knots, double a, double b) {
            std::vector<double> breaks{a};
            for (double k : knots)
                if (k > breaks.back() && k < b)
                    breaks.push_back(k);
            breaks.push_back(b);
            std::vector<std::pair<double, double>> nodes;
            for (size_t k = 0; k + 1 < breaks.size(); ++k)
                for (int piece = 0; piece < 4; ++piece) {
                    const double lo = breaks[k] + (breaks[k + 1] - breaks[k]) * piece / 4.0, hi = breaks[k] + (breaks[k + 1] - breaks[k]) * (piece + 1) / 4.0;
                    const double mid = 0.5 * (lo + hi), half = 0.5 * (hi - lo);
                    for (size_t g = 0; g < gx.size(); ++g) {
                        nodes.push_back({mid - half * gx[g], half * gw[g]});
                        nodes.push_back({mid + half * gx[g], half * gw[g]});
                    }
                }
            return nodes;
        };
        double area = 0.0;
        const std::vector<std::pair<double, double>> uNodes = nodesOf(map.uKnots, u0, u1), vNodes = nodesOf(map.vKnots, v0, v1);
        for (const auto &[U, wu] : uNodes)
            for (const auto &[V, wv] : vNodes)
                area += map.AreaElement({su * U, sv * V}) * su * sv * wu * wv;
        GProp_GProps occArea;
        BRepGProp::SurfaceProperties(face, occArea, 1e-12);
        const Vertex middle{su * 0.5 * (u0 + u1), sv * 0.5 * (v0 + v1)};
        py::list seams;
        for (const Affine2 &seam : map.Seams())
            seams.append(py::make_tuple(seam.t.x, seam.t.y));
        out["xyz"] = xyz / size;
        out["onto"] = onto / size;
        out["normal"] = normal;
        out["back"] = back;
        out["partials"] = std::max(first, second);
        out["first"] = first;
        out["second"] = second;
        out["third"] = third;
        out["stretch"] = stretch;
        out["su"] = su;
        out["sv"] = sv;
        out["area"] = std::abs(area - occArea.Mass()) / occArea.Mass();
        out["our area"] = area;
        out["occ area"] = occArea.Mass();
        out["size"] = size;
        out["seams"] = seams;
        out["closed"] = py::make_tuple(map.isUClosed, map.isVClosed);
        out["degrees"] = py::make_tuple(map.uDegree, map.vDegree);
        out["poles"] = py::make_tuple(map.UCount(), map.VCount());
        out["rational"] = !map.weights.empty();
        out["vdir"] = Tuple3(Normalized(map.Partials(middle).v));
        out["kind"] = std::string(occ->DynamicType()->Name());
        out["points"] = points;
        return out;
    }, py::arg("face"), py::arg("samples") = 9,
          "_BSplineSurfaceCheck(face: TopoDS_Shape, samples: int = 9) -> dict\n\n"
          "test hook: the face's surface converted to the own B-spline kind and checked on a samples x samples "
          "grid of its parameter range against OCC: {xyz: our point's largest distance from OCC's at the same (U, V), onto: from "
          "OCC's surface, both relative to the poles' box, normal: the largest angle to OCC's (sign ignored), back: (u, v) "
          "found again, in grid steps, partials: the first and second partials' largest relative miss of central differences "
          "(first, second, third likewise), stretch: the Jacobian's largest singular value, su, sv, area: our area's relative "
          "miss of OCC's, seams, closed, points: ours on the grid, refused: the reason or None}");
    const auto reportOf = [](const TopoDS_Shape &shape, const auto &make) {
        const Shape3d s = Shape3dOf(shape);
        py::dict out;
        py::list volumes, problems, kinds;
        try {
            const Shape3d filleted = make(s);
            py::list areas;
            for (const Face3d &f : filleted.Faces())
                areas.append(f.Area());
            out["areas"] = areas;
            for (uint32_t k = 0; k < (uint32_t)filleted.Solids().size(); ++k) {
                const std::optional<double> v = filleted.SolidVolume(k);
                volumes.append(v ? py::object(py::float_(*v)) : py::object(py::none()));
            }
            for (const std::string &problem : filleted.Check())
                problems.append(problem);
            for (const Face3d &f : filleted.Faces())
                kinds.append((int)f.Map().index());
            out["refused"] = py::none();
            py::list open;
            for (const Edge3d &e : filleted.Edges())
                if (e.faces.size() != 2)
                    open.append(py::make_tuple(Tuple3(filleted.Vertices()[e.start].point), Tuple3(filleted.Vertices()[e.end].point), e.faces));
            out["open"] = open;
            out["faces"] = filleted.Faces().size();
            py::list pictures;
            for (const Face3d &f : filleted.Faces()) {
                const Wire &w = f.Domain().Edges();
                py::list open;
                for (const auto &[k, isEnd] : w.OpenEnds()) {
                    const Edge &e = w.Edges()[k];
                    const Vertex at = isEnd ? EndOf(e) : StartOf(e);
                    open.append(py::make_tuple(k, isEnd, at.x, at.y));
                }
                py::list ends;
                for (const Edge &e : w.Edges())
                    ends.append(py::make_tuple(e.index(), StartOf(e).x, StartOf(e).y, EndOf(e).x, EndOf(e).y));
                pictures.append(py::make_tuple(w.Edges().size(), f.Domain().Outer().Size(), open, ends, (double)w.Tol()));
            }
            out["pictures"] = pictures;
            py::list uses;
            for (const Shell3d &shell : filleted.Shells())
                for (const auto &[e, u] : filleted.EdgeUses(shell)) {
                    py::list by;
                    for (const auto &[f, along] : u)
                        by.append(py::make_tuple(f, along));
                    uses.append(py::make_tuple(e, by));
                }
            out["uses"] = uses;
            out["edges"] = filleted.Edges().size();
            out["shells"] = filleted.Shells().size();
            out["shape"] = py::none();
            out["export_refused"] = py::none();
            try {
                out["shape"] = TypedShape(OccShapeOf(filleted));
            } catch (const std::exception &e) {
                out["export_refused"] = std::string(e.what());
            }
        } catch (const std::exception &e) {
            out["refused"] = std::string(e.what());
        }
        out["volumes"] = volumes;
        out["problems"] = problems;
        out["kinds"] = kinds;
        return out;
    };
    m.def("_Fillet3d", [reportOf](const TopoDS_Shape &shape, uint32_t edge, double radius) {
        return reportOf(shape, [&](const Shape3d &s) { return Filleted(s, {edge}, radius); });
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"),
          "_Fillet3d(shape: TopoDS_Shape, edge: int, radius: float) -> dict\n\n"
          "test hook: one edge of the shape's own B-rep rounded by the kernel's own fillet: {refused: the reason or None, "
          "volumes: each solid's, problems: its check's, kinds: each face's surface kind (0 plane, 1 cylinder, 2 cone, 3 sphere, "
          "4 torus, 5 fillet face), open: the edges not held by two faces (start, end, faces), faces, edges, shells, shape: the result exported to OCC, None where a face cannot be yet}");
    m.def("_Fillet3dEdges", [reportOf](const TopoDS_Shape &shape, const std::vector<uint32_t> &edges, double radius, bool curvature) {
        return reportOf(shape, [&](const Shape3d &s) { return Filleted(s, edges, radius, Setbacks{}, curvature ? Continuity::Curvature : Continuity::Tangent); });
    },
          py::arg("shape"), py::arg("edges"), py::arg("radius"), py::arg("curvature") = false,
          "_Fillet3dEdges(shape: TopoDS_Shape, edges: list[int], radius: float) -> dict\n\n"
          "test hook: the shape's own B-rep with the edges rounded at once with radius r (each along its tangent chain; where "
          "three meet at a vertex, a corner closed by a piece of the ball touching their three faces); as _Fillet3d");
    // the worst angle between the two faces' normals and the worst gap along every edge, by the pair of the faces' kinds:
    // each picture on the first face sampled, the point found on the second face's pictures (64 steps, then thirds)
    const auto seamsOf = [](const Shape3d &s) {
        std::map<std::string, std::array<double, 2>> worst;
        std::map<std::string, Vector3> worstAt;
        const auto picturesOf = [&](uint32_t f, uint32_t e) {
            std::vector<Edge> out;
            for (const Edge &d : s.Faces()[f].Domain().Edges().Edges())
                if (const Properties &p = PropsOf(d); p && p->edge3d && *p->edge3d == e)
                    out.push_back(d);
            return out;
        };
        for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e) {
            const auto &faces = s.Edges()[e].faces;
            if (faces.size() != 2 || faces[0] == faces[1])
                continue;
            const SurfaceMap &a = s.Faces()[faces[0]].Map(), &b = s.Faces()[faces[1]].Map();
            const std::vector<Edge> on = picturesOf(faces[0], e), across = picturesOf(faces[1], e);
            const int ka = (int)a.index(), kb = (int)b.index();
            std::array<double, 2> &w = worst[std::to_string(std::min(ka, kb)) + "-" + std::to_string(std::max(ka, kb))];
            for (const Edge &d : on)
                for (int i = 1; i < 20; ++i) {
                    const Vertex uv = ExactPointAtFraction(d, i / 20.0);
                    const Vector3 p = ToXYZ(a, uv);
                    const auto gap = [&](const Edge &c, double t) { return Norm(ToXYZ(b, ExactPointAtFraction(c, t)) - p); };
                    double best = std::numeric_limits<double>::infinity();
                    Vertex at{};
                    for (const Edge &c : across) {
                        double t0 = 0.0, d0 = gap(c, 0.0);
                        for (int j = 1; j <= 64; ++j)
                            if (const double dj = gap(c, j / 64.0); dj < d0) {
                                d0 = dj;
                                t0 = j / 64.0;
                            }
                        double lo = std::max(0.0, t0 - 1.0 / 64.0), hi = std::min(1.0, t0 + 1.0 / 64.0);
                        for (int it = 0; it < 90; ++it) {
                            const double m1 = lo + (hi - lo) / 3.0, m2 = hi - (hi - lo) / 3.0;
                            if (gap(c, m1) < gap(c, m2))
                                hi = m2;
                            else
                                lo = m1;
                        }
                        if (const double dd = gap(c, 0.5 * (lo + hi)); dd < best) {
                            best = dd;
                            at = ExactPointAtFraction(c, 0.5 * (lo + hi));
                        }
                    }
                    const Vector3 na = Normal(a, uv), nb = Normal(b, at);
                    if (!std::isfinite(best) || Norm(na) < 1e-12 || Norm(nb) < 1e-12)
                        continue;
                    if (const double angle = std::asin(std::min(1.0, Norm(Cross(Normalized(na), Normalized(nb))))); angle > w[0]) {
                        w[0] = angle;
                        worstAt[std::to_string(std::min(ka, kb)) + "-" + std::to_string(std::max(ka, kb))] = p;
                    }
                    w[1] = std::max(w[1], best);
                }
        }
        py::dict out;
        for (const auto &[key, v] : worst)
            out[py::str(key)] = py::make_tuple(v[0], v[1], Tuple3(worstAt[key]));
        return out;
    };
    m.def("_Fillet3dSetback", [reportOf, seamsOf](const TopoDS_Shape &shape, const std::vector<uint32_t> &edges, double radius, const py::list &setbacks) {
        std::optional<Shape3d> made;
        py::dict out = reportOf(shape, [&](const Shape3d &s) {
            Setbacks given;
            for (const py::handle item : setbacks) {
                const py::tuple pair = item.cast<py::tuple>();
                const std::array<double, 3> p = pair[0].cast<std::array<double, 3>>();
                const Vector3 at{p[0], p[1], p[2]};
                uint32_t v = 0;
                for (uint32_t k = 1; k < (uint32_t)s.Vertices().size(); ++k)
                    if (Norm(s.Vertices()[k].point - at) < Norm(s.Vertices()[v].point - at))
                        v = k;
                if (py::isinstance<py::dict>(pair[1])) {
                    for (const auto &[edge, d] : pair[1].cast<py::dict>())
                        given[v][edge.cast<uint32_t>()] = d.cast<double>();
                    continue;
                }
                for (uint32_t e = 0; e < (uint32_t)s.Edges().size(); ++e)
                    if (s.Edges()[e].start == v || s.Edges()[e].end == v)
                        given[v][e] = pair[1].cast<double>();
            }
            made = Filleted(s, edges, radius, given);
            return *made;
        });
        if (made)
            out["seams"] = seamsOf(*made);
        return out;
    },
          py::arg("shape"), py::arg("edges"), py::arg("radius"), py::arg("setbacks"),
          "_Fillet3dSetback(shape: TopoDS_Shape, edges: list[int], radius: float, setbacks: list[tuple[tuple[float, float, float], float | dict[int, float]]]) -> dict\n\n"
          "test hook: as _Fillet3dEdges, with setbacks: per corner (the vertex nearest the point) one value for every edge there "
          "or a value per edge; the fillets stop that far along their edges from the vertex and a patch closes the corner; seams: per pair of face kinds (\"0-6\") the worst angle between the faces' normals, the worst gap along their edges and where the worst angle is");
    m.def("_Chamfer3dEdges", [reportOf](const TopoDS_Shape &shape, const std::vector<uint32_t> &edges, double d, double d2) {
        return reportOf(shape, [&](const Shape3d &s) { return Chamfered(s, edges, d, d2); });
    },
          py::arg("shape"), py::arg("edges"), py::arg("d"), py::arg("d2"),
          "_Chamfer3dEdges(shape: TopoDS_Shape, edges: list[int], d: float, d2: float) -> dict\n\n"
          "test hook: the shape's own B-rep with the edges chamfered at once, d on each edge's first face and d2 on the other "
          "(each along its tangent chain); as _Fillet3d");
    m.def("_ThickSurface3d", [reportOf](const TopoDS_Shape &shape, double t, double t2, bool isRound) {
        return reportOf(shape, [&](const Shape3d &s) { return ThickSurface(s, t, t2, isRound ? OffsetCorner::Round : OffsetCorner::Sharp); });
    }, py::arg("shape"), py::arg("t"), py::arg("t2") = 0.0, py::arg("round") = false,
          "_ThickSurface3d(shape: TopoDS_Shape, t: float, t2: float = 0.0, round: bool = False) -> dict\n\n"
          "test hook: each open shell of the shape's own B-rep made a solid t thick along its faces' normals and t2 to the "
          "other side; as _Offset3d");
    m.def("_SetbackPatchCheck", [](double r, double s, double share) {
        const std::array<Vector3, 3> axes{Vector3{1.0, 0.0, 0.0}, Vector3{0.0, 1.0, 0.0}, Vector3{0.0, 0.0, 1.0}};
        const auto others = [](size_t k) { return std::array<size_t, 2>{k == 0 ? 1u : 0u, k == 2 ? 1u : 2u}; };
        std::vector<SetbackBorder> border;
        for (const auto &[isArc, k] : std::vector<std::pair<bool, size_t>>{{true, 0}, {false, 1}, {true, 2}, {false, 0}, {true, 1}, {false, 2}}) {
            const auto [a, b] = others(k);
            SetbackBorder c;
            c.isArc = isArc;
            c.normal = axes[k];
            c.weight = std::sqrt(0.5);
            if (isArc) {
                const Vector3 centre = axes[k] * -s + (axes[a] + axes[b]) * -r;
                c.points = {centre + axes[b] * r, centre + (axes[a] + axes[b]) * r, centre + axes[a] * r};
            } else
                c.points = {axes[a] * -s + axes[b] * -r, (axes[a] + axes[b]) * -r, axes[b] * -s + axes[a] * -r};
            if (!border.empty() && Norm(border.back().points[2] - c.points[0]) > 1e-12)
                std::swap(c.points[0], c.points[2]);
            border.push_back(c);
        }
        const Vector3 diagonal = Normalized(Vector3{1.0, 1.0, 1.0});
        const double dr = r * (std::sqrt(3.0) - 1.0), ds = s * (std::sqrt(3.0) - 1.0);
        const SetbackPatch patch = SetbackPatchOf(border, diagonal * -(dr + share * (ds - dr)), diagonal);
        const size_t n = patch.pieces.size();
        double arcSides = 0.0, faceSides = 0.0, spokes = 0.0, area = 0.0;
        for (size_t k = 0; k < n; ++k) {
            const BSplineMap &m = patch.pieces[k], &next = patch.pieces[(k + 1) % n];
            for (int i = 0; i <= 40; ++i) {
                const double t = i / 40.0;
                const Vector3 normal = m.Normal({t * m.uScale, 0.0});
                if (border[k].isArc)
                    arcSides = std::max(arcSides, std::abs(Dot(normal, border[k].normal)));
                else
                    faceSides = std::max(faceSides, Norm(Cross(normal, border[k].normal)));
                const double t2 = std::min(t, 0.999);
                spokes = std::max(spokes, std::asin(std::min(1.0, Norm(Cross(m.Normal({m.uScale, t2 * m.vScale}), next.Normal({t2 * next.uScale, next.vScale}))))));
            }
            for (int i = 0; i < 40; ++i)
                for (int j = 0; j < 40; ++j)
                    area += m.AreaElement({(i + 0.5) / 40.0 * m.uScale, (j + 0.5) / 40.0 * m.vScale}) * m.uScale * m.vScale / 1600.0;
        }
        const Vector3 at = patch.pieces[0].ToXYZ({patch.pieces[0].uScale, patch.pieces[0].vScale});
        py::dict out;
        out["arc_sides"] = arcSides;
        out["face_sides"] = faceSides;
        out["spokes"] = spokes;
        out["area"] = area;
        out["centre_distance"] = Norm(at);
        out["pieces"] = n;
        return out;
    }, py::arg("r"), py::arg("s"), py::arg("share") = 0.21,
          "_SetbackPatchCheck(r: float, s: float, share: float = 0.21) -> dict\n\n"
          "test hook: the setback patch of a box corner (fillets r, setbacks s, the centre at share): the worst angle across "
          "its end arcs, face borders and spokes, its area and its distance from the vertex at the centre");
    m.def("_OwnBallCentre", [](const Shape3d &s, uint32_t edge, double r, const std::array<double, 3> &at, const std::array<double, 3> &direction) {
        const ssi::EdgeBall ball = ssi::RollingBallAt(s, edge, r);
        py::dict out;
        out["towards"] = py::make_tuple(ball.ball.TowardsA(), ball.ball.TowardsB());
        out["kinds"] = py::make_tuple((int)ball.ball.MovedA().index(), (int)ball.ball.MovedB().index());
        const Vector3 x{at[0], at[1], at[2]}, d{direction[0], direction[1], direction[2]};
        for (const auto &[name, map] : {std::pair{"a", &ball.ball.MovedA()}, std::pair{"b", &ball.ball.MovedB()}}) {
            const Vertex uv = ToUV(*map, x);
            out[name] = py::make_tuple(py::make_tuple(uv.x, uv.y), Tuple3(ToXYZ(*map, uv)), Tuple3(Normal(*map, uv)));
        }
        const std::optional<ssi::CutPoint> c = ball.ball.CentreNear(x, d);
        out["centre"] = c ? py::object(Tuple3(c->x)) : py::object(py::none());
        {
            const SurfaceMap &a = ball.ball.A(), &b = ball.ball.B();
            const Vertex ua = ToUV(a, x), ub = ToUV(b, x);
            const Vector3 na = Normalized(Normal(a, ua)), nb = Normalized(Normal(b, ub));
            const double ra = ball.ball.TowardsA() - Dot(x - ToXYZ(a, ua), na), rb = ball.ball.TowardsB() - Dot(x - ToXYZ(b, ub), nb), cc = Dot(na, nb), det = 1.0 - cc * cc;
            out["start"] = Tuple3(x + na * ((ra - cc * rb) / det) + nb * ((rb - cc * ra) / det));
            out["base_normals"] = py::make_tuple(Tuple3(na), Tuple3(nb), Tuple3(ToXYZ(a, ua)), Tuple3(ToXYZ(b, ub)));
        }
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("r"), py::arg("at"), py::arg("direction"),
          "_OwnBallCentre(shape: _Shape3d, edge: int, r: float, at: Point3, direction: Point3) -> dict\n\ntest hook: the edge's "
          "ball: its moves, its moved surfaces' kinds, each one's foot of at ((u, v), point, normal), the centre near at or None");
    m.def("_EdgeTolerances", [](const TopoDS_Shape &shape) {
        TopTools_IndexedMapOfShape edges;
        TopExp::MapShapes(shape, TopAbs_EDGE, edges);
        std::vector<double> out;
        for (int i = 1; i <= edges.Extent(); ++i)
            out.push_back(BRep_Tool::Tolerance(TopoDS::Edge(edges(i))));
        return out;
    }, py::arg("shape"), "_EdgeTolerances(shape: TopoDS_Shape) -> list[float]\n\ntest hook: OCC's stored tolerance of each edge");
    m.def("_OwnRayCrossings", [](const Shape3d &s, uint32_t face, const std::array<double, 3> &origin, const std::array<double, 3> &direction, double far) {
        const BSplineMap &m = std::get<BSplineMap>(s.Faces()[face].Map());
        const Vector3 o{origin[0], origin[1], origin[2]}, d{direction[0], direction[1], direction[2]};
        const auto ray = [&](double t) { return o + d * t; };
        BBox3 reach;
        reach.Grow(o);
        reach.Grow(ray(far));
        const BSplineMap::Crossings found = m.CrossingsOf(ray, 1, 0.0, far, reach);
        py::list out;
        for (const BSplineMap::Crossing &c : found.at)
            out.append(py::make_tuple(c.t, c.U, c.V, Tuple3(m.ToXYZ({c.U * m.uScale, c.V * m.vScale})), Norm(m.ToXYZ({c.U * m.uScale, c.V * m.vScale}) - ray(c.t))));
        return py::make_tuple(found.isSettled, out);
    }, py::arg("shape"), py::arg("face"), py::arg("origin"), py::arg("direction"), py::arg("far"),
          "_OwnRayCrossings(shape: _Shape3d, face: int, origin: Point3, direction: Point3, far: float) -> tuple\n\ntest hook: "
          "a B-spline face's surface crossed by the ray: (settled, [(t, U, V, the surface's point there, its distance from "
          "the ray's point)])");
    m.def("_OwnSurfaceOf", [](const Shape3d &s, uint32_t face) {
        py::dict out;
        if (const BSplineMap *m = std::get_if<BSplineMap>(&s.Faces()[face].Map())) {
            out["degrees"] = py::make_tuple(m->uDegree, m->vDegree);
            out["knots"] = py::make_tuple(m->uKnots, m->vKnots);
            out["scales"] = py::make_tuple(m->uScale, m->vScale);
            out["closed"] = py::make_tuple(m->isUClosed, m->isVClosed);
            out["rational"] = !m->weights.empty();
        }
        return out;
    }, py::arg("shape"), py::arg("face"),
          "_OwnSurfaceOf(shape: _Shape3d, face: int) -> dict\n\ntest hook: a B-spline face's degrees, knots, scales, closed "
          "directions and whether it has weights");
    m.def("_OwnFoot", [](const Shape3d &s, uint32_t face, const std::array<double, 3> &at) {
        const Face3d &f = s.Faces()[face];
        const Vector3 x{at[0], at[1], at[2]};
        const Vertex uv = ToUV(f.Map(), x);
        const BBox box = f.Domain().Box();
        double best = std::numeric_limits<double>::infinity();
        Vertex near{};
        for (int i = 0; i <= 400; ++i)
            for (int j = 0; j <= 400; ++j) {
                const Vertex q{box.x0 + (box.x1 - box.x0) * i / 400.0, box.y0 + (box.y1 - box.y0) * j / 400.0};
                if (const double d = Norm(ToXYZ(f.Map(), q) - x); d < best) {
                    best = d;
                    near = q;
                }
            }
        py::list ways;
        if (const BSplineMap *m = std::get_if<BSplineMap>(&f.Map())) {
            const double U = uv.x / m->uScale, V = uv.y / m->vScale;
            for (const BSplineMap::Patch &q : m->Patches())
                if (q.U0 <= U && U <= q.U1 && q.V0 <= V && V <= q.V1) {
                    const BSplineMap::Lifted a = m->LiftedAt(q, U, V, 0), b = m->LiftedAt(q, std::vector<Vertex>{{U, V}}, 0)[0];
                    ways.append(py::make_tuple(Tuple3(m->ToXYZ(uv)), Tuple3(a.p[0] / a.w[0]), Tuple3(b.p[0] / b.w[0])));
                    break;
                }
        }
        return py::make_tuple(py::make_tuple(uv.x, uv.y), Norm(ToXYZ(f.Map(), uv) - x), py::make_tuple(near.x, near.y), best,
                              py::make_tuple(box.x0, box.x1, box.y0, box.y1), ways);
    }, py::arg("shape"), py::arg("face"), py::arg("at"),
          "_OwnFoot(shape: _Shape3d, face: int, at: Point3) -> tuple\n\ntest hook: ((u, v) by ToUV, its distance, (u, v) of "
          "the nearest of a 401 x 401 sample grid over the face's window, its distance, the window)");
    m.def("_OwnCutPieces", [](const Shape3d &a, uint32_t fa, const Shape3d &b, uint32_t fb, const std::vector<std::array<double, 3>> &seeds, bool withForks) {
        const Face3d &faceA = a.Faces()[fa], &faceB = b.Faces()[fb];
        py::dict out;
        const std::optional<ssi::FlatCut> cut = ssi::FlatCut::Of(faceA, faceB, 256);
        if (!cut)
            return out;
        out["flat"] = &cut->FlatFace() == &faceA ? "a" : "b";
        const std::optional<ssi::SpecialPoints> special = cut->SpecialPointsOf();
        out["special"] = special.has_value();
        if (!special)
            return out;
        std::vector<Vertex> at;
        py::list seedsAt;
        for (const auto &x : seeds) {
            at.push_back(cut->ParametersOf(Vector3{x[0], x[1], x[2]}));
            seedsAt.append(py::make_tuple(at.back().x, at.back().y, Tuple3(cut->Point(at.back().x, at.back().y))));
        }
        out["seeds"] = seedsAt;
        // with_forks: the special points' forks as `CutsOf` passes them, a given seed where it is the fork's point
        std::vector<ssi::SeedFork> forks;
        if (withForks)
            for (size_t q = 0; q < special->forks.size(); ++q) {
                const Vector3 &x = special->forks[q];
                size_t seed = seeds.size();
                for (size_t k = 0; k < seeds.size(); ++k)
                    if (Norm(Vector3{seeds[k][0], seeds[k][1], seeds[k][2]} - x) <= ssi::PointRounding(Norm(x)) * 1e3)
                        seed = k;
                if (seed == seeds.size())
                    at.push_back(cut->ParametersOf(x));
                forks.push_back({seed == seeds.size() ? at.size() - 1 : seed, seed < seeds.size(), x, special->forkBoxes[q][0], special->forkBoxes[q][1]});
            }
        out["forks"] = forks.size();
        const ssi::SeededCut seeded = cut->SeededPieces(at, special->folds, forks, special->foundFolds);
        out["unplaced"] = seeded.unplacedAt ? py::object(Tuple3(*seeded.unplacedAt)) : py::object(py::none());
        out["unresolved"] = seeded.unresolvedAt ? py::object(Tuple3(*seeded.unresolvedAt)) : py::object(py::none());
        if (!seeded.pieces)
            return out;
        py::list pieces;
        for (const ssi::SeededPiece &piece : *seeded.pieces) {
            py::list points;
            for (const Vertex &uv : piece.uv)
                points.append(Tuple3(cut->Point(uv.x, uv.y)));
            pieces.append(py::make_tuple(points, piece.start, piece.end));
        }
        out["pieces"] = pieces;
        return out;
    }, py::arg("a"), py::arg("face_a"), py::arg("b"), py::arg("face_b"), py::arg("seeds"), py::arg("with_forks") = false,
          "_OwnCutPieces(a: _Shape3d, face_a: int, b: _Shape3d, face_b: int, seeds: [Point3], with_forks: bool = False) -> dict\n\ntest hook: the flat cut "
          "of two own faces from the seeds given (with_forks: and the special points' forks, as the cut passes them): {flat, special, seeds: [(u, v, point)], forks, unplaced, unresolved, pieces: [([3D point], start, end)]}");
    // a segment against a fillet face's surface: per stretch of it near the tube (t0, t1, the centres' box's diagonal, per pair of
    // sides whether its search settled, its boxes, how many crossings and unsettled boxes)
    m.def("_BallSegmentSearches", [](const Shape3d &s, uint32_t face, std::array<double, 3> a, std::array<double, 3> b, size_t budget) {
        const ssi::RollingBallSurface &ball = *std::get<RollingBallMap>(s.Faces().at(face).Map()).surface;
        const Vector3 from{a[0], a[1], a[2]}, step = Vector3{b[0], b[1], b[2]} - from;
        const auto at = [&](double t) { return from + step * t; };
        BBox3 reach;
        reach.Grow(from);
        reach.Grow(from + step);
        py::list out;
        for (const auto &[t0, t1, box] : ssi::TubeStretchesOf(ball, at, 1, 0.0, 1.0, reach)) {
            py::list searches;
            const std::array<std::vector<ssi::BallSide>, 2> sides = ssi::BallSidesNear(ball.Ball(), box);
            for (const ssi::BallSide &p : sides[0])
                for (const ssi::BallSide &q : sides[1]) {
                    const auto [lo, hi] = ssi::BallBoxOf(p, q, t0, t1, box);
                    const auto f = ssi::BoxSearch<ssi::BallCurveSystem<decltype(at)>>({ball.Ball(), p, q, at, 1}, lo, hi).Solutions(budget);
                    searches.append(py::make_tuple(f.isComplete, f.boxes, f.solutions, f.unsettled));
                }
            out.append(py::make_tuple(t0, t1, Norm(box.hi - box.lo), searches));
        }
        return out;
    }, py::arg("shape"), py::arg("face"), py::arg("a"), py::arg("b"), py::arg("budget") = 4096,
          "_BallSegmentSearches(shape: _Shape3d, face: int, a: Point3, b: Point3, budget: int = 4096) -> list\n\ntest hook: a segment's searches against a fillet "
          "face: [(t0, t1, size, [(complete, boxes, solutions, unsettled)])]");
    m.def("_BallPatchPoints", [](const Shape3d &a, uint32_t fa, const Shape3d &b, uint32_t fb, const std::string &kind, bool isAlongU, size_t budget) {
        const Face3d &face = a.Faces()[fa];
        const std::optional<BSplineMap> converted =
            std::holds_alternative<BSplineMap>(face.Map()) ? std::nullopt : std::optional(ExactBSplineOf(face.Map(), face.Domain().Box()));
        const BSplineMap &flat = converted ? *converted : std::get<BSplineMap>(face.Map());
        const ssi::RollingBallSurface &ball = *std::get<RollingBallMap>(b.Faces()[fb].Map()).surface;
        const std::vector<std::string> names{"fold", "normals", "contactA", "contactB", "sections"};
        const size_t k = (size_t)(std::find(names.begin(), names.end(), kind) - names.begin());
        if (k == names.size())
            throw std::invalid_argument("_BallPatchPoints: no kind " + kind);
        py::list out;
        for (const BSplineMap::Patch &p : flat.Patches()) {
            const auto begun = std::chrono::steady_clock::now();
            // the margins of `FlatCut::LinesOf` with 256 cells: across the lines a 1024th of the patch, along them a 256th
            const double hu = (p.U1 - p.U0) / (isAlongU ? 256.0 : 1024.0), hv = (p.V1 - p.V0) / (isAlongU ? 1024.0 : 256.0);
            const std::array<double, 2> lo = isAlongU ? std::array{p.V0 - hv, p.U0 - hu} : std::array{p.U0 - hu, p.V0 - hv};
            const std::array<double, 2> hi = isAlongU ? std::array{p.V1 + hv, p.U1 + hu} : std::array{p.U1 + hu, p.V1 + hv};
            const Vector3 size = p.hull.hi - p.hull.lo;
            const double near = 2.0 / 1024.0 * std::max({size.x, size.y, size.z});
            BBox3 reach = p.hull;
            reach.lo = reach.lo - Vector3{near, near, near};
            reach.hi = reach.hi + Vector3{near, near, near};
            const ssi::BallPatchPoints found = ssi::BallPatchPointsOf(ball, (ssi::BallPatchKind)k, flat, p, isAlongU, lo, hi, reach, budget);
            py::list points, unsettled;
            for (const ssi::BallPatchPoint &q : found.found)
                points.append(py::make_tuple(Tuple3(q.point), Tuple3(q.centre)));
            for (const std::vector<double> &x : found.unsettled)
                unsettled.append(py::cast(x));
            py::dict d;
            d["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
            d["complete"] = found.isComplete;
            d["found"] = points;
            d["unsettled"] = unsettled;
            out.append(d);
        }
        return out;
    }, py::arg("a"), py::arg("face_a"), py::arg("b"), py::arg("face_b"), py::arg("kind"), py::arg("along_u"), py::arg("budget"),
          "_BallPatchPoints(a: _Shape3d, face_a: int, b: _Shape3d, face_b: int, kind: str, along_u: bool, budget: int) -> list\n\ntest "
          "hook: per patch of a's face (a plane, cylinder, cone, sphere or torus as its exact B-spline form) the points of its cut "
          "with b's fillet face of one kind by the box search: [{seconds, complete, found: [(point, centre)], unsettled: [x]}]");
    m.def("_TwoBallPoints", [](const Shape3d &a, uint32_t fa, const Shape3d &b, uint32_t fb, const std::string &kind, size_t budget) {
        const ssi::RollingBallSurface &flat = *std::get<RollingBallMap>(a.Faces()[fa].Map()).surface, &other = *std::get<RollingBallMap>(b.Faces()[fb].Map()).surface;
        const std::vector<std::string> names{"fold", "contactA1", "contactB1", "contactA2", "contactB2", "sections1", "sections2", "normals"};
        const size_t k = (size_t)(std::find(names.begin(), names.end(), kind) - names.begin());
        if (k == names.size())
            throw std::invalid_argument("_TwoBallPoints: no kind " + kind);
        const auto begun = std::chrono::steady_clock::now();
        const std::vector<ssi::TwoBallReach> reaches = ssi::TwoBallReaches(flat, other);
        py::dict out;
        py::list regions, points;
        bool isComplete = true;
        size_t unsettled = 0;
        for (const ssi::TwoBallReach &r : reaches) {
            regions.append(py::make_tuple(Tuple3(r.region.lo), Tuple3(r.region.hi), r.u0, r.u1));
            const ssi::TwoBallPoints found = ssi::TwoBallPointsOf(flat, other, (ssi::TwoBallKind)k, r.region, budget);
            isComplete = isComplete && found.isComplete;
            unsettled += found.unsettled;
            for (const ssi::TwoBallPoint &x : found.found)
                points.append(py::make_tuple(Tuple3(x.x), x.u));
        }
        out["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
        out["complete"] = isComplete;
        out["unsettled"] = unsettled;
        out["regions"] = regions;
        out["found"] = points;
        return out;
    }, py::arg("a"), py::arg("face_a"), py::arg("b"), py::arg("face_b"), py::arg("kind"), py::arg("budget"),
          "_TwoBallPoints(a: _Shape3d, face_a: int, b: _Shape3d, face_b: int, kind: str, budget: int) -> dict\n\ntest hook: the points "
          "of two fillet faces' cut of one kind by the box search in their reaches: {seconds, complete, unsettled, regions: [(lo, hi, u0, u1)], found: [(point, u)]}");
    m.def("_OwnCuts", [](const Shape3d &a, const Shape3d &b) {
        const ssi::CutEdges cuts = ssi::Intersection(a, b);
        py::dict out;
        out["refused"] = cuts.refused ? py::object(py::str(*cuts.refused)) : py::object(py::none());
        py::list edges;
        for (const ssi::CutEdge &e : cuts.edges) {
            py::list along;
            for (int k = 0; k <= 4; ++k)
                along.append(Tuple3(std::visit([&](const auto &c) -> Vector3 {
                    if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                        return ToXYZ(c.map, c.curve.ExactPointAtFraction((double)k / 4.0));
                    else
                        return c.PointAtFraction((double)k / 4.0);
                }, e.curve)));
            edges.append(py::make_tuple(e.a, e.b, along));
        }
        out["edges"] = edges;
        py::list points;
        for (const Vector3 &x : cuts.points)
            points.append(Tuple3(x));
        out["points"] = points;
        return out;
    }, py::arg("a"), py::arg("b"),
          "_OwnCuts(a: _Shape3d, b: _Shape3d) -> dict\n\ntest hook: two own shapes' cut: {refused, edges: [(face of a, face of b, "
          "[3D point at each quarter])]}");
    m.def("_OffsetLineCrossings", [](const Shape3d &s, uint32_t face, double d, const std::array<double, 3> &a, const std::array<double, 3> &b) {
        const OffsetMap moved(std::get<BSplineMap>(s.Faces().at(face).Map()), d);
        const Vector3 from{a[0], a[1], a[2]}, to{b[0], b[1], b[2]};
        const auto line = [&](double t) { return from + (to - from) * t; };
        BBox3 reach;
        reach.Grow(from);
        reach.Grow(to);
        const BSplineMap::Crossings found = moved.CrossingsOf(line, 1, 0.0, 1.0, reach);
        py::list out;
        for (const BSplineMap::Crossing &c : found.at)
            out.append(py::make_tuple(c.t, Tuple3(line(c.t)), Tuple3(moved.ToXYZ({c.U * moved.uScale, c.V * moved.vScale}))));
        return py::make_tuple(out, found.isSettled);
    }, py::arg("shape"), py::arg("face"), py::arg("d"), py::arg("a"), py::arg("b"),
          "_OffsetLineCrossings(shape: _Shape3d, face: int, d: float, a: Point3, b: Point3) -> tuple[list, bool]\n\n"
          "test hook: the line from a to b against the B-spline face moved by d: (t, the line's point, the moved surface's "
          "point at the crossing's (U, V)) per crossing, and whether the search settled");
    m.def("_BSplineSolid", [](const std::string &name) { return BSplineTestSolid(name); }, py::arg("name"),
          "_BSplineSolid(name: str) -> _Shape3d\n\ntest hook: _BSplineTestSolid's solid itself");
    m.def("_BSplineTestSolid", [reportOf](const std::string &name) {
        return reportOf(TopoDS_Shape(), [&](const Shape3d &) { return BSplineTestSolid(name); });
    }, py::arg("name"),
          "_BSplineTestSolid(name: str) -> dict\n\n"
          "test hook: a solid of the own B-rep with a B-spline face, built directly (\"flat\": the unit cube, its top a "
          "bilinear patch; \"quarter\": the quarter cylinder of radius 1 and height 1, its side an exact rational B-spline); "
          "as _Offset3d");
    m.def("_Shell3d", [reportOf](const TopoDS_Shape &shape, double t, double outside, const std::vector<uint32_t> &faces, bool isRound) {
        return reportOf(shape, [&](const Shape3d &s) { return Shell(s, t, outside, faces, isRound ? OffsetCorner::Round : OffsetCorner::Sharp); });
    }, py::arg("shape"), py::arg("t"), py::arg("outside") = 0.0, py::arg("faces") = std::vector<uint32_t>{}, py::arg("round") = false,
          "_Shell3d(shape: TopoDS_Shape, t: float, outside: float = 0.0, faces: list[int] = [], round: bool = False) -> dict\n\n"
          "test hook: each solid of the shape's own B-rep made hollow, t thick inward and outside thick outward, the faces "
          "named (own B-rep face numbers) opened and kept where they are; as _Offset3d");
    m.def("_RollingBallMoved", [](const TopoDS_Shape &shape, uint32_t edge, double radius, double d, int samples) {
        const Shape3d s = Shape3dOf(shape);
        if (edge >= s.Edges().size())
            throw std::out_of_range("_RollingBallMoved: the shape has " + std::to_string(s.Edges().size()) + " edges");
        const SurfaceMap map = RollingBallMap{std::make_shared<const ssi::RollingBallSurface>(ssi::RollingBallSurfaceAlong(s, edge, radius, 8))};
        const SurfaceMap moved = ssi::MovedBy(map, d);
        const ssi::RollingBallSurface &surface = *std::get<RollingBallMap>(map).surface, &grown = *std::get<RollingBallMap>(moved).surface;
        const double k = grown.Across() / surface.Across();
        double off = 0.0, turned = 0.0, onBall = 0.0;
        for (int i = 0; i < samples; ++i)
            for (int j = 0; j <= 4; ++j) {
                const Vertex uv{surface.Length() * ((double)i + 0.37) / (double)samples, surface.Across() * (double)j / 4.0}, to{uv.x, uv.y * k};
                const Vector3 p = ToXYZ(map, uv), n = Normal(map, uv), q = ToXYZ(moved, to);
                off = std::max(off, Norm(q - (p + n * d)));
                turned = std::max(turned, Norm(Normal(moved, to) - n));
                const ssi::Implicit f = ssi::ImplicitOf(moved, q);
                onBall = std::max(onBall, std::abs(f.value) / Norm(f.gradient));
            }
        py::dict out;
        out["off"] = off;
        out["turned"] = turned;
        out["on_ball"] = onBall;
        out["radius"] = grown.Ball().Radius();
        out["across"] = py::make_tuple(surface.Across(), grown.Across());
        out["is_away"] = surface.IsAway();
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"), py::arg("d"), py::arg("samples") = 16,
          "_RollingBallMoved(shape: TopoDS_Shape, edge: int, radius: float, d: float, samples: int = 16) -> dict\n\n"
          "test hook: the edge's fillet face moved by d along its normal: off: the largest distance of a moved point from "
          "the point plus d times the normal, turned: of the moved normal from the old, on_ball: off the moved surface's "
          "equation, radius: the moved ball's, across: the old and moved widths, is_away: the normal away from the centre line");
    m.def("_Offset3d", [reportOf](const TopoDS_Shape &shape, double d, bool isRound) {
        return reportOf(shape, [&](const Shape3d &s) { return Offset(s, d, isRound ? OffsetCorner::Round : OffsetCorner::Sharp); });
    }, py::arg("shape"), py::arg("d"), py::arg("round") = false,
          "_Offset3d(shape: TopoDS_Shape, d: float, round: bool = False) -> dict\n\n"
          "test hook: the shape's own B-rep with every face moved by d along its outward normal (out of its solid; an open "
          "shell's face by its orientation); as _Fillet3d, with areas: each face's area");
    m.def("_OffsetFace", [](const TopoDS_Shape &face, double d, const std::vector<std::array<double, 2>> &fractions) {
        py::dict out;
        out["refused"] = py::none();
        try {
            const Shape3d moved = Offset(Shape3dOf(face), d, OffsetCorner::Sharp);
            const Face3d &f = moved.Faces().at(0);
            const OffsetMap &map = std::get<OffsetMap>(f.Map());
            const BBox box = f.Domain().Box();
            std::vector<std::array<double, 2>> at;
            py::list uvs, points, normals, problems;
            for (const std::array<double, 2> &t : fractions) {
                at.push_back({(box.x0 + t[0] * (box.x1 - box.x0)) / map.uScale, (box.y0 + t[1] * (box.y1 - box.y0)) / map.vScale});
                uvs.append(py::make_tuple(at.back()[0], at.back()[1]));
                points.append(Tuple3(map.ToXYZ({at.back()[0] * map.uScale, at.back()[1] * map.vScale})));
                normals.append(Tuple3(map.Normal({at.back()[0] * map.uScale, at.back()[1] * map.vScale})));
            }
            for (const std::string &problem : moved.Check())
                problems.append(problem);
            out["at"] = uvs;
            out["points"] = points;
            out["normals"] = normals;
            out["distance"] = map.distance;
            out["scales"] = py::make_tuple(map.uScale / map.base.uScale, map.vScale / map.base.vScale);
            out["area"] = f.Area();
            out["problems"] = problems;
            out["export_refused"] = py::none();
            try {
                const TopoDS_Shape exported = OccShapeOf(moved);
                const TopoDS_Face occFace = TopoDS::Face(TopExp_Explorer(exported, TopAbs_FACE).Current());
                const Handle(Geom_Surface) occ = BRep_Tool::Surface(occFace);
                py::list occPoints;
                for (const std::array<double, 2> &uv : at)
                    occPoints.append(Tuple3(Vector3Of(occ->Value(uv[0], uv[1]).XYZ())));
                out["occ_points"] = occPoints;
                out["occ_kind"] = std::string(occ->DynamicType()->Name());
                const Shape3d back = Shape3dOf(exported);
                const OffsetMap &read = std::get<OffsetMap>(back.Faces().at(0).Map());
                py::list backPoints;
                for (const std::array<double, 2> &uv : at)
                    backPoints.append(Tuple3(read.ToXYZ({uv[0] * read.uScale, uv[1] * read.vScale})));
                out["back_points"] = backPoints;
                out["back_area"] = back.Faces().at(0).Area();
                out["back_distance"] = read.distance;
            } catch (const std::exception &e) {
                out["export_refused"] = std::string(e.what());
            }
        } catch (const std::exception &e) {
            out["refused"] = std::string(e.what());
        }
        return out;
    }, py::arg("face"), py::arg("d"), py::arg("fractions"),
          "_OffsetFace(face: TopoDS_Shape, d: float, fractions: list[tuple[float, float]]) -> dict\n\n"
          "test hook: one face of a B-spline surface moved by d along its outward normal): {refused: "
          "the reason or None, at: the surface's own (U, V) at each fraction of the moved face's domain box, points, normals: "
          "ours there, occ_points: the exported Geom_OffsetSurface's there, back_points: the exported face read back, there, "
          "distance: along the map's normal, scales: the picture's over the base's, area, back_area, back_distance, occ_kind, "
          "problems: Check(), export_refused: the export's or read-back's reason or None}");
    m.def("_CommonBalls", [](const TopoDS_Shape &shape, const std::vector<uint32_t> &faces, const std::vector<double> &moved, const std::array<double, 3> &lo,
                             const std::array<double, 3> &hi, size_t budget) {
        const Shape3d s = Shape3dOf(shape);
        std::vector<SurfaceMap> maps;
        for (size_t k = 0; k < faces.size(); ++k)
            maps.push_back(ssi::MovedBy(s.Faces()[faces[k]].Map(), moved[k]));
        const ssi::BallCentres found = ssi::CommonBalls(maps, Vec3(lo), Vec3(hi), budget);
        py::list centres, unsettled;
        double worst = 0.0;
        for (const Vector3 &c : found.centres) {
            centres.append(Tuple3(c));
            for (const SurfaceMap &map : maps) {
                const ssi::Implicit f = ssi::ImplicitOf(map, c);
                worst = std::max(worst, std::abs(f.value) / Norm(f.gradient));
            }
        }
        for (const Vector3 &c : found.unsettled)
            unsettled.append(Tuple3(c));
        py::dict out;
        out["centres"] = centres;
        out["unsettled"] = unsettled;
        out["boxes"] = found.boxes;
        out["complete"] = found.isComplete;
        out["worst off a surface"] = worst;
        return out;
    }, py::arg("shape"), py::arg("faces"), py::arg("moved"), py::arg("lo"), py::arg("hi"), py::arg("budget") = 100000,
          "_CommonBalls(shape: TopoDS_Shape, faces: list[int], moved: list[float], lo: tuple, hi: tuple, budget: int = 100000) -> dict\n\n"
          "test hook: every point of the box lo..hi on all three of the faces' surfaces, each moved by its distance along its "
          "map's normal (the centres of the balls touching the three faces), by the exact box search: {centres, unsettled: "
          "boxes down at rounding that hold touching solutions, boxes: how many were looked at, complete: the budget held, "
          "worst off a surface}");
    m.def("_BallCutEvents", [](const TopoDS_Shape &shape, uint32_t edge, double radius, uint32_t face, const std::string &end, int border,
                               const std::array<double, 3> &lo, const std::array<double, 3> &hi, size_t budget) {
        const Shape3d s = Shape3dOf(shape);
        const ssi::EdgeBall at = ssi::RollingBallAt(s, edge, radius);
        const SurfaceMap &other = s.Faces()[face].Map();
        const ssi::BallCutEnd kind = end == "first" ? ssi::BallCutEnd::OnFirst : end == "second" ? ssi::BallCutEnd::OnSecond : ssi::BallCutEnd::OnSurface;
        const auto begun = std::chrono::steady_clock::now();
        const ssi::BallCutEvents found = ssi::BallCutEventsOf(at.ball, other, kind, border >= 0 ? s.Faces()[(uint32_t)border].Map() : other, Vec3(lo), Vec3(hi), budget);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
        py::list events, unsettled;
        for (const ssi::BallCutEvents::Event &e : found.events)
            events.append(py::make_tuple(Tuple3(e.point), Tuple3(e.centre)));
        for (const ssi::BallCutEvents::Event &e : found.unsettled)
            unsettled.append(py::make_tuple(Tuple3(e.point), Tuple3(e.centre)));
        py::dict out;
        out["faces"] = py::make_tuple(at.a, at.b);
        out["events"] = events;
        out["unsettled"] = unsettled;
        out["boxes"] = found.boxes;
        out["complete"] = found.isComplete;
        out["empty by"] = found.emptyBy;
        out["excluded"] = found.excluded;
        out["halved"] = found.halved;
        out["seconds"] = seconds;
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"), py::arg("face"), py::arg("end"), py::arg("border") = -1, py::arg("lo") = std::array<double, 3>{},
          py::arg("hi") = std::array<double, 3>{}, py::arg("budget") = 200000,
          "_BallCutEvents(shape: TopoDS_Shape, edge: int, radius: float, face: int, end: str, border: int = -1, lo: tuple = (0, 0, 0), hi: "
          "tuple = (0, 0, 0), budget: int = 200000) -> dict\n\n"
          "test hook: the ends of the cut of the rolling ball's surface along an edge with another face of the shape's own B-rep, "
          "by the exact box search in the point and the ball's centre; end: 'first' or 'second' (on the ball's contact line with "
          "the edge's first or second face) or 'surface' (on the surface of the face `border`); the point in lo..hi: {faces: the "
          "edge's two, events: [(point, centre)], unsettled, boxes, complete, seconds}");
    m.def("_BallCutPiece", [](const TopoDS_Shape &shape, uint32_t edge, double radius, uint32_t face, const std::array<double, 6> &from,
                              const std::array<double, 6> &to, double step) {
        const Shape3d s = Shape3dOf(shape);
        const ssi::EdgeBall at = ssi::RollingBallAt(s, edge, radius);
        const std::vector<ssi::BallCutEvents::Event> piece = ssi::BallCutBetween(at.ball, s.Faces()[face].Map(), {{from[0], from[1], from[2]}, {from[3], from[4], from[5]}},
                                                                                 {{to[0], to[1], to[2]}, {to[3], to[4], to[5]}}, step);
        py::list points;
        for (const ssi::BallCutEvents::Event &e : piece)
            points.append(py::make_tuple(Tuple3(e.point), Tuple3(e.centre)));
        return points;
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"), py::arg("face"), py::arg("start"), py::arg("end"), py::arg("step"),
          "_BallCutPiece(shape: TopoDS_Shape, edge: int, radius: float, face: int, start: tuple, end: tuple, step: float) -> list\n\n"
          "test hook: the cut of the rolling ball's surface along an edge with another face, followed from one end to another "
          "(each a point and its centre, six numbers) in steps of the given length: [(point, centre)], each solved on the cut's "
          "five equations");
    m.def("_ContactLineEnds", [](const TopoDS_Shape &shape, uint32_t edge, double radius, bool first, uint32_t face, const std::array<double, 3> &lo,
                                 const std::array<double, 3> &hi, size_t budget) {
        const Shape3d s = Shape3dOf(shape);
        if (edge >= s.Edges().size() || face >= s.Faces().size())
            throw std::invalid_argument("_ContactLineEnds: the shape has " + std::to_string(s.Edges().size()) + " edges and " + std::to_string(s.Faces().size()) + " faces");
        const ssi::EdgeBall at = ssi::RollingBallAt(s, edge, radius);
        const auto begun = std::chrono::steady_clock::now();
        const ssi::ContactEnds found = ssi::ContactLineEnds(at.ball, first, s.Faces()[face].Map(), Vec3(lo), Vec3(hi), budget);
        py::list points;
        for (const Vector3 &p : found.points)
            points.append(Tuple3(p));
        py::dict out;
        out["faces"] = py::make_tuple(at.a, at.b);
        out["points"] = points;
        out["boxes"] = found.boxes;
        out["complete"] = found.isComplete;
        out["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
        return out;
    }, py::arg("shape"), py::arg("edge"), py::arg("radius"), py::arg("first"), py::arg("face"), py::arg("lo"), py::arg("hi"), py::arg("budget") = 200000,
          "_ContactLineEnds(shape: TopoDS_Shape, edge: int, radius: float, first: bool, face: int, lo: tuple, hi: tuple, budget: int = 200000) -> dict\n\n"
          "test hook: where the rolling ball's contact line along an edge on its first face (first) or its second meets the "
          "surface of the shape's face `face`, every such point in lo..hi: {faces: the edge's two, points, boxes, complete, seconds}");
    m.def("_LocatePoints", [](const TopoDS_Shape &shape, const std::vector<std::array<double, 3>> &points) {
        static constexpr const char *names[] = {"outside", "inside", "boundary"};
        const Shape3d s = Shape3dOf(shape);
        py::list ours, occ;
        for (const std::array<double, 3> &q : points) {
            const std::optional<Where> where = s.Locate(Vector3{q[0], q[1], q[2]});
            ours.append(where ? py::object(py::str(names[(int)*where])) : py::object(py::none()));
            BRepClass3d_SolidClassifier classifier(shape, gp_Pnt(q[0], q[1], q[2]), 1e-7);
            const TopAbs_State state = classifier.State();
            occ.append(py::str(state == TopAbs_IN ? "inside" : state == TopAbs_OUT ? "outside" : state == TopAbs_ON ? "boundary" : "unknown"));
        }
        py::dict out;
        out["ours"] = ours;
        out["occ"] = occ;
        return out;
    }, py::arg("shape"), py::arg("points"),
          "_LocatePoints(shape: TopoDS_Shape, points: list) -> dict\n\n"
          "test hook: each point inside, outside or on the boundary of the shape's own B-rep's solids (none where every ray "
          "met a border or grazed a surface), and OCC's solid classifier's answer (tolerance 1e-7): {ours, occ}");
    m.def("_SsiCutPoints", [](const TopoDS_Shape &a, const TopoDS_Shape &b, int samples) {
        const auto pointOn = [](const Curve3d &curve, double t) {
            return std::visit([&](const auto &c) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, curve);
        };
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        const ssi::CutEdges cuts = ssi::Intersection(sa, sb);
        const auto offSurface = [](const SurfaceMap &map, const Vector3 &x) { return Norm(x - ToXYZ(map, ToUV(map, x))); };
        py::list out;
        for (const ssi::CutEdge &e : cuts.edges) {
            const SurfaceMap &fa = sa.Faces()[e.a].Map(), &fb = sb.Faces()[e.b].Map();
            py::list points;
            for (int k = 1; k < samples; ++k) {
                const double t = (double)k / samples, d = 1e-4;
                py::list row;
                for (const double at : {t - d, t, t + d}) {
                    const Vector3 guess = pointOn(e.curve, at), direction = pointOn(e.curve, at + 1e-6) - pointOn(e.curve, at - 1e-6);
                    const std::optional<ssi::CutPoint> p = ssi::CutPointNear(fa, fb, guess, direction);
                    if (!p) {
                        row.append(py::none());
                        continue;
                    }
                    py::dict told;
                    told["x"] = Tuple3(p->x);
                    told["tangent"] = Tuple3(p->tangent);
                    told["curvature"] = Tuple3(p->curvature);
                    told["third"] = Tuple3(p->third);
                    told["off"] = py::make_tuple(offSurface(fa, p->x), offSurface(fb, p->x));
                    py::list pictures;
                    for (const SurfaceMap *map : {&fa, &fb}) {
                        const ssi::PicturePoint q = ssi::PictureOf(*map, *p, ToUV(*map, guess), false);
                        pictures.append(py::make_tuple(Tuple2(q.uv), Tuple2(q.d1), Tuple2(q.d2), Tuple2(q.d3)));
                    }
                    told["pictures"] = pictures;
                    row.append(told);
                }
                points.append(row);
            }
            out.append(points);
        }
        return out;
    }, py::arg("a"), py::arg("b"), py::arg("samples") = 8,
          "_SsiCutPoints(a: TopoDS_Shape, b: TopoDS_Shape, samples: int = 8) -> list\n\n"
          "test hook: per cut edge, at samples - 1 inner fractions t (each with t -+ 1e-4 beside it), the exact cut point from the "
          "reference's point: {x, tangent, curvature, off: its distance from each face's surface, pictures: on a's face, b's: (uv, "
          "d1, d2) along the picture's arc length}, None where it does not settle");
    m.def("_MapPartialsCheck", [](const TopoDS_Shape &shape) {
        static constexpr const char *kinds[] = {"plane", "cylinder", "cone", "sphere", "torus"};
        py::dict out;
        const Shape3d s = Shape3dOf(shape);
        for (const Face3d &f : s.Faces()) {
            const SurfaceMap &map = f.Map();
            const BBox box = f.Domain().Box();
            const double h = 1e-5 * std::max(1.0, std::max(box.x1 - box.x0, box.y1 - box.y0));
            const Vertex du{1.0, 0.0}, dv{0.0, 1.0};
            // central differences at h and h / 2, extrapolated: their h^2 error cancels (near a cone's tip it reaches 1e-7)
            const auto along = [&](const auto &value, const Vertex &uv, const Vertex &d) {
                const auto central = [&](double k) { return (value(uv + d * k) - value(uv - d * k)) * (0.5 / k); };
                return (central(0.5 * h) * 4.0 - central(h)) * (1.0 / 3.0);
            };
            const auto point = [&](const Vertex &q) { return ToXYZ(map, q); };
            const auto u = [&](const Vertex &q) { return Partials(map, q).u; };
            const auto v = [&](const Vertex &q) { return Partials(map, q).v; };
            const auto uu = [&](const Vertex &q) { return Partials(map, q).uu; };
            const auto mixed = [&](const Vertex &q) { return Partials(map, q).uv; };
            const auto vv = [&](const Vertex &q) { return Partials(map, q).vv; };
            double worst = 0.0;
            for (const double i : {0.25, 0.5, 0.75})
                for (const double j : {0.25, 0.5, 0.75}) {
                    const Vertex at{box.x0 + (box.x1 - box.x0) * i, box.y0 + (box.y1 - box.y0) * j};
                    const SurfacePartials p = Partials(map, at);
                    for (const double e : {Norm(p.u - along(point, at, du)), Norm(p.v - along(point, at, dv)), Norm(p.uu - along(u, at, du)),
                                           Norm(p.uv - along(u, at, dv)), Norm(p.uv - along(v, at, du)), Norm(p.vv - along(v, at, dv)),
                                           Norm(p.uuu - along(uu, at, du)), Norm(p.uuv - along(uu, at, dv)), Norm(p.uuv - along(mixed, at, du)),
                                           Norm(p.uvv - along(mixed, at, dv)), Norm(p.uvv - along(vv, at, du)), Norm(p.vvv - along(vv, at, dv))})
                        worst = std::max(worst, e);
                }
            const py::str kind(kinds[map.index()]);
            out[kind] = std::max(worst, out.contains(kind) ? out[kind].cast<double>() : 0.0);
        }
        return out;
    }, py::arg("shape"),
          "_MapPartialsCheck(shape: TopoDS_Shape) -> dict\n\n"
          "test hook: per surface kind of the shape's faces, the largest difference between its maps' first, second and third "
          "partial derivatives and central differences (of the points, the first and the second derivatives; at h and h / 2, extrapolated) at nine points "
          "inside each face");
    m.def("_SsiThreeWay", [](const TopoDS_Shape &a, const TopoDS_Shape &b, int samples) {
        const auto ourPoint = [](const Curve3d &curve, double t) {
            return std::visit([&](const auto &c) -> Vector3 {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline3d>)
                    return ToXYZ(c.map, c.curve.ExactPointAtFraction(t));
                else
                    return c.PointAtFraction(t);
            }, curve);
        };
        const auto now = [] { return std::chrono::steady_clock::now(); };
        const auto seconds = [](auto from, auto to) { return std::chrono::duration<double>(to - from).count(); };
        const Shape3d sa = Shape3dOf(a), sb = Shape3dOf(b);
        // the arbiter: the nearest foot on a face of the shape that holds it
        const auto nearestFace = [](const Shape3d &s, const Vector3 &p) {
            std::pair<double, const Face3d *> best{std::numeric_limits<double>::infinity(), nullptr};
            for (const Face3d &f : s.Faces())
                if (const double d = Norm(p - f.PointAt(f.UVOf(p))); d < best.first && f.Locate(p) != Where::Outside)
                    best = {d, &f};
            return best;
        };
        struct Side {
            std::string name;
            double seconds = 0.0;
            std::optional<std::string> refused;
            std::vector<Vector3> points;
            std::vector<double> off;
            std::vector<Vector3> exact;
            std::optional<TopoDS_Shape> occ;
            size_t count = 0;
        };
        std::vector<Side> sides(3);
        auto t = now();
        const ssi::CutEdges ours = ssi::Intersection(sa, sb);
        sides[0] = {"ours", seconds(t, now()), ours.refused};
        sides[0].count = ours.edges.size();
        for (const ssi::CutEdge &e : ours.edges)
            for (int k = 0; k <= samples; ++k)
                sides[0].points.push_back(ourPoint(e.curve, (double)k / samples));
        t = now();
        std::optional<TopoDS_Compound> old;
        try {
            old = FlattenedCuts(a, b, 256);
        } catch (const Standard_Failure &) {
        }
        sides[1] = {"old", seconds(t, now()), old ? std::nullopt : std::optional<std::string>("refused")};
        t = now();
        BRepAlgoAPI_Section section(a, b);
        section.Build();
        sides[2] = {"occ", seconds(t, now()), section.IsDone() ? std::nullopt : std::optional<std::string>("failed")};
        if (old)
            sides[1].occ = *old;
        if (section.IsDone())
            sides[2].occ = section.Shape();
        for (size_t k = 1; k < 3; ++k)
            if (sides[k].occ)
                for (TopExp_Explorer e(*sides[k].occ, TopAbs_EDGE); e.More(); e.Next())
                    if (const TopoDS_Edge &edge = TopoDS::Edge(e.Current()); !BRep_Tool::Degenerated(edge)) {
                        ++sides[k].count;
                        double f, l;
                        const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, f, l);
                        for (int j = 0; j <= samples; ++j)
                            sides[k].points.push_back(Vector3Of(c->Value(f + (l - f) * j / samples).XYZ()));
                    }
        for (Side &side : sides)
            for (const Vector3 &p : side.points) {
                const auto [da, fa] = nearestFace(sa, p);
                const auto [db, fb] = nearestFace(sb, p);
                side.off.push_back(std::max(da, db));
                // a point within 1e-6 of both surfaces lies up to 1e-6 / sine of their angle off the cut: measured from the
                // exact cut point across it
                const std::optional<ssi::CutPoint> c = fa && fb ? ssi::CutPointNear(fa->Map(), fb->Map(), p, Vector3{1.0, 0.0, 0.0}) : std::nullopt;
                side.exact.push_back(c && Norm(c->x - p) <= 1e-4 ? c->x : p);
            }
        // how far a point lies from a side's curves
        const auto from = [&](const Side &side, size_t k, const Vector3 &q) {
            if (k > 0) {
                const BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(ToOCC(q)).Vertex(), *side.occ);
                return d.IsDone() ? d.Value() : std::numeric_limits<double>::infinity();
            }
            double nearest = std::numeric_limits<double>::infinity();
            for (const ssi::CutEdge &e : ours.edges) {
                const auto off = [&](double u) { return Norm(ourPoint(e.curve, u) - q); };
                int best = 0;
                for (int j = 1; j <= 64; ++j)
                    if (off(j / 64.0) < off(best / 64.0))
                        best = j;
                nearest = std::min(nearest, off(LeastAt(std::max(best - 1, 0) / 64.0, std::min(best + 1, 64) / 64.0, off)));
            }
            return nearest;
        };
        py::dict out;
        for (size_t k = 0; k < 3; ++k) {
            const Side &side = sides[k];
            double missing = 0.0;
            const bool isEmpty = side.points.empty() || (k > 0 && !side.occ);
            for (size_t j = 0; j < 3; ++j)
                if (j != k)
                    for (size_t i = 0; i < sides[j].points.size(); ++i)
                        if (sides[j].off[i] <= 1e-6)
                            missing = std::max(missing, isEmpty ? std::numeric_limits<double>::infinity() : from(side, k, sides[j].exact[i]));
            py::dict d;
            d["seconds"] = side.seconds;
            d["refused"] = side.refused ? py::object(py::str(*side.refused)) : py::object(py::none());
            d["count"] = side.count;
            d["off"] = side.off.empty() ? 0.0 : *std::max_element(side.off.begin(), side.off.end());
            d["missing"] = missing;
            out[py::str(side.name)] = d;
        }
        return out;
    }, py::arg("a"), py::arg("b"), py::arg("samples") = 16,
          "_SsiThreeWay(a: TopoDS_Shape, b: TopoDS_Shape, samples: int = 16) -> dict\n\n"
          "test hook: two OCC shapes cut three ways: {ours (px3's own B-rep), old (the flattened cut on OCC's), occ "
          "(BRepAlgoAPI_Section): {seconds, refused, count: edges, off: its points' largest distance from either shape's faces, "
          "missing: the other sides' points within 1e-6 of both shapes, their largest distance from its curves}}");
    m.def("_RoundTrip", [](const TopoDS_Shape &shape, const std::vector<double> &fractions) {
        const auto start = std::chrono::steady_clock::now();
        const Shape3d s = Shape3dOf(shape);
        const auto imported = std::chrono::steady_clock::now();
        const TopoDS_Shape out = OccShapeOf(s);
        const auto exported = std::chrono::steady_clock::now();
        py::dict told = RoundTripFacts(shape, out, fractions);
        told["seconds"] = py::make_tuple(std::chrono::duration<double>(imported - start).count(), std::chrono::duration<double>(exported - imported).count());
        return py::make_tuple(TypedShape(out), told);
    }, py::arg("shape"), py::arg("fractions"),
          "_RoundTrip(shape: TopoDS_Shape, fractions: list[float]) -> tuple\n\n"
          "test hook: an OCC shape imported into px3's own B-rep and exported again: (the exported OCC shape, {original, "
          "exported: {valid, volume, volume_fixed_order, area, counts: (solids, shells with a face in none as one, faces, edges without the degenerated ones, vertices on edges)}, "
          "largest_tolerance: the original's, edges: [(the farthest of its points at the fractions and its middle from the "
          "original edge nearest that middle, that edge's tolerance at least 1e-7, its own tolerance)] per exported edge, "
          "vertices: [(distance to the nearest original vertex, that vertex's tolerance at least 1e-7, its own tolerance)], "
          "seconds: (import, export)})");
    m.def("_ExportedCylinder", [](const std::array<double, 3> &origin, const std::array<double, 3> &normal, const std::array<double, 3> &x,
                                  double r, double h, const std::vector<double> &fractions) {
        const TopoDS_Shape s = OccShapeOf(CylinderTestShape(AxisSystem(Pnt3(origin), Vec3(normal), Vec3(x)), r, h, std::nullopt, {}, true));
        return py::make_tuple(TypedShape(s), OccChecks(s, fractions));
    }, py::arg("origin"), py::arg("normal"), py::arg("x"), py::arg("r"), py::arg("h"), py::arg("fractions"),
          "_ExportedCylinder(origin: Point3, normal: Point3, x: Point3, r: float, h: float, fractions: list[float]) -> tuple\n\n"
          "test hook: _CylinderShape's solid exported to OCC: (the OCC shape, what OCC says of it: {valid, volume, area, "
          "vertex_tolerances, edge_tolerances, curves: [(3D curve kind, periodic, weights or None, [point at each fraction of "
          "its range]) or None where degenerated]})");
    m.def("_ExportedTriangles", [](const std::vector<std::array<double, 3>> &points, const std::vector<std::array<uint32_t, 3>> &triangles,
                                   const std::vector<std::vector<uint32_t>> &solids, const std::vector<double> &fractions) {
        std::vector<Vector3> p;
        for (const std::array<double, 3> &q : points)
            p.push_back(Pnt3(q));
        const TopoDS_Shape s = OccShapeOf(TriangleTestShape(p, triangles, solids, std::nullopt, {}));
        return py::make_tuple(TypedShape(s), OccChecks(s, fractions));
    }, py::arg("points"), py::arg("triangles"), py::arg("solids"), py::arg("fractions"),
          "_ExportedTriangles(points: list[Point3], triangles: list[tuple[int, int, int]], solids: list[list[int]], fractions: "
          "list[float]) -> tuple\n\ntest hook: _TriangleShape's solids exported to OCC, as _ExportedCylinder");
    m.def("_ExportedFreeCurves", [](const std::vector<py::tuple> &curves, const std::vector<double> &fractions) {
        Shape3d shape;
        py::list ours;
        for (const py::tuple &spec : curves) {
            const Curve3d c = FreeCurveOf(spec);
            std::visit([&](const auto &k) {
                const uint32_t a = shape.AddVertex(k.Start());
                const uint32_t b = Norm(k.End() - k.Start()) == 0.0 ? a : shape.AddVertex(k.End());
                shape.Add(Edge3d{c, a, b});
                py::list along;
                for (double t : fractions)
                    along.append(Tuple3(k.PointAtFraction(t)));
                ours.append(along);
            }, c);
        }
        const TopoDS_Shape s = OccShapeOf(shape);
        return py::make_tuple(TypedShape(s), OccChecks(s, fractions), ours);
    }, py::arg("curves"), py::arg("fractions"),
          "_ExportedFreeCurves(curves: list[tuple], fractions: list[float]) -> tuple\n\n"
          "test hook: free curves, each (\"line\", a, b), (\"arc\", a, through, b), (\"circle\", centre, normal, r) or "
          "(\"spline\", poles, weights, knots, degree, closed) in px3's layout, exported to OCC as free edges: (the OCC shape, "
          "as _ExportedCylinder, [[our point at each fraction] per curve])");
}
