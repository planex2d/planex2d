// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/brepimport.hpp"

#include <BRepAdaptor_Surface.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <Geom2dConvert.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomConvert.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SweptSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/readbody.hpp"
#include "planex/core/timer.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occbsplinesurface.hpp"
#include "planex/integrations/netgenocc/occspline.hpp"

namespace planex2d {

    namespace {

        // gp_Ax2 and gp_Ax3
        template <class A>
        ReadFrame ReadFrameOf(const A &a) {
            return {Vector3Of(a.Location().XYZ()), Vector3Of(a.Direction().XYZ()), Vector3Of(a.XDirection().XYZ()), Vector3Of(a.YDirection().XYZ())};
        }

        Vertex VertexOf(const gp_Pnt2d &p) { return {p.X(), p.Y()}; }

        // its surface may be read as a B-spline: a swept one's too
        bool IsBSplineKind(const TopoDS_Face &face) {
            const GeomAbs_SurfaceType t = BRepAdaptor_Surface(face, Standard_False).GetType();
            return t == GeomAbs_BSplineSurface || t == GeomAbs_OffsetSurface || t == GeomAbs_SurfaceOfExtrusion || t == GeomAbs_SurfaceOfRevolution;
        }

        class ShapeReader {
            private:
                const Shape3 *given;
                bool withPictures;
                TopTools_IndexedMapOfShape vertices, edges, faces, shells, bounding, besideBSpline;
                ReadBody body;

                Properties PropsOf(TopAbs_ShapeEnum kind, int i) const { return given ? given->Props(kind, i) : Properties(); }
                uint32_t IndexOf(const TopoDS_Shape &v) const { return (uint32_t)vertices.FindIndex(v) - 1; }
                ReadFaceUse FaceUseOf(const TopoDS_Shape &f) const { return {(uint32_t)faces.FindIndex(f) - 1, f.Orientation() == TopAbs_REVERSED}; }
                ReadCurve CurveOfEdge(const TopoDS_Edge &e, int index) const;
                ReadSurface SurfaceOfFace(const TopoDS_Face &face, const std::string &name) const;
                std::array<bool, 2> ClosedDirections(const TopoDS_Face &face) const;
                ReadPicture PictureOf(const TopoDS_Edge &use, const TopoDS_Face &face) const;
                std::vector<std::vector<ReadUse>> LoopsOf(const TopoDS_Face &face) const;
                void ReadElements();
                void ReadShells(const TopoDS_Shape &shape);

            public:
                ShapeReader(const TopoDS_Shape &shape, const Shape3 *given, bool withPictures) : given(given), withPictures(withPictures) {
                    TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
                    TopExp::MapShapes(shape, TopAbs_EDGE, edges);
                    TopExp::MapShapes(shape, TopAbs_FACE, faces);
                    TopExp::MapShapes(shape, TopAbs_SHELL, shells);
                    for (int i = 1; i <= faces.Extent(); ++i) {
                        TopExp::MapShapes(faces(i), TopAbs_EDGE, bounding);
                        if (IsBSplineKind(TopoDS::Face(faces(i))))
                            TopExp::MapShapes(faces(i), TopAbs_EDGE, besideBSpline);
                    }
                    ReadElements();
                    ReadShells(shape);
                }
                const ReadBody &Body() const { return body; }
        };

        void ShapeReader::ReadElements() {
            for (int i = 1; i <= vertices.Extent(); ++i) {
                const TopoDS_Vertex &v = TopoDS::Vertex(vertices(i));
                body.vertices.push_back({Vector3Of(BRep_Tool::Pnt(v).XYZ()), BRep_Tool::Tolerance(v), PropsOf(TopAbs_VERTEX, i - 1)});
            }
            for (int i = 1; i <= edges.Extent(); ++i) {
                const TopoDS_Edge e = TopoDS::Edge(edges(i).Oriented(TopAbs_FORWARD));
                const bool isPole = BRep_Tool::Degenerated(e);
                body.edges.push_back({isPole ? ReadCurve{} : CurveOfEdge(e, i - 1), IndexOf(TopExp::FirstVertex(e)), IndexOf(TopExp::LastVertex(e)), isPole, BRep_Tool::Tolerance(e),
                                      PropsOf(TopAbs_EDGE, i - 1)});
            }
            for (int i = 1; i <= faces.Extent(); ++i) {
                const TopoDS_Face face = TopoDS::Face(faces(i).Oriented(TopAbs_FORWARD));
                ReadFace out;
                out.surface = SurfaceOfFace(face, "Shape3dOf: face " + std::to_string(i - 1));
                BRepTools::UVBounds(face, out.range[0], out.range[1], out.range[2], out.range[3]);
                out.isClosed = ClosedDirections(face);
                out.tolerance = BRep_Tool::Tolerance(face);
                out.props = PropsOf(TopAbs_FACE, i - 1);
                out.loops = LoopsOf(face);
                body.faces.push_back(std::move(out));
            }
        }

        void ShapeReader::ReadShells(const TopoDS_Shape &shape) {
            for (int i = 1; i <= shells.Extent(); ++i) {
                body.shells.emplace_back();
                for (TopExp_Explorer f(shells(i), TopAbs_FACE); f.More(); f.Next())
                    body.shells.back().push_back(FaceUseOf(f.Current()));
            }
            for (TopExp_Explorer s(shape, TopAbs_SOLID); s.More(); s.Next()) {
                ReadSolid solid{{}, given ? given->Props(TopAbs_SOLID, given->IndexOf(s.Current())) : Properties()};
                for (TopExp_Explorer h(s.Current(), TopAbs_SHELL); h.More(); h.Next())
                    solid.shells.push_back((uint32_t)shells.FindIndex(h.Current()) - 1);
                body.solids.push_back(std::move(solid));
            }
            for (TopExp_Explorer f(shape, TopAbs_FACE, TopAbs_SHELL); f.More(); f.Next())
                body.looseFaces.push_back(FaceUseOf(f.Current()));
        }

        // a periodic curve as an open one over its period: OCC's cut (`Segment`) of a periodic curve is wrong where the range ends within 1e-9 of the whole period
        template <class C>
        Handle(C) Opened(const Handle(C) &c) {
            if (!c->IsPeriodic())
                return c;
            const Handle(C) out = Handle(C)::DownCast(c->Copy());
            out->SetNotPeriodic();
            return out;
        }

        // an edge of no face keeps its curve, as a B-spline over its own range where it is no line and no circle
        ReadCurve ShapeReader::CurveOfEdge(const TopoDS_Edge &e, int index) const {
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            if (c.IsNull())
                throw std::invalid_argument("Shape3dOf: edge " + std::to_string(index) + " has no curve in space, only pictures on its faces, which is not read yet");
            ReadCurve out = ReadCurveOf(c);
            out.first = f;
            out.last = l;
            const bool isBSpline = out.kind == ReadCurve::Kind::BSpline || out.kind == ReadCurve::Kind::Other;
            if (isBSpline || (!bounding.Contains(e) && out.kind != ReadCurve::Kind::Line && out.kind != ReadCurve::Kind::Circle)) {
                Handle(Geom_BSplineCurve) s = Handle(Geom_BSplineCurve)::DownCast(c);
                if (s.IsNull() || f != s->FirstParameter() || l != s->LastParameter()) {
                    const bool isInPeriod = !s.IsNull() && f >= s->FirstParameter() && l <= s->LastParameter();
                    s = GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(isInPeriod ? Handle(Geom_Curve)(Opened(s)) : c, f, l));
                }
                out.spline = CurveOf(s);
                out.kind = ReadCurve::Kind::BSpline;
                out.first = s->FirstParameter();
                out.last = s->LastParameter();
            }
            return out;
        }

        ReadSurface ShapeReader::SurfaceOfFace(const TopoDS_Face &face, const std::string &name) const {
            const BRepAdaptor_Surface surface(face);
            ReadSurface out;
            switch (surface.GetType()) {
                case GeomAbs_Plane:
                    out.frame = ReadFrameOf(surface.Plane().Position());
                    return out;
                case GeomAbs_Cylinder:
                    out.kind = ReadSurface::Kind::Cylinder;
                    out.frame = ReadFrameOf(surface.Cylinder().Position());
                    out.radius = surface.Cylinder().Radius();
                    return out;
                case GeomAbs_Sphere:
                    out.kind = ReadSurface::Kind::Sphere;
                    out.frame = ReadFrameOf(surface.Sphere().Position());
                    out.radius = surface.Sphere().Radius();
                    return out;
                case GeomAbs_Torus:
                    out.kind = ReadSurface::Kind::Torus;
                    out.frame = ReadFrameOf(surface.Torus().Position());
                    out.radius = surface.Torus().MajorRadius();
                    out.minorRadius = surface.Torus().MinorRadius();
                    return out;
                case GeomAbs_Cone:
                    out.kind = ReadSurface::Kind::Cone;
                    out.frame = ReadFrameOf(surface.Cone().Position());
                    out.frame.origin = Vector3Of(surface.Cone().Apex().XYZ());
                    out.radius = surface.Cone().RefRadius();
                    out.halfAngle = surface.Cone().SemiAngle();
                    return out;
                case GeomAbs_SurfaceOfExtrusion:
                case GeomAbs_SurfaceOfRevolution:
                case GeomAbs_BSplineSurface:
                case GeomAbs_OffsetSurface:
                    break;
                default: {
                    static constexpr const char *kinds[] = {"", "", "", "", "", "a Bezier surface", "", "", "", "an offset surface", "another kind of surface"};
                    throw std::invalid_argument(name + " lies on " + kinds[std::min((int)surface.GetType(), 10)] +
                                                "; only planes, cylinders, cones, spheres, tori, B-spline surfaces, surfaces of "
                                                "revolution and of extrusion and their offsets are imported");
                }
            }
            try {
                Handle(Geom_Surface) held = BRep_Tool::Surface(face);
                const Handle(Geom_OffsetSurface) offset = Handle(Geom_OffsetSurface)::DownCast(held);
                if (surface.GetType() == GeomAbs_OffsetSurface) {
                    if (offset.IsNull())
                        throw std::invalid_argument("its offset surface is trimmed");
                    held = offset->BasisSurface();
                }
                const Handle(Geom_RectangularTrimmedSurface) trimmed = Handle(Geom_RectangularTrimmedSurface)::DownCast(held);
                const Handle(Geom_Surface) basis = trimmed.IsNull() ? held : trimmed->BasisSurface();
                if (basis->IsKind(STANDARD_TYPE(Geom_SweptSurface)))
                    out = SweptSurfaceOf(basis);
                else {
                    out.kind = ReadSurface::Kind::BSpline;
                    out.spline = BSplineMapOf(held);
                }
                out.isOffset = !offset.IsNull();
                out.offset = out.isOffset ? offset->Offset() : 0.0;
                return out;
            } catch (const std::invalid_argument &e) {
                throw std::invalid_argument(name + ": " + e.what());
            }
        }

        // an edge OCC holds closed on the face is a seam: the direction its two pcurves lie a range apart in is closed
        std::array<bool, 2> ShapeReader::ClosedDirections(const TopoDS_Face &face) const {
            std::array<bool, 2> out{};
            for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(x.Current());
                if (!BRep_Tool::IsClosed(e, face))
                    continue;
                double f, l, u0, u1, v0, v1;
                const Handle(Geom2d_Curve) a = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Oriented(TopAbs_FORWARD)), face, f, l);
                const Handle(Geom2d_Curve) b = BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Oriented(TopAbs_REVERSED)), face, f, l);
                const gp_Pnt2d p = a->Value(0.5 * (f + l)), q = b->Value(0.5 * (f + l));
                BRep_Tool::Surface(face)->Bounds(u0, u1, v0, v1);
                out[std::abs(p.X() - q.X()) / (u1 - u0) >= std::abs(p.Y() - q.Y()) / (v1 - v0) ? 0 : 1] = true;
            }
            return out;
        }

        ReadPicture ShapeReader::PictureOf(const TopoDS_Edge &use, const TopoDS_Face &face) const {
            double f, l;
            const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(use, face, f, l);
            ReadPicture out{{VertexOf(c->Value(f)), VertexOf(c->Value(0.5 * (f + l))), VertexOf(c->Value(l))}, {}, {}};
            Handle(Geom2d_Curve) basis = c;
            while (basis->IsKind(STANDARD_TYPE(Geom2d_TrimmedCurve)))
                basis = Handle(Geom2d_TrimmedCurve)::DownCast(basis)->BasisCurve();
            if (const Handle(Geom2d_Line) line = Handle(Geom2d_Line)::DownCast(basis); !line.IsNull())
                out.direction = Vertex{line->Direction().X(), line->Direction().Y()};
            else if (besideBSpline.Contains(use) && !BRep_Tool::Degenerated(use)) {
                const Handle(Geom2d_BSplineCurve) spline = Handle(Geom2d_BSplineCurve)::DownCast(basis);
                const bool isInPeriod = !spline.IsNull() && f >= spline->FirstParameter() && l <= spline->LastParameter();
                out.curve = CurveOf(Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(isInPeriod ? Handle(Geom2d_Curve)(Opened(spline)) : c, f, l)));
            }
            return out;
        }

        std::vector<std::vector<ReadUse>> ShapeReader::LoopsOf(const TopoDS_Face &face) const {
            std::vector<std::vector<ReadUse>> out;
            for (TopExp_Explorer w(face, TopAbs_WIRE); w.More(); w.Next()) {
                out.emplace_back();
                for (BRepTools_WireExplorer x(TopoDS::Wire(w.Current()), face); x.More(); x.Next())
                    out.back().push_back(
                        {(uint32_t)edges.FindIndex(x.Current()) - 1, IndexOf(x.CurrentVertex()), x.Current().Orientation() == TopAbs_REVERSED, withPictures || BRep_Tool::Degenerated(x.Current()) ? std::optional(PictureOf(x.Current(), face)) : std::nullopt});
            }
            return out;
        }

        // given's properties by OCC's map index (TopExp::MapShapes's order, from 0)
        Shape3d Imported(const TopoDS_Shape &shape, const Shape3 *given, bool withPictures) {
            static Timer timing("planex brep import from OCC");
            Region timed(timing);
            return Shape3dOf(ShapeReader(shape, given, withPictures).Body(), "Shape3dOf");
        }

    }

    Shape3d Shape3dOf(const TopoDS_Shape &shape, bool withPictures) { return Imported(shape, nullptr, withPictures); }

    Shape3d Shape3dOf(const Shape3 &shape) { return Imported(shape.OCC(), &shape, true); }

}
