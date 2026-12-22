// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/roundingband.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

#include <BRepAdaptor_Curve.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomLProp_SLProps.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include "planex/boolean/snap.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/curves/arc.hpp"
#include "planex/curves/line.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/project.hpp"
#include "planex/integrations/netgenocc/shapeexport.hpp"
#include "planex/shape/face.hpp"
#include "planex/shape/shape.hpp"
#include "planex/shape/shapeops.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        // the strip runs this far past the reach (a fraction of it): a face the rounding takes up exactly (OCC 1177, a fillet
        // of the face's width) counts as run past
        constexpr double past = 1e-4;

        // the columns fill the copy half a reach farther than the rounding goes: they only fill, and a face it runs past is
        // extended past the rounding's end
        constexpr double wider = 1.5;

        struct Beside {
            TopoDS_Face face;
            gp_Pln plane;
            gp_Dir into;
        };

        // a plane beside an edge, and the way into the other face where it is a plane too
        struct Side {
            TopoDS_Edge edge;
            Beside at;
            std::optional<gp_Dir> otherInto;
            double reach;
            bool outside;
        };

        TopTools_IndexedDataMapOfShapeListOfShape FacesOfEdges(const TopoDS_Shape &solid) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_EDGE, TopAbs_FACE, owners);
            return owners;
        }

        gp_Pnt Middle(const BRepAdaptor_Curve &c) { return c.Value(0.5 * (c.FirstParameter() + c.LastParameter())); }

        // the outward normal from FlatPlaneOf, the edge run as the face runs it: the face lies on its left about the normal
        std::optional<Beside> BesideOf(const TopoDS_Edge &e, const TopoDS_Face &f) {
            const std::optional<gp_Pln> plane = FlatPlaneOf(f);
            if (!plane)
                return std::nullopt;
            const BRepAdaptor_Curve c(e);
            gp_Pnt m;
            gp_Vec d;
            c.D1(0.5 * (c.FirstParameter() + c.LastParameter()), m, d);
            for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next())
                if (x.Current().IsSame(e)) {
                    const gp_Dir along = x.Current().Orientation() == TopAbs_REVERSED ? gp_Dir(d.Reversed()) : gp_Dir(d);
                    return Beside{f, *plane, plane->Axis().Direction().Crossed(along)};
                }
            return std::nullopt;
        }

        // the face's outward normal at a point on it
        std::optional<gp_Dir> NormalAt(const TopoDS_Face &f, const gp_Pnt &p) {
            const Handle(Geom_Surface) s = BRep_Tool::Surface(f);
            GeomAPI_ProjectPointOnSurf on(p, s);
            if (on.NbPoints() == 0)
                return std::nullopt;
            double u, v;
            on.LowerDistanceParameters(u, v);
            GeomLProp_SLProps props(s, u, v, 1, Precision::Confusion());
            if (!props.IsNormalDefined())
                return std::nullopt;
            return f.Orientation() == TopAbs_REVERSED ? props.Normal().Reversed() : props.Normal();
        }

        double ReachOf(const gp_Dir &a, const gp_Dir &b, const Reach &reach) {
            return reach.isFillet ? reach.size * std::tan(0.5 * a.Angle(b)) : reach.size;
        }

        // the way f's other edge at the corner v leaves it
        std::optional<gp_Dir> Onwards(const TopoDS_Face &f, const TopoDS_Edge &e, const TopoDS_Vertex &v) {
            for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next()) {
                const TopoDS_Edge &g = TopoDS::Edge(x.Current());
                TopoDS_Vertex a, b;
                TopExp::Vertices(g, a, b);
                if (g.IsSame(e) || (!a.IsSame(v) && !b.IsSame(v)))
                    continue;
                const BRepAdaptor_Curve c(g);
                const double t = BRep_Tool::Parameter(v, g);
                gp_Pnt p;
                gp_Vec d;
                c.D1(t, p, d);
                if (d.Magnitude() <= gp::Resolution())
                    return std::nullopt;
                return std::abs(t - c.FirstParameter()) <= std::abs(t - c.LastParameter()) ? gp_Dir(d) : gp_Dir(d.Reversed());
            }
            return std::nullopt;
        }

        // across the strip from the corner v: along the face's next edge to the strip's far side (straight in where that edge
        // runs on along the chain)
        gp_Vec FarFrom(const Beside &at, const TopoDS_Edge &e, const TopoDS_Vertex &v, double width) {
            const gp_Vec in(at.into);
            const std::optional<gp_Dir> onwards = Onwards(at.face, e, v);
            if (!onwards)
                return in * width;
            const double across = gp_Vec(*onwards).Dot(in);
            return std::abs(across) <= 1e-9 ? in * width : gp_Vec(*onwards) * (width / across);
        }

        AxisSystem AxesOf(const gp_Pln &plane) {
            return AxesAlong(Vector3Of(plane.Location().XYZ()), Vector3Of(plane.Axis().Direction().XYZ()));
        }

        Shape DiskOf(const Vertex &center, double r, const AxisSystem &axes) {
            Wire w(axes);
            const Vertex a = center + Vertex{r, 0.0}, b = center - Vertex{r, 0.0};
            w.Add(Arc(a, b, center, true));
            w.Add(Arc(b, a, center, true));
            return Shape(std::move(w), nullptr);
        }

        // an arc's strip: between it and its offset into the face, the ends radial (the joints of a chain run on
        // tangentially); a whole circle's a ring
        Shape ArcStripOf(const Side &s, const AxisSystem &axes, double width) {
            const BRepAdaptor_Curve c(s.edge);
            const gp_Circ circle = c.Circle();
            const auto hv = [&](const gp_Pnt &p) { return axes.ToHV(Vector3Of(p.XYZ())); };
            const Vertex center = hv(circle.Location()), a = hv(c.Value(c.FirstParameter())), b = hv(c.Value(c.LastParameter()));
            const bool inward = gp_Vec(s.at.into).Dot(gp_Vec(Middle(c), circle.Location())) > 0.0;
            const double r = circle.Radius(), offset = inward ? r - width : r + width;
            if (BRep_Tool::IsClosed(s.edge) || a.IsClose(b, 1e-12 * r)) {
                if (offset <= 0.0)
                    return DiskOf(center, r, axes);
                return inward ? Subtract(ShapeList{DiskOf(center, r, axes), DiskOf(center, offset, axes)})
                              : Subtract(ShapeList{DiskOf(center, offset, axes), DiskOf(center, r, axes)});
            }
            const bool ccw = circle.Axis().Direction().Dot(s.at.plane.Axis().Direction()) > 0.0;
            Wire w(axes);
            w.Add(Arc(a, b, center, ccw));
            if (offset <= 0.0) {
                w.Add(Line(b, center));
                w.Add(Line(center, a));
            } else {
                const Vertex bo = center + (b - center) * (offset / r), ao = center + (a - center) * (offset / r);
                w.Add(Line(b, bo));
                w.Add(Arc(bo, ao, center, !ccw));
                w.Add(Line(ao, a));
            }
            return Shape(InitialClean(w), nullptr);
        }

        Shape StripOf(const Side &s, const AxisSystem &axes, double width) {
            if (BRepAdaptor_Curve(s.edge).GetType() == GeomAbs_Circle)
                return ArcStripOf(s, axes, width);
            TopoDS_Vertex a, b;
            TopExp::Vertices(s.edge, a, b);
            const gp_Pnt pa = BRep_Tool::Pnt(a), pb = BRep_Tool::Pnt(b);
            const auto hv = [&](const gp_Pnt &p) { return axes.ToHV(Vector3Of(p.XYZ())); };
            std::vector<Vertex> corners{hv(pa), hv(pb), hv(pb.Translated(FarFrom(s.at, s.edge, b, width))),
                                        hv(pa.Translated(FarFrom(s.at, s.edge, a, width)))};
            double area = 0.0;
            for (size_t k = 0; k < corners.size(); ++k)
                area += Cross(corners[k], corners[(k + 1) % corners.size()]);
            if (area < 0.0)
                std::reverse(corners.begin(), corners.end());
            Wire w(axes);
            for (size_t k = 0; k < corners.size(); ++k)
                w.Add(Line(corners[k], corners[(k + 1) % corners.size()]));
            return Shape(std::move(w), nullptr);
        }

        bool IsWhollyOn(const TopoDS_Face &f, const gp_Pln &plane, double tol) {
            for (TopExp_Explorer v(f, TopAbs_VERTEX); v.More(); v.Next())
                if (plane.Distance(BRep_Tool::Pnt(TopoDS::Vertex(v.Current()))) > tol)
                    return false;
            return true;
        }

        // every face of the solid in the plane facing the same way: faces on one plane beside each other count as one
        Shape RegionOf(const TopoDS_Shape &solid, const gp_Pln &plane, const AxisSystem &axes, double tol) {
            ShapeList faces;
            for (TopExp_Explorer x(solid, TopAbs_FACE); x.More(); x.Next()) {
                const TopoDS_Face &g = TopoDS::Face(x.Current());
                const std::optional<gp_Pln> own = FlatPlaneOf(g);
                if (own && own->Axis().Direction().IsEqual(plane.Axis().Direction(), Precision::Angular()) && IsWhollyOn(g, plane, tol))
                    faces.emplace_back(InitialClean(ProjectedFaceEdges(g, axes)), nullptr);
            }
            return faces.size() == 1 ? faces.front() : Unify(faces);
        }

        // the region with its holes closed: a rounding meeting the face beyond it runs past the face
        Shape FilledOf(const Shape &region) {
            ShapeList outers;
            for (const Face &f : region.Faces())
                outers.emplace_back(f.Outer(), nullptr);
            return outers.size() == 1 ? outers.front() : Unify(outers);
        }

        // where the rounding meets the face (the strip's far side) the face goes on, but where it leaves the face through the
        // face's edge at an open end of the chain (a run-out: the face ending there, OCC 1569; a slanted end): else the
        // rounding is wider than the face, and no fillet tangent to it fits (item 6)
        bool IsMeetingLineOnFace(const Side &s, const AxisSystem &axes, const Shape &filled, bool isOpenAtStart, bool isOpenAtEnd, double tol) {
            TopoDS_Vertex a, b;
            TopExp::Vertices(s.edge, a, b);
            const gp_Pnt pa = BRep_Tool::Pnt(a), pb = BRep_Tool::Pnt(b);
            const auto hv = [&](const gp_Pnt &p) { return axes.ToHV(Vector3Of(p.XYZ())); };
            const Vertex ha = hv(pa), hb = hv(pb);
            const gp_Vec across = gp_Vec(s.at.into) * s.reach;
            const Wire &outline = filled.Edges();
            for (int k = 0; k <= 32; ++k) {
                const Vertex q = hv(pa.Translated(gp_Vec(pa, pb) * (k / 32.0) + across));
                if (outline.Contains(q) || outline.Distance(q) <= tol)
                    continue;
                const Edge *nearest = nullptr;
                double best = std::numeric_limits<double>::infinity();
                for (const Edge &e : outline)
                    if (const double d = Distance(q, e); d < best) {
                        best = d;
                        nearest = &e;
                    }
                const auto isAt = [&](const Vertex &v) { return StartOf(*nearest).IsClose(v, tol) || EndOf(*nearest).IsClose(v, tol); };
                if (!((isOpenAtStart && isAt(ha)) || (isOpenAtEnd && isAt(hb))))
                    return false;
            }
            return true;
        }

        TopoDS_Shape Moved(const TopoDS_Shape &s, const gp_Vec &by) {
            gp_Trsf t;
            t.SetTranslation(by);
            return BRepBuilderAPI_Transform(s, t, true).Shape();
        }

        // a column's side on a face of the solid (a hole's or a boss's wall continued through the rounding) is that face's
        // continuation: its id and properties, so the merge after the Boolean keeps them whichever face comes first
        void NamedAfterFeatures(const TopoDS_Shape &column, const TopoDS_Shape &solid, double size) {
            for (TopExp_Explorer c(column, TopAbs_FACE); c.More(); c.Next())
                for (TopExp_Explorer f(solid, TopAbs_FACE); f.More(); f.Next())
                    if (IsOnOneSurface(TopoDS::Face(c.Current()), TopoDS::Face(f.Current()), size)) {
                        if (const std::string id = IdOf(f.Current()); !id.empty())
                            SetIdOf(c.Current(), id);
                        if (netgen::OCCGeometry::HaveProperties(f.Current()))
                            netgen::OCCGeometry::GetProperties(c.Current()).Merge(netgen::OCCGeometry::GetProperties(f.Current()));
                        break;
                    }
        }

        // where the strip is not the face, as deep either way along its normal as the rounding reaches on the other face
        std::vector<TopoDS_Shape> ColumnsOf(const Shape &missing, const gp_Pln &plane, double depth) {
            std::vector<TopoDS_Shape> out;
            const gp_Vec n(plane.Axis().Direction());
            for (const TopoDS_Shape &part : ToOCCParts(missing, ArcFit{}, SplineFit{},
                                                       Cleanup{.remove_edges_smaller = 0.0, .close_gaps_smaller = 0.0, .remove_free_edges = false,
                                                               .merge_collinear_closer = 0.0},
                                                       false))
                for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next())
                    out.push_back(BRepPrimAPI_MakePrism(Moved(f.Current(), n * -depth), n * (2.0 * depth)).Shape());
            return out;
        }

        // the part the two planes bound at the edge: between the ways into both faces (the material at an outside edge, the
        // air at an inside one), reach far beyond the columns
        TopoDS_Shape SectorOf(const Side &s, double reach) {
            const BRepAdaptor_Curve c(s.edge);
            const gp_Vec t(c.Line().Direction()), u(s.at.into), v(*s.otherInto);
            const gp_Pnt p = c.Value(c.FirstParameter()).Translated(t * -reach);
            BRepBuilderAPI_MakePolygon cut(p, p.Translated(u * reach), p.Translated((u + v) * reach), p.Translated(v * reach), Standard_True);
            const double length = c.LastParameter() - c.FirstParameter();
            return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(cut.Wire(), Standard_True).Face(), t * (length + 2.0 * reach)).Shape();
        }

        // each plane beside an edge (line or arc); flat: every edge a line between two planes (px3's own route takes these)
        std::vector<Side> SidesOf(const TopoDS_Shape &solid, const std::vector<TopoDS_Edge> &edges, const Reach &reach, bool &isFlat) {
            const TopTools_IndexedDataMapOfShapeListOfShape owners = FacesOfEdges(solid);
            std::vector<Side> sides;
            for (const TopoDS_Edge &e : edges) {
                const TopTools_ListOfShape &faces = owners.FindFromKey(e);
                if (faces.Extent() != 2) {
                    isFlat = false;
                    continue;
                }
                const BRepAdaptor_Curve c(e);
                const TopoDS_Face f[2] = {TopoDS::Face(faces.First()), TopoDS::Face(faces.Last())};
                const std::optional<Beside> beside[2] = {BesideOf(e, f[0]), BesideOf(e, f[1])};
                const std::optional<gp_Dir> normal[2] = {beside[0] ? beside[0]->plane.Axis().Direction() : NormalAt(f[0], Middle(c)),
                                                         beside[1] ? beside[1]->plane.Axis().Direction() : NormalAt(f[1], Middle(c))};
                isFlat = isFlat && beside[0] && beside[1] && c.GetType() == GeomAbs_Line;
                if (!normal[0] || !normal[1])
                    continue;
                const double r = ReachOf(*normal[0], *normal[1], reach);
                for (int k = 0; k < 2; ++k)
                    if (beside[k] && (c.GetType() == GeomAbs_Line || c.GetType() == GeomAbs_Circle)) {
                        const bool outside = gp_Vec(beside[k]->into).Dot(gp_Vec(*normal[1 - k])) < 0.0;
                        const std::optional<gp_Dir> into = beside[1 - k] ? std::optional<gp_Dir>(beside[1 - k]->into) : std::nullopt;
                        sides.push_back({e, *beside[k], into, r, outside});
                    }
            }
            return sides;
        }

        double LengthOf(const TopoDS_Edge &e) { return GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e)); }

        TopoDS_Compound CompoundOf(const std::vector<TopoDS_Edge> &edges) {
            BRep_Builder builder;
            TopoDS_Compound c;
            builder.MakeCompound(c);
            for (const TopoDS_Edge &e : edges)
                builder.Add(c, e);
            return c;
        }

        // two chains' strips on a face beside both reach each other
        bool AreMeeting(const std::vector<Side> &sa, const Bnd_Box &ba, const std::vector<TopoDS_Edge> &a, const std::vector<Side> &sb,
                        const Bnd_Box &bb, const std::vector<TopoDS_Edge> &b) {
            double far = -1.0;
            for (const Side &x : sa)
                for (const Side &y : sb)
                    if (x.at.face.IsSame(y.at.face))
                        far = std::max(far, (1.0 + past) * (x.reach + y.reach));
            if (far < 0.0 || ba.Distance(bb) > far)
                return false;
            const BRepExtrema_DistShapeShape between(CompoundOf(a), CompoundOf(b));
            return between.IsDone() && between.Value() <= far;
        }

    }

    // per chain, the strip the rounding takes on each plane beside its edges, less the face and its neighbours in the plane:
    // what is left (a hole, a boss's footprint, a slot, a face run past) flags the chain, as do two chains' strips meeting on
    // one face (OCC 1177: fillets on opposite edges of a face as wide as both). Curved faces are not read. With the columns: wider, over what is left, and the same filled by the planes' half-spaces at the edge
    std::vector<Band> BandsOf(const TopoDS_Shape &solid, const std::vector<std::vector<TopoDS_Edge>> &chains, const Reach &reach, bool withColumns) {
        const double size = LargestCoordinate(solid);
        const double tol = std::max(1e-9 * size, Precision::Confusion());
        TopTools_IndexedMapOfShape planes;
        std::vector<Shape> regions;
        const auto regionOf = [&](const Beside &at) -> const Shape & {
            if (const int k = planes.FindIndex(at.face); k > 0)
                return regions[(size_t)k - 1];
            planes.Add(at.face);
            regions.push_back(RegionOf(solid, at.plane, AxesOf(at.plane), tol));
            return regions.back();
        };
        std::vector<Band> bands(chains.size());
        std::vector<std::vector<Side>> sides(chains.size());
        std::vector<Bnd_Box> boxes(chains.size());
        for (size_t c = 0; c < chains.size(); ++c) {
            sides[c] = SidesOf(solid, chains[c], reach, bands[c].isFlat);
            TopTools_IndexedDataMapOfShapeListOfShape cornersOf;
            for (const TopoDS_Edge &e : chains[c]) {
                BRepBndLib::Add(e, boxes[c]);
                TopExp::MapShapesAndUniqueAncestors(e, TopAbs_VERTEX, TopAbs_EDGE, cornersOf);
            }
            const auto isOpen = [&](const TopoDS_Vertex &v) { return cornersOf.FindFromKey(v).Extent() == 1; };
            for (const Side &s : sides[c]) {
                bands[c].reach = std::max(bands[c].reach, s.reach);
                const Shape strip = StripOf(s, AxesOf(s.at.plane), (1.0 + past) * s.reach);
                const Shape &region = regionOf(s.at);
                if (Subtract(ShapeList{strip, region}).Area() <= 1e-2 * past * s.reach * LengthOf(s.edge))
                    continue;
                bands[c].isFlagged = true;
                if (bands[c].isOverrun || BRepAdaptor_Curve(s.edge).GetType() != GeomAbs_Line)
                    continue;
                TopoDS_Vertex a, b;
                TopExp::Vertices(s.edge, a, b);
                bands[c].isOverrun = !IsMeetingLineOnFace(s, AxesOf(s.at.plane), FilledOf(region), isOpen(a), isOpen(b), tol);
            }
        }
        for (size_t a = 0; a < chains.size(); ++a)
            for (size_t b = a + 1; b < chains.size(); ++b)
                if (!(bands[a].isFlagged && bands[b].isFlagged) && AreMeeting(sides[a], boxes[a], chains[a], sides[b], boxes[b], chains[b]))
                    bands[a].isFlagged = bands[b].isFlagged = true;
        if (!withColumns)
            return bands;
        for (size_t c = 0; c < chains.size(); ++c) {
            if (!bands[c].isFlagged || !bands[c].isFlat)
                continue;
            for (const Side &s : sides[c]) {
                const Shape left = Subtract(ShapeList{StripOf(s, AxesOf(s.at.plane), (wider + past) * s.reach), regionOf(s.at)});
                if (left.Area() <= 1e-2 * past * s.reach * LengthOf(s.edge))
                    continue;
                const TopoDS_Shape sector = SectorOf(s, 10.0 * (size + bands[c].reach));
                for (const TopoDS_Shape &column : ColumnsOf(left, s.at.plane, (1.0 + 2.0 * past) * s.reach)) {
                    NamedAfterFeatures(column, solid, size);
                    bands[c].columns.push_back(column);
                    bands[c].filled.push_back(s.outside ? Intersect({column, sector}, false) : Subtract({column, sector}, false));
                }
            }
        }
        return bands;
    }

    // the solid near the edges, the columns in it filled: what OCC rounds in place of the solid
    TopoDS_Shape NearCopy(const TopoDS_Shape &solid, const std::vector<TopoDS_Edge> &edges, double size, const Band &band) {
        Bnd_Box box;
        for (const TopoDS_Edge &e : edges)
            BRepBndLib::Add(e, box);
        box.Enlarge(3.0 * band.reach + size);
        const TopoDS_Shape near = Intersect({solid, BRepPrimAPI_MakeBox(box.CornerMin(), box.CornerMax()).Shape()}, false);
        if (band.columns.empty())
            return near;
        std::vector<TopoDS_Shape> filled{Without(near, band)};
        filled.insert(filled.end(), band.filled.begin(), band.filled.end());
        return Unify(filled, false);
    }

    TopoDS_Shape Without(const TopoDS_Shape &shape, const Band &band) {
        if (band.columns.empty())
            return shape;
        std::vector<TopoDS_Shape> parts{shape};
        parts.insert(parts.end(), band.columns.begin(), band.columns.end());
        return Subtract(parts, false);
    }

}
