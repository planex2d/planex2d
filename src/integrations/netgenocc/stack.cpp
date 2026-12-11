// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/stack.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepTools.hxx>
#include <gp_Ax3.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec2d.hxx>

#include "planex/core/timer.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/shape/shapeops.hpp"

namespace planex2d {

    Interface InterfaceAt(const Shape &shape, double z, double q, const ArcFit &arcs, const SplineFit &fit, const Cleanup &cleanup) {
        static Timer t("planex stack interface");
        Region region(t);
        Interface in;
        Shape s = shape;
        s.Translate(Vector3{0.0, 0.0, z});
        for (const TopoDS_Shape &part : ToOCCParts(s, arcs, fit, cleanup, false, &in.edgeOf)) {
            for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next())
                in.caps.push_back(TopoDS::Face(f.Current()));
            for (TopExp_Explorer e(part, TopAbs_EDGE); e.More(); e.Next()) {
                const TopoDS_Edge &edge = TopoDS::Edge(e.Current());
                in.edgeAt.emplace(EdgeKey(edge, q), edge);
                TopoDS_Vertex a, b;
                TopExp::Vertices(edge, a, b);
                in.edgesFrom.emplace(KeyOf(BRep_Tool::Pnt(a), q), edge);
                in.edgesFrom.emplace(KeyOf(BRep_Tool::Pnt(b), q), edge);
            }
            for (TopExp_Explorer v(part, TopAbs_VERTEX); v.More(); v.Next())
                in.vertexAt.emplace(KeyOf(BRep_Tool::Pnt(TopoDS::Vertex(v.Current())), q), TopoDS::Vertex(v.Current()));
        }
        return in;
    }

    // the side walls of the prism as its shell uses them (Generated gives them without that orientation), with the
    // properties of the region's edges they come from
    std::vector<TopoDS_Face> SideWalls(BRepPrimAPI_MakePrism &prism, const TopoDS_Shape &face) {
        TopTools_IndexedMapOfShape baseEdges, capFaces;
        TopExp::MapShapes(face, TopAbs_EDGE, baseEdges);
        TopTools_DataMapOfShapeShape edgeOf;
        for (int k = 1; k <= baseEdges.Extent(); ++k)
            for (const TopoDS_Shape &w : prism.Generated(baseEdges(k)))
                edgeOf.Bind(w, baseEdges(k));
        TopExp::MapShapes(prism.FirstShape(), TopAbs_FACE, capFaces);
        TopExp::MapShapes(prism.LastShape(), TopAbs_FACE, capFaces);
        std::vector<TopoDS_Face> walls;
        for (TopExp_Explorer f(prism.Shape(), TopAbs_FACE); f.More(); f.Next()) {
            if (capFaces.Contains(f.Current()))
                continue;
            if (edgeOf.IsBound(f.Current()) && netgen::OCCGeometry::HaveProperties(edgeOf(f.Current())))
                netgen::OCCGeometry::GetProperties(f.Current()).Merge(netgen::OCCGeometry::GetProperties(edgeOf(f.Current())));
            walls.push_back(TopoDS::Face(f.Current()));
        }
        return walls;
    }

    std::optional<TopoDS_Compound> ChainAlong(const TopoDS_Edge &e, const Interface &in, double q) {
        TopoDS_Vertex a, b;
        TopExp::Vertices(e, a, b);
        double f, l;
        Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
        // a piece lies along the edge within the edge's own tolerance: planex reads an arc whose ends miss its circle with its
        // center moved, off the OCC curve by far more than q
        const double tol = std::max(q, BRep_Tool::Tolerance(e));
        const PointKey end = KeyOf(BRep_Tool::Pnt(b), q);
        PointKey at = KeyOf(BRep_Tool::Pnt(a), q);
        double along = f;
        BRep_Builder builder;
        TopoDS_Compound chain;
        builder.MakeCompound(chain);
        for (size_t steps = 0; at != end; ++steps) {
            std::optional<TopoDS_Edge> next;
            const auto [lo, hi] = in.edgesFrom.equal_range(at);
            for (auto it = lo; it != hi && !next; ++it) {
                double xf, xl;
                Handle(Geom_Curve) xc = BRep_Tool::Curve(it->second, xf, xl);
                GeomAPI_ProjectPointOnCurve on(xc->Value(0.5 * (xf + xl)), c, f, l);
                if (on.NbPoints() > 0 && on.LowerDistance() <= tol && on.LowerDistanceParameter() > along) {
                    next = it->second;
                    along = on.LowerDistanceParameter();
                }
            }
            if (!next || steps > in.edgesFrom.size())
                return std::nullopt;
            TopoDS_Vertex xa, xb;
            TopExp::Vertices(*next, xa, xb);
            const bool forward = KeyOf(BRep_Tool::Pnt(xa), q) == at;
            builder.Add(chain, next->Oriented(forward ? TopAbs_FORWARD : TopAbs_REVERSED));
            at = KeyOf(BRep_Tool::Pnt(forward ? xb : xa), q);
        }
        return chain;
    }

    bool IsOnAnySide(const Wire &region, const std::vector<size_t> &sides, const Vertex &p, double tol) {
        for (size_t i : sides) {
            const bool on = std::visit([&](const auto &e) {
                using E = std::decay_t<decltype(e)>;
                if constexpr (IsCircle<E>)
                    return e.OnCarrier(p, tol);
                else if constexpr (std::is_same_v<E, Spline>)
                    return false;
                else
                    return e.Locate(p, tol) != Location::Off;
            }, region[i]);
            if (on)
                return true;
        }
        return false;
    }

    static void SplitCirclesAtEnds(Wire &r, const ShapeList &interfaces, double tol) {
        std::vector<Vertex> ends;
        for (const Shape &s : interfaces)
            for (const Edge &e : s.Edges()) {
                ends.push_back(StartOf(e));
                if (!IsClosedEdge(e))
                    ends.push_back(EndOf(e));
            }
        std::vector<std::vector<Vertex>> on(r.Size());
        Grid endGrid = Grid::Of(ends, tol);
        std::vector<uint32_t> nearby;
        for (size_t i = 0; i < r.Size(); ++i)
            if (const Circle *c = std::get_if<Circle>(&r[i])) {
                nearby.clear();
                endGrid.InBox(c->Box().Grown(tol), nearby);
                for (uint32_t k : nearby)
                    if (c->OnCarrier(ends[k], tol) && !ends[k].IsClose(c->Start(), tol))
                        on[i].push_back(ends[k]);
            }
        r.SplitAt(on, tol);
    }

    static void SplitAtCorners(ShapeList &interfaces, const std::vector<Vertex> &corners, Grid &cornerGrid, double tol) {
        std::vector<uint32_t> nearby;
        for (Shape &s : interfaces) {
            Wire &w = s.Edges();
            std::vector<std::vector<Vertex>> inside(w.Size());
            for (size_t i = 0; i < w.Size(); ++i) {
                nearby.clear();
                cornerGrid.InBox(BoxOf(w[i]).Grown(tol), nearby);
                std::visit([&](const auto &e) {
                    using E = std::decay_t<decltype(e)>;
                    for (uint32_t k : nearby) {
                        const Vertex &p = corners[k];
                        if constexpr (IsCircle<E>) {
                            if (e.OnCarrier(p, tol) && !p.IsClose(e.Start(), tol))
                                inside[i].push_back(p);
                        } else if constexpr (!std::is_same_v<E, Spline>) {
                            if (e.Locate(p, tol) == Location::Inside)
                                inside[i].push_back(p);
                        }
                    }
                }, w[i]);
            }
            w.SplitAt(inside, tol);
        }
    }

    static void SnapToCorners(ShapeList &interfaces, const Wire &r, const std::vector<Vertex> &corners, Grid &cornerGrid, double tol, double snap) {
        std::vector<uint32_t> nearby;
        std::vector<std::vector<size_t>> sidesAt(corners.size());
        for (size_t i = 0; i < r.Size(); ++i)
            for (const Vertex &p : {StartOf(r[i]), EndOf(r[i])})
                cornerGrid.ForCell(p, [&](size_t k) {
                    if (corners[k] == p)
                        sidesAt[k].push_back(i);
                });
        for (Shape &s : interfaces) {
            std::vector<std::pair<Vertex, Vertex>> moves;
            for (const Vertex &p : s.Edges().Endpoints()) {
                nearby.clear();
                cornerGrid.InBox(BBox::Of(p, p).Grown(snap), nearby);
                for (uint32_t k : nearby)
                    if (corners[k] != p && p.IsClose(corners[k], snap) && IsOnAnySide(r, sidesAt[k], p, tol)) {
                        moves.emplace_back(p, corners[k]);
                        break;
                    }
            }
            s.MoveVertices(moves, tol, snap);
        }
    }

    void ShareCorners(Shape &region, ShapeList &interfaces, double tol, double snap) {
        static Timer t("planex stack corners");
        Region timed(t);
        Wire &r = region.Edges();
        SplitCirclesAtEnds(r, interfaces, tol);
        const std::vector<Vertex> corners = r.Endpoints();
        Grid cornerGrid = Grid::Of(corners, tol);
        SplitAtCorners(interfaces, corners, cornerGrid, tol);
        if (snap > tol)
            SnapToCorners(interfaces, r, corners, cornerGrid, tol, snap);
    }

    std::vector<TopoDS_Face> WallsBetween(const Shape &shared, const std::vector<Interface> &at, size_t i, const std::vector<double> &z, double q,
                                          const ArcFit &arcs, const SplineFit &fit, const Cleanup &inner) {
        static Timer baseTimer("planex stack walls base"), prismTimer("planex stack walls prism"), swapTimer("planex stack walls swap"), applyTimer("planex stack walls apply");
        std::optional<Region> timed(std::in_place, baseTimer);
        Shape base = shared;
        base.Translate(Vector3{0.0, 0.0, z[i + 1]});
        const TopoDS_Shape face = ToOCCShape(base, arcs, fit, inner, false);
        timed.emplace(prismTimer);
        // each face its own prism: OCC's sweep of a compound of many faces costs far more than of each alone (900 squares:
        // 1.23 s against 0.18 s for px3.Pad of them)
        std::vector<TopoDS_Face> walls;
        for (TopExp_Explorer f(face, TopAbs_FACE); f.More(); f.Next()) {
            BRepPrimAPI_MakePrism prism(f.Current(), gp_Vec(0.0, 0.0, z[i] - z[i + 1]));
            const std::vector<TopoDS_Face> sides = SideWalls(prism, f.Current());
            walls.insert(walls.end(), sides.begin(), sides.end());
        }
        timed.emplace(swapTimer);
        BRepTools_ReShape reshape;
        SwapForInterfaces(reshape, walls, at, [&](const gp_Pnt &p) { return std::abs(p.Z() - z[i]) < std::abs(p.Z() - z[i + 1]) ? i : i + 1; }, q);
        timed.emplace(applyTimer);
        std::vector<TopoDS_Face> out;
        ShapeFix_Edge fix;
        for (const TopoDS_Face &w : walls) {
            double u0, u1, v0, v1;
            BRepTools::UVBounds(w, u0, u1, v0, v1);
            const TopoDS_Face swapped = TopoDS::Face(reshape.Apply(w));
            const BRepAdaptor_Surface surface(swapped, false);
            // the interfaces' edges know their curves on the flat caps only: a wall on a cylinder needs them on its
            // surface too, added to the same edges so they stay shared
            for (TopExp_Explorer e(swapped, TopAbs_EDGE); e.More(); e.Next()) {
                const TopoDS_Edge &edge = TopoDS::Edge(e.Current());
                double f, l;
                if (!BRep_Tool::CurveOnSurface(edge, swapped, f, l).IsNull())
                    continue;
                fix.FixAddPCurve(edge, swapped, false);
                // a curve projected onto an extrusion is fitted: its parameters follow the edge's only within a tolerance
                if (surface.GetType() == GeomAbs_SurfaceOfExtrusion)
                    fix.FixSameParameter(edge);
                if (!surface.IsUPeriodic())
                    continue;
                // OCC adds a curve on a closed surface where the projection falls, possibly a period away from the wall's seam
                const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(edge, swapped, f, l);
                const double period = surface.UPeriod();
                const double shift = period * std::floor((0.5 * (u0 + u1) - c->Value(0.5 * (f + l)).X()) / period + 0.5);
                if (shift != 0.0)
                    BRep_Builder().UpdateEdge(edge, Handle(Geom2d_Curve)::DownCast(c->Translated(gp_Vec2d(shift, 0.0))), swapped, BRep_Tool::Tolerance(edge));
            }
            if (netgen::OCCGeometry::HaveProperties(w))
                netgen::OCCGeometry::GetProperties(swapped).Merge(netgen::OCCGeometry::GetProperties(w));
            out.push_back(swapped);
        }
        return out;
    }

    static TopoDS_Solid PrismBetween(const Shape &shared, const std::vector<Interface> &at, size_t i, const std::vector<double> &z, double q, const ArcFit &arcs,
                                     const SplineFit &fit, const Cleanup &inner) {
        BRep_Builder builder;
        TopoDS_Shell shell;
        builder.MakeShell(shell);
        for (const TopoDS_Face &w : WallsBetween(shared, at, i, z, q, arcs, fit, inner))
            builder.Add(shell, w);
        for (const TopoDS_Face &f : at[i].caps)
            builder.Add(shell, f);
        for (const TopoDS_Face &f : at[i + 1].caps)
            builder.Add(shell, f.Reversed());
        shell.Closed(true);
        TopoDS_Solid solid;
        builder.MakeSolid(solid);
        builder.Add(solid, shell);
        return solid;
    }

    // a stack of prisms of one region: interface k (faces, the copper of a PCB layer glued into the region) lies at
    // z[k] from the top, prism i between z[i] and z[i + 1] is the region extruded. Every interface is exported once and is
    // the top of the prism below and the bottom of the one above; the walls' edges and corners are the interfaces' own
    TopoDS_Shape StackedPrisms(const ShapeList &interfaces, const Shape &region, const std::vector<double> &z,
                               const std::vector<std::string> &names, const ArcFit &arcs,
                               const SplineFit &fit, const Cleanup &cleanup) {
        const size_t n = interfaces.size();
        if (n < 2 || z.size() != n || (!names.empty() && names.size() != n - 1))
            throw std::invalid_argument("StackedPrisms: n sections need n heights and n - 1 names");
        // coordinates one rounding apart share a cell, distinct points of the geometry are far more than this apart
        const double q = 1e-9 * std::max(1.0, region.Box().NormInf());
        Shape shared = region;
        ShapeList faces = interfaces;
        Cleanup inner = cleanup;
        inner.merge_slivers_thinner = 0.0;
        if (cleanup.merge_slivers_thinner > 0.0)
            for (Shape &f : faces) {
                Shape merged = f.WithoutSlivers(cleanup.merge_slivers_thinner, true);
                if (cleanup.remove_faces_smaller > 0.0)
                    merged = merged.WithoutSmallFaces(cleanup.remove_faces_smaller, cleanup.merge_small_faces_instead);
                merged.Ids() = f.Ids();
                f = std::move(merged);
            }
        ShareCorners(shared, faces, q, cleanup.remove_edges_smaller);
        std::vector<Interface> at;
        for (size_t k = 0; k < n; ++k)
            at.push_back(InterfaceAt(faces[k], z[k], q, arcs, fit, inner));
        BRep_Builder builder;
        TopoDS_Compound all;
        builder.MakeCompound(all);
        for (size_t i = 0; i + 1 < n; ++i) {
            const TopoDS_Solid solid = PrismBetween(shared, at, i, z, q, arcs, fit, inner);
            if (!names.empty())
                netgen::OCCGeometry::GetProperties(solid).name = names[i];
            builder.Add(all, solid);
        }
        return all;
    }

    namespace {

        Shape InFrame(const Shape &section, const AxisSystem &frame) {
            const AxisSystem &a = section.Axes();
            if (Norm(Cross(a.Normal(), frame.Normal())) > config::state->axes_angle || Dot(a.Normal(), frame.Normal()) < 0.0 ||
                Norm(Cross(a.XDirection(), frame.XDirection())) > config::state->axes_angle || Dot(a.XDirection(), frame.XDirection()) < 0.0)
                throw std::invalid_argument("StackedPrisms: the sections and the region lie on parallel planes with the same h and v axes");
            Shape s = section;
            s.Edges().SetAxes(AxisSystem());
            s.Translate(frame.ToHV(a.Origin()));
            return s;
        }

    }

    TopoDS_Shape StackedPrismsOfSections(const ShapeList &sections, const std::optional<Shape> &region, const std::vector<double> &heights,
                                         const std::vector<std::string> &names, const ArcFit &arcs, const SplineFit &fit, const Cleanup &cleanup) {
        const size_t n = sections.size();
        if (n < 2)
            throw std::invalid_argument("StackedPrisms: give two sections or more");
        if (!heights.empty() && heights.size() != n)
            throw std::invalid_argument("StackedPrisms: n sections need n heights");
        const AxisSystem frame = sections.front().Axes();
        const Shape outline = region ? InFrame(*region, frame) : Unify(ShapeList{InFrame(sections.front(), frame)});
        ShapeList flat;
        std::vector<double> z;
        for (size_t k = 0; k < n; ++k) {
            const Shape s = InFrame(sections[k], frame);
            flat.push_back(region ? Glue(ShapeList{Intersect(ShapeList{s, outline}), outline}) : s);
            z.push_back(heights.empty() ? frame.Height(sections[k].Axes().Origin()) : heights[k] - Dot(frame.Origin(), frame.Normal()));
        }
        for (size_t k = 1; k < n; ++k)
            if (z[k] == z[k - 1] || (k + 1 < n && (z[k] - z[k - 1]) * (z[k + 1] - z[k]) <= 0.0))
                throw std::invalid_argument("StackedPrisms: the sections are not in order along their normal");
        std::vector<std::string> named = names;
        if (z.back() > z.front()) {
            std::reverse(flat.begin(), flat.end());
            std::reverse(z.begin(), z.end());
            std::reverse(named.begin(), named.end());
        }
        const TopoDS_Shape stack = StackedPrisms(flat, outline, z, named, arcs, fit, cleanup);
        gp_Trsf place;
        place.SetDisplacement(gp_Ax3(), ToOCC(frame));
        BRepBuilderAPI_Transform move(stack, place, true);
        PropagateProperties(move, stack);
        return move.Shape();
    }

}
