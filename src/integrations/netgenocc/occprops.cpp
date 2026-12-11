// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/occprops.hpp"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <optional>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GeomAbs_CurveType.hxx>
#include <NCollection_DataMap.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_TShape.hxx>
#include <gp_Circ.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d {

    namespace {

        NCollection_DataMap<TopoDS_Shape, std::string, TopTools_ShapeMapHasher> ids;
        // calls that run without Python's lock (Split, Trim, fillets) read and set ids too: guarded, as netgen guards its shape
        // properties
        std::mutex idsGuard;

        // a sweep pays off once the maps hold some thousand shapes, then each time they have doubled
        constexpr size_t firstSweep = 4096;
        size_t nextSweep = firstSweep;

        // netgen keeps the shapes' properties either in a map with its lock (netgen after 6.2.2607) or in an indexed list of
        // shapes beside a list of properties, without a lock (6.2.2607)
        template <class G>
        concept HasLockedProperties = requires { G::global_shape_mutex; };

        template <class G>
        std::unique_lock<std::mutex> PropertiesLock() {
            if constexpr (HasLockedProperties<G>)
                return std::unique_lock<std::mutex>(G::global_shape_mutex);
            else
                return std::unique_lock<std::mutex>();
        }

        template <class G>
        size_t PropertiesHeld() {
            if constexpr (HasLockedProperties<G>)
                return G::global_shape_properties.size();
            else
                return (size_t)G::global_shape_property_indices.Extent();
        }

        // a key without a shape (netgen asked for the properties of an empty one) is neither counted nor dropped
        template <class G>
        void CountPropertyKeys(std::unordered_map<const TopoDS_TShape *, int> &keys) {
            if constexpr (HasLockedProperties<G>) {
                for (const auto &[shape, p] : G::global_shape_properties)
                    if (!shape.IsNull())
                        ++keys[shape.TShape().get()];
            } else {
                for (int i = 1; i <= G::global_shape_property_indices.Extent(); ++i)
                    if (const TopoDS_Shape &shape = G::global_shape_property_indices(i); !shape.IsNull())
                        ++keys[shape.TShape().get()];
            }
        }

        // the indexed list from its end: OCC's map gives a dropped key's index to its last key, so the last properties move there
        template <class G>
        void DropProperties(const std::unordered_set<const TopoDS_TShape *> &unheld) {
            if constexpr (HasLockedProperties<G>) {
                std::erase_if(G::global_shape_properties, [&](const auto &e) { return unheld.contains(e.first.TShape().get()); });
            } else {
                auto &shapes = G::global_shape_property_indices;
                auto &properties = G::global_shape_properties;
                for (int i = shapes.Extent(); i >= 1; --i)
                    if (unheld.contains(shapes(i).TShape().get())) {
                        if ((size_t)i != properties.size())
                            properties[(size_t)i - 1] = std::move(properties.back());
                        properties.pop_back();
                        shapes.RemoveFromIndex(i);
                    }
            }
        }

        // entries whose shape nothing but these maps holds go: OCC counts a shape's references, each key one. Their shapes then
        // go, and those shapes' sub-shapes may be held by nothing but the maps in turn. Called with idsGuard held
        void SweepUnheld() {
            const std::unique_lock<std::mutex> guard = PropertiesLock<netgen::OCCGeometry>();
            for (;;) {
                std::unordered_map<const TopoDS_TShape *, int> keys;
                for (NCollection_DataMap<TopoDS_Shape, std::string, TopTools_ShapeMapHasher>::Iterator it(ids); it.More(); it.Next())
                    if (!it.Key().IsNull())
                        ++keys[it.Key().TShape().get()];
                CountPropertyKeys<netgen::OCCGeometry>(keys);
                std::unordered_set<const TopoDS_TShape *> unheld;
                for (const auto &[t, n] : keys)
                    if (t->GetRefCount() == n)
                        unheld.insert(t);
                if (unheld.empty())
                    return;
                std::vector<TopoDS_Shape> dropped;
                for (NCollection_DataMap<TopoDS_Shape, std::string, TopTools_ShapeMapHasher>::Iterator it(ids); it.More(); it.Next())
                    if (unheld.contains(it.Key().TShape().get()))
                        dropped.push_back(it.Key());
                for (const TopoDS_Shape &shape : dropped)
                    ids.UnBind(shape);
                DropProperties<netgen::OCCGeometry>(unheld);
            }
        }

        // called with idsGuard held, where an id is added
        void SweepIfDoubled() {
            if ((size_t)ids.Extent() < nextSweep)
                return;
            SweepUnheld();
            nextSweep = std::max(firstSweep, 2 * (size_t)ids.Extent());
        }

        // by Green's theorem along the edges in the plane's coordinates, exact for lines and circles; none where another curve
        // bounds it. o, a corner of the face, keeps the sums of large coordinates from cancelling
        std::optional<Vector3> FlatCentreOf(const TopoDS_Face &face) {
            const std::optional<gp_Pln> plane = FlatPlaneOf(face);
            TopExp_Explorer corner(face, TopAbs_VERTEX);
            if (!plane || !corner.More())
                return std::nullopt;
            const gp_XYZ u = plane->Position().XDirection().XYZ(), v = plane->Position().YDirection().XYZ();
            const gp_XYZ o = BRep_Tool::Pnt(TopoDS::Vertex(corner.Current())).XYZ();
            const auto In2D = [&](const gp_XYZ &p) { return Vertex{(p - o).Dot(u), (p - o).Dot(v)}; };
            Moments m;
            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
                const BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
                const bool forward = e.Current().Orientation() != TopAbs_REVERSED;
                const double f = c.FirstParameter(), l = c.LastParameter();
                if (c.GetType() == GeomAbs_Line) {
                    const Vertex a = In2D(c.Value(f).XYZ()), b = In2D(c.Value(l).XYZ());
                    m += forward ? BoundaryMoments(a, b) : BoundaryMoments(b, a);
                } else if (c.GetType() == GeomAbs_Circle) {
                    const gp_Circ circle = c.Circle();
                    const gp_XYZ x = circle.XAxis().Direction().XYZ();
                    // the circle's angle runs the plane's way round where its axis points along u x v
                    const double turn = circle.Axis().Direction().XYZ().Dot(u.Crossed(v)) > 0.0 ? 1.0 : -1.0;
                    const double at = std::atan2(x.Dot(v), x.Dot(u));
                    const Vertex centre = In2D(circle.Location().XYZ());
                    const double t0 = at + turn * f, t1 = at + turn * l;
                    m += forward ? BoundaryMoments(centre, circle.Radius(), t0, t1) : BoundaryMoments(centre, circle.Radius(), t1, t0);
                } else {
                    return std::nullopt;
                }
            }
            if (m.m == 0.0)
                return std::nullopt;
            return Vector3Of(o + u * (m.su / m.m) + v * (m.sv / m.m));
        }

        using Centred = std::pair<Vector3, TopoDS_Shape>;

        // by coordinate k, then each run of centres that follow each other within tol by the next coordinate
        void SortByCentres(std::span<Centred> pieces, int k, double tol) {
            const auto At = [k](const Centred &p) { return k == 0 ? p.first.x : k == 1 ? p.first.y : p.first.z; };
            std::ranges::sort(pieces, {}, At);
            if (k == 2)
                return;
            size_t start = 0;
            for (size_t i = 1; i <= pieces.size(); ++i)
                if (i == pieces.size() || At(pieces[i]) - At(pieces[i - 1]) > tol) {
                    SortByCentres(pieces.subspan(start, i - start), k + 1, tol);
                    start = i;
                }
        }

    }

    void SetProperties(const TopoDS_Shape &s, const Properties &p) {
        if (!p)
            return;
        netgen::ShapeProperties &prop = netgen::OCCGeometry::GetProperties(s);
        if (p->name)
            prop.name = *p->name;
        if (p->maxh)
            prop.maxh = *p->maxh;
        if (p->minh)
            SetMinH(prop, *p->minh);
        if (p->hpref)
            prop.hpref = *p->hpref;
        if (p->layer)
            prop.layer = *p->layer;
        if (p->col)
            prop.col = netgen::Vec<4>((*p->col)[0], (*p->col)[1], (*p->col)[2], (*p->col)[3]);
        if (p->quad_dominated)
            prop.quad_dominated = *p->quad_dominated;
    }

    void ReplaceProperties(const TopoDS_Shape &s, const Properties &p) {
        if (netgen::OCCGeometry::HaveProperties(s))
            netgen::OCCGeometry::GetProperties(s) = netgen::ShapeProperties();
        SetProperties(s, p);
    }

    std::string IdOf(const TopoDS_Shape &s) {
        const std::lock_guard<std::mutex> guard(idsGuard);
        const std::string *id = ids.Seek(s);
        return id ? *id : std::string();
    }

    void SetIdOf(const TopoDS_Shape &s, const std::string &id) {
        const std::lock_guard<std::mutex> guard(idsGuard);
        ids.Bind(s, id);
        SweepIfDoubled();
    }

    size_t IdCount() {
        const std::lock_guard<std::mutex> guard(idsGuard);
        return (size_t)ids.Extent();
    }

    size_t PropertyCount() {
        const std::unique_lock<std::mutex> guard = PropertiesLock<netgen::OCCGeometry>();
        return PropertiesHeld<netgen::OCCGeometry>();
    }

    void ClearIdsOf(const TopoDS_Shape &s) {
        const std::lock_guard<std::mutex> guard(idsGuard);
        ids.UnBind(s);
        for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
            for (TopExp_Explorer x(s, kind); x.More(); x.Next())
                ids.UnBind(x.Current());
    }

    // a merged shape keeps the first id passed to it
    void PassId(const std::string &id, const TopoDS_Shape &to) {
        const std::lock_guard<std::mutex> guard(idsGuard);
        if (!ids.IsBound(to))
            ids.Bind(to, id);
        SweepIfDoubled();
    }

    // split pieces are numbered under the id in the order of their centres, x, then y, then z; centres within planex's
    // tolerance of each other in a coordinate tie there (a flat piece's centre is exact, another's OCC's integration)
    void PassId(const std::string &id, const TopTools_ListOfShape &pieces) {
        if (pieces.Extent() == 1) {
            PassId(id, pieces.First());
            return;
        }
        std::vector<Centred> ordered;
        double size = 0.0;
        for (const TopoDS_Shape &p : pieces) {
            const std::optional<Vector3> flat = p.ShapeType() == TopAbs_FACE ? FlatCentreOf(TopoDS::Face(p)) : std::nullopt;
            const Vector3 c = flat ? *flat : MassOf(p).center;
            size = std::max({size, std::abs(c.x), std::abs(c.y), std::abs(c.z)});
            ordered.emplace_back(c, p);
        }
        SortByCentres(ordered, 0, Tol(size));
        for (size_t k = 0; k < ordered.size(); ++k)
            PassId(id + "." + std::to_string(k + 1), ordered[k].second);
    }

    // one copy of all the shapes, so what they share stays shared. OCC's safe mode (SetNonDestructive) loses split faces where
    // its arguments share edges, so with the setting on OCC works in its normal mode on this copy. The geometry is copied
    // too: OCC keeps one 2D curve per edge and surface, so parts built apart on one surface object (two quarters of a
    // cylinder) lost the other side of its seam where their edges were merged
    std::vector<TopoDS_Shape> CopiedForOCC(const std::vector<TopoDS_Shape> &shapes) {
        if (!config::state->non_destructive)
            return shapes;
        BRep_Builder builder;
        TopoDS_Compound all;
        builder.MakeCompound(all);
        for (const TopoDS_Shape &s : shapes)
            builder.Add(all, s);
        BRepBuilderAPI_Copy copy(all, true);
        for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX}) {
            TopTools_IndexedMapOfShape subs;
            TopExp::MapShapes(all, kind, subs);
            for (int i = 1; i <= subs.Extent(); ++i) {
                const TopoDS_Shape &made = copy.ModifiedShape(subs(i));
                if (netgen::OCCGeometry::HaveProperties(subs(i)))
                    netgen::OCCGeometry::GetProperties(made).Merge(netgen::OCCGeometry::GetProperties(subs(i)));
                if (const std::string id = IdOf(subs(i)); !id.empty())
                    SetIdOf(made, id);
            }
        }
        std::vector<TopoDS_Shape> out;
        for (TopoDS_Iterator k(copy.Shape()); k.More(); k.Next())
            out.push_back(k.Value());
        return out;
    }

    // an id an operand shares with one before it gets the call's scope and the operand's place in front
    // (Unify.1.2.Box.1.Face.6); a shape two operands share keeps its id, as the boolean keeps it once
    std::vector<TopoDS_Shape> WithIdsApart(std::vector<TopoDS_Shape> operands, const std::string &scope) {
        std::unordered_set<std::string> taken;
        TopTools_IndexedMapOfShape seen;
        for (size_t k = 0; k < operands.size(); ++k) {
            const std::string head = scope + "." + std::to_string(k + 1) + ".";
            std::vector<std::string> given;
            for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX}) {
                TopTools_IndexedMapOfShape subs;
                TopExp::MapShapes(operands[k], kind, subs);
                for (int i = 1; i <= subs.Extent(); ++i) {
                    std::string id = IdOf(subs(i));
                    if (id.empty() || seen.Contains(subs(i)))
                        continue;
                    if (taken.contains(id)) {
                        id = head + id;
                        SetIdOf(subs(i), id);
                    }
                    given.push_back(std::move(id));
                }
                for (int i = 1; i <= subs.Extent(); ++i)
                    seen.Add(subs(i));
            }
            taken.insert(given.begin(), given.end());
        }
        return operands;
    }

}
