// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/shape3.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <optional>

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRep_Tool.hxx>
#include <Geom2d_Curve.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS.hxx>

#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/project.hpp"

namespace planex2d {

    namespace {

        // OCC's approximated fillets meet within 6.5e-5 rad, sharp edges far beyond
        constexpr double tangentAngle = 1e-4;
        constexpr double curvatureRelative = 1e-4;
        // the points along an edge where its two faces are compared
        constexpr int samples = 21;

        bool SameCurvature(double a, double b) { return std::abs(a - b) <= curvatureRelative * std::max(std::abs(a), std::abs(b)); }

        struct Side {
            std::optional<gp_Dir> normal;
            double curvature = 0.0;
        };

        Side SideAt(const TopoDS_Edge &edge, const TopoDS_Face &face, double t, const gp_Vec &tangent) {
            double f, l;
            const Handle(Geom2d_Curve) pcurve = BRep_Tool::CurveOnSurface(edge, face, f, l);
            const gp_Pnt2d uv = pcurve->Value(t);
            const BRepAdaptor_Surface surface(face);
            BRepLProp_SLProps p(surface, uv.X(), uv.Y(), 2, Precision::Confusion());
            if (!p.IsNormalDefined())
                return {};
            const double sign = face.Orientation() == TopAbs_REVERSED ? -1.0 : 1.0;
            const gp_Dir n = sign < 0.0 ? p.Normal().Reversed() : p.Normal();
            if (!p.IsCurvatureDefined())
                return {n, 0.0};
            if (p.IsUmbilic())
                return {n, sign * p.MeanCurvature()};
            gp_Dir most, least;
            p.CurvatureDirections(most, least);
            const double cos = gp_Dir(gp_Vec(n).Crossed(tangent)).Dot(most);
            return {n, sign * (p.MaxCurvature() * cos * cos + p.MinCurvature() * (1.0 - cos * cos))};
        }

        bool FacesContinue(const TopoDS_Edge &edge, const TopoDS_Face &a, const TopoDS_Face &b, Continuity c) {
            const GeomAbs_Shape stored = BRep_Tool::HasContinuity(edge, a, b) ? BRep_Tool::Continuity(edge, a, b) : GeomAbs_C0;
            if (stored >= (c == Continuity::Tangent ? GeomAbs_G1 : GeomAbs_G2))
                return true;
            const BRepAdaptor_Curve curve(edge);
            const double t0 = curve.FirstParameter(), t1 = curve.LastParameter();
            for (int k = 0; k < samples; ++k) {
                const double t = t0 + (t1 - t0) * (double)k / (double)(samples - 1);
                gp_Pnt p;
                gp_Vec tangent;
                curve.D1(t, p, tangent);
                const Side sa = SideAt(edge, a, t, tangent), sb = SideAt(edge, b, t, tangent);
                if (!sa.normal || !sb.normal)
                    continue;
                if (sa.normal->Angle(*sb.normal) > tangentAngle || (c == Continuity::Curvature && !SameCurvature(sa.curvature, sb.curvature)))
                    return false;
            }
            return true;
        }

        struct End {
            gp_Vec away;
            gp_Vec curvature;
        };

        End EndAt(const TopoDS_Vertex &v, const TopoDS_Edge &e) {
            const BRepAdaptor_Curve curve(e);
            const double t = BRep_Tool::Parameter(v, e);
            gp_Pnt p;
            gp_Vec d1, d2;
            curve.D2(t, p, d1, d2);
            const double s = d1.SquareMagnitude();
            const gp_Vec curvature = (d2 - d1 * (d2.Dot(d1) / s)) / s;
            const bool atStart = std::abs(t - curve.FirstParameter()) <= std::abs(t - curve.LastParameter());
            return {atStart ? d1 : d1.Reversed(), curvature};
        }

        bool EdgesContinue(const TopoDS_Vertex &v, const TopoDS_Edge &a, const TopoDS_Edge &b, Continuity c) {
            const End ea = EndAt(v, a), eb = EndAt(v, b);
            if (ea.away.Angle(eb.away.Reversed()) > tangentAngle)
                return false;
            return c == Continuity::Tangent ||
                   (ea.curvature - eb.curvature).Magnitude() <= curvatureRelative * std::max(ea.curvature.Magnitude(), eb.curvature.Magnitude());
        }

        bool Continues(const TopoDS_Shape &across, const TopoDS_Shape &from, const TopoDS_Shape &to, Continuity c) {
            if (c == Continuity::Point)
                return true;
            if (across.ShapeType() == TopAbs_EDGE)
                return FacesContinue(TopoDS::Edge(across), TopoDS::Face(from), TopoDS::Face(to), c);
            return EdgesContinue(TopoDS::Vertex(across), TopoDS::Edge(from), TopoDS::Edge(to), c);
        }

    }

    Shape3::Shape3(const TopoDS_Shape &shape) : shape(shape) { Index(); }

    Shape3::Shape3(const TopoDS_Shape &shape, const std::string &scope) : shape(shape), scope(scope) {
        Index();
        Number(scope);
    }

    void Shape3::Map() {
        constexpr TopAbs_ShapeEnum kinds[] = {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX};
        for (size_t k = 0; k < maps.size(); ++k) {
            maps[k].Clear();
            TopExp::MapShapes(shape, kinds[k], maps[k]);
        }
    }

    void Shape3::Index() {
        Map();
        for (size_t k = 0; k < maps.size(); ++k) {
            props[k].assign((size_t)maps[k].Extent(), nullptr);
            for (int i = 1; i <= maps[k].Extent(); ++i) {
                Properties &p = props[k][(size_t)i - 1];
                p = PropertiesOf(maps[k](i));
                if (std::string given = IdOf(maps[k](i)); !given.empty())
                    p = ChangedProperties(p, [&](ShapeProperties &q) { q.id = std::move(given); });
            }
        }
    }

    // what has no id yet is numbered in the order of the part's lists, after the numbers its scope already gave that kind
    void Shape3::Number(const std::string &scope) {
        constexpr const char *words[] = {"Solid", "Face", "Edge", "Vertex"};
        for (size_t k = 0; k < props.size(); ++k) {
            const std::string head = scope + "." + words[k] + ".";
            int n = 0;
            for (const Properties &p : props[k])
                if (p && p->id && p->id->starts_with(head))
                    n = std::max(n, std::atoi(p->id->c_str() + head.size()));
            for (Properties &p : props[k])
                if (!p || !p->id)
                    p = ChangedProperties(p, [&](ShapeProperties &q) { q.id = head + std::to_string(++n); });
        }
    }

    // without an id the place in the part's list, counted from 1
    std::string Shape3::IdAt(TopAbs_ShapeEnum kind, int i) const {
        const Properties &p = Props(kind, i);
        if (p && p->id)
            return *p->id;
        const char *title = kind == TopAbs_SOLID ? "Solid" : kind == TopAbs_FACE ? "Face" : kind == TopAbs_EDGE ? "Edge" : "Vertex";
        return std::string(title) + "." + std::to_string(i + 1);
    }

    // no other element's id may be it or lie under it: a selection by an id takes what lies under it too
    void Shape3::SetIdAt(TopAbs_ShapeEnum kind, int i, const std::string &id) {
        CheckUserId(id);
        const std::string head = id + ".";
        for (TopAbs_ShapeEnum k : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
            for (int j = 0; j < Count(k); ++j)
                if (const std::string other = IdAt(k, j); (k != kind || j != i) && (other == id || other.starts_with(head)))
                    throw std::invalid_argument("id '" + id + "' is taken in this shape: " + other);
        Properties &p = props[Slot(kind)][(size_t)i];
        p = ChangedProperties(p, [&](ShapeProperties &q) { q.id = id; });
    }

    void Shape3::Replace(const TopoDS_Shape &s) {
        shape = s;
        Index();
        ++changes;
    }

    Shape3 Shape3::Fused(const TopoDS_Shape &other, const std::string &scope) const {
        return Shape3(Unify(WithIdsApart({Exported(), other}, scope), false), scope);
    }
    Shape3 Shape3::Subtracted(const TopoDS_Shape &other, const std::string &scope) const {
        return Shape3(Subtract(WithIdsApart({Exported(), other}, scope), false), scope);
    }
    Shape3 Shape3::Intersected(const TopoDS_Shape &other, const std::string &scope) const {
        return Shape3(Intersect(WithIdsApart({Exported(), other}, scope), false), scope);
    }

    std::vector<int> Shape3::IndicesWithin(TopAbs_ShapeEnum kind, const TopoDS_Shape &sub) const {
        TopTools_IndexedMapOfShape parts;
        TopExp::MapShapes(sub, kind, parts);
        std::vector<int> out;
        for (int i = 1; i <= parts.Extent(); ++i)
            out.push_back(IndexOf(parts(i)));
        return out;
    }

    std::vector<int> Shape3::IndicesAround(TopAbs_ShapeEnum kind, const TopoDS_Shape &sub) const {
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndUniqueAncestors(shape, sub.ShapeType(), kind, owners);
        std::vector<int> out;
        for (const TopoDS_Shape &o : owners.FindFromKey(sub))
            out.push_back(IndexOf(o));
        return out;
    }

    // a move keeps the numbering, so the views taken before it and the part's own properties hold (netgen's table has no
    // minh)
    void Shape3::Transform(const gp_Trsf &t) {
        shape = BRepBuilderAPI_Transform(shape, t, true).Shape();
        Map();
    }

    Shape3 Shape3::Transformed(const gp_Trsf &t) const {
        Shape3 out(*this);
        out.Transform(t);
        return out;
    }

    // a pattern's or an assembly's instance: its place in front of every id, also of one that starts with the place by
    // chance (a group placed as pin around its own instance pin)
    Shape3 Shape3::Prefixed(const std::string &place) const {
        Shape3 out(*this);
        const std::string head = place + ".";
        for (std::vector<Properties> &all : out.props)
            for (Properties &p : all)
                if (p && p->id)
                    p = ChangedProperties(p, [&](ShapeProperties &q) { q.id = head + *q.id; });
        return out;
    }

    // the scope of the call that made the part replaced in front of the ids under it, for an id= given after the part was
    // numbered
    void Shape3::Rename(const std::string &to) {
        if (!scope.empty())
            RenameScope(scope, to);
        scope = to;
    }

    // the ids under from moved under to: a part's feature, made under a scope of its own, takes its number in the part
    void Shape3::RenameScope(const std::string &from, const std::string &to) {
        const std::string head = from + ".";
        for (std::vector<Properties> &all : props)
            for (Properties &p : all)
                if (p && p->id && p->id->starts_with(head))
                    p = ChangedProperties(p, [&](ShapeProperties &q) { q.id = to + "." + q.id->substr(head.size()); });
    }

    TopoDS_Shape Shape3::Exported() const {
        for (size_t k = 0; k < maps.size(); ++k)
            for (int i = 1; i <= maps[k].Extent(); ++i) {
                const Properties &p = props[k][(size_t)i - 1];
                ReplaceProperties(maps[k](i), p);
                if (p && p->id)
                    SetIdOf(maps[k](i), *p->id);
            }
        return shape;
    }

    // a branch counts among the elements chosen from (a face's edges), as in 2D: a box's top edges chain round the top
    // though a side edge meets each corner
    std::vector<int> Shape3::Propagated(TopAbs_ShapeEnum kind, const std::vector<int> &seeds, Continuity c, const std::vector<int> &among) const {
        const TopAbs_ShapeEnum across = kind == TopAbs_FACE ? TopAbs_EDGE : TopAbs_VERTEX;
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndUniqueAncestors(shape, across, kind, owners);
        std::vector<bool> allowed((size_t)Count(kind), false);
        for (int k : among)
            allowed[(size_t)k] = true;
        std::vector<bool> taken((size_t)Count(kind), false);
        for (int s : seeds)
            taken[(size_t)s] = true;
        std::vector<int> out = seeds;
        for (size_t n = 0; n < out.size(); ++n) {
            const TopoDS_Shape &from = SubShape(kind, out[n]);
            for (TopExp_Explorer x(from, across); x.More(); x.Next()) {
                int next = -1, continuing = 0;
                for (const TopoDS_Shape &o : owners.FindFromKey(x.Current()))
                    if (!o.IsSame(from) && allowed[(size_t)IndexOf(o)] && Continues(x.Current(), from, o, c)) {
                        ++continuing;
                        next = IndexOf(o);
                    }
                if (continuing == 1 && !taken[(size_t)next]) {
                    taken[(size_t)next] = true;
                    out.push_back(next);
                }
            }
        }
        return out;
    }

}
