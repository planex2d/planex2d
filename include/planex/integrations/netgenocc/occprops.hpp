// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS_Shape.hxx>
#include <occ/occgeom.hpp>

#include "planex/curves/edge.hpp"

namespace planex2d {

    // only netgen versions that have a minh property get it
    template <class P>
    void SetMinH(P &prop, double minh) {
        if constexpr (requires { prop.minh; })
            prop.minh = minh;
    }

    void SetProperties(const TopoDS_Shape &s, const Properties &p);
    void ReplaceProperties(const TopoDS_Shape &s, const Properties &p);

    // px3's ids live next to netgen's table, keyed the same way; "" = none
    std::string IdOf(const TopoDS_Shape &s);
    void SetIdOf(const TopoDS_Shape &s, const std::string &id);
    void PassId(const std::string &id, const TopTools_ListOfShape &pieces);
    void PassId(const std::string &id, const TopoDS_Shape &to);
    void ClearIdsOf(const TopoDS_Shape &s);
    std::vector<TopoDS_Shape> WithIdsApart(std::vector<TopoDS_Shape> operands, const std::string &scope);

    std::vector<TopoDS_Shape> CopiedForOCC(const std::vector<TopoDS_Shape> &shapes);
    size_t IdCount();
    size_t PropertyCount();
    inline TopoDS_Shape CopiedForOCC(const TopoDS_Shape &shape) { return CopiedForOCC(std::vector<TopoDS_Shape>{shape}).front(); }

    // fractions of the OCC curve's parameter range, as netgen's edge division reads them
    inline void SetPartition(const TopoDS_Shape &edge, const std::vector<double> &params) {
        if (params.empty())
            return;
        netgen::Array<double> a(params.size());
        for (size_t i = 0; i < params.size(); ++i)
            a[i] = params[i];
        netgen::OCCGeometry::GetProperties(edge).partition = std::move(a);
    }

    // netgen::PropagateProperties also carries identifications, which needs netgen symbols that are not exported; the builder
    // is any of OCC's with Modified (BRepOffset_MakeOffset is no BRepBuilderAPI_MakeShape)
    template <class Builder>
    void PropagateProperties(Builder &builder, const TopoDS_Shape &original) {
        for (TopAbs_ShapeEnum type : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX}) {
            TopTools_IndexedMapOfShape shapes;
            TopExp::MapShapes(original, type, shapes);
            for (int k = 1; k <= shapes.Extent(); ++k) {
                const TopoDS_Shape &s = shapes(k);
                if (const std::string id = IdOf(s); !id.empty())
                    PassId(id, builder.Modified(s));
                if (!netgen::OCCGeometry::HaveProperties(s))
                    continue;
                netgen::ShapeProperties prop = netgen::OCCGeometry::GetProperties(s);
                for (const TopoDS_Shape &m : builder.Modified(s))
                    netgen::OCCGeometry::GetProperties(m).Merge(prop);
            }
        }
    }

    // OCC's draft leaves the faces it tilts out of Modified; ModifiedShape has them
    template <class Modifier>
    void PropagateToModifiedFaces(Modifier &modifier, const TopoDS_Shape &original) {
        for (TopExp_Explorer f(original, TopAbs_FACE); f.More(); f.Next()) {
            const TopoDS_Shape image = modifier.ModifiedShape(f.Current());
            if (const std::string id = IdOf(f.Current()); !id.empty())
                PassId(id, image);
            if (netgen::OCCGeometry::HaveProperties(f.Current())) {
                const netgen::ShapeProperties prop = netgen::OCCGeometry::GetProperties(f.Current());
                netgen::OCCGeometry::GetProperties(image).Merge(prop);
            }
        }
    }

}
