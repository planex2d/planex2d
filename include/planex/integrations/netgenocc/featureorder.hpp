// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <TopExp.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>

#include "planex/integrations/netgenocc/occprops.hpp"

namespace planex2d {

    // the faces a sweep makes are tagged in the id table: start cap #0, the side of the base's k-th edge #(first + k - 1), end
    // cap #E; the steps after it carry the tags as they carry ids, and SweptOrder reads the feature's face order from them
    template <class Sweep>
    void TagSwept(Sweep &sweep, const TopoDS_Shape &base, int first = 1) {
        TopTools_IndexedMapOfShape edges;
        TopExp::MapShapes(base, TopAbs_EDGE, edges);
        for (int k = 1; k <= edges.Extent(); ++k)
            for (const TopoDS_Shape &f : sweep.Generated(edges(k)))
                if (f.ShapeType() == TopAbs_FACE)
                    SetIdOf(f, "#" + std::to_string(first + k - 1));
        SetIdOf(sweep.FirstShape(), "#0");
        SetIdOf(sweep.LastShape(), "#E");
    }

    inline int EdgeCount(const TopoDS_Shape &s) {
        TopTools_IndexedMapOfShape edges;
        TopExp::MapShapes(s, TopAbs_EDGE, edges);
        return edges.Extent();
    }

    void SwapCapTags(const TopoDS_Shape &s);
    TopoDS_Solid InFaceOrder(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &order);
    std::vector<TopoDS_Face> SweptOrder(const TopoDS_Shape &solid);
    TopoDS_Shape InSweptOrder(const TopoDS_Shape &shape);
    void NumberFaces(const std::vector<TopoDS_Solid> &solids, const std::string &scope);

}
