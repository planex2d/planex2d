// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>

namespace planex2d {

    // a fillet reaches size * tan(half the angle between the faces' normals) into a face beside its edge, a chamfer its
    // length as it is
    struct Reach {
        double size;
        bool isFillet;
    };

    struct Band {
        bool isFlat = true;
        bool isFlagged = false;
        bool isOverrun = false;
        double reach = 0.0;
        std::vector<TopoDS_Shape> columns;
        std::vector<TopoDS_Shape> filled;
    };

    std::vector<Band> BandsOf(const TopoDS_Shape &solid, const std::vector<std::vector<TopoDS_Edge>> &chains, const Reach &reach, bool withColumns);
    TopoDS_Shape NearCopy(const TopoDS_Shape &solid, const std::vector<TopoDS_Edge> &edges, double size, const Band &band);
    TopoDS_Shape Without(const TopoDS_Shape &shape, const Band &band);

}
