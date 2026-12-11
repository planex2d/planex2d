// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>

namespace planex2d {

    struct RadiusAt {
        gp_Pnt point;
        double r;
    };

    struct PickedEdge {
        TopoDS_Edge edge;
        TopoDS_Face first;
        std::string id;
    };

    bool &RoundingCheckFull();
    TopoDS_Shape Filleted(const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, double r, const std::string &scope);
    TopoDS_Shape Filleted(const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, const std::vector<RadiusAt> &radii,
                          const std::string &scope);
    TopoDS_Shape Chamfered(const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, double d, const std::optional<double> &d2,
                           const std::optional<double> &angle, const std::string &scope);

}
