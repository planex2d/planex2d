// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include <TopoDS_Shape.hxx>

namespace planex2d {

    TopoDS_Shape JoinedFaces(const std::vector<TopoDS_Shape> &faces);
    TopoDS_Shape JoinedEdges(const std::vector<TopoDS_Shape> &edges);
    double OwnTolerance(const std::vector<TopoDS_Shape> &shapes);
    TopoDS_Shape SewnFaces(const std::vector<TopoDS_Shape> &faces, double tol);
    TopoDS_Shape ConnectedEdges(const std::vector<TopoDS_Shape> &edges, double tol);
    TopoDS_Shape Joined(const std::vector<TopoDS_Shape> &parts, const std::optional<double> &tol, const std::string &call);

}
