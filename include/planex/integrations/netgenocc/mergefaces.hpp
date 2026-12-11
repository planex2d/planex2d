// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>

namespace planex2d {

    double LargestCoordinate(const TopoDS_Shape &s);
    std::string NamesOf(const std::vector<TopoDS_Face> &group);
    bool IsOnOneSurface(const TopoDS_Face &a, const TopoDS_Face &b, double size);
    std::vector<std::vector<TopoDS_Face>> FacesOnOneSurface(const TopoDS_Shape &shape);
    TopoDS_Shape MergedFaces(const TopoDS_Shape &shape, const std::vector<std::vector<TopoDS_Face>> &groups);
    TopoDS_Shape FacesMerged(const TopoDS_Shape &shape);
    TopoDS_Shape FacesMergedOnImport(const TopoDS_Shape &shape, const std::string &call);

}
