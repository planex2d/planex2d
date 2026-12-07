// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>

namespace planex2d {

    std::vector<TopoDS_Solid> ThickenedRegions(const TopoDS_Face &face, const TopoDS_Shape &outline, double height, const std::string &call);

}
