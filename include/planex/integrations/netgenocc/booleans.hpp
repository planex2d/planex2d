// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include <TopoDS_Compound.hxx>
#include <TopoDS_Shape.hxx>

namespace planex2d {

    TopoDS_Shape Unify(const std::vector<TopoDS_Shape> &parts, bool parallel);
    TopoDS_Shape Intersect(const std::vector<TopoDS_Shape> &parts, bool parallel);
    TopoDS_Shape Subtract(const std::vector<TopoDS_Shape> &parts, bool parallel);
    TopoDS_Shape Glue(const std::vector<TopoDS_Shape> &parts, bool parallel);
    TopoDS_Compound CompoundOf(const std::vector<TopoDS_Shape> &parts);

}
