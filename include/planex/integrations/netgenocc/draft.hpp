// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>

namespace planex2d {

    TopoDS_Shape Drafted(const TopoDS_Shape &solid, const std::vector<TopoDS_Face> &faces, const std::vector<std::string> &ids, double angle,
                         const gp_Pln &neutral, const gp_Dir &pull);

}
