// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>

namespace planex2d {

    TopoDS_Shape GuidedLoft(const std::vector<TopoDS_Shape> &sections, const std::vector<TopoDS_Wire> &guides, bool solid);

}
