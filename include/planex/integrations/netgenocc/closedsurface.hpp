// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>

#include <TopoDS_Shape.hxx>
#include <TopoDS_Solid.hxx>

namespace planex2d {

    TopoDS_Solid ClosedSurface(const TopoDS_Shape &surface, const std::string &call);

}
