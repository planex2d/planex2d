// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>

#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Dir.hxx>

#include "planex/core/axissystem.hpp"

namespace planex2d {

    TopoDS_Shape ProjectedAlong(const TopoDS_Shape &planar, const AxisSystem &plane, const TopoDS_Face &face, const std::optional<gp_Dir> &direction,
                                bool nearest);
    TopoDS_Shape ProjectedAlongNormals(const TopoDS_Shape &planar, const TopoDS_Face &face);

}
