// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <TopoDS_Shape.hxx>

#include "planex/brep/shape3d.hpp"
#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    TopoDS_Shape OccShapeOf(const Shape3d &s);
    // each subshape with its own entity's properties; a degenerated edge has none
    Shape3 Shape3Of(const Shape3d &s);

}
