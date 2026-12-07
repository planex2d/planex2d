// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include <TopoDS_Shape.hxx>

#include "planex/integrations/netgenocc/shape3.hpp"

namespace planex2d {

    TopoDS_Shape FacesRemoved(const Shape3 &part, const std::vector<int> &faces, const std::vector<int> &keep);

}
