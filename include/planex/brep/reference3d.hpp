// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>

#include "planex/assembly/reference.hpp"
#include "planex/brep/part3d.hpp"

namespace planex2d {

    // what a constraint or a sketch reads of a face, an edge or a vertex of the part; raises for any other kind
    assembly::Reference ReferenceOf(const Part3d &part, Kind3d kind, uint32_t i);

}
