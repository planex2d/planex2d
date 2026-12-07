// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <TopoDS_Shape.hxx>

#include "planex/assembly/reference.hpp"

namespace planex2d {

    assembly::Reference ReferenceOf(const TopoDS_Shape &s);

}
