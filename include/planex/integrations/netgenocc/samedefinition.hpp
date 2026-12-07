// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>

#include <Geom_Surface.hxx>

#include "planex/integrations/netgenocc/onesurface.hpp"

namespace planex2d {

    std::optional<UVMap> DefinitionMap(const Handle(Geom_Surface) &from, const Handle(Geom_Surface) &to, double size, double tol);

}
