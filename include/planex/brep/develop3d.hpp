// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>
#include <vector>

#include "planex/brep/face3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/vector3.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    Shape3d Developed(const std::vector<Wire> &wires, const Face3d &face, const std::optional<Vector3> &origin, const std::string &call);

}
