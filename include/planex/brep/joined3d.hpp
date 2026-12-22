// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>

#include "planex/brep/shape3d.hpp"

namespace planex2d {

    // sheets side by side in one shape joined where their free borders lie within tol of each other: the two faces run on or
    // are trimmed to where their surfaces cross, one edge there for both. Refused, naming the faces, where the surfaces do not
    // cross within tol of both borders
    Shape3d JoinedAcross(const Shape3d &sheets, double tol, const std::string &call);

}
