// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>

#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    // refused for a seam of a face, at a point of it: the cut runs beside it nearer than twice the fit, not on it (at a whole
    // ball's pole: past it). A seam is no geometry: the Boolean lays it elsewhere and begins again
    struct SeamInTheWay : std::invalid_argument {
        bool isOfA;
        uint32_t face;
        Vector3 at;

        SeamInTheWay(const std::string &why, bool isOfA, uint32_t face, const Vector3 &at) : std::invalid_argument(why), isOfA(isOfA), face(face), at(at) {}
    };

}
