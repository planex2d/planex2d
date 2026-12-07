// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>

#include "planex/assembly/reference.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::assembly {

    enum class Kind { Concentric, Coincident, Contact, Distance, Angle, Parallel, Perpendicular, Fix, FixX, FixY, FixZ };
    // Auto: the way the parts stand at each solve
    enum class Orientation { Auto, Same, Opposite };

    // value: a Distance's length, an Angle's radians; along: the unit direction in the assembly's axes a fix holds its
    // instance's points at their coordinates along, zero for a Fix of the whole instance
    struct Constraint {
        Kind kind = Kind::Coincident;
        std::array<size_t, 2> instances{};
        std::array<Reference, 2> refs;
        double value = 0.0;
        Orientation orientation = Orientation::Auto;
        Vector3 along;

        bool IsFix() const { return kind == Kind::Fix || kind == Kind::FixX || kind == Kind::FixY || kind == Kind::FixZ; }
        bool HoldsWhole() const { return kind == Kind::Fix && Dot(along, along) == 0.0; }
    };

}
