// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <limits>

#include "planex/core/vector3.hpp"

namespace planex2d {

    struct BBox3 {
        static constexpr double inf = std::numeric_limits<double>::infinity();
        Vector3 lo{inf, inf, inf}, hi{-inf, -inf, -inf};

        void Grow(const Vector3 &p) {
            lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
            hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
        }
        void Grow(const BBox3 &b) {
            lo = {std::min(lo.x, b.lo.x), std::min(lo.y, b.lo.y), std::min(lo.z, b.lo.z)};
            hi = {std::max(hi.x, b.hi.x), std::max(hi.y, b.hi.y), std::max(hi.z, b.hi.z)};
        }
        bool Holds(const BBox3 &b) const {
            return lo.x <= b.lo.x && lo.y <= b.lo.y && lo.z <= b.lo.z && b.hi.x <= hi.x && b.hi.y <= hi.y && b.hi.z <= hi.z;
        }
        bool Holds(const Vector3 &p) const { return lo.x <= p.x && lo.y <= p.y && lo.z <= p.z && p.x <= hi.x && p.y <= hi.y && p.z <= hi.z; }
        BBox3 Common(const BBox3 &b) const {
            BBox3 out;
            out.lo = {std::max(lo.x, b.lo.x), std::max(lo.y, b.lo.y), std::max(lo.z, b.lo.z)};
            out.hi = {std::min(hi.x, b.hi.x), std::min(hi.y, b.hi.y), std::min(hi.z, b.hi.z)};
            return out;
        }
        bool Overlaps(const BBox3 &b, double margin) const {
            return lo.x <= b.hi.x + margin && b.lo.x <= hi.x + margin && lo.y <= b.hi.y + margin && b.lo.y <= hi.y + margin && lo.z <= b.hi.z + margin &&
                   b.lo.z <= hi.z + margin;
        }
    };

}
