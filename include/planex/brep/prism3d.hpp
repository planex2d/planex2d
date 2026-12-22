// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <optional>
#include <string>

#include "planex/brep/shape3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/until.hpp"
#include "planex/core/vector3.hpp"
#include "planex/shape/face.hpp"

namespace planex2d {

    // px3's prism of a Pad or a Pocket on the own kernel: a face of the profile extruded along its normal or against it
    // (isDown), from length2 behind its plane to length ahead, or to a plane moved by offset along its normal away from the
    // profile, or to a curved face; a Pocket's px.first and px.last reach a face of the target
    class Prism3d {
        public:
            std::string call;
            bool isDown = false;
            // the direction where it is tilted from the normal (dir=), a unit vector
            std::optional<Vector3> slant;
            std::optional<double> length;
            double length2 = 0.0;
            Until reach = Until::No;
            std::optional<AxisSystem> plane;
            // a curved face alone, the end
            std::optional<Shape3d> surface;
            double offset = 0.0;

            void Check(bool hasTarget) const;
            // in a pad's order with px3.Pad's properties
            Shape3d Of(const Face &face) const;
            // the face of the target the prism reaches first or last ahead of the profile, a face along the prism passed;
            // its index in the target's faces
            uint32_t Reached(const Face &face, const Shape3d &target) const;

        private:
            double Sense() const { return isDown ? -1.0 : 1.0; }
            Vector3 Direction(const Face &face) const { return slant ? *slant : face.Axes().Normal() * Sense(); }
            // from `back` behind the profile to `ahead` of it along the direction
            Shape3d Extruded(const Face &face, double ahead, double back) const;
            // the travel along the prism's direction to the plane from the profile's nearest and farthest point
            std::pair<double, double> TravelTo(const AxisSystem &end, const Face &face) const;
            Shape3d EndedAt(const AxisSystem &end, const Face &face) const;
            Shape3d EndedOn(const Shape3d &end, const Face &face) const;
    };

}
