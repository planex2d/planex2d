// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <optional>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/until.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // px3's Hole on the own kernel: a drill's turned outline along dir from a center, as deep as length, to a plane moved by
    // offset, to the target's first or last face along its axis plus offset, or through the target; angles in radians
    class Hole3d {
        public:
            Vector3 dir;
            std::optional<double> length;
            std::optional<AxisSystem> plane;
            // a curved face alone, the end where the axis first meets it
            std::optional<Shape3d> surface;
            Until reach = Until::No;
            double offset = 0.0;
            std::optional<double> pointAngle;
            // the counterbore's diameter and depth, the countersink's diameter and angle
            std::optional<std::pair<double, double>> counterbore, countersink;

            // the k-th hole's tool, a full turn's faces
            Shape3d Tool(const Shape3d &target, const Vector3 &center, double d, size_t k) const;

        private:
            double Depth(const Shape3d &target, const Vector3 &center, size_t k) const;
            std::vector<Vertex> Outline(double r, double depth, bool isThrough, size_t k) const;
    };

}
