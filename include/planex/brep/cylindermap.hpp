// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <numbers>
#include <vector>

#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // u = radius * angle, v = height along the frame's normal
    struct CylinderMap {
        AxisSystem frame;
        double radius = 0.0;

        Vector3 Normal(const Vertex &uv) const { return frame.InPlaneDirection(uv.x / radius); }
        double AreaElement(const Vertex &) const { return 1.0; }
        Vector3 ToXYZ(const Vertex &uv) const { return frame.Origin() + Normal(uv) * radius + frame.Normal() * uv.y; }
        SurfacePartials Partials(const Vertex &uv) const {
            const double a = uv.x / radius;
            const Vector3 across = frame.XDirection() * -std::sin(a) + frame.YDirection() * std::cos(a);
            return {across, frame.Normal(), Normal(uv) * (-1.0 / radius), {}, {}, across * (-1.0 / (radius * radius)), {}, {}, {}};
        }
        Vertex ToUV(const Vector3 &p) const { return {radius * PositiveAngleOf(frame.ToHV(p)), frame.Height(p)}; }
        std::vector<Affine2> Seams() const { return {Affine2::Translation({2.0 * std::numbers::pi * radius, 0.0})}; }
    };

}
