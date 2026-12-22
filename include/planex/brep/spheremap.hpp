// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cmath>
#include <numbers>
#include <vector>

#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // u = radius * longitude, v = radius * latitude (0 on the equator)
    struct SphereMap {
        AxisSystem frame;
        double radius = 0.0;

        Vector3 Normal(const Vertex &uv) const {
            const double latitude = uv.y / radius;
            return frame.InPlaneDirection(uv.x / radius) * std::cos(latitude) + frame.Normal() * std::sin(latitude);
        }
        Vector3 ToXYZ(const Vertex &uv) const { return frame.Origin() + Normal(uv) * radius; }
        SurfacePartials Partials(const Vertex &uv) const {
            const double a = uv.x / radius, c = std::cos(uv.y / radius), s = std::sin(uv.y / radius);
            const Vector3 out = frame.InPlaneDirection(a), across = frame.XDirection() * -std::sin(a) + frame.YDirection() * std::cos(a);
            const double r2 = radius * radius;
            return {across * c,          frame.Normal() * c - out * s, out * (-c / radius),           across * (-s / radius), Normal(uv) * (-1.0 / radius),
                    across * (-c / r2), out * (s / r2),                across * (-c / r2), (out * s - frame.Normal() * c) * (1.0 / r2)};
        }
        double AreaElement(const Vertex &uv) const { return std::cos(uv.y / radius); }
        Vertex ToUV(const Vector3 &p) const {
            const Vertex q = frame.ToHV(p);
            return {radius * PositiveAngleOf(q), radius * std::atan2(frame.Height(p), Norm(q))};
        }
        std::vector<Affine2> Seams() const { return {Affine2::Translation({2.0 * std::numbers::pi * radius, 0.0})}; }
    };

}
