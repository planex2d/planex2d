// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cmath>
#include <numbers>
#include <vector>

#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/config.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // u = (majorRadius + minorRadius) * angle about the axis, v = minorRadius * angle about the tube (0 on the outer
    // equator); minorRadius < majorRadius. Else a spindle, |majorRadius| <= minorRadius: the part of the surface where
    // majorRadius + minorRadius cos(v / minorRadius) >= 0, the outer one with majorRadius > 0, the inner (the lemon) with majorRadius < 0; v within +-
    // TubeEnd, whose two ends are its points on the axis
    struct TorusMap {
        AxisSystem frame;
        double majorRadius = 0.0;
        double minorRadius = 0.0;

        Vector3 Normal(const Vertex &uv) const {
            const double tube = uv.y / minorRadius;
            return frame.InPlaneDirection(uv.x / (majorRadius + minorRadius)) * std::cos(tube) + frame.Normal() * std::sin(tube);
        }
        Vector3 ToXYZ(const Vertex &uv) const {
            return frame.Origin() + frame.InPlaneDirection(uv.x / (majorRadius + minorRadius)) * majorRadius + Normal(uv) * minorRadius;
        }
        double AreaElement(const Vertex &uv) const { return (majorRadius + minorRadius * std::cos(uv.y / minorRadius)) / (majorRadius + minorRadius); }
        SurfacePartials Partials(const Vertex &uv) const {
            const double scale = majorRadius + minorRadius, a = uv.x / scale, c = std::cos(uv.y / minorRadius), s = std::sin(uv.y / minorRadius);
            const double reach = majorRadius + minorRadius * c;
            const Vector3 out = frame.InPlaneDirection(a), across = frame.XDirection() * -std::sin(a) + frame.YDirection() * std::cos(a);
            return {across * (reach / scale),
                    frame.Normal() * c - out * s,
                    out * (-reach / (scale * scale)),
                    across * (-s / scale),
                    Normal(uv) * (-1.0 / minorRadius),
                    across * (-reach / (scale * scale * scale)),
                    out * (s / (scale * scale)),
                    across * (-c / (scale * minorRadius)),
                    (out * s - frame.Normal() * c) * (1.0 / (minorRadius * minorRadius))};
        }
        bool IsSpindle() const { return !(minorRadius < majorRadius); }
        double TubeEnd() const { return minorRadius * std::acos(-majorRadius / minorRadius); }
        // a point of the whole spindle surface: on this part, not on the other one
        bool IsOnPart(const Vector3 &p) const {
            const Vector3 q = p - frame.Origin();
            return (Dot(q, q) + majorRadius * majorRadius - minorRadius * minorRadius) * majorRadius >= -Tol(1.0) * minorRadius * minorRadius * minorRadius;
        }
        Vertex ToUV(const Vector3 &p) const {
            const Vertex q = frame.ToHV(p);
            const double out = Norm(q) - majorRadius, h = frame.Height(p);
            return {(majorRadius + minorRadius) * PositiveAngleOf(q), minorRadius * (IsSpindle() ? std::atan2(h, out) : PositiveAngleOf({out, h}))};
        }
        std::vector<Affine2> Seams() const {
            const Affine2 round = Affine2::Translation({2.0 * std::numbers::pi * (majorRadius + minorRadius), 0.0});
            if (IsSpindle())
                return {round};
            return {round, Affine2::Translation({0.0, 2.0 * std::numbers::pi * minorRadius})};
        }
    };

}
