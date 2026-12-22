// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // the frame's origin is the tip and its normal points into the opening; s = distance from the tip along the cone,
    // (u, v) = s (cos(angle sin halfAngle), -sin(angle sin halfAngle)): the sector mirrored so the normal points outward.
    // The sector plane covers the cone 1 / sin halfAngle times: ToXYZ reads the turn about the tip centred on
    // windowMiddle (radians about the axis)
    struct ConeMap {
        AxisSystem frame;
        double halfAngle = 0.0;
        double windowMiddle = std::numbers::pi;

        double AngleAboutAxis(const Vertex &uv) const {
            const double sine = std::sin(halfAngle);
            const Vertex middle{std::cos(windowMiddle * sine), -std::sin(windowMiddle * sine)};
            return windowMiddle - std::atan2(Cross(middle, uv), Dot(middle, uv)) / sine;
        }
        Vector3 Normal(const Vertex &uv) const {
            return frame.InPlaneDirection(AngleAboutAxis(uv)) * std::cos(halfAngle) - frame.Normal() * std::sin(halfAngle);
        }
        double AreaElement(const Vertex &) const { return 1.0; }
        Vector3 ToXYZ(const Vertex &uv) const {
            const Vector3 along = frame.InPlaneDirection(AngleAboutAxis(uv)) * std::sin(halfAngle) + frame.Normal() * std::cos(halfAngle);
            return frame.Origin() + along * Norm(uv);
        }
        SurfacePartials Partials(const Vertex &uv) const;
        Vertex ToUV(const Vector3 &p) const {
            const double sine = std::sin(halfAngle);
            const Vertex q = frame.ToHV(p);
            const double s = std::max(0.0, Norm(q) * sine + frame.Height(p) * std::cos(halfAngle));
            // the turn nearest windowMiddle, the one ToXYZ reads back
            const double phi = (windowMiddle + std::remainder(PositiveAngleOf(q) - windowMiddle, 2.0 * std::numbers::pi)) * sine;
            return {s * std::cos(phi), -s * std::sin(phi)};
        }
        // on the ruling where the window ends
        Vector3 OnSeam() const {
            const double phi = (windowMiddle - std::numbers::pi) * std::sin(halfAngle);
            return ToXYZ({std::cos(phi), -std::sin(phi)});
        }
        std::vector<Affine2> Seams() const {
            const double turn = -2.0 * std::numbers::pi * std::sin(halfAngle);
            return {Affine2{{std::cos(turn), -std::sin(turn), std::sin(turn), std::cos(turn)}, {}}};
        }
    };

}
