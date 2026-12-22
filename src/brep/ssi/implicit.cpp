// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/implicit.hpp"

#include <cmath>
#include <type_traits>
#include <variant>

#include "planex/brep/ssi/rollingball.hpp"

namespace planex2d::ssi {

    // each surface as F(x) = 0 about its frame's origin: a plane its height, a cylinder its squared distance from the
    // axis less the radius squared, a sphere's from the centre likewise, a cone (y.a)^2 - |y|^2 cos^2 of its half
    // angle about its tip (both nappes), a torus its quartic
    double EquationReach(const SurfaceMap &map, const Vector3 &x) {
        return std::visit([&](const auto &m) -> double {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, PlaneMap> || std::is_same_v<M, CylinderMap> || std::is_same_v<M, ConeMap> || std::is_same_v<M, SphereMap> ||
                          std::is_same_v<M, TorusMap>)
                return Norm(x - m.frame.Origin());
            else
                return 0.0;
        }, map);
    }

    Implicit EquationNear(const SurfaceMap &map, const Vector3 &x) {
        if (std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map) || std::holds_alternative<NormalSweepMap>(map)) {
            const Vertex uv = ToUV(map, x);
            const Vector3 n = Normalized(Normal(map, uv));
            return {Dot(x - ToXYZ(map, uv), n), n, {}};
        }
        return ImplicitOf(map, x);
    }

    Implicit ImplicitOf(const SurfaceMap &map, const Vector3 &x) {
        return std::visit([&](const auto &m) -> Implicit {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, RollingBallMap>)
                return m.surface->EquationAt(x);
            else if constexpr (std::is_same_v<M, BSplineMap>)
                throw std::invalid_argument("a B-spline face's equation is not used yet");
            else if constexpr (std::is_same_v<M, OffsetMap>)
                throw std::invalid_argument("an offset face's equation is not used yet");
            else if constexpr (std::is_same_v<M, NormalSweepMap>)
                throw std::invalid_argument("a thickened surface's side face's equation is not used yet");
            else {
            const Vector3 y = x - m.frame.Origin(), a = m.frame.Normal();
            const double h = Dot(y, a);
            if constexpr (std::is_same_v<M, PlaneMap>)
                return {h, a, {}};
            else if constexpr (std::is_same_v<M, CylinderMap>) {
                const Vector3 off = y - a * h;
                return {Dot(off, off) - m.radius * m.radius, off * 2.0, Matrix3::Identity().Minus(Matrix3::Outer(a)).Scaled(2.0)};
            } else if constexpr (std::is_same_v<M, SphereMap>)
                return {Dot(y, y) - m.radius * m.radius, y * 2.0, Matrix3::Identity().Scaled(2.0)};
            else if constexpr (std::is_same_v<M, ConeMap>) {
                const double c2 = std::cos(m.halfAngle) * std::cos(m.halfAngle);
                return {h * h - Dot(y, y) * c2, a * (2.0 * h) - y * (2.0 * c2), Matrix3::Outer(a).Minus(Matrix3::Identity().Scaled(c2)).Scaled(2.0)};
            } else {
                const double big2 = m.majorRadius * m.majorRadius, s = Dot(y, y) + big2 - m.minorRadius * m.minorRadius;
                const Matrix3 hessian = Matrix3::Outer(y).Scaled(8.0).Minus(Matrix3::Outer(a).Scaled(-8.0 * big2)).Minus(Matrix3::Identity().Scaled(8.0 * big2 - 4.0 * s));
                return {s * s - 4.0 * big2 * (Dot(y, y) - h * h), y * (4.0 * s) - (y - a * h) * (8.0 * big2), hessian};
            }
            }
        }, map);
    }

}
