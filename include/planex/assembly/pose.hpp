// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "planex/constraint_sketch/dual.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::assembly {

    // an instance's unknowns: its translation, then its rotation as a quaternion (w, x, y, z) of any length: the rotation
    // divides by its squared length, a row of its own holds that at one
    constexpr size_t poseSize = 7;

    struct Pose {
        Vector3 t;
        double w = 1.0;
        Vector3 v;

        static Pose At(const std::vector<double> &values, size_t first) {
            return {{values[first], values[first + 1], values[first + 2]}, values[first + 3], {values[first + 4], values[first + 5], values[first + 6]}};
        }
        void Write(std::vector<double> &values, size_t first) const {
            const double q[poseSize] = {t.x, t.y, t.z, w, v.x, v.y, v.z};
            for (size_t k = 0; k < poseSize; ++k)
                values[first + k] = q[k];
        }
        Vector3 Rotated(const Vector3 &a) const {
            const double vv = Dot(v, v);
            return (a * (w * w - vv) + v * (2.0 * Dot(v, a)) + Cross(v, a) * (2.0 * w)) / (w * w + vv);
        }
        Vector3 Placed(const Vector3 &a) const { return Rotated(a) + t; }
        Vector3 Unrotated(const Vector3 &a) const { return Pose{{}, w, -v}.Rotated(a); }
        // turned by angle (radians) about the line through point along unitAxis
        Pose Turned(const Vector3 &point, const Vector3 &unitAxis, double angle) const {
            const double c = std::cos(0.5 * angle);
            const Vector3 k = unitAxis * std::sin(0.5 * angle);
            return {point + planex2d::Rotated(t - point, unitAxis, std::cos(angle), std::sin(angle)), c * w - Dot(k, v), v * c + k * w + Cross(k, v)};
        }
        // the cosine of half the turn from o to it: 1 for none
        double HalfTurnCosine(const Pose &o) const {
            return std::abs(w * o.w + Dot(v, o.v)) / std::sqrt((w * w + Dot(v, v)) * (o.w * o.w + Dot(o.v, o.v)));
        }
    };

    struct DualPose {
        cs::DualVector3 t;
        cs::Dual w;
        cs::DualVector3 v;

        static DualPose At(const std::vector<cs::Dual> &u, size_t first) {
            return {{u[first], u[first + 1], u[first + 2]}, u[first + 3], {u[first + 4], u[first + 5], u[first + 6]}};
        }
        cs::DualVector3 Rotated(const Vector3 &a) const {
            const cs::DualVector3 d = cs::DualOf(a);
            const cs::Dual vv = Dot(v, v);
            return (d * (w * w - vv) + v * (cs::Dual(2.0) * Dot(v, d)) + Cross(v, d) * (cs::Dual(2.0) * w)) * (cs::Dual(1.0) / (w * w + vv));
        }
        cs::DualVector3 Placed(const Vector3 &a) const { return Rotated(a) + t; }
    };

}
