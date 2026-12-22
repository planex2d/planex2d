// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d {

    // a surface's curvature at a point p of it against its unit normal: of the normal sections the largest and the smallest and
    // their unit directions (where the two are equal any two do), positive where the surface bends towards the normal: a ball's
    // outside has -1 / r
    struct FaceCurvature {
        double k1 = 0.0, k2 = 0.0;
        Vector3 d1, d2, normal;

        double Gaussian() const { return k1 * k2; }
        double Mean() const { return 0.5 * (k1 + k2); }

        static FaceCurvature At(const SurfaceMap &map, const Vector3 &p, const Vector3 &normal);
    };

    // of the normal section along the unit tangent d
    double NormalCurvatureAlong(const SurfaceMap &map, const Vector3 &p, const Vector3 &normal, const Vector3 &d);

}
