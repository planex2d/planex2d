// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    struct FreeSpline3d {
        Curve<double, Vector3> curve;

        Vector3 Start() const { return curve.At(curve.First()); }
        Vector3 End() const { return curve.At(curve.Last()); }
        Vector3 PointAtFraction(double t) const { return curve.At(curve.First() + (curve.Last() - curve.First()) * t); }
        double Distance(const Vector3 &p, double a, double b) const;
        double Distance(const Vector3 &p) const;
        // the index of the nearest of 64 samples along the curve's parameter
        int NearestSample(const Vector3 &p) const;
        // the parameter nearest p, found in the stretch either side of the nearest sample
        double NearestParameter(const Vector3 &p) const;
    };

}
