// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/arc.hpp"
#include "planex/curves/circle.hpp"
#include "planex/curves/line.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    // the curve in the (u, v) of the face that made it; the map is that face's
    template <class E>
    struct Mapped {
        SurfaceMap map;
        E curve;

        Vector3 Start() const { return ToXYZ(map, curve.Start()); }
        Vector3 End() const { return ToXYZ(map, curve.End()); }
        Vector3 PointAtFraction(double t) const { return ToXYZ(map, curve.PointAtFraction(t)); }
    };

    using Line3d = Mapped<Line>;
    using Arc3d = Mapped<Arc>;
    using Circle3d = Mapped<Circle>;
    using Spline3d = Mapped<Spline>;

}
