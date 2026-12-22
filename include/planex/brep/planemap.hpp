// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    struct PlaneMap {
        AxisSystem frame;

        Vector3 ToXYZ(const Vertex &uv) const { return frame.ToXYZ(uv); }
        Vertex ToUV(const Vector3 &p) const { return frame.ToHV(p); }
        Vector3 Normal(const Vertex &) const { return frame.Normal(); }
        SurfacePartials Partials(const Vertex &) const { return {frame.XDirection(), frame.YDirection(), {}, {}, {}, {}, {}, {}, {}}; }
        double AreaElement(const Vertex &) const { return 1.0; }
        std::vector<Affine2> Seams() const { return {}; }
    };

}
