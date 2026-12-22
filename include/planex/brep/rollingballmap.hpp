// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <memory>
#include <vector>

#include "planex/brep/surfacepartials.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    namespace ssi {
        class RollingBallSurface;
    }

    // the surface's own (u, v): a face's ends are trim curves in it
    struct RollingBallMap {
        std::shared_ptr<const ssi::RollingBallSurface> surface;

        Vector3 ToXYZ(const Vertex &uv) const;
        Vertex ToUV(const Vector3 &p) const;
        Vector3 Normal(const Vertex &uv) const;
        SurfacePartials Partials(const Vertex &uv) const;
        double AreaElement(const Vertex &uv) const;
        std::vector<Affine2> Seams() const;
        BBox3 Box() const;
        RollingBallMap &Translate(const Vector3 &v);
        RollingBallMap &Rotate(const Axis &axis, double degrees);
        std::array<Vertex, 2> Mirror(const AxisSystem &plane);
        RollingBallMap &Scale(const Vector3 &p, double s);
    };

}
