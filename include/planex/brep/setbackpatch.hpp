// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <memory>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // the border's curves in order, each starting where the one before ends; normal: an end arc's plane normal pointing
    // into the patch, a face conic's face normal
    struct SetbackBorder {
        std::array<Vector3, 3> points;
        double weight = 1.0;
        bool isArc = false;
        Vector3 normal;
        // on a curved face: its surface and the conic's points in its (u, v); points then the ends and the tangents' meeting there, normal the
        // face's at the middle
        std::shared_ptr<const SurfaceMap> face;
        std::array<Vertex, 3> uv{};

        Vector3 PointAt(double t) const;
    };

    // piece k sits where curve k - 1 ends and curve k starts: V 0 curve k's first half, U 0 curve k - 1's second half run
    // back, U 1 the spoke from curve k's middle to the centre, V 1 the spoke from curve k - 1's middle
    struct SetbackPatch {
        std::vector<BSplineMap> pieces;
        std::vector<Vector3> middles;
        Vector3 centre;
    };

    SetbackPatch SetbackPatchOf(const std::vector<SetbackBorder> &border, const Vector3 &centre, const Vector3 &normal);

}
