// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/curve3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // where a fillet runs over a rounding between two plane walls that is no larger than its ball: the walls' fillets run on to the tip, where their contact lines on
    // the common face cross, and the patches close the corner between them, tangent to both, to the rounding and to the common face at the tip. A chamfer's likewise:
    // a cone from the tip, tangent to both chamfers
    struct CornerDome {
        // side: on that side's fillet; face: drawn on that face of the shape; insteadOf: laid on the face of that drawn border in its place and in that of the stretch of
        // the rounding's edge between the two (a border that ends tangent to that edge does not cut the face cleanly); none of them: between the two patches
        struct Border {
            size_t from = 0, to = 0;
            Curve3d curve;
            std::optional<size_t> side;
            std::optional<uint32_t> face;
            std::optional<size_t> insteadOf;
        };
        // a border in the patch's own (u, v), from its first point to its second
        struct Side {
            size_t border = 0;
            Vertex from, to;
        };
        // isAtTip: V 0 is the tip, a pole row
        struct Patch {
            BSplineMap map;
            std::vector<Side> around;
            bool isAtTip = false;
        };

        uint32_t arc = 0, common = 0, rounding = 0;
        // the arc's ends, each beside its wall
        std::array<uint32_t, 2> vertices{};
        // the tip, then where the fillets' contact lines on the two walls end, then the others
        std::vector<Vector3> points;
        std::vector<Border> borders;
        std::vector<Patch> patches;

        const Vector3 &ContactOn(uint32_t face, uint32_t vertex) const { return points[face == common ? 0 : vertices[0] == vertex ? 1 : 2]; }
    };

    // the edge an arc between a plane and a rounding whose centre a fillet's or chamfer's border on the plane reaches; lengths: on each of the edge's two faces
    bool IsDomed(const Shape3d &s, uint32_t edge, const std::array<double, 2> &lengths);
    // walls: the faces beside the rounding at the arc's start and at its end; inset: the length on the common face, depth: on the walls
    CornerDome CornerDomeOf(const Shape3d &s, uint32_t arc, const std::array<uint32_t, 2> &walls, double inset, double depth, bool isChamfer);

}
