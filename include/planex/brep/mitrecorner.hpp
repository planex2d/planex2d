// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>

#include "planex/core/vertex.hpp"

namespace planex2d {

    // a quarter turn counterclockwise
    inline Vertex LeftOf(const Vertex &t) { return {-t.y, t.x}; }

    // a sharp corner of a spine of lines and arcs in the spine's plane: where the rails that run beside the two pieces at one
    // offset (to the left of the spine positive) meet. On the outer side both go straight on along the tangents, to the corner's
    // bisector; on the inner side each piece's own rail, a line or a circle about the arc's centre
    class MitreCorner {
        public:
            // a piece at the corner: its unit tangent there and, for an arc, its centre
            struct Rail {
                Vertex tangent;
                std::optional<Vertex> center;
            };
            // the point and its first two derivatives by the offset
            struct Meet {
                Vertex p, d, dd;
            };

        private:
            Vertex at;
            std::array<Rail, 2> rails;
            // the tangent of half the turn, a left turn positive
            double half = 0.0;

        public:
            MitreCorner(const Vertex &at, const Rail &before, const Rail &after);
            bool IsInner(double offset) const { return offset * half > 0.0; }
            bool HasArc() const { return rails[0].center || rails[1].center; }
            Meet OnBisector(double offset) const;
            // on the inner side; none where the rails do not meet
            std::optional<Meet> OnRails(double offset) const;
    };

}
