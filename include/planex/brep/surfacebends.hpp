// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <vector>

#include "planex/brep/surfacemap.hpp"
#include "planex/core/bbox.hpp"

namespace planex2d {

    // bounds of a surface's first and second partials over parts of its (u, v)
    class SurfaceBends {
        public:
            struct Bend {
                double u = 0.0, v = 0.0, uu = 0.0, uv = 0.0, vv = 0.0;

                // the surface over a segment or a triangle of these extents bends by at most this over a constant (8 a segment from its chord,
                // 6 a triangle)
                double Of(double du, double dv) const { return uu * du * du + 2.0 * uv * du * dv + vv * dv * dv; }
                // the larger of each
                Bend With(const Bend &b) const;
            };

        private:
            struct Part {
                BBox over;
                Bend bend;
            };
            // one for the whole surface where there are no parts
            Bend whole;
            std::vector<Part> parts;
            bool isProven = true;

            static Part PartOf(const BSplineMap &m, const BSplineMap::Patch &patch, const BSplineMap::BezierNet &net);

        public:
            // over: the part of the (u, v) asked about later
            SurfaceBends(const SurfaceMap &map, const BBox &over);

            Bend Over(const BBox &box) const;
            // false: no bound is at hand (a fillet, offset or thickened side face), the values are measured on a grid
            bool IsProven() const { return isProven; }
    };

}
