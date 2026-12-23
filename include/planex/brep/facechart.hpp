// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <variant>

#include "planex/brep/face3d.hpp"
#include "planex/brep/surfacebends.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    // the plane a face is triangulated in: its (u, v), a cone's distance from the tip and angle about it, each divided by the step the
    // surface's curvature allows, and how far a triangle there lies off the surface
    class FaceChart {
        private:
            const SurfaceMap &map;
            double tolerance, angle;
            Vertex step{1.0, 1.0};
            // a cone's: the angle of its window's middle in the (u, v), and the sine of its half angle
            double middle = 0.0, sine = 1.0;
            SurfaceBends bends;

            void SetSteps(double u, double v);

        public:
            // angle: radians
            FaceChart(const Face3d &face, double tolerance, double angle);

            // the most a circle of this radius may turn between two points
            static double TurnOf(double radius, double tolerance, double angle);

            bool IsPolar() const { return std::holds_alternative<ConeMap>(map); }
            bool IsFlat() const { return std::holds_alternative<PlaneMap>(map); }
            Vertex ToChart(const Vertex &uv) const;
            Vertex ToUV(const Vertex &q) const;
            // the surface's normal, 0 at a pole or a cone's tip, where it has none
            Vector3 NormalAt(const Vertex &uv) const;
            // n: the normals at its corners. Above 1 where the triangle lies farther off the surface than the tolerance or turns more than the angle
            double Excess(const std::array<Vertex, 3> &uv, const std::array<Vector3, 3> &p, const std::array<Vector3, 3> &n) const;
            // above 1 where no triangle on the segment can be within them
            double SegmentExcess(const Vertex &a, const Vertex &b, const Vector3 &p, const Vector3 &q) const;
    };

}
