// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/brep/surfacemap.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    // a picture run on past its end in the surface's (u, v), by the length there: straight, or along a circle (bend: its
    // signed curvature, a left turn positive)
    class PictureRun {
        private:
            const SurfaceMap &map;
            Vertex from, along;
            double bend = 0.0;

            PictureRun(const SurfaceMap &map, const Vertex &from, const Vertex &along, double bend) : map(map), from(from), along(along), bend(bend) {}
            Vertex Center() const { return from + Vertex{-along.y, along.x} * (1.0 / bend); }
            // where it leaves the range of the surface's (u, v), infinite where it never does
            double Exit() const;
            double ExitAt(const Vertex &outward, double at) const;

        public:
            static PictureRun From(const SurfaceMap &map, const Edge &picture, bool atEnd, bool keepsCurvature);
            Vertex At(double s) const;
            Edge Piece(double s) const;
            // the length in (u, v) whose curve in space has the length; asFarAs: less where the surface ends or the circle closes
            double ReachOf(double length, bool asFarAs) const;
    };

}
