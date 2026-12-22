// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>

#include "planex/brep/surfacemap.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d::ssi {

    class RollingBallSurface;

    class RollingBallEnds {
        private:
            std::array<SurfaceMap, 2> ends;
            std::array<std::array<double, 2>, 2> starts;
            double across = 0.0, length = 0.0;

            double UOn(const RollingBallSurface &s, size_t end, double v) const;
            double SlopeOf(const RollingBallSurface &s, size_t end, double u, double v) const;

        public:
            RollingBallEnds(const RollingBallSurface &s, std::array<SurfaceMap, 2> ends, const std::array<std::array<double, 2>, 2> &starts);
            double Length() const { return length; }
            Vertex Along(const RollingBallSurface &s, const Vertex &uv) const;
            Vertex Back(const RollingBallSurface &s, const Vertex &uv) const;
            SurfacePartials PartialsAt(const RollingBallSurface &s, const Vertex &uv) const;
            RollingBallEnds &Translate(const Vector3 &v);
            RollingBallEnds &Mirror(const AxisSystem &plane);
            RollingBallEnds &Scale(const Vector3 &p, double s);
    };

}
