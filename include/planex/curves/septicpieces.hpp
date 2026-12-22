// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <vector>

#include "planex/core/vertex.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/primitiveedge.hpp"

namespace planex2d {

    class SepticPieces {
        private:
            const Curve<double, Vertex> &curve;
            std::vector<double> breaks;
            std::vector<std::array<double, 8>> xs, ys;

        public:
            explicit SepticPieces(const Curve<double, Vertex> &c);
            Vertex At(double u) const { return curve.At(u); }
            Vertex Derivative(double u) const { return curve.Derivative(u); }
            double Project(const Vertex &p, double ua, double ub) const;
            bool IsWithin(const std::vector<PrimitiveEdge> &e, double ua, double ub, double atol) const;
    };

    inline bool IsFitWithin(const SepticPieces &c, const std::vector<PrimitiveEdge> &e, double ua, double ub, double atol) {
        return c.IsWithin(e, ua, ub, atol);
    }

}
