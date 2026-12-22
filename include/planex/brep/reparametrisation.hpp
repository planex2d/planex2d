// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <string>
#include <vector>

#include "planex/brep/bezier.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    // a curve of the loft's network moved onto the common parameters: the monotone cubic Hermite r
    // through the nodes (v_k, t_k) where the curve crosses the other family, slopes min(d_(k-1), d_k) of the chords' slopes
    // d_k, the end slopes the end chords'; each knot of the curve inside (t_k, t_(k+1)) a node at the same fraction of
    // (v_k, v_(k+1)), so C(r(v)) is one polynomial of degree 3 p between neighbouring nodes, composed exactly
    class Reparametrisation {
        public:
            // curve on [0, 1], v and t from 0 to 1, both increasing; at: the curve's points at t (its crossings)
            Reparametrisation(const Curve<double, Vector3> &curve, const std::vector<double> &v, const std::vector<double> &t, const std::vector<Vector3> &at,
                              const std::string &named, const std::string &call);
            const Curve<double, Vector3> &Composed() const { return composed; }
            double At(double v) const;
            // r(v)'s rounding where At gives it
            double Rounding() const { return rounding; }

        private:
            std::vector<double> nodes;
            std::vector<Bezier<double>> pieces;
            Curve<double, Vector3> composed;
            double rounding = 0.0;
    };

}
