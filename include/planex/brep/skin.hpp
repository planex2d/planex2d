// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <string>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/reparametrisation.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    // the smooth loft's pole net across the sections (The NURBS Book 10.3): each coupled segment's section curves of
    // one degree and one knot vector, interpolated across in homogeneous coordinates at centripetal spacing averaged over
    // the pole rows of every segment, knots by averaging, of degree min(across, poles across - 1), across 3
    // (cubic) unless the trial asks for 5 (the poles across are the sections plus the end conditions); an
    // end's continuity conditions fix the pole rows next to it
    class Skin {
        public:
            // per pole of the end row: the derivative across, into the loft, and its second derivative where order is 2
            struct End {
                size_t order = 0;
                std::vector<Vector3> d1, d2;
            };

            // segments[j][i]: segment j's curve on section i, all of a segment's matched
            Skin(const std::vector<std::vector<Curve<double, Vector3>>> &segments, size_t startOrder, size_t endOrder, const std::string &call,
                 size_t across = 3);
            // the sections at the given V (a network's common parameters, a spine's stations), its
            // ends' conditions of these orders
            Skin(std::vector<double> at, const std::string &call, size_t startOrder = 0, size_t endOrder = 0);
            double Length() const { return length; }
            const std::vector<double> &At() const { return at; }
            BSplineMap Map(const std::vector<Curve<double, Vector3>> &rows, const std::array<End, 2> &ends, bool isClosed) const;
            // Map's pole net alone, without its picture (a net whose poles stay put along V, as a spine's sections in their
            // frames, has none)
            BSplineMap Net(const std::vector<Curve<double, Vector3>> &rows, const std::array<End, 2> &ends, bool isClosed) const;
            // S_U x S_V proven nonzero on every patch (with the factor of a border row of one point divided out), else
            // refused naming the sections about the box not proven; at: the sections' V
            static void CheckUnfolded(const BSplineMap &map, const std::vector<double> &at, const std::array<bool, 2> &isPointRow, const std::string &call);
            // where the curve (on [0, 1]) crosses the plane through point with normal: per span the roots of
            // normal . (w C - w point) in Chebyshev form, each polished by Newton's steps on the curve's own value
            static std::vector<double> PlaneCrossings(const Curve<double, Vector3> &curve, const Vector3 &point, const Vector3 &normal);
            // the map's line V = at (isAlongU) or U = at against the curve, through r where given (the line's V the curve's
            // r(V)), proven within 5e-8 on every patch the line runs over, else refused naming it
            //
            static void CheckMeets(const BSplineMap &map, bool isAlongU, double at, const Curve<double, Vector3> &curve, const Reparametrisation *r,
                                   const std::string &named, const std::string &call);

        private:
            void Knots();

            std::string call;
            std::vector<double> at;
            std::array<size_t, 2> orders{};
            size_t degree = 1;
            size_t most = 3;
            std::vector<double> knots;
            double length = 0.0;
    };

}
