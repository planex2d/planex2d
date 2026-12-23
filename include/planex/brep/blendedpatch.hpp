// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    // a rational curve over 0 to 1, or a field of tangents along one: (x w, y w, z w, w) by powers of the parameter
    class HomogeneousCurve {
        public:
            using Point = std::array<double, 4>;

        private:
            std::vector<Point> powers;

        public:
            HomogeneousCurve() = default;
            explicit HomogeneousCurve(std::vector<Point> powers) : powers(std::move(powers)) {}
            // the unit arc of less than half a turn from one direction to another, both of unit length; its end weights 1
            static HomogeneousCurve UnitArc(const Vector3 &from, const Vector3 &to);
            // the cubic with these ends and end derivatives
            static HomogeneousCurve Hermite(const Point &a, const Point &da, const Point &b, const Point &db);
            static HomogeneousCurve Hermite(double a, double da, double b, double db, const Vector3 &along);

            const std::vector<Point> &Powers() const & { return powers; }
            std::vector<Point> Powers() && { return std::move(powers); }
            Point At(double t) const;
            HomogeneousCurve Slope() const;
            HomogeneousCurve operator+(const HomogeneousCurve &o) const;
            HomogeneousCurve operator*(const std::vector<double> &factor) const;
            // the weight alone times a point, and times a direction
            HomogeneousCurve Weighted(const Vector3 &p) const;
            HomogeneousCurve WeightedAlong(const Vector3 &direction) const;
            Curve<double, Vector3> ToCurve(const Vector3 &origin) const;
    };

    struct PatchBorder {
        HomogeneousCurve curve, across;
    };

    // the bicubically blended Coons patch of four homogeneous borders with the derivatives across them, top and bottom (V 0 and 1) along U, left and right (U 0 and 1)
    // along V; the borders agree at the corners, there with their derivatives and twists: one rational patch exact on all four, each time in the plane its across lies in
    BSplineMap BlendedPatch(const PatchBorder &top, const PatchBorder &bottom, const PatchBorder &left, const PatchBorder &right, const Vector3 &origin);

}
