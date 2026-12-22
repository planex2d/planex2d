// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/core/config.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/curve.hpp"

namespace planex2d {

    template <class S>
    struct TangentSetting {
        S tension = S(1.0);
        std::optional<S> curvature;
    };

    template <class P>
    void CheckSpline(const std::vector<P> &pts, const std::map<size_t, P> &tangents, bool periodic, double tol,
                     const std::map<size_t, TangentSetting<double>> &settings = {});

    template <class S, class P>
    bool SolveDense(std::vector<std::vector<S>> a, std::vector<P> &b);

    inline double AbsOf(double v) { return std::abs(v); }

    template <class S, class P>
    Curve<S, P> Interpolate(const std::vector<P> &points, const std::vector<size_t> &tangentAt, const std::vector<P> &tangents, bool closed,
                            SplineStyle style, const std::vector<TangentSetting<S>> &settings);

    inline Curve<double, Vertex> Interpolate(const std::vector<Vertex> &points, const std::vector<size_t> &tangentAt,
                                             const std::vector<Vertex> &tangents, bool closed, SplineStyle style = SplineStyle::Averaged,
                                             const std::vector<TangentSetting<double>> &settings = {}) {
        return Interpolate<double, Vertex>(points, tangentAt, tangents, closed, style, settings);
    }

    // the sketch's Spline and px3's: clamped scales the tangents as OCC does, whatever their length
    template <class P>
    Curve<double, P> InterpolatedCurve(const std::vector<P> &pts, const std::map<size_t, P> &tangents, bool periodic, double tol,
                                       SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings);

    // septic Hermite pieces through the points at the given parameters, increasing, each piece from its two ends' first,
    // second and third derivatives along the parameter: continuous through the third derivative, local (a piece depends on
    // its two ends only)
    Curve<double, Vertex> SepticHermite(const std::vector<Vertex> &points, const std::vector<double> &params, const std::vector<Vertex> &d1,
                                        const std::vector<Vertex> &d2, const std::vector<Vertex> &d3);
    Curve<double, Vector3> SepticHermite(const std::vector<Vector3> &points, const std::vector<double> &params, const std::vector<Vector3> &d1,
                                         const std::vector<Vector3> &d2, const std::vector<Vector3> &d3);

}
