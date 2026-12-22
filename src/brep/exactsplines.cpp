// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/exactsplines.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace planex2d {

    namespace {

        // a rational quadratic arc from angle a0 to a1 in pieces of at most a quarter turn: knots by angle (U about the
        // angle at the pieces' ends), its poles' (cos, sin) and weights; a whole turn ends on its first pole exactly
        struct TurnArc {
            std::vector<double> knots, cosines, sines, weights;
        };

        TurnArc ArcOf(double a0, double a1) {
            const size_t n = std::max<size_t>(1, (size_t)std::ceil((a1 - a0) / (0.5 * std::numbers::pi) - 1e-12));
            const double step = (a1 - a0) / (double)n, half = 0.5 * step, w = std::cos(half);
            TurnArc out;
            out.knots = {a0, a0, a0};
            for (size_t k = 0; k < n; ++k) {
                const double b = a0 + step * (double)k;
                if (k > 0) {
                    out.knots.push_back(b);
                    out.knots.push_back(b);
                }
                out.cosines.push_back(std::cos(b));
                out.sines.push_back(std::sin(b));
                out.weights.push_back(1.0);
                out.cosines.push_back(std::cos(b + half) / w);
                out.sines.push_back(std::sin(b + half) / w);
                out.weights.push_back(w);
            }
            const bool isWhole = a1 - a0 >= 2.0 * std::numbers::pi * (1.0 - 1e-12);
            out.cosines.push_back(isWhole ? out.cosines.front() : std::cos(a1));
            out.sines.push_back(isWhole ? out.sines.front() : std::sin(a1));
            out.weights.push_back(1.0);
            out.knots.insert(out.knots.end(), {a1, a1, a1});
            return out;
        }

        // the straight direction's two ends
        TurnArc LineOf(double t0, double t1) { return {{t0, t0, t1, t1}, {t0, t1}, {0.0, 0.0}, {1.0, 1.0}}; }

        // poles (i along U, j along V) from each pair's point, weights the product
        // a turn's arc whole (its last pole its first, exactly): a closed direction
        bool IsWhole(const TurnArc &a) { return a.weights.size() > 2 && a.cosines.back() == a.cosines.front() && a.sines.back() == a.sines.front(); }

        BSplineMap Product(const TurnArc &u, const TurnArc &v, bool isURational, bool isVRational, const auto &pointOf) {
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < u.weights.size(); ++i)
                for (size_t j = 0; j < v.weights.size(); ++j) {
                    poles.push_back(pointOf(i, j));
                    weights.push_back(u.weights[i] * v.weights[j]);
                }
            if (!isURational && !isVRational)
                weights.clear();
            return {isURational ? 2u : 1u, isVRational ? 2u : 1u, u.knots, v.knots, std::move(poles), std::move(weights), isURational && IsWhole(u), isVRational && IsWhole(v)};
        }

    }

    // a cone's window read in polar form about its tip: the box's corners give the turn (none: the tip inside, the whole
    // window's turn) and the farthest distance, its point nearest the tip the least
    BSplineMap ExactBSplineOf(const SurfaceMap &map, const BBox &window) {
        const Vertex corners[4] = {{window.x0, window.y0}, {window.x1, window.y0}, {window.x0, window.y1}, {window.x1, window.y1}};
        if (const PlaneMap *m = std::get_if<PlaneMap>(&map))
            return Product(LineOf(window.x0, window.x1), LineOf(window.y0, window.y1), false, false,
                           [&](size_t i, size_t j) { return m->ToXYZ({i == 0 ? window.x0 : window.x1, j == 0 ? window.y0 : window.y1}); });
        if (const CylinderMap *m = std::get_if<CylinderMap>(&map)) {
            const TurnArc u = ArcOf(window.x0 / m->radius, window.x1 / m->radius), v = LineOf(window.y0, window.y1);
            const AxisSystem &f = m->frame;
            return Product(u, v, true, false, [&](size_t i, size_t j) {
                return f.Origin() + (f.XDirection() * u.cosines[i] + f.YDirection() * u.sines[i]) * m->radius + f.Normal() * v.cosines[j];
            });
        }
        if (const SphereMap *m = std::get_if<SphereMap>(&map)) {
            const TurnArc u = ArcOf(window.x0 / m->radius, window.x1 / m->radius), v = ArcOf(window.y0 / m->radius, window.y1 / m->radius);
            const AxisSystem &f = m->frame;
            return Product(u, v, true, true, [&](size_t i, size_t j) {
                return f.Origin() + ((f.XDirection() * u.cosines[i] + f.YDirection() * u.sines[i]) * v.cosines[j] + f.Normal() * v.sines[j]) * m->radius;
            });
        }
        if (const TorusMap *m = std::get_if<TorusMap>(&map)) {
            const double scale = m->majorRadius + m->minorRadius;
            const TurnArc u = ArcOf(window.x0 / scale, window.x1 / scale), v = ArcOf(window.y0 / m->minorRadius, window.y1 / m->minorRadius);
            const AxisSystem &f = m->frame;
            return Product(u, v, true, true, [&](size_t i, size_t j) {
                return f.Origin() + (f.XDirection() * u.cosines[i] + f.YDirection() * u.sines[i]) * (m->majorRadius + m->minorRadius * v.cosines[j]) +
                       f.Normal() * (m->minorRadius * v.sines[j]);
            });
        }
        if (const ConeMap *m = std::get_if<ConeMap>(&map)) {
            const bool isTipInside = window.x0 <= 0.0 && 0.0 <= window.x1 && window.y0 <= 0.0 && 0.0 <= window.y1;
            double a0 = m->windowMiddle - std::numbers::pi, a1 = m->windowMiddle + std::numbers::pi, far = 0.0;
            if (!isTipInside) {
                a0 = std::numeric_limits<double>::infinity();
                a1 = -a0;
            }
            for (const Vertex &c : corners) {
                far = std::max(far, Norm(c));
                if (!isTipInside) {
                    a0 = std::min(a0, m->AngleAboutAxis(c));
                    a1 = std::max(a1, m->AngleAboutAxis(c));
                }
            }
            const double near = isTipInside ? 0.0 : Norm(Vertex{std::clamp(0.0, window.x0, window.x1), std::clamp(0.0, window.y0, window.y1)});
            const TurnArc u = ArcOf(a0, a1), v = LineOf(near, far);
            const AxisSystem &f = m->frame;
            const double sine = std::sin(m->halfAngle), cosine = std::cos(m->halfAngle);
            return Product(u, v, true, false, [&](size_t i, size_t j) {
                return f.Origin() + ((f.XDirection() * u.cosines[i] + f.YDirection() * u.sines[i]) * sine + f.Normal() * cosine) * v.cosines[j];
            });
        }
        throw std::invalid_argument("only a plane, cylinder, cone, sphere or torus is written as an exact B-spline surface");
    }

}
