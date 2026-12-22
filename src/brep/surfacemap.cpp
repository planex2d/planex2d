// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/surfacemap.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <type_traits>
#include <utility>
#include <variant>

#include "planex/core/config.hpp"

namespace planex2d {

    namespace {

        double ColumnDot(const std::vector<double> &a, const std::vector<double> &b) {
            double s = 0.0;
            for (size_t i = 0; i < a.size(); ++i)
                s += a[i] * b[i];
            return s;
        }

        // N = U S V^T, d = V S^+ U^T r; singular values below rank_tol times the largest count as zero
        Vector3 LeastChange(const std::vector<Vector3> &normals, const std::vector<double> &r) {
            std::array<std::vector<double>, 3> column;
            for (const Vector3 &n : normals) {
                column[0].push_back(n.x);
                column[1].push_back(n.y);
                column[2].push_back(n.z);
            }
            std::array<Vector3, 3> v{Vector3{1.0, 0.0, 0.0}, Vector3{0.0, 1.0, 0.0}, Vector3{0.0, 0.0, 1.0}};
            // Jacobi converges quadratically: three columns are orthogonal to rounding within a few sweeps
            for (int sweep = 0; sweep < 30; ++sweep) {
                bool isRotated = false;
                for (const auto &[p, q] : {std::pair{0, 1}, std::pair{0, 2}, std::pair{1, 2}}) {
                    const double alpha = ColumnDot(column[p], column[p]), beta = ColumnDot(column[q], column[q]), gamma = ColumnDot(column[p], column[q]);
                    if (std::abs(gamma) <= std::numeric_limits<double>::epsilon() * std::sqrt(alpha * beta))
                        continue;
                    const double zeta = (beta - alpha) / (2.0 * gamma);
                    const double t = (zeta >= 0.0 ? 1.0 : -1.0) / (std::abs(zeta) + std::sqrt(1.0 + zeta * zeta));
                    const double c = 1.0 / std::sqrt(1.0 + t * t), s = c * t;
                    for (size_t i = 0; i < column[p].size(); ++i) {
                        const double a = column[p][i];
                        column[p][i] = c * a - s * column[q][i];
                        column[q][i] = s * a + c * column[q][i];
                    }
                    const Vector3 a = v[p];
                    v[p] = a * c - v[q] * s;
                    v[q] = a * s + v[q] * c;
                    isRotated = true;
                }
                if (!isRotated)
                    break;
            }
            std::array<double, 3> sigma{};
            double largest = 0.0;
            for (int c = 0; c < 3; ++c)
                largest = std::max(largest, sigma[c] = std::sqrt(ColumnDot(column[c], column[c])));
            Vector3 d{};
            for (int c = 0; c < 3; ++c)
                if (sigma[c] > config::state->rank_tol * largest)
                    d = d + v[c] * (ColumnDot(column[c], r) / (sigma[c] * sigma[c]));
            return d;
        }

    }

    Vector3 Snapped(const std::vector<const SurfaceMap *> &maps, Vector3 p) {
        // where two surfaces touch, each step halves the distance: from 1e-3 to rounding takes about 40
        for (int step = 0; step < 100; ++step) {
            std::vector<Vector3> normals;
            std::vector<double> r;
            for (const SurfaceMap *m : maps) {
                const Vertex uv = ToUV(*m, p);
                normals.push_back(Normal(*m, uv));
                r.push_back(Dot(ToXYZ(*m, uv) - p, normals.back()));
            }
            const Vector3 d = LeastChange(normals, r);
            p = p + d;
            if (Norm(d) <= Tol(Norm(p)))
                break;
        }
        return p;
    }

    // a cone's periods are turns about its axis: the sector's turns overlap in the plane
    Vertex NearestCopy(const SurfaceMap &map, const Vector3 &p, const Vertex &near) {
        const Vertex at = ToUV(map, p);
        if (const ConeMap *c = std::get_if<ConeMap>(&map)) {
            const double turn = 2.0 * std::numbers::pi, theta = PositiveAngleOf(c->frame.ToHV(p));
            const double phi = (theta + turn * std::round((c->AngleAboutAxis(near) - theta) / turn)) * std::sin(c->halfAngle);
            return Vertex{std::cos(phi), -std::sin(phi)} * Norm(at);
        }
        // at a sphere's pole every u is the point: near's; so on a spindle's points on the axis
        if (const SphereMap *s = std::get_if<SphereMap>(&map); s && Norm(s->frame.ToHV(p)) <= Tol(s->radius))
            return {near.x, at.y};
        if (const TorusMap *t = std::get_if<TorusMap>(&map); t && t->IsSpindle() && Norm(t->frame.ToHV(p)) <= Tol(t->minorRadius))
            return {near.x, std::copysign(t->TubeEnd(), at.y)};
        return NearestCopy(map, at, near);
    }

    // across seams that are translations; a cone's turn is not one (its copies go through its 3D point)
    Vertex NearestCopy(const SurfaceMap &map, const Vertex &uv, const Vertex &near) {
        Vertex out = uv;
        for (const Affine2 &g : Seams(map))
            out = out + g.t * std::round(Dot(near - uv, g.t) / Dot(g.t, g.t));
        return out;
    }

    // a frame (R origin, R normal, R x) has the third axis -R y: a plane's v turns; the turn about a revolution's axis turns,
    // u to its period less u, which keeps the picture in its window; the cone's sector v as well, its window with it
    std::array<Vertex, 2> Mirror(SurfaceMap &map, const AxisSystem &plane) {
        return std::visit([&](auto &m) -> std::array<Vertex, 2> {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, RollingBallMap> || std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap> ||
                          std::is_same_v<M, NormalSweepMap>)
                return m.Mirror(plane);
            else {
                m.frame.Mirror(plane);
                if constexpr (std::is_same_v<M, CylinderMap> || std::is_same_v<M, SphereMap>)
                    return {Vertex{std::numbers::pi * m.radius, 0.0}, Vertex{0.0, 1.0}};
                else if constexpr (std::is_same_v<M, TorusMap>)
                    return {Vertex{std::numbers::pi * (m.majorRadius + m.minorRadius), 0.0}, Vertex{0.0, 1.0}};
                else {
                    if constexpr (std::is_same_v<M, ConeMap>)
                        m.windowMiddle = -m.windowMiddle;
                    return {Vertex{0.0, 0.0}, Vertex{1.0, 0.0}};
                }
            }
        }, map);
    }

    // a cone's half-angle and window stay
    void Scale(SurfaceMap &map, const Vector3 &p, double s) {
        std::visit([&](auto &m) {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, RollingBallMap> || std::is_same_v<M, BSplineMap> || std::is_same_v<M, OffsetMap> ||
                          std::is_same_v<M, NormalSweepMap>)
                m.Scale(p, s);
            else {
                m.frame.Scale(p, s);
                if constexpr (std::is_same_v<M, CylinderMap> || std::is_same_v<M, SphereMap>)
                    m.radius *= s;
                else if constexpr (std::is_same_v<M, TorusMap>) {
                    m.majorRadius *= s;
                    m.minorRadius *= s;
                }
            }
        }, map);
    }

}
