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

#include "planex/brep/facecurvature.hpp"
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
        // where two surfaces touch, each step halves the distance: from 1e-3 to rounding takes about 40. After the first a
        // B-spline surface's foot is run on from its last, no farther off than that one and the step together
        std::vector<std::optional<Vertex>> feet(maps.size());
        std::vector<double> off(maps.size(), 0.0);
        double moved = 0.0;
        for (int step = 0; step < 100; ++step) {
            std::vector<Vector3> normals;
            std::vector<double> r;
            for (size_t k = 0; k < maps.size(); ++k) {
                const SurfaceMap &m = *maps[k];
                const BSplineMap *s = std::get_if<BSplineMap>(&m);
                const std::optional<Vertex> near = s && feet[k] ? s->FootNear(p, *feet[k], off[k] + moved + Tol(Norm(p))) : std::nullopt;
                const Vertex uv = near ? *near : ToUV(m, p);
                const Vector3 to = ToXYZ(m, uv) - p;
                feet[k] = uv;
                off[k] = Norm(to);
                normals.push_back(Normal(m, uv));
                r.push_back(Dot(to, normals.back()));
            }
            const Vector3 d = LeastChange(normals, r);
            p = p + d;
            moved = Norm(d);
            if (Norm(d) <= Tol(Norm(p)))
                break;
        }
        return p;
    }

    // three surfaces or more touch where their normals lie in one plane, and there their equations fix a point along the
    // touching direction to second order only. Along the cut of the two that cross most steeply, a secant on the part of the
    // others' normal most out of those two's plane, from p's place on it and toward's
    std::optional<Vector3> TouchingPoint(const std::vector<const SurfaceMap *> &maps, const Vector3 &p, const Vector3 &toward) {
        const auto normalAt = [&](size_t k, const Vector3 &x) { return Normalized(Normal(*maps[k], ToUV(*maps[k], x))); };
        std::vector<Vector3> normals;
        for (size_t k = 0; k < maps.size(); ++k)
            normals.push_back(normalAt(k, p));
        size_t a = 0, b = 0, c = 0;
        for (size_t i = 0; i < maps.size(); ++i)
            for (size_t j = i + 1; j < maps.size(); ++j)
                if (Norm(Cross(normals[i], normals[j])) > Norm(Cross(normals[a], normals[b]))) {
                    a = i;
                    b = j;
                }
        if (a == b)
            return std::nullopt;
        const Vector3 along = Normalized(Cross(normals[a], normals[b]));
        for (size_t k = 0; k < maps.size(); ++k)
            if (std::abs(Dot(normals[k], along)) > std::abs(Dot(normals[c], along)))
                c = k;
        const auto placeAt = [&](double h) { return Snapped({maps[a], maps[b]}, p + along * h); };
        const auto outOfPlane = [&](const Vector3 &x) { return Dot(normalAt(c, x), Normalized(Cross(normalAt(a, x), normalAt(b, x)))); };
        double h0 = 0.0, h1 = Dot(toward - p, along);
        Vector3 at = placeAt(h1);
        double g0 = outOfPlane(placeAt(h0)), g1 = outOfPlane(at);
        for (int step = 0; step < 100 && g1 != g0; ++step) {
            const double h = h1 - g1 * (h1 - h0) / (g1 - g0);
            const bool isSettled = std::abs(h - h1) <= Tol(Norm(p));
            h0 = h1;
            g0 = g1;
            h1 = h;
            at = placeAt(h1);
            if (isSettled)
                return at;
            g1 = outOfPlane(at);
        }
        return g1 == 0.0 ? std::optional(at) : std::nullopt;
    }

    // two of the surfaces, the most nearly parallel at p, touch along a line: their heights over the tangent plane differ by a form that bends
    // in one direction only, across that line. The least change onto all the surfaces with the two's slopes alike across it: along it p keeps
    // its place, or the others fix it. Whether the point is one is the caller's to ask: two that cross have none near
    std::optional<Vector3> TouchingLinePoint(const std::vector<const SurfaceMap *> &maps, Vector3 p) {
        double previous = std::numeric_limits<double>::infinity();
        for (int step = 0; step < 16; ++step) {
            std::vector<Vector3> normals;
            std::vector<double> r;
            for (const SurfaceMap *m : maps) {
                const Vertex uv = ToUV(*m, p);
                normals.push_back(Normalized(Normal(*m, uv)));
                r.push_back(Dot(ToXYZ(*m, uv) - p, normals.back()));
            }
            size_t a = 0, b = 1;
            for (size_t i = 0; i < maps.size(); ++i)
                for (size_t j = i + 1; j < maps.size(); ++j)
                    if (Norm(Cross(normals[i], normals[j])) < Norm(Cross(normals[a], normals[b]))) {
                        a = i;
                        b = j;
                    }
            const Vector3 n = normals[a], other = normals[b] * (Dot(n, normals[b]) < 0.0 ? -1.0 : 1.0);
            const Vector3 e = Normalized(Norm(Cross(n, Vector3{1.0, 0.0, 0.0})) > 0.5 ? Cross(n, Vector3{1.0, 0.0, 0.0}) : Cross(n, Vector3{0.0, 1.0, 0.0})), f = Cross(n, e);
            const auto bend = [&](const Vector3 &d) { return NormalCurvatureAlong(*maps[a], p, n, d) - NormalCurvatureAlong(*maps[b], p, n, d); };
            const double ee = bend(e), ff = bend(f), ef = bend(Normalized(e + f)) - 0.5 * (ee + ff);
            // the eigenvector of the larger eigenvalue of ((ee, ef), (ef, ff))
            const double turn = 0.5 * std::atan2(2.0 * ef, ee - ff), first = 0.5 * (ee + ff) + 0.5 * std::hypot(ee - ff, 2.0 * ef), second = ee + ff - first;
            const Vector3 g = e * std::cos(turn) + f * std::sin(turn), across = std::abs(first) >= std::abs(second) ? g : Cross(n, g);
            const double most = std::abs(first) >= std::abs(second) ? first : second;
            if (!(std::abs(most) > 0.0))
                return std::nullopt;
            // the two are one row, half way between them: their normals' difference, rounding or the file's error, fixes nothing along the line
            r[a] = 0.5 * (r[a] + (Dot(n, normals[b]) < 0.0 ? -r[b] : r[b]));
            normals[b] = across;
            r[b] = -Dot(other - n * Dot(other, n), across) / most;
            const Vector3 d = LeastChange(normals, r);
            const double length = Norm(d);
            // no longer halving: down at the file's own error, or on a surface's end
            if (!(length < 0.5 * previous))
                return p;
            p = p + d;
            if (length <= Tol(Norm(p)))
                return p;
            previous = length;
        }
        return std::nullopt;
    }

    Vertex NearestCopy(const SurfaceMap &map, const Vector3 &p, const Vertex &near) {
        const Vertex at = ToUV(map, p);
        // at a sphere's pole every u is the point: near's; so on a spindle's points on the axis
        if (const SphereMap *s = std::get_if<SphereMap>(&map); s && Norm(s->frame.ToHV(p)) <= Tol(s->radius))
            return {near.x, at.y};
        if (const TorusMap *t = std::get_if<TorusMap>(&map); t && t->IsSpindle() && Norm(t->frame.ToHV(p)) <= Tol(t->minorRadius))
            return {near.x, std::copysign(t->TubeEnd(), at.y)};
        return NearestCopy(map, at, near);
    }

    // the other seams are translations; a cone's periods are turns about its axis, counted there: the sector's turns overlap in the plane
    Vertex NearestCopy(const SurfaceMap &map, const Vertex &uv, const Vertex &near) {
        if (const ConeMap *c = std::get_if<ConeMap>(&map)) {
            const double turns = std::round((c->AngleAboutAxis(near) - c->AngleAboutAxis(uv)) / (2.0 * std::numbers::pi));
            const double phi = 2.0 * std::numbers::pi * turns * std::sin(c->halfAngle);
            return turns == 0.0 ? uv : Vertex{uv.x * std::cos(phi) + uv.y * std::sin(phi), uv.y * std::cos(phi) - uv.x * std::sin(phi)};
        }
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
