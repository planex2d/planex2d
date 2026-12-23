// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/facechart.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <variant>
#include <vector>

namespace planex2d {

    namespace {

        // a straight direction's step in the other's
        constexpr double alongStraight = 8.0;
        // an outline's segment takes this much of the bound at most
        constexpr double share = 0.5;

        double Range(double a, double b, double c) { return std::max({a, b, c}) - std::min({a, b, c}); }

    }

    // the chord's height radius (1 - cos(turn / 2)) as 2 radius sin^2(turn / 4): no cancellation
    double FaceChart::TurnOf(double radius, double tolerance, double angle) {
        const double height = tolerance / (2.0 * radius);
        return std::min(angle, height < 1.0 ? 4.0 * std::asin(std::sqrt(height)) : 2.0 * std::numbers::pi);
    }

    void FaceChart::SetSteps(double u, double v) {
        const bool isU = std::isfinite(u) && u > 0.0, isV = std::isfinite(v) && v > 0.0;
        if (!isU && !isV)
            return;
        step = {isU ? u : alongStraight * v, isV ? v : alongStraight * u};
        step = {std::min(step.x, alongStraight * step.y), std::min(step.y, alongStraight * step.x)};
    }

    FaceChart::FaceChart(const Face3d &face, double tolerance, double angle)
        : map(face.Map()), tolerance(tolerance), angle(angle), bends(face.Map(), face.Domain().Box()) {
        const BBox box = face.Domain().Box();
        constexpr double none = std::numeric_limits<double>::infinity();
        if (IsFlat())
            return;
        if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
            SetSteps(m->radius * TurnOf(m->radius, tolerance, angle), none);
        else if (const ConeMap *m = std::get_if<ConeMap>(&map)) {
            sine = std::sin(m->halfAngle);
            middle = -m->windowMiddle * sine;
            double reach = 0.0;
            for (const Edge &e : face.Domain().Edges().Edges())
                for (const Vertex &p : {StartOf(e), MidPointOf(e)})
                    reach = std::max(reach, Norm(p));
            const double turn = TurnOf(reach * sine, tolerance, angle);
            step = {alongStraight * reach * sine * turn, turn * sine};
        } else {
            const SurfaceBends::Bend b = bends.Over(box);
            const auto stepOf = [&](double bend, double range) { return std::min(range, bend > 0.0 ? std::sqrt(6.0 * share * tolerance / bend) : none); };
            SetSteps(stepOf(b.uu, box.x1 - box.x0), stepOf(b.vv, box.y1 - box.y0));
        }
    }

    Vector3 FaceChart::NormalAt(const Vertex &uv) const {
        if (IsPolar() && Norm(uv) == 0.0)
            return {};
        const Vector3 n = Normal(map, uv);
        // unit where there is one
        return std::isfinite(Dot(n, n)) && Dot(n, n) > 0.25 ? n : Vector3{};
    }

    Vertex FaceChart::ToChart(const Vertex &uv) const {
        if (!IsPolar())
            return {uv.x / step.x, uv.y / step.y};
        const Vertex axis{std::cos(middle), std::sin(middle)};
        return {Norm(uv) / step.x, std::atan2(Cross(axis, uv), Dot(axis, uv)) / step.y};
    }

    Vertex FaceChart::ToUV(const Vertex &q) const {
        const Vertex p{q.x * step.x, q.y * step.y};
        return IsPolar() ? Vertex{std::cos(middle + p.y), std::sin(middle + p.y)} * p.x : p;
    }

    // a triangle on the segment has at least its extents, so nothing inside the face can bring it under the bound where the segment alone is
    // over it; on a torus, a B-spline and the measured kinds, whose bound grows with both extents, the segment leaves the rest to the triangle
    double FaceChart::SegmentExcess(const Vertex &a, const Vertex &b, const Vector3 &p, const Vector3 &q) const {
        const bool isShared = !(IsFlat() || IsPolar() || std::holds_alternative<CylinderMap>(map) || std::holds_alternative<SphereMap>(map));
        const Vector3 n = NormalAt(a);
        return Excess({a, b, a}, {p, q, p}, {n, NormalAt(b), n}) / (isShared ? share : 1.0);
    }

    // the distance from the surface: a cylinder and a cone r (1 - cos(turn / 2)), r the largest radius; a sphere R - sqrt(R^2 - L^2 / 3), L the
    // longest side; a torus and a B-spline (|S_uu| du^2 + 2 |S_uv| du dv + |S_vv| dv^2) / 6; else measured at the middles
    double FaceChart::Excess(const std::array<Vertex, 3> &uv, const std::array<Vector3, 3> &p, const std::array<Vector3, 3> &n) const {
        if (IsFlat())
            return 0.0;
        const auto round = [&](double radius, double turn) {
            const double s = std::sin(0.25 * std::min(turn, 2.0 * std::numbers::pi));
            return std::max(2.0 * radius * s * s / tolerance, turn / angle);
        };
        if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
            return round(m->radius, Range(uv[0].x, uv[1].x, uv[2].x) / m->radius);
        if (IsPolar()) {
            std::array<Vertex, 3> q;
            for (size_t k = 0; k < 3; ++k)
                q[k] = ToChart(uv[k]);
            // a corner on the tip has no angle of its own
            std::vector<double> turns;
            double reach = 0.0;
            for (size_t k = 0; k < 3; ++k) {
                reach = std::max(reach, Norm(uv[k]));
                if (Norm(uv[k]) > 0.0)
                    turns.push_back(q[k].y * step.y / sine);
            }
            return round(reach * sine, *std::max_element(turns.begin(), turns.end()) - *std::min_element(turns.begin(), turns.end()));
        }
        const double longest = std::max({Norm(p[1] - p[0]), Norm(p[2] - p[1]), Norm(p[0] - p[2])});
        if (const SphereMap *m = std::get_if<SphereMap>(&map)) {
            const double r = m->radius, third = longest * longest / 3.0;
            const double off = third < r * r ? third / (r + std::sqrt(r * r - third)) : r;
            return std::max(off / tolerance, 2.0 * std::asin(std::min(1.0, longest / (2.0 * r))) / angle);
        }
        const double du = Range(uv[0].x, uv[1].x, uv[2].x), dv = Range(uv[0].y, uv[1].y, uv[2].y);
        double off = 0.0;
        if (std::holds_alternative<TorusMap>(map) || std::holds_alternative<BSplineMap>(map)) {
            BBox box;
            for (const Vertex &q : uv)
                box.Grow(q);
            off = bends.Over(box).Of(du, dv) / 6.0;
        } else {
            const auto miss = [&](const Vertex &q, const Vector3 &x) { return Norm(ToXYZ(map, q) - x); };
            for (size_t k = 0; k < 3; ++k)
                off = std::max(off, miss((uv[k] + uv[(k + 1) % 3]) * 0.5, (p[k] + p[(k + 1) % 3]) * 0.5));
            off = std::max(off, miss((uv[0] + uv[1] + uv[2]) * (1.0 / 3.0), (p[0] + p[1] + p[2]) * (1.0 / 3.0)));
        }
        double turn = 0.0;
        if (const TorusMap *m = std::get_if<TorusMap>(&map))
            turn = std::max(du / (m->majorRadius + m->minorRadius), dv / m->minorRadius);
        else
            for (size_t k = 0; k < 3; ++k)
                if (const Vector3 &a = n[k], &b = n[(k + 1) % 3]; Dot(a, a) > 0.0 && Dot(b, b) > 0.0)
                    turn = std::max(turn, std::acos(std::clamp(Dot(a, b), -1.0, 1.0)));
        return std::max(off / tolerance, turn / angle);
    }

}
