// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/picturerun.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/edge3d.hpp"
#include "planex/brep/freecurves.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/config.hpp"

namespace planex2d {

    namespace {

        constexpr double unbounded = std::numeric_limits<double>::infinity();

        // the range of the surface's (u, v), low then high; a closed direction and the plain kinds' turns have none
        std::array<Vertex, 2> RangeOf(const SurfaceMap &map) {
            std::array<Vertex, 2> out{Vertex{-unbounded, -unbounded}, Vertex{unbounded, unbounded}};
            const auto spline = [&](const BSplineMap &m, double uScale, double vScale) {
                if (!m.isUClosed) {
                    out[0].x = m.uKnots[m.uDegree] * uScale;
                    out[1].x = m.uKnots[m.UCount()] * uScale;
                }
                if (!m.isVClosed) {
                    out[0].y = m.vKnots[m.vDegree] * vScale;
                    out[1].y = m.vKnots[m.VCount()] * vScale;
                }
            };
            std::visit([&](const auto &m) {
                using M = std::decay_t<decltype(m)>;
                if constexpr (std::is_same_v<M, SphereMap>) {
                    out[0].y = -0.5 * std::numbers::pi * m.radius;
                    out[1].y = 0.5 * std::numbers::pi * m.radius;
                } else if constexpr (std::is_same_v<M, TorusMap>) {
                    if (m.IsSpindle()) {
                        out[0].y = -m.TubeEnd();
                        out[1].y = m.TubeEnd();
                    }
                } else if constexpr (std::is_same_v<M, BSplineMap>)
                    spline(m, m.uScale, m.vScale);
                else if constexpr (std::is_same_v<M, OffsetMap>)
                    spline(m.base, m.uScale, m.vScale);
                else if constexpr (std::is_same_v<M, RollingBallMap>) {
                    if (!m.surface->IsClosed()) {
                        out[0].x = 0.0;
                        out[1].x = m.surface->Length();
                    }
                    out[0].y = 0.0;
                    out[1].y = m.surface->Across();
                } else if constexpr (std::is_same_v<M, NormalSweepMap>) {
                    const BSplineMap &b = m.base;
                    if (!(m.isAlongV ? b.isVClosed : b.isUClosed)) {
                        out[0].x = (m.isAlongV ? b.vKnots[b.vDegree] : b.uKnots[b.uDegree]) * m.sScale;
                        out[1].x = (m.isAlongV ? b.vKnots[b.VCount()] : b.uKnots[b.UCount()]) * m.sScale;
                    }
                    out[0].y = m.w0;
                    out[1].y = m.w1;
                }
            }, map);
            return out;
        }

    }

    PictureRun PictureRun::From(const SurfaceMap &map, const Edge &picture, bool atEnd, bool keepsCurvature) {
        return std::visit([&](const auto &c) {
            using C = std::decay_t<decltype(c)>;
            Vertex along;
            double bend = 0.0;
            if constexpr (std::is_same_v<C, Spline>) {
                const Curve<double, Vertex> &s = c.Segment();
                const double u = atEnd ? s.Last() : s.First();
                along = Normalized(s.At(u, 1));
                bend = s.Curvature(u);
            } else {
                along = c.TangentAtFraction(atEnd ? 1.0 : 0.0);
                if constexpr (!std::is_same_v<C, Line>)
                    bend = (c.CCW() ? 1.0 : -1.0) / c.Radius();
            }
            const Vertex from = atEnd ? c.End() : c.Start();
            const SurfacePartials p = Partials(map, from);
            const double speed = Norm(p.u * along.x + p.v * along.y), across = Norm(p.v * along.x - p.u * along.y);
            // straight as a free curve is: the bend within the surface, in space, below the curves' confusion
            if (!keepsCurvature || std::abs(bend) * across / (speed * speed) <= curveConfusion)
                bend = 0.0;
            return PictureRun(map, from, along * (atEnd ? 1.0 : -1.0), atEnd ? bend : -bend);
        }, picture);
    }

    Vertex PictureRun::At(double s) const {
        if (bend == 0.0)
            return from + along * s;
        const double turn = bend * s, half = 2.0 * std::sin(0.5 * turn) / bend;
        // the chord to it, half the turn off the tangent
        return from + Rotated(along, Vertex{0.0, 0.0}, std::cos(0.5 * turn), std::sin(0.5 * turn)) * half;
    }

    Edge PictureRun::Piece(double s) const {
        if (bend == 0.0)
            return Line(from, At(s));
        return Arc(from, At(s), Center(), bend > 0.0);
    }

    // the first s where it crosses the line outward . p = at from inside; on it already and heading out: 0
    double PictureRun::ExitAt(const Vertex &outward, double at) const {
        if (!std::isfinite(at))
            return unbounded;
        const double left = at - Dot(outward, from), speed = Dot(outward, along);
        if (left <= 0.0 && speed > 0.0)
            return 0.0;
        if (bend == 0.0)
            return speed > 0.0 ? left / speed : unbounded;
        const Vertex c = Center(), a = from - c;
        const double radius = 1.0 / std::abs(bend), share = (at - Dot(outward, c)) / radius, turn = 2.0 * std::numbers::pi;
        if (!(std::abs(share) < 1.0))
            return unbounded;
        // the turn from `from` to where the radius points at the angle -acos(share) off outward, there heading out
        const double sense = bend > 0.0 ? 1.0 : -1.0, start = sense * std::atan2(Cross(outward, a), Dot(outward, a)), angle = -std::acos(share) - start;
        return (angle - turn * std::floor(angle / turn)) * radius;
    }

    double PictureRun::Exit() const {
        const std::array<Vertex, 2> range = RangeOf(map);
        return std::min({ExitAt({1.0, 0.0}, range[1].x), ExitAt({-1.0, 0.0}, -range[0].x), ExitAt({0.0, 1.0}, range[1].y), ExitAt({0.0, -1.0}, -range[0].y)});
    }

    double PictureRun::ReachOf(double length, bool asFarAs) const {
        // a full turn is never reached by a search
        constexpr double shortOfClosing = 0.999;
        const double exit = Exit(), closing = bend == 0.0 ? unbounded : 2.0 * std::numbers::pi / std::abs(bend) * shortOfClosing, most = std::min(exit, closing);
        if (!(most > 0.0))
            throw std::invalid_argument("Extend: the curve ends at the border of its face's surface, which goes no further there");
        const auto pieceOf = [&](double s) {
            return Edge3d{std::visit([&](const auto &c) -> Curve3d {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, Spline>)
                    throw std::logic_error("Extend: a run's piece is a line or an arc");
                else
                    return Mapped<std::decay_t<decltype(c)>>{map, c};
            }, Piece(s)), 0, 1};
        };
        const SurfacePartials p = Partials(map, from);
        double s = std::min(most, 2.0 * length / Norm(p.u * along.x + p.v * along.y)), made = pieceOf(s).Length();
        while (made < length && s < most) {
            s = std::min(most, 2.0 * s);
            made = pieceOf(s).Length();
        }
        if (made < length) {
            if (asFarAs)
                return s;
            if (closing <= exit)
                throw std::invalid_argument("Extend: the arc would close on itself");
            throw std::invalid_argument("Extend: the curve would leave its face's surface after " + NumberText(made) + "; give a shorter length");
        }
        return s * pieceOf(s).FractionAtLength(length / made);
    }

}
