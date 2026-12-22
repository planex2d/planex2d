// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/rollingballends.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/rollingball.hpp"

namespace planex2d::ssi {

    // a rolling-ball face between two end faces, its own (u', v) a rectangle: u' from 0 on the cut with the first end face
    // to `Length` on the cut with the second, v across as the surface's. starts: each end's u where it meets the contact
    // line on the first face (v = 0) and on the second (v = across); between them each end's u is solved on its face's
    // equation wherever the face is evaluated, the starts giving only the first guess. Each end must cross every
    // cross-section once: the end equation's slope along u keeps its sign over the face (checked at 17 places across),
    // else the end cut turns back across the fillet and it raises
    RollingBallEnds::RollingBallEnds(const RollingBallSurface &s, std::array<SurfaceMap, 2> ends, const std::array<std::array<double, 2>, 2> &starts)
        : ends(std::move(ends)), starts(starts), across(s.Across()) {
        for (size_t end = 0; end < 2; ++end) {
            double sign = 0.0;
            for (int k = 0; k <= 16; ++k) {
                const double v = across * (double)k / 16.0, slope = SlopeOf(s, end, UOn(s, end, v), v);
                if (!(slope != 0.0) || (sign != 0.0 && (slope > 0.0) != (sign > 0.0)))
                    throw std::invalid_argument("Fillet: the fillet face's cut with the face at an end turns back across it: not built yet");
                sign = slope;
            }
        }
        length = UOn(s, 1, 0.5 * across) - UOn(s, 0, 0.5 * across);
        if (!(length > 0.0))
            throw std::invalid_argument("Fillet: the fillet face's two end cuts cross each other");
    }

    double RollingBallEnds::SlopeOf(const RollingBallSurface &s, size_t end, double u, double v) const {
        return Dot(EquationNear(ends[end], s.PointAt({u, v})).gradient, s.PartialsAt({u, v}).u);
    }

    // Newton on the end face's equation along u from the starts' value at v, settled as `CutPointNear` settles
    double RollingBallEnds::UOn(const RollingBallSurface &s, size_t end, double v) const {
        double u = starts[end][0] + (starts[end][1] - starts[end][0]) * (v / across), previous = std::numeric_limits<double>::infinity();
        for (int k = 0; k < 16; ++k) {
            const Vector3 x = s.PointAt({u, v});
            const Implicit f = EquationNear(ends[end], x);
            const double slope = Dot(f.gradient, s.PartialsAt({u, v}).u);
            if (!(slope != 0.0))
                break;
            const double step = f.value / slope;
            u -= step;
            if (std::abs(step) <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::abs(u)) || std::abs(step) >= 0.5 * previous)
                break;
            previous = std::abs(step);
        }
        return u;
    }

    Vertex RollingBallEnds::Along(const RollingBallSurface &s, const Vertex &uv) const {
        const double u0 = UOn(s, 0, uv.y), u1 = UOn(s, 1, uv.y);
        return {u0 + (uv.x / length) * (u1 - u0), uv.y};
    }

    Vertex RollingBallEnds::Back(const RollingBallSurface &s, const Vertex &uv) const {
        const double u0 = UOn(s, 0, uv.y), u1 = UOn(s, 1, uv.y);
        return {length * (uv.x - u0) / (u1 - u0), uv.y};
    }

    // the first partials, exact: along u' the surface's along u times (u1 - u0) / length; along v the surface's along v
    // and along u times the ends' rates, each end's u moving with v as -(grad F . S_v) / (grad F . S_u) there. The second
    // and third are not worked out: not finite, as the surface's
    SurfacePartials RollingBallEnds::PartialsAt(const RollingBallSurface &s, const Vertex &uv) const {
        std::array<double, 2> u{}, rate{};
        for (size_t end = 0; end < 2; ++end) {
            u[end] = UOn(s, end, uv.y);
            const SurfacePartials p = s.PartialsAt({u[end], uv.y});
            const Vector3 g = EquationNear(ends[end], s.PointAt({u[end], uv.y})).gradient;
            rate[end] = -Dot(g, p.v) / Dot(g, p.u);
        }
        const double share = uv.x / length;
        SurfacePartials p = s.PartialsAt({u[0] + share * (u[1] - u[0]), uv.y});
        const Vector3 alongU = p.u;
        p.u = alongU * ((u[1] - u[0]) / length);
        p.v = p.v + alongU * (rate[0] + share * (rate[1] - rate[0]));
        return p;
    }

    RollingBallEnds &RollingBallEnds::Translate(const Vector3 &v) {
        for (SurfaceMap &map : ends)
            planex2d::Translate(map, v);
        return *this;
    }

    // v turns with the surface's: each end's starts on the two contact lines swap
    RollingBallEnds &RollingBallEnds::Mirror(const AxisSystem &plane) {
        for (SurfaceMap &map : ends)
            planex2d::Mirror(map, plane);
        for (std::array<double, 2> &s : starts)
            std::swap(s[0], s[1]);
        return *this;
    }

    RollingBallEnds &RollingBallEnds::Scale(const Vector3 &p, double s) {
        for (SurfaceMap &map : ends)
            planex2d::Scale(map, p, s);
        for (std::array<double, 2> &x : starts) {
            x[0] *= s;
            x[1] *= s;
        }
        across *= s;
        length *= s;
        return *this;
    }

}
