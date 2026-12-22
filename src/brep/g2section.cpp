// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/g2section.hpp"

#include <cmath>
#include <numbers>
#include <vector>

#include "planex/curves/blend.hpp"

namespace planex2d {

    // t = a S_u + b S_v by the first fundamental form; the second fundamental form along t is the trace's curvature
    // times the unit normal (Meusnier): a curvature vector independent of the normal's sign
    Vector3 NormalCurvatureVector(const SurfaceMap &face, const Vector3 &p, const Vector3 &t) {
        const Vertex uv = ToUV(face, p);
        const SurfacePartials d = Partials(face, uv);
        const double e = Dot(d.u, d.u), f = Dot(d.u, d.v), g = Dot(d.v, d.v), det = e * g - f * f;
        const double ru = Dot(t, d.u), rv = Dot(t, d.v);
        const double a = (g * ru - f * rv) / det, b = (e * rv - f * ru) / det;
        const Vector3 n = Normalized(Cross(d.u, d.v));
        return n * Dot(d.uu * (a * a) + d.uv * (2.0 * a * b) + d.vv * (b * b), n);
    }

    // across: the unit normal of the section plane; the tangent at a contact the face's direction in that plane, running
    // from the first contact towards the second
    G2Section::G2Section(const ssi::RollingBall &ball, const Vector3 &centre, const Vector3 &across) {
        const Vector3 p0 = ball.OnA(centre), p1 = ball.OnB(centre);
        const auto tangentAt = [&](const Vector3 &p) {
            const Vector3 t = Normalized(Cross(across, Normalized(centre - p)));
            return t * (Dot(t, p1 - p0) < 0.0 ? -1.0 : 1.0);
        };
        const Vector3 t0 = tangentAt(p0), t1 = tangentAt(p1);
        const Curve<double, Vector3> blend = G2Blend(p0, t0, NormalCurvatureVector(ball.A(), p0, t0), p1, t1, NormalCurvatureVector(ball.B(), p1, t1), 1.0, 1.0);
        std::copy(blend.poles.begin(), blend.poles.end(), poles.begin());
    }

    namespace {

        std::vector<double> Bezier5Knots() { return {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}; }

    }

    BSplineMap G2Section::Extruded(const Vector3 &along, double from, double to) const {
        std::vector<Vector3> net;
        for (const double t : {from, to})
            for (const Vector3 &q : poles)
                net.push_back(q + along * t);
        return BSplineMap(1, 5, {from, from, to, to}, Bezier5Knots(), std::move(net), {}, false, false);
    }

    // the circle's nine poles (the quarters' ends and corners, the corners' weight sqrt(2) / 2) in the frame
    BSplineMap G2Section::Revolved(const AxisSystem &frame, const Vector3 &radial) const {
        constexpr double w = std::numbers::sqrt2 / 2.0;
        constexpr std::array<std::array<double, 3>, 9> circle{{{1.0, 0.0, 1.0}, {1.0, 1.0, w}, {0.0, 1.0, 1.0}, {-1.0, 1.0, w}, {-1.0, 0.0, 1.0},
                                                               {-1.0, -1.0, w}, {0.0, -1.0, 1.0}, {1.0, -1.0, w}, {1.0, 0.0, 1.0}}};
        std::vector<Vector3> net;
        std::vector<double> weights;
        for (const auto &c : circle)
            for (const Vector3 &q : poles) {
                const double rho = Dot(q - frame.Origin(), radial);
                net.push_back(frame.Origin() + frame.Normal() * frame.Height(q) + (frame.XDirection() * c[0] + frame.YDirection() * c[1]) * rho);
                weights.push_back(c[2]);
            }
        constexpr double turn = 2.0 * std::numbers::pi;
        return BSplineMap(2, 5, {0.0, 0.0, 0.0, 0.25 * turn, 0.25 * turn, 0.5 * turn, 0.5 * turn, 0.75 * turn, 0.75 * turn, turn, turn, turn}, Bezier5Knots(),
                          std::move(net), std::move(weights), true, false);
    }

}
