// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/conemap.hpp"

#include <array>
#include <cmath>

namespace planex2d {

    // the point at its distance r = |uv| from the tip along the generator A(theta), theta the angle about the axis, which
    // falls by the polar angle psi of uv over the sine of the half angle: each partial of r A(theta) by the product rule
    // from the partials of r and theta (index 0 for u, 1 for v). Not at the tip (r = 0)
    SurfacePartials ConeMap::Partials(const Vertex &uv) const {
        const double sine = std::sin(halfAngle), r = Norm(uv), r2 = r * r, r4 = r2 * r2, r6 = r4 * r2, x = uv.x, y = uv.y;
        const double angle = AngleAboutAxis(uv);
        const Vector3 out = frame.InPlaneDirection(angle), across = frame.XDirection() * -std::sin(angle) + frame.YDirection() * std::cos(angle);
        const std::array<Vector3, 4> a{out * sine + frame.Normal() * std::cos(halfAngle), across * sine, out * -sine, across * -sine};
        const double q[2] = {x, y};
        double ri[2], rij[2][2], rijk[2][2][2];
        for (int i = 0; i < 2; ++i)
            ri[i] = q[i] / r;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                rij[i][j] = ((i == j ? 1.0 : 0.0) - ri[i] * ri[j]) / r;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < 2; ++k)
                    rijk[i][j][k] = -(rij[i][j] * ri[k] + rij[i][k] * ri[j] + rij[j][k] * ri[i]) / r;
        const double ti[2] = {y / (r2 * sine), -x / (r2 * sine)};
        const double tij[2][2] = {{-2.0 * x * y / (r4 * sine), (x * x - y * y) / (r4 * sine)}, {(x * x - y * y) / (r4 * sine), 2.0 * x * y / (r4 * sine)}};
        const double uuu = -2.0 * y * (y * y - 3.0 * x * x) / (r6 * sine), uuv = -2.0 * x * (x * x - 3.0 * y * y) / (r6 * sine);
        const double tijk[2][2][2] = {{{uuu, uuv}, {uuv, -uuu}}, {{uuv, -uuu}, {-uuu, -uuv}}};
        const auto first = [&](int i) { return a[0] * ri[i] + a[1] * (r * ti[i]); };
        const auto second = [&](int i, int j) {
            return a[0] * rij[i][j] + a[1] * (ri[i] * ti[j] + ri[j] * ti[i] + r * tij[i][j]) + a[2] * (r * ti[i] * ti[j]);
        };
        const auto third = [&](int i, int j, int k) {
            return a[0] * rijk[i][j][k] +
                   a[1] * (rij[i][j] * ti[k] + rij[i][k] * ti[j] + rij[j][k] * ti[i] + ri[i] * tij[j][k] + ri[j] * tij[i][k] + ri[k] * tij[i][j] +
                           r * tijk[i][j][k]) +
                   a[2] * (ri[i] * ti[j] * ti[k] + ri[j] * ti[i] * ti[k] + ri[k] * ti[i] * ti[j] +
                           r * (tij[i][j] * ti[k] + tij[i][k] * ti[j] + tij[j][k] * ti[i])) +
                   a[3] * (r * ti[i] * ti[j] * ti[k]);
        };
        return {first(0), first(1), second(0, 0), second(0, 1), second(1, 1), third(0, 0, 0), third(0, 0, 1), third(0, 1, 1), third(1, 1, 1)};
    }

}
