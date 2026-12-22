// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/mitrecorner.hpp"

#include <cmath>

namespace planex2d {

    MitreCorner::MitreCorner(const Vertex &at, const Rail &before, const Rail &after) : at(at), rails{before, after} {
        half = Cross(before.tangent, after.tangent) / (1.0 + Dot(before.tangent, after.tangent));
    }

    MitreCorner::Meet MitreCorner::OnBisector(double offset) const {
        const Vertex slope = LeftOf(rails[0].tangent) - rails[0].tangent * half;
        return {at + slope * offset, slope, {}};
    }

    // a rail is e . (X - at) = offset beside a line (e to its left), |X - c|^2 = rho^2 beside an arc, rho = R - offset to the
    // side of its centre, R + offset away from it. Of the two points the one that is the corner at offset 0. The derivatives
    // from the two equations' own, differentiated along the offset
    std::optional<MitreCorner::Meet> MitreCorner::OnRails(double offset) const {
        const auto sideOf = [&](const Rail &r) { return Dot(*r.center - at, LeftOf(r.tangent)) > 0.0 ? 1.0 : -1.0; };
        const auto radiusOf = [&](const Rail &r) { return Norm(*r.center - at) - sideOf(r) * offset; };
        for (const Rail &r : rails)
            if (r.center && !(radiusOf(r) > 0.0))
                return std::nullopt;
        Vertex x;
        if (rails[0].center && rails[1].center) {
            const Vertex across = *rails[1].center - *rails[0].center;
            const double apart = Norm(across), r0 = radiusOf(rails[0]), r1 = radiusOf(rails[1]);
            const Vertex u = across * (1.0 / apart), v = LeftOf(u);
            const double a = (r0 * r0 - r1 * r1 + apart * apart) / (2.0 * apart), left = r0 * r0 - a * a;
            if (!(left > 0.0))
                return std::nullopt;
            x = *rails[0].center + u * a + v * std::copysign(std::sqrt(left), Dot(at - *rails[0].center, v));
        } else {
            const Rail &line = rails[0].center ? rails[1] : rails[0], &arc = rails[0].center ? rails[0] : rails[1];
            const Vertex from = at + LeftOf(line.tangent) * offset, w = from - *arc.center;
            const double r = radiusOf(arc), along = Dot(w, line.tangent), left = along * along - Dot(w, w) + r * r;
            if (!(left > 0.0))
                return std::nullopt;
            x = from + line.tangent * (std::copysign(std::sqrt(left), Dot(at - *arc.center, line.tangent)) - along);
        }
        std::array<Vertex, 2> gradient;
        std::array<double, 2> first;
        for (size_t k = 0; k < 2; ++k) {
            gradient[k] = rails[k].center ? x - *rails[k].center : LeftOf(rails[k].tangent);
            first[k] = rails[k].center ? -sideOf(rails[k]) * radiusOf(rails[k]) : 1.0;
        }
        const double det = Cross(gradient[0], gradient[1]);
        const auto solved = [&](double a, double b) { return Vertex{(a * gradient[1].y - b * gradient[0].y) / det, (b * gradient[0].x - a * gradient[1].x) / det}; };
        const Vertex d = solved(first[0], first[1]);
        const auto second = [&](const Rail &r) { return r.center ? 1.0 - Dot(d, d) : 0.0; };
        return Meet{x, d, solved(second(rails[0]), second(rails[1]))};
    }

}
