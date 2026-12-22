// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/curves/arc.hpp"

namespace planex2d {

    // the center onto the chord's bisector, the nearest center both ends lie on. Beyond a half turn the far side
    // moves with the center, and near a full turn the short chord's bisector is ill-conditioned: there the center
    // stays where it would move farther than the ends did and they stay on its circle within rounding
    void Arc::Recenter(double moved, double rounding) {
        Vertex chord = end - start;
        double l = Norm(chord);
        if (l > 0.0) {
            Vertex m = (start + end) * 0.5;
            Vertex nb = Vertex{-chord.y, chord.x} / l;
            Vertex c = m + nb * Dot(center - m, nb);
            if (Param(end) <= std::numbers::pi || Norm(c - center) <= moved ||
                std::abs(Norm(end - center) - Norm(start - center)) > rounding)
                center = c;
        }
    }

    // an arc of less than a quarter turn has its extreme from its start: center + v rounds at the center's distance,
    // and radius - c of a point (c, o) of the circle is o^2 / (radius + c) for c > 0
    BBox Arc::Box() const {
        BBox box = BBox::Of(start, end);
        const Vertex rho = start - center;
        const auto beyond = [&](double c, double o) { return c > 0.0 ? o * o / (radius + c) : radius - c; };
        const bool isFar = sweep < 0.5 * std::numbers::pi;
        if (Covers({radius, 0.0}))
            box.Grow(isFar ? start + Vertex{beyond(rho.x, rho.y), -rho.y} : center + Vertex{radius, 0.0});
        if (Covers({-radius, 0.0}))
            box.Grow(isFar ? start + Vertex{-beyond(-rho.x, rho.y), -rho.y} : center + Vertex{-radius, 0.0});
        if (Covers({0.0, radius}))
            box.Grow(isFar ? start + Vertex{-rho.x, beyond(rho.y, rho.x)} : center + Vertex{0.0, radius});
        if (Covers({0.0, -radius}))
            box.Grow(isFar ? start + Vertex{-rho.x, -beyond(-rho.y, rho.x)} : center + Vertex{0.0, -radius});
        return box;
    }

    std::optional<Arc> Arc::Joined(const Arc &b, const Vertex &v) const {
        const double tol = Tol(std::max(LengthScale(), b.LengthScale()));
        if (fromSpline || b.fromSpline || Norm(center - b.center) > tol || std::abs(radius - b.radius) > tol)
            return std::nullopt;
        const Arc in = end == v ? *this : Reversed(), out = b.start == v ? b : b.Reversed();
        if (in.ccw != out.ccw || in.start == out.end)
            return std::nullopt;
        Arc r(in.start, out.end, center, in.ccw);
        r.props = props;
        r.ends = MakeEnds(PropsAtEnd(in.ends, false), PropsAtEnd(out.ends, true));
        return end == v ? r : r.Reversed();
    }

}
