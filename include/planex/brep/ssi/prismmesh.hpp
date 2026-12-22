// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "planex/brep/ssi/chebyshev.hpp"

namespace planex2d::ssi {

    using Point2 = std::array<double, 2>;

    // each coordinate in Chebyshev form on [-1, 1]
    struct BorderCurve {
        std::array<std::vector<double>, 2> c;

        Point2 At(double t) const { return {ChebyshevAt(c[0], t), ChebyshevAt(c[1], t)}; }
        // each coordinate's range (|T_k| <= 1)
        std::array<Bracket, 2> Bounds() const;
        bool Meets(double s0, double s1, double x0, double x1) const;
        // t in [-1, 1)
        size_t CrossingsAbove(const Point2 &p) const;
    };

    // on t in [-1, 1]; ends and endDirections: c and d at t = -1 and 1
    struct PrismPiece {
        std::array<std::vector<double>, 2> c, d, cSlope, dSlope;
        std::array<Point2, 2> ends, endDirections;

        Point2 C(double t) const { return t == -1.0 ? ends[0] : t == 1.0 ? ends[1] : Point2{ChebyshevAt(c[0], t), ChebyshevAt(c[1], t)}; }
        Point2 D(double t) const { return t == -1.0 ? endDirections[0] : t == 1.0 ? endDirections[1] : Point2{ChebyshevAt(d[0], t), ChebyshevAt(d[1], t)}; }
        Point2 CSlope(double t) const { return {ChebyshevAt(cSlope[0], t), ChebyshevAt(cSlope[1], t)}; }
        Point2 DSlope(double t) const { return {ChebyshevAt(dSlope[0], t), ChebyshevAt(dSlope[1], t)}; }
    };

    // the square's image: c(t) + n D(t) over t0..t1, n0..n1 of its piece, or a fan cell inner(t) l + centre (1 - l), l from
    // n0 to n1, inner = c + inner D; its own coordinates (a, b) on [-1, 1]^2, a along t
    struct PrismCell {
        PrismPiece piece;
        double t0 = -1.0, t1 = 1.0, n0 = 0.0, n1 = 0.0;
        bool isFan = false;
        double inner = 0.0;
        Point2 centre{};
        size_t halvings = 0;

        Point2 At(double a, double b) const;
        // d/da, d/db
        std::array<Point2, 2> Slopes(double a, double b) const;
        // a loop: b = -1, a = 1, b = 1, a = -1
        std::array<BorderCurve, 4> Borders(size_t degree) const;
        PrismCell Half(bool isAlongT, bool isSecond) const;
    };

    // a traced curve's points (a closed chain's last point joins its first)
    struct PrismChain {
        std::vector<Point2> points;
        bool isClosed = false;

        // from the first point (a closed chain once round)
        std::vector<double> ArcLengths() const;
        // > 0 where a closed chain runs anticlockwise
        double SignedArea() const;
        // split by arc length at the given parameters (0 to 1 of its length): each piece the degree-k interpolant through
        // distinct points nearest its Lobatto nodes in the chain's order, d = c' turned by 90 degrees over half the piece's
        // length, linearly corrected to the mean of both pieces' at each join (an open chain's own at its ends)
        std::vector<PrismPiece> Pieces(const std::vector<double> &breaks, size_t degree) const;
        // the chain's points from the one nearest from to the one nearest to (0 to 1 of its length), less one
        size_t Spacings(double from, double to) const;
        // the largest distance of the points from..to (by arc length) from the piece at their arc-length parameter; NaN where
        // any is
        double Miss(double from, double to, const PrismPiece &piece) const;
    };

}
