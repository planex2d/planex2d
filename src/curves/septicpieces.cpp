// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/curves/septicpieces.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <numbers>
#include <variant>

#include "planex/curves/arc.hpp"
#include "planex/curves/line.hpp"

// ngcore's SIMD classes under a name of planex2d's own: the OCC module links netgen's ngcore, another version of the same
// classes. Included in sources only and never beside netgen's own headers: the two share their include guards
#define ngcore planex2d_simd
#define ngbla planex2d_simd_bla
#include "simd.hpp"
#undef ngbla
#undef ngcore

namespace planex2d {

    namespace {

        using Lanes = planex2d_simd::SIMD<double, 4>;

        struct Points {
            Lanes x, y;
        };

        Lanes Casteljau(std::array<Lanes, 8> w, Lanes s) {
            for (size_t n = 7; n > 0; --n)
                for (size_t j = 0; j < n; ++j)
                    w[j] = FMA(s, w[j + 1] - w[j], w[j]);
            return w[0];
        }

        Lanes Norm(Lanes x, Lanes y) { return sqrt(FMA(x, x, y * y)); }

        Lanes Least(Lanes a, Lanes b) { return If(a <= b, a, b); }

        Lanes DistanceTo(const Line &line, const Points &q) {
            const Vertex r = line.End() - line.Start();
            const Lanes wx = q.x - Lanes(line.Start().x), wy = q.y - Lanes(line.Start().y);
            const Lanes t = FMA(wx, Lanes(r.x), wy * Lanes(r.y)) / Lanes(Dot(r, r));
            const Lanes within = Least(If(t >= Lanes(0.0), t, Lanes(0.0)), Lanes(1.0));
            return Norm(FNMA(Lanes(r.x), within, wx), FNMA(Lanes(r.y), within, wy));
        }

        // Arc::Distance a lane: on the carrier within the sweep (`Arc::IsInSweep`, `Arc::CarrierDistance`), else to the
        // nearer end
        Lanes DistanceTo(const Arc &arc, const Points &q) {
            const Vertex a = arc.Start() - arc.Center(), b = arc.End() - arc.Center();
            const Lanes turn(arc.CCW() ? 1.0 : -1.0), zero(0.0);
            const Lanes wx = q.x - Lanes(arc.Start().x), wy = q.y - Lanes(arc.Start().y), vx = q.x - Lanes(arc.End().x), vy = q.y - Lanes(arc.End().y);
            const Lanes pastStart = turn * (Lanes(a.x) * wy - Lanes(a.y) * wx), beforeEnd = turn * (vx * Lanes(b.y) - vy * Lanes(b.x));
            const Lanes power = FMA(wx, wx, FMA(wy, wy, Lanes(2.0) * FMA(wx, Lanes(a.x), wy * Lanes(a.y))));
            const Lanes carrier = fabs(power) / (Norm(q.x - Lanes(arc.Center().x), q.y - Lanes(arc.Center().y)) + Lanes(arc.Radius()));
            const Lanes ends = Least(Norm(wx, wy), Norm(vx, vy));
            if (arc.Sweep() <= std::numbers::pi)
                return If(pastStart >= zero, If(beforeEnd >= zero, carrier, ends), ends);
            return If(pastStart >= zero, carrier, If(beforeEnd >= zero, carrier, ends));
        }

        Lanes DistanceTo(const std::vector<PrimitiveEdge> &e, const Points &q) {
            Lanes d(std::numeric_limits<double>::infinity());
            for (const PrimitiveEdge &piece : e)
                d = Least(d, std::visit([&](const auto &x) { return DistanceTo(x, q); }, piece));
            return d;
        }

        size_t PieceAt(const std::vector<double> &breaks, double u) {
            const size_t i = (size_t)(std::upper_bound(breaks.begin(), breaks.end(), u) - breaks.begin());
            return std::min(std::max(i, (size_t)1), breaks.size() - 1) - 1;
        }

        // each lane on its own piece; one piece's points to all four where they share it
        Points PointsAt(const std::vector<double> &breaks, const std::vector<std::array<double, 8>> &xs, const std::vector<std::array<double, 8>> &ys,
                        const std::array<double, 4> &u) {
            std::array<size_t, 4> i;
            std::array<double, 4> s;
            for (size_t l = 0; l < 4; ++l) {
                i[l] = PieceAt(breaks, u[l]);
                s[l] = (u[l] - breaks[i[l]]) / (breaks[i[l] + 1] - breaks[i[l]]);
            }
            std::array<Lanes, 8> wx, wy;
            if (i[0] == i[3])
                for (size_t j = 0; j < 8; ++j) {
                    wx[j] = Lanes(xs[i[0]][j]);
                    wy[j] = Lanes(ys[i[0]][j]);
                }
            else
                for (size_t j = 0; j < 8; ++j) {
                    const std::array<double, 4> x{xs[i[0]][j], xs[i[1]][j], xs[i[2]][j], xs[i[3]][j]}, y{ys[i[0]][j], ys[i[1]][j], ys[i[2]][j], ys[i[3]][j]};
                    wx[j] = Lanes(x.data());
                    wy[j] = Lanes(y.data());
                }
            return {Casteljau(wx, Lanes(s.data())), Casteljau(wy, Lanes(s.data()))};
        }

    }

    // c: septic Hermite pieces (`SepticHermite`: every inner knot seven times, each span's eight poles its Bezier points);
    // it outlives this. The pieces' points with the x's and y's apart, for four parameters at once: the lanes measure and
    // choose (the samples, the search for the largest error, the joint's start), every number that is kept comes from the
    // curve's own evaluation
    SepticPieces::SepticPieces(const Curve<double, Vertex> &c) : curve(c), breaks(c.params) {
        for (size_t i = 0; i + 1 < breaks.size(); ++i) {
            std::array<double, 8> x, y;
            for (size_t j = 0; j < 8; ++j) {
                x[j] = c.poles[7 * i + j].x;
                y[j] = c.poles[7 * i + j].y;
            }
            xs.push_back(x);
            ys.push_back(y);
        }
    }

    // `Curve::Project` between two parameters, its 16 start samples four at a time
    double SepticPieces::Project(const Vertex &p, double ua, double ub) const {
        double u = ua, least = planex2d::Norm(curve.At(u) - p);
        std::array<double, 4> t, d;
        for (size_t k = 1; k <= 16; k += 4) {
            for (size_t l = 0; l < 4; ++l)
                t[l] = ua + (ub - ua) * ((double)(k + l) / 16.0);
            const Points q = PointsAt(breaks, xs, ys, t);
            Norm(q.x - Lanes(p.x), q.y - Lanes(p.y)).Store(d.data());
            for (size_t l = 0; l < 4; ++l)
                if (d[l] < least) {
                    u = t[l];
                    least = d[l];
                }
        }
        return curve.ProjectFrom(p, u, ua, ub);
    }

    // the fit's check (`IsFitWithin`) four parameters at a time: the 15 samples, then four points a step between the
    // neighbours of the largest; the 18 steps shrink that bracket to 1e-7 of the sample spacing
    bool SepticPieces::IsWithin(const std::vector<PrimitiveEdge> &e, double ua, double ub, double atol) const {
        const double h = (ub - ua) / 16.0;
        double err = 0.0;
        size_t kmax = 1;
        std::array<double, 4> d;
        for (size_t k = 1; k < 16; k += 4) {
            DistanceTo(e, PointsAt(breaks, xs, ys, {ua + h * (double)k, ua + h * (double)(k + 1), ua + h * (double)(k + 2), ua + h * (double)(k + 3)})).Store(d.data());
            for (size_t l = 0; l < 4 && k + l < 16; ++l) {
                if (d[l] > atol)
                    return false;
                if (d[l] > err) {
                    err = d[l];
                    kmax = k + l;
                }
            }
        }
        double lo = ua + h * (double)(kmax - 1), hi = ua + h * (double)(kmax + 1);
        for (int it = 0; it < 18; ++it) {
            const double w = (hi - lo) / 5.0;
            DistanceTo(e, PointsAt(breaks, xs, ys, {lo + w, lo + 2.0 * w, lo + 3.0 * w, lo + 4.0 * w})).Store(d.data());
            size_t m = 0;
            for (size_t l = 0; l < 4; ++l) {
                if (d[l] > atol)
                    return false;
                if (d[l] > d[m])
                    m = l;
            }
            hi = lo + (double)(m + 2) * w;
            lo = lo + (double)m * w;
        }
        return true;
    }

}
