// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/fittedmaps.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "planex/brep/quintichermite.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/interpolate.hpp"

namespace planex2d {

    namespace {

        // a control curve's value and its first derivative along u
        using Jet = std::array<Vector3, 2>;

        // the cubic Hermite through the points with their slopes at the nodes, a Bezier span between each two (C1)
        Curve<double, Vector3> CubicHermite(const std::vector<Vector3> &points, const std::vector<double> &nodes, const std::vector<Vector3> &slopes) {
            Curve<double, Vector3> c;
            c.degree = 3;
            c.knots.assign(4, nodes.front());
            c.poles.push_back(points.front());
            for (size_t i = 0; i + 1 < nodes.size(); ++i) {
                const double h = (nodes[i + 1] - nodes[i]) / 3.0;
                c.poles.insert(c.poles.end(), {points[i] + slopes[i] * h, points[i + 1] - slopes[i + 1] * h, points[i + 1]});
                c.knots.insert(c.knots.end(), i + 2 < nodes.size() ? 3 : 4, nodes[i + 1]);
            }
            return c;
        }

        // each row a cubic Hermite through its jets at shared nodes (so the rows share their knots; the rolling ball's
        // surface gives first partials only), a span halved where isWithin fails at a quarter, the middle or three quarters
        // of it; raised past 4096 spans
        template <class Jets, class Within>
        std::vector<Curve<double, Vector3>> FittedRows(const Jets &jets, double u0, double u1, size_t count, const Within &isWithin, const std::string &what) {
            std::vector<double> nodes;
            for (size_t k = 0; k <= 8; ++k)
                nodes.push_back(u0 + (u1 - u0) * (double)k / 8.0);
            for (;;) {
                std::vector<std::array<std::vector<Vector3>, 2>> at(count);
                for (const double u : nodes) {
                    const std::vector<Jet> j = jets(u);
                    for (size_t k = 0; k < count; ++k)
                        for (size_t d = 0; d < 2; ++d)
                            at[k][d].push_back(j[k][d]);
                }
                std::vector<Curve<double, Vector3>> rows;
                for (const std::array<std::vector<Vector3>, 2> &a : at)
                    rows.push_back(CubicHermite(a[0], nodes, a[1]));
                std::vector<double> refined{nodes.front()};
                for (size_t i = 1; i < nodes.size(); ++i) {
                    bool isWithinSpan = true;
                    for (const double f : {0.25, 0.5, 0.75})
                        isWithinSpan = isWithinSpan && isWithin(rows, nodes[i - 1] + (nodes[i] - nodes[i - 1]) * f);
                    if (!isWithinSpan)
                        refined.push_back(0.5 * (nodes[i - 1] + nodes[i]));
                    refined.push_back(nodes[i]);
                }
                if (refined.size() == nodes.size())
                    return rows;
                if (refined.size() > 4097)
                    throw std::invalid_argument("the export of " + what + " is not fitted within its tolerance in 4096 spans");
                nodes = std::move(refined);
            }
        }

        // the arc's opening from its ends and the ball's radius
        double Opening(const Vector3 &a, const Vector3 &b, double r) { return 2.0 * std::asin(std::min(1.0, Norm(b - a) / (2.0 * r))); }

        // the rational quadratic arc's parameter of the angle phi from its start, opening theta: t / (1 - t) =
        // tan(phi / 2) / (sin(theta / 2) - tan(phi / 2) cos(theta / 2))
        double RationalAt(double phi, double theta) {
            const double t = std::tan(0.5 * phi), s = std::sin(0.5 * theta), c = std::cos(0.5 * theta);
            return t / (t + s - t * c);
        }

        // the arc's angle at the rational parameter t: 2 atan2(k sin(theta / 2), 1 + k cos(theta / 2)), k = t / (1 - t)
        double AngleAt(double t, double theta) { return 2.0 * std::atan2(t * std::sin(0.5 * theta), (1.0 - t) + t * std::cos(0.5 * theta)); }

    }

    BSplineMap FittedOf(const NormalSweepMap &m, double s0, double s1, double tolerance) {
        const auto jets = [&](double s) {
            std::vector<Jet> out;
            for (const double w : {m.w0, m.w1}) {
                out.push_back({m.ToXYZ({s, w}), m.Partials({s, w}).u});
            }
            return out;
        };
        const auto isWithin = [&](const std::vector<Curve<double, Vector3>> &rows, double s) {
            return Norm(rows[0].At(s) - m.ToXYZ({s, m.w0})) <= tolerance && Norm(rows[1].At(s) - m.ToXYZ({s, m.w1})) <= tolerance;
        };
        const std::vector<Curve<double, Vector3>> rows = FittedRows(jets, s0, s1, 2, isWithin, "a thickened surface's side face");
        std::vector<Vector3> poles;
        for (size_t i = 0; i < rows[0].poles.size(); ++i) {
            poles.push_back(rows[0].poles[i]);
            poles.push_back(rows[1].poles[i]);
        }
        return BSplineMap(rows[0].degree, 1, rows[0].knots, {m.w0, m.w0, m.w1, m.w1}, std::move(poles), {}, false, false);
    }

    // span by span of the base (its derivatives may jump at a knot), each halved where a row misses the side face by more than tolerance at a
    // quarter, half or three quarters of it; beyond the line's ends the first and last span's own polynomials
    BSplineMap SupportOf(const NormalSweepMap &m, double tolerance, double beyond) {
        const double k = 1.0 / m.sScale;
        const std::array<double, 2> across{m.w0 - beyond, m.w1 + beyond};
        const auto jetsAt = [&](const BSplineMap::Patch &patch, double x) {
            const BSplineMap::Derivatives d = m.base.DerivativesOn(patch, m.isAlongV ? m.at : x, m.isAlongV ? x : m.at, 4).first;
            const auto [n, np] = NormalPartials(d);
            std::array<std::array<Vector3, 4>, 2> out;
            for (size_t row = 0; row < 2; ++row) {
                const double w = m.side * across[row];
                out[row] = m.isAlongV ? std::array{d[0][0] + n * w, (d[0][1] + np.v * w) * k, (d[0][2] + np.vv * w) * (k * k), (d[0][3] + np.vvv * w) * (k * k * k)}
                                      : std::array{d[0][0] + n * w, (d[1][0] + np.u * w) * k, (d[2][0] + np.uu * w) * (k * k), (d[3][0] + np.uuu * w) * (k * k * k)};
            }
            return out;
        };
        std::vector<BSplineMap::Patch> patches = m.LinePatches();
        const bool isClosed = !m.Seams().empty();
        if (!isClosed) {
            (m.isAlongV ? patches.front().V0 : patches.front().U0) -= beyond * k;
            (m.isAlongV ? patches.back().V1 : patches.back().U1) += beyond * k;
        }
        std::vector<double> knots;
        std::vector<Vector3> poles;
        for (const BSplineMap::Patch &patch : patches) {
            const double from = m.isAlongV ? patch.V0 : patch.U0, to = m.isAlongV ? patch.V1 : patch.U1;
            if (!knots.empty() && !(from * m.sScale >= knots.back()))
                continue;
            std::vector<std::array<double, 2>> open{{0.5 * (from + to), to}, {from, 0.5 * (from + to)}};
            for (size_t count = 0; !open.empty(); ++count) {
                if (count > 8192)
                    throw std::invalid_argument("a thickened surface's side face is not fitted within its tolerance as a fillet's support");
                const auto [x0, x1] = open.back();
                open.pop_back();
                const auto a = jetsAt(patch, x0), b = jetsAt(patch, x1);
                std::array<Curve<double, Vector3>, 2> rows;
                bool isWithin = true;
                for (size_t row = 0; row < 2; ++row)
                    rows[row] = SepticHermite({a[row][0], b[row][0]}, {x0 * m.sScale, x1 * m.sScale}, {a[row][1], b[row][1]}, {a[row][2], b[row][2]}, {a[row][3], b[row][3]});
                for (const double f : {0.25, 0.5, 0.75}) {
                    const double x = x0 + (x1 - x0) * f;
                    const auto exact = jetsAt(patch, x);
                    for (size_t row = 0; row < 2; ++row)
                        isWithin = isWithin && Norm(rows[row].At(x * m.sScale) - exact[row][0]) <= tolerance;
                }
                if (!isWithin) {
                    open.push_back({0.5 * (x0 + x1), x1});
                    open.push_back({x0, 0.5 * (x0 + x1)});
                    continue;
                }
                if (knots.empty()) {
                    knots.assign(8, x0 * m.sScale);
                    poles = {rows[0].poles[0], rows[1].poles[0]};
                }
                for (size_t i = 1; i <= 7; ++i)
                    poles.insert(poles.end(), {rows[0].poles[i], rows[1].poles[i]});
                knots.insert(knots.end(), 7, x1 * m.sScale);
            }
        }
        knots.push_back(knots.back());
        if (isClosed) {
            poles[poles.size() - 2] = poles[0];
            poles[poles.size() - 1] = poles[1];
        }
        return BSplineMap(7, 1, std::move(knots), {across[0], across[0], across[1], across[1]}, std::move(poles), {}, isClosed, false);
    }

    namespace {

        // rows A (v = 0), w P1 and w (the arc's middle pole and weight, P1's from the arc's middle M: w P1 = (1 + w) M - (A + B) / 2,
        // w = cos(theta / 2) = sqrt(1 - q), q = |B - A|^2 / (4 r^2)) and B (v = across), with their derivatives along u
        std::vector<Jet> ArcJets(const ssi::RollingBallSurface &s, double u) {
            const double r = s.Ball().Radius(), across = s.Across(), k = 1.0 / (4.0 * r * r);
            const auto jetAt = [&](double v) { return Jet{s.PointAt({u, v}), s.PartialsAt({u, v}).u}; };
            const Jet a = jetAt(0.0), b = jetAt(across), mid = jetAt(0.5 * across);
            const Vector3 d = b[0] - a[0], d1 = b[1] - a[1];
            const double w = std::sqrt(1.0 - Dot(d, d) * k), w1 = -Dot(d, d1) * k / w;
            const Jet h{mid[0] * (1.0 + w) - (a[0] + b[0]) * 0.5, mid[0] * w1 + mid[1] * (1.0 + w) - (a[1] + b[1]) * 0.5};
            return {a, h, Jet{Vector3{w, 0.0, 0.0}, Vector3{w1, 0.0, 0.0}}, b};
        }

        bool IsArcWithin(const ssi::RollingBallSurface &s, const std::vector<Curve<double, Vector3>> &rows, double u, double tolerance) {
            const double across = s.Across();
            const Vector3 a = rows[0].At(u), h = rows[1].At(u), b = rows[3].At(u);
            const double w = rows[2].At(u).x, theta = Opening(s.PointAt({u, 0.0}), s.PointAt({u, across}), s.Ball().Radius());
            for (const double t : {0.0, 0.25, 0.5, 0.75, 1.0}) {
                const double b0 = (1.0 - t) * (1.0 - t), b1 = 2.0 * t * (1.0 - t), b2 = t * t;
                const Vector3 fitted = (a * b0 + h * b1 + b * b2) * (1.0 / (b0 + b1 * w + b2));
                if (!(Norm(fitted - s.PointAt({u, across * AngleAt(t, theta) / theta})) <= tolerance))
                    return false;
            }
            return true;
        }

        BSplineMap ArcSurface(const std::vector<Curve<double, Vector3>> &rows, bool isClosed) {
            std::vector<Vector3> poles;
            std::vector<double> weights;
            for (size_t i = 0; i < rows[0].poles.size(); ++i) {
                const double w = rows[2].poles[i].x;
                poles.insert(poles.end(), {rows[0].poles[i], rows[1].poles[i] * (1.0 / w), rows[3].poles[i]});
                weights.insert(weights.end(), {1.0, w, 1.0});
            }
            return BSplineMap(rows[0].degree, 2, rows[0].knots, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, std::move(poles), std::move(weights), isClosed, false);
        }

    }

    BSplineMap FittedOf(const RollingBallMap &m, double tolerance) { return FittedOf(m, 0.0, m.surface->Length(), tolerance); }

    // over u0 to u1 alone: past the rounded edges' ends the centre line runs on carried on surfaces and may stop before the surface's end
    BSplineMap FittedOf(const RollingBallMap &m, double u0, double u1, double tolerance) {
        const ssi::RollingBallSurface &s = *m.surface;
        const double from = s.IsClosed() ? 0.0 : std::max(0.0, u0), to = s.IsClosed() ? s.Length() : std::min(s.Length(), u1);
        return ArcSurface(FittedRows([&](double u) { return ArcJets(s, u); }, from, to, 4,
                                     [&](const std::vector<Curve<double, Vector3>> &rows, double u) { return IsArcWithin(s, rows, u, tolerance); }, "a fillet face"),
                          false);
    }

    // the rows of `FittedOf` as quintic pieces, their second derivatives by differences of the exact first ones (they steer the pieces, the
    // tolerance judges them), so that the copy moved along its normal has no kink
    BSplineMap SupportOf(const RollingBallMap &m, double tolerance) {
        const ssi::RollingBallSurface &s = *m.surface;
        const double last = s.Length(), h = 1e-3 * s.Ball().Radius();
        using Row = std::array<std::array<Vector3, 3>, 4>;
        const auto rowAt = [&](double u) {
            const std::vector<Jet> own = ArcJets(s, u);
            const double c = std::clamp(u, 2.0 * h, last - 2.0 * h);
            const std::array<std::vector<Jet>, 4> near{ArcJets(s, c - 2.0 * h), ArcJets(s, c - h), ArcJets(s, c + h), ArcJets(s, c + 2.0 * h)};
            Row out;
            for (size_t k = 0; k < 4; ++k)
                out[k] = {own[k][0], own[k][1], ((near[2][k][1] - near[1][k][1]) * 8.0 - (near[3][k][1] - near[0][k][1])) * (1.0 / (12.0 * h))};
            return out;
        };
        std::vector<double> nodes;
        std::vector<Row> at;
        for (size_t k = 0; k <= 8; ++k) {
            nodes.push_back(last * (double)k / 8.0);
            at.push_back(s.IsClosed() && k == 8 ? at.front() : rowAt(nodes.back()));
        }
        std::vector<char> isSettled(8, 0);
        for (;;) {
            std::vector<Curve<double, Vector3>> rows(4);
            for (size_t k = 0; k < 4; ++k) {
                std::vector<std::array<Vector3, 3>> along;
                for (const Row &row : at)
                    along.push_back(row[k]);
                rows[k] = QuinticHermite(nodes, along);
            }
            std::vector<double> denser{nodes.front()};
            std::vector<Row> more{at.front()};
            std::vector<char> settled;
            for (size_t i = 0; i + 1 < nodes.size(); ++i) {
                bool isWithin = true;
                for (const double f : {0.25, 0.5, 0.75})
                    isWithin = isWithin && (isSettled[i] || IsArcWithin(s, rows, nodes[i] + (nodes[i + 1] - nodes[i]) * f, tolerance));
                if (!isWithin) {
                    denser.push_back(0.5 * (nodes[i] + nodes[i + 1]));
                    more.push_back(rowAt(denser.back()));
                    settled.push_back(0);
                }
                settled.push_back(isWithin ? 1 : 0);
                denser.push_back(nodes[i + 1]);
                more.push_back(at[i + 1]);
            }
            if (denser.size() == nodes.size())
                return ArcSurface(rows, s.IsClosed());
            if (denser.size() > 4097)
                throw std::invalid_argument("a fillet face is not fitted within its tolerance as a further fillet's support");
            nodes = std::move(denser);
            at = std::move(more);
            isSettled = std::move(settled);
        }
    }

    Vertex FittedUV(const RollingBallMap &m, const Vertex &uv) {
        const ssi::RollingBallSurface &s = *m.surface;
        const double theta = Opening(s.PointAt({uv.x, 0.0}), s.PointAt({uv.x, s.Across()}), s.Ball().Radius());
        return {uv.x, RationalAt(uv.y / s.Across() * theta, theta)};
    }

    Vertex UnfittedUV(const RollingBallMap &m, const Vertex &own) {
        const ssi::RollingBallSurface &s = *m.surface;
        const double theta = Opening(s.PointAt({own.x, 0.0}), s.PointAt({own.x, s.Across()}), s.Ball().Radius());
        return {own.x, s.Across() * AngleAt(own.y, theta) / theta};
    }

}
