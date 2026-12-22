// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/spineframe.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "planex/brep/skin.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"

namespace planex2d {

    namespace {

        // s + v; a unit one turns x by R(q) x = (s^2 - v.v) x + 2 (v.x) v + 2 s (v x x), any other by R(q) x / |q|^2
        struct Quaternion {
            double s = 1.0;
            Vector3 v;

            Quaternion operator*(const Quaternion &o) const { return {s * o.s - Dot(v, o.v), o.v * s + v * o.s + Cross(v, o.v)}; }
            Quaternion operator*(double k) const { return {s * k, v * k}; }
            Quaternion operator+(const Quaternion &o) const { return {s + o.s, v + o.v}; }
            double Dot4(const Quaternion &o) const { return s * o.s + Dot(v, o.v); }
        };

        Vector3 Turned(double s, const Vector3 &v, const Vector3 &x) { return (x * (s * s - Dot(v, v)) + v * (2.0 * Dot(v, x)) + Cross(v, x) * (2.0 * s)) / (s * s + Dot(v, v)); }

        // the unit quaternion of the rotation taking the world's axes to x, y, z (Shepperd's choice of the largest term)
        Quaternion FromFrame(const Vector3 &x, const Vector3 &y, const Vector3 &z) {
            const double trace = x.x + y.y + z.z;
            if (trace > 0.0) {
                const double k = 2.0 * std::sqrt(trace + 1.0);
                return {0.25 * k, Vector3{y.z - z.y, z.x - x.z, x.y - y.x} * (1.0 / k)};
            }
            if (x.x >= y.y && x.x >= z.z) {
                const double k = 2.0 * std::sqrt(1.0 + x.x - y.y - z.z);
                return {(y.z - z.y) / k, Vector3{0.25 * k, (y.x + x.y) / k, (z.x + x.z) / k}};
            }
            if (y.y >= z.z) {
                const double k = 2.0 * std::sqrt(1.0 + y.y - x.x - z.z);
                return {(z.x - x.z) / k, Vector3{(y.x + x.y) / k, 0.25 * k, (z.y + y.z) / k}};
            }
            const double k = 2.0 * std::sqrt(1.0 + z.z - x.x - y.y);
            return {(x.y - y.x) / k, Vector3{(z.x + x.z) / k, (z.y + y.z) / k, 0.25 * k}};
        }

        template <class P>
        Bezier<P> Derived(const Bezier<P> &b) {
            Bezier<P> d;
            const double n = (double)b.Degree();
            for (size_t i = 0; i + 1 < b.poles.size(); ++i)
                d.poles.push_back((b.poles[i + 1] - b.poles[i]) * n);
            return d;
        }


        // the arc length of the spine on [0, v]: 10-point Gauss-Legendre (exact for degree 19) on each of four equal parts
        // of every stretch between its knots
        double LengthTo(const Curve<double, Vector3> &o, double v) {
            static constexpr std::array<double, 5> x{0.14887433898163121, 0.43339539412924719, 0.67940956829902441, 0.86506336668898451, 0.97390652851717172};
            static constexpr std::array<double, 5> w{0.29552422471475287, 0.26926671930999636, 0.21908636251598204, 0.14945134915058059, 0.066671344308688138};
            double length = 0.0;
            for (size_t j = o.degree; j + 1 < o.poles.size() + 1 && o.knots[j] < v; ++j) {
                if (o.knots[j + 1] == o.knots[j])
                    continue;
                for (size_t part = 0; part < 4; ++part) {
                    const double a = o.knots[j] + (o.knots[j + 1] - o.knots[j]) * (double)part / 4.0;
                    const double b = std::min(v, o.knots[j] + (o.knots[j + 1] - o.knots[j]) * (double)(part + 1) / 4.0);
                    if (!(a < b))
                        break;
                    for (size_t i = 0; i < x.size(); ++i)
                        for (const double u : {0.5 * (a + b) - 0.5 * (b - a) * x[i], 0.5 * (a + b) + 0.5 * (b - a) * x[i]})
                            length += 0.5 * (b - a) * w[i] * Norm(o.At(u, 1));
                }
            }
            return length;
        }

        struct Turn {
            Quaternion q, rate;
        };

        // the angle law through (fraction, degrees) pairs: the monotone cubic Hermite curve (Fritsch and Carlson's slopes, the
        // three-point end slopes kept in the data's direction): C1, between two pairs never past their angles, a straight
        // line through two; before the first pair and after the last the angle of that pair, entered with slope zero where the
        // pair is not at the spine's start or end
        class AngleLaw {
            public:
                explicit AngleLaw(const std::vector<std::pair<double, double>> &pairs) {
                    for (const auto &[at, degrees] : pairs) {
                        x.push_back(at);
                        y.push_back(degrees);
                    }
                    const size_t n = x.size();
                    std::vector<double> d(n > 1 ? n - 1 : 0);
                    for (size_t i = 0; i + 1 < n; ++i)
                        d[i] = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
                    m.assign(n, 0.0);
                    if (n < 2)
                        return;
                    m[0] = x[0] > 0.0 ? 0.0 : End(d, 0);
                    m[n - 1] = x[n - 1] < 1.0 ? 0.0 : End(d, n - 2);
                    for (size_t i = 1; i + 1 < n; ++i)
                        if (d[i - 1] * d[i] > 0.0) {
                            const double h0 = x[i] - x[i - 1], h1 = x[i + 1] - x[i], w0 = 2.0 * h1 + h0, w1 = h1 + 2.0 * h0;
                            m[i] = (w0 + w1) / (w0 / d[i - 1] + w1 / d[i]);
                        }
                }
                // the angle at the fraction f and its derivative with respect to f
                std::pair<double, double> At(double f) const {
                    if (f < x.front() || x.size() == 1)
                        return {y.front(), 0.0};
                    if (f > x.back())
                        return {y.back(), 0.0};
                    size_t i = 0;
                    while (i + 2 < x.size() && x[i + 1] <= f)
                        ++i;
                    const double h = x[i + 1] - x[i], t = (f - x[i]) / h, t2 = t * t, t3 = t2 * t;
                    const double value = (2.0 * t3 - 3.0 * t2 + 1.0) * y[i] + (t3 - 2.0 * t2 + t) * h * m[i] + (-2.0 * t3 + 3.0 * t2) * y[i + 1] + (t3 - t2) * h * m[i + 1];
                    const double slope = ((6.0 * t2 - 6.0 * t) * y[i] + (3.0 * t2 - 4.0 * t + 1.0) * h * m[i] + (-6.0 * t2 + 6.0 * t) * y[i + 1] + (3.0 * t2 - 2.0 * t) * h * m[i + 1]) / h;
                    return {value, slope};
                }

            private:
                std::vector<double> x, y, m;

                // the slope at the end pair of the end piece i: the three-point formula, zero against the data's direction, three
                // times the chord's where the data turns and it is steeper than that
                double End(const std::vector<double> &d, size_t i) const {
                    if (d.size() == 1)
                        return d[0];
                    const size_t j = i == 0 ? 1 : i - 1;
                    const double h0 = x[i + 1] - x[i], h1 = i == 0 ? x[2] - x[1] : x[i] - x[i - 1];
                    const double e = ((2.0 * h0 + h1) * d[i] - h0 * d[j]) / (h0 + h1);
                    if (e * d[i] <= 0.0)
                        return 0.0;
                    return d[i] * d[j] <= 0.0 && std::abs(e) > 3.0 * std::abs(d[i]) ? 3.0 * d[i] : e;
                }
        };

        // the profile's turn at V along a spine for a constant binormal B: the frame (T, B x T, the part of B square to T)
        // against its start, then turned about the tangent by the law's angle; q = r(a) F(V) F(0)^-1 and its derivative
        // by the product rule, each frame vector's derivative from the spine's two derivatives
        class PullLaw {
            public:
                PullLaw(const Curve<double, Vector3> &o, const SweepFrame &law, const std::string &call) : o(o), law(law), call(call), angles(law.angles) {
                    total = LengthTo(o, 1.0);
                    back = Frame(0.0).q;
                    back = {back.s, -back.v};
                }
                Turn At(double v) const {
                    const Turn f = Frame(v);
                    if (law.angles.empty())
                        return {f.q * back, f.rate * back};
                    const Vector3 d1 = o.At(v, 1), d2 = o.At(v, 2);
                    const double l = Norm(d1);
                    const Vector3 e1 = d1 * (1.0 / l), e1d = (d2 - e1 * Dot(d2, e1)) * (1.0 / l);
                    const auto [a, da] = Angle(v, l);
                    const double c = std::cos(0.5 * a), sn = std::sin(0.5 * a);
                    const Quaternion r{c, e1 * sn}, rd{-0.5 * sn * da, e1 * (0.5 * c * da) + e1d * sn};
                    return {r * f.q * back, rd * f.q * back + r * f.rate * back};
                }

            private:
                const Curve<double, Vector3> &o;
                SweepFrame law;
                std::string call;
                AngleLaw angles;
                double total = 0.0;
                Quaternion back;

                // the angle in radians and its derivative with respect to V: the law at the fraction of the whole spine's length
                // (this spine its share from law.from to law.to)
                std::pair<double, double> Angle(double v, double speed) const {
                    const double share = law.to - law.from;
                    const auto [a, da] = angles.At(law.from + share * LengthTo(o, v) / total);
                    return {a * std::numbers::pi / 180.0, da * std::numbers::pi / 180.0 * share * speed / total};
                }

                Turn Frame(double v) const {
                    const Vector3 &b = *law.binormal;
                    const Vector3 d1 = o.At(v, 1), d2 = o.At(v, 2), u = Cross(b, d1), ud = Cross(b, d2);
                    const double l = Norm(d1), m = Norm(u);
                    if (!(m > 0.0))
                        throw std::invalid_argument(call + "(direction=): the direction runs along the spine at a point; give a direction that crosses the spine's "
                                                    "tangent everywhere");
                    const Vector3 e1 = d1 * (1.0 / l), e1d = (d2 - e1 * Dot(d2, e1)) * (1.0 / l);
                    const Vector3 e2 = u * (1.0 / m), e2d = (ud - e2 * Dot(ud, e2)) * (1.0 / m);
                    const Vector3 e3 = Cross(e1, e2), e3d = Cross(e1d, e2) + Cross(e1, e2d);
                    const Vector3 omega = (Cross(e1, e1d) + Cross(e2, e2d) + Cross(e3, e3d)) * 0.5;
                    const Quaternion q = FromFrame(e1, e2, e3);
                    return {q, Quaternion{0.0, omega} * q * 0.5};
                }
        };

        // the rotation-minimising frame's rate: the tangent's angular velocity (T x T'), no turn about the tangent
        Quaternion MinimisingRate(const Curve<double, Vector3> &o, double v, const Quaternion &q) {
            const Vector3 d1 = o.At(v, 1), d2 = o.At(v, 2);
            return Quaternion{0.0, Cross(d1, d2) * (1.0 / Dot(d1, d1))} * q * 0.5;
        }

        // Wang et al.'s double reflection: the frame of the stations before carried to the next, the three vectors reflected
        // in the chord and then in what is left to turn the tangent onto the next tangent
        Quaternion Reflected(const Quaternion &q, const Vector3 &chord, const Vector3 &t0, const Vector3 &t1) {
            const Vector3 axes[3]{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
            std::array<Vector3, 3> x;
            const Vector3 tl = t0 - chord * (2.0 * Dot(chord, t0) / Dot(chord, chord));
            const Vector3 v2 = t1 - tl;
            for (size_t i = 0; i < 3; ++i) {
                const Vector3 a = Turned(q.s, q.v, axes[i]);
                const Vector3 r = a - chord * (2.0 * Dot(chord, a) / Dot(chord, chord));
                x[i] = Dot(v2, v2) > 0.0 ? r - v2 * (2.0 * Dot(v2, r) / Dot(v2, v2)) : r;
            }
            return FromFrame(x[0], x[1], x[2]);
        }


        // the rotation-minimising turn at station k, the frame carried from station k - 1 by double reflection (the
        // identity at the first), its rate the tangent's angular velocity
        Turn MinimisingTurn(const Curve<double, Vector3> &o, const std::vector<double> &through, size_t k, const std::vector<Turn> &before) {
            const Quaternion q = k == 0 ? Quaternion{} : Reflected(before[k - 1].q, o.At(through[k]) - o.At(through[k - 1]), Normalized(o.At(through[k - 1], 1)), Normalized(o.At(through[k], 1)));
            return {q, MinimisingRate(o, through[k], q)};
        }

        // the piece's Hermite quaternion at x, normalised
        Quaternion Hermite(const Bezier<double> &s, const Bezier<Vector3> &v, double x) {
            const Quaternion q{s.At(x), v.At(x)};
            return q * (1.0 / std::sqrt(q.Dot4(q)));
        }

        // one guide: the profile's move in its own plane that puts its anchor on the guide at V. Where the frame is R(q) about
        // the spine O, the unmoved anchor lies at O + R(q) a and the plane through it has the normal R(q) n; the guide's one
        // crossing G(t) of that plane (`Skin::PlaneCrossings`) gives the move d = R(q)^T (G(t) - O) - a, in the profile's
        // local frame; its rate by the implicit derivative of N . (G(t) - X) = 0 with the frame's angular velocity omega
        // (q' = omega q / 2): d' = R^T (G' t' - O' - omega x (G - O))
        class GuideOffset {
            public:
                struct Offset {
                    Vector3 d, rate;
                };

                GuideOffset(const Curve<double, Vector3> &o, const SweepFrame &law, const Quaternion &start, const std::string &call)
                    : o(o), guide(*law.guide), anchor(Turned(start.s, -start.v, law.anchor - o.At(0.0))), normal(Turned(start.s, -start.v, law.normal)), call(call) {}
                Vector3 At(double v, const Quaternion &q) const {
                    if (v == 0.0)
                        return {};
                    return Turned(q.s, -q.v, Meeting(v, q).g - o.At(v)) - anchor;
                }
                Offset At(double v, const Turn &turn) const {
                    const Quaternion &q = turn.q;
                    const Meet c = Meeting(v, q);
                    const Vector3 omega = ((turn.rate * Quaternion{q.s, -q.v}) * 2.0).v, od = o.At(v, 1), gd = guide.At(c.t, 1);
                    const double slope = Dot(c.n, gd);
                    if (slope == 0.0)
                        throw std::invalid_argument(call + "(guides): the guide runs along the profile's plane at " + std::to_string(v) +
                                                    " of the spine; give a guide that crosses the profile's plane across it");
                    const Vector3 ra = Turned(q.s, q.v, anchor), y = c.g - o.At(v);
                    const double dt = (Dot(c.n, od + Cross(omega, ra)) - Dot(Cross(omega, c.n), c.g - c.x)) / slope;
                    return {v == 0.0 ? Vector3{} : Turned(q.s, -q.v, y) - anchor, Turned(q.s, -q.v, gd * dt - od - Cross(omega, y))};
                }

            private:
                struct Meet {
                    double t;
                    Vector3 g, x, n;
                };

                const Curve<double, Vector3> &o, &guide;
                Vector3 anchor, normal;
                std::string call;

                Meet Meeting(double v, const Quaternion &q) const {
                    const Vector3 x = o.At(v) + Turned(q.s, q.v, anchor), n = Turned(q.s, q.v, normal);
                    const std::vector<double> roots = Skin::PlaneCrossings(guide, x, n);
                    if (roots.size() != 1)
                        throw std::invalid_argument(call + "(guides): the guide crosses the profile's plane " + std::to_string(roots.size()) + " times at " + std::to_string(v) +
                                                    " of the spine; give a guide that crosses it once at every station of the sweep");
                    return {roots[0], guide.At(roots[0]), x, n};
                }
        };

        // the quaternions' distance of piece m's Hermite quaternion (normalised) from the true one at a quarter, the middle
        // and three quarters of the piece (the rotation-minimising frame: at the middle and the end from the double
        // reflection through the middle)
        double SweepOff(const Curve<double, Vector3> &o, const std::vector<double> &through, const std::vector<Turn> &turns, size_t m, const PullLaw *pull) {
            const double h = through[m + 1] - through[m];
            const Quaternion b1 = turns[m].q + turns[m].rate * (h / 3.0), b2 = turns[m + 1].q + turns[m + 1].rate * (-h / 3.0);
            const Bezier<double> s{{turns[m].q.s, b1.s, b2.s, turns[m + 1].q.s}};
            const Bezier<Vector3> v{{turns[m].q.v, b1.v, b2.v, turns[m + 1].q.v}};
            const auto distance = [](const Quaternion &a, Quaternion b) {
                if (a.Dot4(b) < 0.0)
                    b = b * -1.0;
                const Quaternion d = a + b * -1.0;
                return std::sqrt(d.Dot4(d));
            };
            const auto hermite = [&](double x) { return Hermite(s, v, x); };
            double worst = 0.0;
            if (pull) {
                for (const double x : {0.25, 0.5, 0.75})
                    worst = std::max(worst, distance(hermite(x), pull->At(through[m] + x * h).q));
                return worst;
            }
            const double middle = through[m] + 0.5 * h;
            const Quaternion a = Reflected(turns[m].q, o.At(middle) - o.At(through[m]), Normalized(o.At(through[m], 1)), Normalized(o.At(middle, 1)));
            const Quaternion e = Reflected(a, o.At(through[m + 1]) - o.At(middle), Normalized(o.At(middle, 1)), Normalized(o.At(through[m + 1], 1)));
            return std::max(distance(hermite(0.5), a), distance(turns[m + 1].q, e));
        }

    }

    // the stations by knowing: the spine's own end or through point (a knot of full multiplicity) where it is the
    // section's point, else the spine's one crossing of the section's plane; the spine cut at the first and the last (knots
    // inserted to full multiplicity) and its parameter scaled to [0, 1]; a frame whose normal turns against the spine's
    // tangent turned over (x, -y, -z: the same plane); the Hermite's neighbouring quaternions of one sign (q . q' > 0)
    SpineFrame::SpineFrame(const Curve<double, Vector3> &spine, const std::optional<Axis> &arcAxis, const std::vector<AxisSystem> &planes, const std::string &call)
        : call(call) {
        const size_t n = planes.size();
        std::vector<double> stations;
        const size_t p = spine.degree;
        for (size_t k = 0; k < n; ++k) {
            const Vector3 x = planes[k].Origin(), normal = planes[k].Normal();
            std::optional<double> station;
            if (spine.poles.front() == x)
                station = spine.knots.front();
            else if (spine.poles.back() == x)
                station = spine.knots.back();
            for (size_t i = p + 1; i + p + 1 < spine.knots.size() && !station; ++i)
                if (spine.knots[i] != spine.knots[i - 1] && spine.poles[i - 1] == x && (size_t)std::count(spine.knots.begin(), spine.knots.end(), spine.knots[i]) >= p)
                    station = spine.knots[i];
            if (!station) {
                const std::vector<double> roots = Skin::PlaneCrossings(spine, x, normal);
                if (roots.size() != 1)
                    throw std::invalid_argument(call + "(spine): the spine crosses section " + std::to_string(k + 1) + "'s plane " + std::to_string(roots.size()) +
                                                " times; give a spine that crosses each section's plane once");
                station = roots[0];
            }
            if (k > 0 && !(*station > stations.back()))
                throw std::invalid_argument(call + "(spine): the spine crosses the planes of sections " + std::to_string(k) + " and " + std::to_string(k + 1) +
                                            " in the other order; give the sections in their order along the spine");
            stations.push_back(*station);
        }
        const double s0 = stations.front(), s1 = stations.back();
        const Curve<double, Vector3> o = Cut(spine, s0, s1);
        for (const double s : stations)
            at.push_back(s == s0 ? 0.0 : s == s1 ? 1.0 : (s - s0) / (s1 - s0));
        breaks = at;
        for (const double x : o.knots)
            breaks.push_back(x);
        std::sort(breaks.begin(), breaks.end());
        breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());
        origin = BezierPieces(o, breaks);
        std::vector<Quaternion> q;
        for (size_t k = 0; k < n; ++k) {
            Vector3 x = planes[k].XDirection(), y = planes[k].YDirection(), z = planes[k].Normal();
            const double along = Dot(z, o.At(at[k], 1));
            if (along == 0.0)
                throw std::invalid_argument(call + "(spine): the spine runs in section " + std::to_string(k + 1) + "'s plane at its crossing");
            if (along < 0.0) {
                y = -y;
                z = -z;
            }
            q.push_back(FromFrame(x, y, z));
            if (k > 0 && q[k].Dot4(q[k - 1]) < 0.0)
                q[k] = q[k] * -1.0;
            if (k > 0 && !arcAxis && q[k].Dot4(q[k - 1]) == 0.0)
                throw std::invalid_argument(call + "(spine): the frame turns through a half turn or more between sections " + std::to_string(k) + " and " +
                                            std::to_string(k + 1) + "; add a section between them");
        }
        double turned = 0.0;
        for (size_t m = 0; m + 1 < breaks.size(); ++m) {
            if (arcAxis) {
                const Homogeneous &a = origin[m].poles.front(), &b = origin[m].poles.back();
                const Vector3 ra = a.p * (1.0 / a.w) - arcAxis->origin, rb = b.p * (1.0 / b.w) - arcAxis->origin;
                const double step = std::atan2(Dot(Cross(ra, rb), arcAxis->direction), Dot(ra, rb));
                const Vector3 axis = Normalized(arcAxis->direction);
                const Quaternion qa = Quaternion{std::cos(0.5 * turned), axis * std::sin(0.5 * turned)} * q[0] * std::sqrt(a.w);
                turned += step;
                const Quaternion qb = Quaternion{std::cos(0.5 * turned), axis * std::sin(0.5 * turned)} * q[0] * std::sqrt(b.w);
                q0.push_back({{qa.s, qb.s}});
                qv.push_back({{qa.v, qb.v}});
                continue;
            }
            size_t k = 0;
            while (k + 2 < n && at[k + 1] <= breaks[m])
                ++k;
            const double h0 = at[k + 1] - at[k];
            std::array<Quaternion, 4> b{q[k], q[k], q[k + 1], q[k + 1]};
            for (size_t e = 0; e < 2; ++e) {
                const double v = at[k + e];
                const Vector3 d1 = o.At(v, 1), d2 = o.At(v, 2);
                const Quaternion rate = Quaternion{0.0, Cross(d1, d2) * (1.0 / Dot(d1, d1))} * q[k + e] * 0.5;
                b[1 + e] = b[1 + e] + rate * (e == 0 ? h0 / 3.0 : -h0 / 3.0);
            }
            const Bezier<double> s{{b[0].s, b[1].s, b[2].s, b[3].s}};
            const Bezier<Vector3> v{{b[0].v, b[1].v, b[2].v, b[3].v}};
            const double from = (breaks[m] - at[k]) / h0, upTo = breaks[m + 1] == at[k + 1] ? 1.0 : (breaks[m + 1] - at[k]) / h0;
            q0.push_back(s.Part(from, upTo));
            qv.push_back(v.Part(from, upTo));
        }
        CheckTurns();
    }

    // the stations: the spine's knots with every stretch in four, then each piece whose frame at a quarter, the middle and
    // three quarters is off the true frame by more than 5e-8 over the profile's reach (twice the quaternions' distance
    // times the reach) halved; the rotation-minimising frame has no closed form: its stations by double reflection and a
    // piece's error the distance of its middle and its end from the same stations with one more between; the Hermite
    // quaternion with the true rate at both ends, its sign carried along the stations
    SpineFrame::SpineFrame(const Curve<double, Vector3> &spine, const SweepFrame &law, const std::string &call) : call(call), isSweep(true) {
        constexpr double within = 5e-8;
        constexpr size_t rounds = 14;
        const Curve<double, Vector3> o = Cut(spine, spine.knots.front(), spine.knots.back());
        at = {0.0, 1.0};
        std::vector<double> through;
        for (size_t i = 0; i + 1 < o.knots.size(); ++i)
            if (o.knots[i + 1] > o.knots[i])
                for (size_t part = 0; part < 4; ++part)
                    through.push_back(o.knots[i] + (o.knots[i + 1] - o.knots[i]) * (double)part / 4.0);
        through.push_back(1.0);
        std::optional<PullLaw> pull;
        if (law.binormal)
            pull.emplace(o, law, call);
        std::optional<GuideOffset> moved;
        if (law.guide)
            moved.emplace(o, law, pull ? pull->At(0.0).q : Quaternion{}, call);
        for (size_t round = 0;; ++round) {
            std::vector<Turn> turns;
            for (size_t k = 0; k < through.size(); ++k) {
                Turn t = pull ? pull->At(through[k]) : MinimisingTurn(o, through, k, turns);
                if (k > 0 && t.q.Dot4(turns.back().q) < 0.0)
                    t = {t.q * -1.0, t.rate * -1.0};
                turns.push_back(t);
            }
            std::vector<GuideOffset::Offset> offsets;
            double reach = law.reach;
            if (moved)
                for (size_t k = 0; k < through.size(); ++k) {
                    offsets.push_back(moved->At(through[k], turns[k]));
                    reach = std::max(reach, law.reach + Norm(offsets.back().d));
                }
            breaks = through;
            origin = BezierPieces(o, breaks);
            q0.clear();
            qv.clear();
            shifts.clear();
            std::vector<double> halved;
            for (size_t m = 0; m + 1 < through.size(); ++m) {
                const double h = through[m + 1] - through[m];
                const Quaternion b1 = turns[m].q + turns[m].rate * (h / 3.0), b2 = turns[m + 1].q + turns[m + 1].rate * (-h / 3.0);
                q0.push_back({{turns[m].q.s, b1.s, b2.s, turns[m + 1].q.s}});
                qv.push_back({{turns[m].q.v, b1.v, b2.v, turns[m + 1].q.v}});
                bool isOff = SweepOff(o, through, turns, m, pull ? &*pull : nullptr) * 2.0 * reach > within;
                if (moved) {
                    shifts.push_back({{offsets[m].d, offsets[m].d + offsets[m].rate * (h / 3.0), offsets[m + 1].d - offsets[m + 1].rate * (h / 3.0), offsets[m + 1].d}});
                    for (const double x : {0.25, 0.5, 0.75})
                        isOff = isOff || Norm(moved->At(through[m] + x * h, Hermite(q0[m], qv[m], x)) - shifts[m].At(x)) > within;
                }
                if (isOff)
                    halved.push_back(through[m] + 0.5 * h);
            }
            if (halved.empty())
                break;
            if (round + 1 == rounds)
                throw std::invalid_argument(call + "(spine): the spine turns so sharply that its frame is not within 5e-8 of the true sweep after " + std::to_string(rounds) +
                                            " halvings of its stations; give a spine without a cusp or a kink");
            through.insert(through.end(), halved.begin(), halved.end());
            std::sort(through.begin(), through.end());
        }
        if (moved)
            shiftEnd = shifts.back().poles.back();
        CheckTurns();
    }

    // the spine cut at from and to (knots inserted to full multiplicity), its parameter scaled to [0, 1]
    Curve<double, Vector3> SpineFrame::Cut(const Curve<double, Vector3> &spine, double s0, double s1) {
        const size_t p = spine.degree;
        isRational = !spine.weights.empty();
        std::vector<double> t = spine.knots, w = spine.weights;
        std::vector<Vector3> h = spine.poles;
        if (w.empty())
            w.assign(h.size(), 1.0);
        for (size_t i = 0; i < h.size(); ++i)
            h[i] = h[i] * w[i];
        for (const double s : {s0, s1})
            while ((size_t)std::count(t.begin(), t.end(), s) < p + (s > t.front() && s < t.back() ? 0 : 1)) {
                std::vector<double> tw = t;
                InsertKnot(tw, w, p, s);
                InsertKnot(t, h, p, s);
            }
        const size_t from = (size_t)(std::find(t.begin(), t.end(), s0) - t.begin()), to = (size_t)(std::find(t.begin(), t.end(), s1) - t.begin());
        Curve<double, Vector3> o;
        o.degree = p;
        for (size_t i = from; i < to; ++i) {
            o.poles.push_back(isRational ? h[i] * (1.0 / w[i]) : h[i]);
            if (isRational)
                o.weights.push_back(w[i]);
        }
        for (size_t i = from; i < to + p + 1; ++i)
            o.knots.push_back(t[i] == s0 ? 0.0 : t[i] == s1 ? 1.0 : (t[i] - s0) / (s1 - s0));
        return o;
    }

    double AngleAt(const std::vector<std::pair<double, double>> &pairs, double f) { return AngleLaw(pairs).At(f).first; }

    Vector3 SpineFrame::TurnedToEnd(const Vector3 &direction) const {
        return Turned(q0.back().poles.back(), qv.back().poles.back(), Turned(q0.front().poles.front(), -qv.front().poles.front(), direction));
    }

    Vector3 SpineFrame::CarriedToEnd(const Vector3 &point) const {
        const Homogeneous &a = origin.front().poles.front(), &b = origin.back().poles.back();
        return b.p * (1.0 / b.w) + TurnedToEnd(point - a.p * (1.0 / a.w)) + Turned(q0.back().poles.back(), qv.back().poles.back(), shiftEnd);
    }

    std::string SpineFrame::SectionsAbout(size_t piece) const {
        size_t k = 0;
        while (k + 2 < at.size() && at[k + 1] <= breaks[piece])
            ++k;
        return "sections " + std::to_string(k + 1) + " and " + std::to_string(k + 2);
    }

    // per piece |q|^2 > 0 and the frame's normal R(q) e_z against the spine's tangent's numerator N' w - N w' > 0, each
    // proven from its values at the Chebyshev points (`Bounded::FromValues`), every value within 8 (degree + 2) eps of
    // the product of its factors' pole sizes (de Casteljau's sums and the products' roundings)
    void SpineFrame::CheckTurns() const {
        const double eps = std::numeric_limits<double>::epsilon();
        const ssi::Chebyshev2 one(1, 1, 1.0);
        for (size_t m = 0; m < q0.size(); ++m) {
            const size_t dq = q0[m].Degree(), dO = origin[m].Degree();
            double sizeQ = 0.0, sizeN = 0.0, sizeW = 0.0;
            for (size_t i = 0; i <= dq; ++i)
                sizeQ = std::max(sizeQ, q0[m].poles[i] * q0[m].poles[i] + Dot(qv[m].poles[i], qv[m].poles[i]));
            for (const Homogeneous &x : origin[m].poles) {
                sizeN = std::max(sizeN, Norm(x.p));
                sizeW = std::max(sizeW, std::abs(x.w));
            }
            const double sizeD = 2.0 * (double)dO * (isRational ? 2.0 * sizeN * sizeW : sizeN);
            Bezier<Vector3> nO;
            Bezier<double> wO;
            for (const Homogeneous &x : origin[m].poles) {
                nO.poles.push_back(x.p);
                wO.poles.push_back(x.w);
            }
            const Bezier<Vector3> dN = Derived(nO);
            const Bezier<double> dW = Derived(wO);
            const size_t d0 = 2 * dq, d1 = 2 * dq + (isRational ? 2 * dO - 1 : dO - 1);
            ssi::Chebyshev2 a(d0 + 1, 1), ra(d0 + 1, 1), b(d1 + 1, 1), rb(d1 + 1, 1);
            for (size_t j = 0; j <= std::max(d0, d1); ++j) {
                if (j <= d0) {
                    const double x = ssi::Node(0.0, 1.0, j, d0), s = q0[m].At(x);
                    const Vector3 v = qv[m].At(x);
                    a.At(j, 0) = s * s + Dot(v, v);
                    ra.At(j, 0) = 8.0 * (double)(dq + 2) * eps * sizeQ;
                }
                if (j <= d1) {
                    const double x = ssi::Node(0.0, 1.0, j, d1), s = q0[m].At(x);
                    const Vector3 v = qv[m].At(x), z{0.0, 0.0, 1.0};
                    const Vector3 normal = z * (s * s - Dot(v, v)) + v * (2.0 * v.z) + Cross(v, z) * (2.0 * s);
                    const Vector3 tangent = isRational ? dN.At(x) * wO.At(x) - nO.At(x) * dW.At(x) : dN.At(x);
                    b.At(j, 0) = Dot(normal, tangent);
                    rb.At(j, 0) = 8.0 * (double)(2 * dq + 2 * dO + 2) * eps * 3.0 * sizeQ * sizeD;
                }
            }
            const ssi::Bounded fa = ssi::Bounded::FromValues(a, ra, ssi::ChebyshevWeights(d0), one);
            const ssi::Bounded fb = ssi::Bounded::FromValues(b, rb, ssi::ChebyshevWeights(d1), one);
            if (!(fa.Values().lo > 0.0 && (isSweep || fb.Values().lo > 0.0)))
                throw std::invalid_argument(call + "(spine): the frame turns through a half turn or more between " + SectionsAbout(m) + "; add a section between them");
        }
    }

    // L = R(q_k)^T (P - O(V_k)) / |q_k|^2 on each pole, the weights kept
    Curve<double, Vector3> SpineFrame::Local(const Curve<double, Vector3> &section, size_t k) const {
        size_t m = 0;
        while (m + 1 < breaks.size() - 1 && breaks[m] < at[k])
            ++m;
        const bool isEnd = breaks[m] != at[k];
        const double s = isEnd ? q0[m].poles.back() : q0[m].poles.front();
        const Vector3 v = isEnd ? qv[m].poles.back() : qv[m].poles.front();
        const Homogeneous &x = isEnd ? origin[m].poles.back() : origin[m].poles.front();
        const Vector3 o = x.p * (1.0 / x.w);
        Curve<double, Vector3> out = section;
        for (Vector3 &pole : out.poles)
            pole = Turned(s, -v, pole - o);
        return out;
    }

    // the section in the frame at the start, cubic in V: the pieces' Bezier poles one after the other (the knots of the stations
    // three times), every pole plus the move's pole, the section's weights kept along V
    BSplineMap SpineFrame::Moved(const Curve<double, Vector3> &section, bool isClosed) const {
        const Curve<double, Vector3> l = Local(section, 0);
        const size_t pieces = shifts.size(), rows = 3 * pieces + 1, count = l.poles.size();
        std::vector<double> knots(4, 0.0);
        for (size_t m = 1; m < pieces; ++m)
            knots.insert(knots.end(), 3, breaks[m]);
        knots.insert(knots.end(), 4, 1.0);
        std::vector<Vector3> poles;
        std::vector<double> weights;
        for (size_t c = 0; c < count; ++c)
            for (size_t r = 0; r < rows; ++r) {
                poles.push_back(l.poles[c] + shifts[r == 0 ? 0 : (r - 1) / 3].poles[r == 0 ? 0 : (r - 1) % 3 + 1]);
                if (!l.weights.empty())
                    weights.push_back(l.weights[c]);
            }
        return BSplineMap(l.degree, 3, l.knots, std::move(knots), std::move(poles), std::move(weights), isClosed, false);
    }

    // per piece between the frame's breaks and the skin's knots and per pole column of the skin (N_L, w_L):
    // S^h = (|q|^2 w_L N_O + w_O R(q) N_L, |q|^2 w_O w_L), each product exact in Bernstein form, all pieces raised to one
    // degree (6 + the spine's, more where the skin's is higher) and joined at knots of full multiplicity
    BSplineMap SpineFrame::Map(const BSplineMap &local, const Curve<double, Vector3> &first, const Curve<double, Vector3> &last) const {
        std::vector<double> all = breaks;
        for (const double x : local.vKnots)
            all.push_back(x);
        std::sort(all.begin(), all.end());
        all.erase(std::unique(all.begin(), all.end()), all.end());
        const size_t columns = local.UCount(), rows = local.VCount(), pieces = all.size() - 1;
        const bool isLocalRational = !local.weights.empty();
        const auto times = [](double a, double b) { return a * b; };
        const auto scaled = [](double a, const Vector3 &b) { return b * a; };
        const auto dot = [](const Vector3 &a, const Vector3 &b) { return Dot(a, b); };
        const auto cross = [](const Vector3 &a, const Vector3 &b) { return Cross(a, b); };
        std::vector<std::vector<Bezier<Homogeneous>>> out(columns);
        size_t degree = 0;
        for (size_t c = 0; c < columns; ++c) {
            Curve<double, Vector3> column;
            column.degree = local.vDegree;
            column.knots = local.vKnots;
            column.poles.assign(local.poles.begin() + (std::ptrdiff_t)(c * rows), local.poles.begin() + (std::ptrdiff_t)((c + 1) * rows));
            if (isLocalRational)
                column.weights.assign(local.weights.begin() + (std::ptrdiff_t)(c * rows), local.weights.begin() + (std::ptrdiff_t)((c + 1) * rows));
            const std::vector<Bezier<Homogeneous>> l = BezierPieces(column, all);
            for (size_t m = 0; m < pieces; ++m) {
                size_t k = 0;
                while (k + 2 < breaks.size() && breaks[k + 1] <= all[m])
                    ++k;
                const double width = breaks[k + 1] - breaks[k], a = (all[m] - breaks[k]) / width, b = all[m + 1] == breaks[k + 1] ? 1.0 : (all[m + 1] - breaks[k]) / width;
                const Bezier<double> s = q0[k].Part(a, b);
                const Bezier<Vector3> v = qv[k].Part(a, b);
                const Bezier<Homogeneous> o = origin[k].Part(a, b);
                Bezier<Vector3> nO, nL;
                Bezier<double> wO{{1.0}}, wL{{1.0}};
                if (isRational)
                    wO.poles.clear();
                if (isLocalRational)
                    wL.poles.clear();
                for (const Homogeneous &x : o.poles) {
                    nO.poles.push_back(x.p);
                    if (isRational)
                        wO.poles.push_back(x.w);
                }
                for (const Homogeneous &x : l[m].poles) {
                    nL.poles.push_back(x.p);
                    if (isLocalRational)
                        wL.poles.push_back(x.w);
                }
                const Bezier<double> ss = s.Times(s, times), vv = v.Times(v, dot);
                Bezier<double> minus = vv;
                for (double &x : minus.poles)
                    x = -x;
                const Bezier<double> qq = ss.Plus(vv), diagonal = ss.Plus(minus);
                Bezier<double> twice = s;
                for (double &x : twice.poles)
                    x *= 2.0;
                Bezier<Vector3> along = v.Times(nL, dot).Times(v, scaled);
                for (Vector3 &x : along.poles)
                    x = x * 2.0;
                const Bezier<Vector3> turned = diagonal.Times(nL, scaled).Plus(along).Plus(twice.Times(v.Times(nL, cross), scaled));
                const Bezier<Vector3> numerator = qq.Times(wL.Times(nO, scaled), scaled).Plus(wO.Times(turned, scaled));
                const Bezier<double> weight = qq.Times(wO, times).Times(wL, times);
                Bezier<Homogeneous> piece;
                const size_t d = std::max(numerator.Degree(), weight.Degree());
                const Bezier<Vector3> en = numerator.Elevated(d);
                const Bezier<double> ew = weight.Elevated(d);
                for (size_t i = 0; i <= d; ++i)
                    piece.poles.push_back({en.poles[i], ew.poles[i]});
                degree = std::max(degree, d);
                out[c].push_back(std::move(piece));
            }
        }
        const size_t count = degree * pieces + 1;
        std::vector<double> knots(degree + 1, 0.0);
        for (size_t m = 1; m < pieces; ++m)
            knots.insert(knots.end(), degree, all[m]);
        knots.insert(knots.end(), degree + 1, 1.0);
        std::vector<Vector3> poles(columns * count);
        std::vector<double> weights(columns * count);
        for (size_t c = 0; c < columns; ++c)
            for (size_t m = 0; m < pieces; ++m) {
                const Bezier<Homogeneous> e = out[c][m].Elevated(degree);
                for (size_t i = m == 0 ? 0 : 1; i <= degree; ++i) {
                    const size_t j = m * degree + i;
                    weights[c * count + j] = e.poles[i].w;
                    poles[c * count + j] = j == 0 ? first.poles[c] : j + 1 == count ? last.poles[c] : e.poles[i].p * (1.0 / e.poles[i].w);
                }
            }
        return BSplineMap(local.uDegree, degree, local.uKnots, std::move(knots), std::move(poles), std::move(weights), local.isUClosed, false);
    }

}
