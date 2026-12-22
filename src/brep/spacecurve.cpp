// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/spacecurve.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/surfacemap.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    namespace {

        struct SpaceJet {
            Vector3 p, d, dd;
        };

        // the curve S(q(t)) on a face: q its picture's curve
        struct CurveOnFace {
            SurfaceMap map;
            Curve<double, Vertex> q;

            Vector3 At(double t) const { return ToXYZ(map, q.At(t)); }
            SpaceJet Jet(double t) const {
                const Vertex uv = q.At(t), d = q.At(t, 1), dd = q.At(t, 2);
                const SurfacePartials s = Partials(map, uv);
                return {ToXYZ(map, uv), s.u * d.x + s.v * d.y, s.u * dd.x + s.v * dd.y + s.uu * (d.x * d.x) + s.uv * (2.0 * d.x * d.y) + s.vv * (d.y * d.y)};
            }
        };

        // the quintic Hermite piece's points at a quarter, the middle and three quarters
        std::array<Vector3, 3> QuarterPoints(const SpaceJet &a, const SpaceJet &b, double h) {
            const std::array<Vector3, 6> q{a.p, a.p + a.d * (h / 5.0), a.p + a.d * (2.0 * h / 5.0) + a.dd * (h * h / 20.0),
                                           b.p - b.d * (2.0 * h / 5.0) + b.dd * (h * h / 20.0), b.p - b.d * (h / 5.0), b.p};
            std::array<Vector3, 3> out;
            for (size_t k = 0; k < 3; ++k) {
                const double t = 0.25 * (double)(k + 1);
                std::array<Vector3, 6> c = q;
                for (size_t r = 1; r < 6; ++r)
                    for (size_t i = 0; i + r < 6; ++i)
                        c[i] = c[i] * (1.0 - t) + c[i + 1] * t;
                out[k] = c[0];
            }
            return out;
        }

        // the C2 quintic spline through the jets at the nodes t, each inner knot threefold: a node's pole for the knots
        // t + x and t + y among its five is p + (x + y) d / 5 + x y dd / 20
        Curve<double, Vector3> QuinticSpline(const std::vector<double> &t, const std::vector<SpaceJet> &jets) {
            Curve<double, Vector3> c;
            c.degree = 5;
            c.knots.assign(6, t.front());
            for (size_t k = 1; k + 1 < t.size(); ++k)
                c.knots.insert(c.knots.end(), 3, t[k]);
            c.knots.insert(c.knots.end(), 6, t.back());
            for (size_t k = 0; k < t.size(); ++k) {
                const SpaceJet &j = jets[k];
                const auto pole = [&](double x, double y) { return j.p + j.d * ((x + y) / 5.0) + j.dd * (x * y / 20.0); };
                const double before = k > 0 ? t[k - 1] - t[k] : 0.0, after = k + 1 < t.size() ? t[k + 1] - t[k] : 0.0;
                if (k == 0)
                    c.poles.insert(c.poles.end(), {j.p, pole(after, 0.0), pole(after, after)});
                else if (k + 1 == t.size())
                    c.poles.insert(c.poles.end(), {pole(before, before), pole(before, 0.0), j.p});
                else
                    c.poles.insert(c.poles.end(), {pole(before, before), pole(before, after), pole(after, after)});
            }
            return c;
        }

        // curves on faces end to end as one: each on its own stretch of the parameter, scaled so that the speeds agree where two meet
        class Course {
            private:
                std::vector<CurveOnFace> pieces;
                std::vector<double> starts{0.0}, scales;

                size_t PieceAt(double t) const {
                    size_t k = 0;
                    while (k + 1 < pieces.size() && t > starts[k + 1])
                        ++k;
                    return k;
                }
                double Own(size_t k, double t) const { return k + 1 < pieces.size() && t == starts[k + 1] ? pieces[k].q.Last() : pieces[k].q.First() + (t - starts[k]) / scales[k]; }
                SpaceJet JetOf(size_t k, double t) const {
                    const SpaceJet j = pieces[k].Jet(t == starts[k] ? pieces[k].q.First() : Own(k, t));
                    return {j.p, j.d * (1.0 / scales[k]), j.dd * (1.0 / (scales[k] * scales[k]))};
                }

            public:
                void Add(CurveOnFace c) {
                    double scale = 1.0;
                    if (!pieces.empty())
                        scale = Norm(c.Jet(c.q.First()).d) / Norm(JetOf(pieces.size() - 1, starts.back()).d);
                    starts.push_back(starts.back() + (c.q.Last() - c.q.First()) * scale);
                    scales.push_back(scale);
                    pieces.push_back(std::move(c));
                }
                // whether c goes on from the end without a corner or a jump of the curvature; what is left is part of the fit's miss
                bool GoesOnInto(const CurveOnFace &c) const {
                    constexpr double alike = 1e-6;
                    const SpaceJet a = JetOf(pieces.size() - 1, starts.back()), b = c.Jet(c.q.First());
                    const auto bend = [](const SpaceJet &j) { return Cross(j.d, j.dd) * (1.0 / (Dot(j.d, j.d) * Norm(j.d))); };
                    return Norm(Normalized(a.d) - Normalized(b.d)) <= alike && Norm(bend(a) - bend(b)) * starts.back() * Norm(a.d) <= 1e2 * alike;
                }
                std::vector<double> Nodes() const {
                    std::vector<double> t;
                    for (size_t k = 0; k < pieces.size(); ++k) {
                        const Curve<double, Vertex> &q = pieces[k].q;
                        for (size_t i = q.degree; i <= q.poles.size(); ++i)
                            if (const double x = i == q.poles.size() ? starts[k + 1] : i == q.degree ? starts[k] : starts[k] + (q.knots[i] - q.First()) * scales[k];
                                t.empty() || x > t.back())
                                t.push_back(x);
                    }
                    return t;
                }
                Vector3 At(double t) const {
                    const size_t k = PieceAt(t);
                    return pieces[k].At(Own(k, t));
                }
                SpaceJet Jet(double t) const {
                    const size_t k = PieceAt(t);
                    const SpaceJet a = JetOf(k, t);
                    if (k + 1 == pieces.size() || t != starts[k + 1])
                        return a;
                    const SpaceJet b = JetOf(k + 1, t);
                    return {(a.p + b.p) * 0.5, (a.d + b.d) * 0.5, (a.dd + b.dd) * 0.5};
                }
        };

        std::optional<Curve<double, Vector3>> FittedStretch(const Course &c) {
            // a hundredth of the 5e-8 a curve on two faces is fitted to them within
            constexpr double within = 5e-10;
            constexpr size_t most = 4096;
            std::vector<double> t = c.Nodes();
            std::vector<SpaceJet> jets;
            for (const double x : t)
                jets.push_back(c.Jet(x));
            for (size_t k = 0; k + 1 < t.size();) {
                const double h = t[k + 1] - t[k];
                const std::array<Vector3, 3> fitted = QuarterPoints(jets[k], jets[k + 1], h);
                double miss = 0.0;
                for (size_t j = 0; j < 3; ++j) {
                    // the distance from the curve: along it only the parameter differs
                    const double at = t[k] + 0.25 * h * (double)(j + 1);
                    const Vector3 off = fitted[j] - c.At(at), along = Normalized(c.Jet(at).d);
                    miss = std::max(miss, Norm(off - along * Dot(off, along)));
                }
                if (miss <= within) {
                    ++k;
                    continue;
                }
                if (!std::isfinite(miss) || t.size() > most)
                    return std::nullopt;
                const double middle = t[k] + 0.5 * h;
                t.insert(t.begin() + (std::ptrdiff_t)k + 1, middle);
                jets.insert(jets.begin() + (std::ptrdiff_t)k + 1, c.Jet(middle));
            }
            return QuinticSpline(t, jets);
        }

        // the edge's picture in pieces no knot of which can hide a corner
        bool AddPieces(const Edge3d &e, std::vector<CurveOnFace> &out) {
            return std::visit([&](const auto &c) {
                if constexpr (std::is_same_v<std::decay_t<decltype(c)>, FreeSpline3d>)
                    return false;
                else {
                    const Curve<double, Vertex> q = PlaneCurveOf(Edge(c.curve));
                    std::vector<double> breaks{q.First()};
                    for (size_t i = q.degree + 1; i < q.poles.size(); ++i)
                        if (q.knots[i] > breaks.back() && (size_t)std::count(q.knots.begin(), q.knots.end(), q.knots[i]) + 2 > q.degree)
                            breaks.push_back(q.knots[i]);
                    breaks.push_back(q.Last());
                    for (size_t k = 0; k + 1 < breaks.size(); ++k)
                        out.push_back({c.map, breaks.size() == 2 ? q : q.Segment(breaks[k], breaks[k + 1])});
                    return true;
                }
            }, e.curve);
        }

        std::optional<Curve<double, Vector3>> FittedAlong(const std::vector<CurveOnFace> &pieces, const Vector3 &from, const Vector3 &to) {
            std::vector<Course> courses;
            for (const CurveOnFace &p : pieces) {
                if (courses.empty() || !courses.back().GoesOnInto(p))
                    courses.emplace_back();
                courses.back().Add(p);
            }
            std::vector<Curve<double, Vector3>> fitted;
            for (const Course &c : courses) {
                const std::optional<Curve<double, Vector3>> f = FittedStretch(c);
                if (!f)
                    return std::nullopt;
                fitted.push_back(*f);
            }
            for (size_t k = 0; k + 1 < fitted.size(); ++k)
                fitted[k + 1].poles.front() = fitted[k].poles.back();
            fitted.front().poles.front() = from;
            fitted.back().poles.back() = to;
            Curve<double, Vector3> out = fitted.front();
            for (size_t k = 1; k < fitted.size(); ++k)
                out = out.Joined(fitted[k].Shifted(out.Last() - fitted[k].First()));
            return out;
        }

    }

    // the edge's own curve on its plane: a line of degree 1 on [0, 1], an arc or a circle its rational quarter arcs, a
    // spline its segment
    Curve<double, Vertex> PlaneCurveOf(const Edge &e) {
        return std::visit([](const auto &x) {
            using E = std::decay_t<decltype(x)>;
            if constexpr (std::is_same_v<E, Line>) {
                Curve<double, Vertex> l;
                l.degree = 1;
                l.knots = {0.0, 0.0, 1.0, 1.0};
                l.poles = {x.Start(), x.End()};
                return l;
            } else if constexpr (std::is_same_v<E, Arc>)
                return RationalArc(x.Start(), x.End(), x.Center(), x.Radius(), x.CCW(), x.Sweep());
            else if constexpr (std::is_same_v<E, Circle>)
                return RationalArc(x.Start(), x.Start(), x.Center(), x.Radius(), x.CCW(), 2.0 * std::numbers::pi);
            else
                return x.Segment();
        }, e);
    }

    std::optional<Curve<double, Vector3>> ExactSpaceCurve(const Edge3d &e, const std::array<Vector3, 2> &ends) {
        const Spline3d *s = std::get_if<Spline3d>(&e.curve);
        const PlaneMap *plane = s ? std::get_if<PlaneMap>(&s->map) : nullptr;
        if (!plane)
            return e.Nurbs(ends[0], ends[1]);
        const Curve<double, Vertex> &flat = s->curve.Segment();
        Curve<double, Vector3> c;
        c.degree = flat.degree;
        c.knots = flat.knots;
        c.weights = flat.weights;
        for (const Vertex &p : flat.poles)
            c.poles.push_back(plane->ToXYZ(p));
        c.poles.front() = ends[0];
        c.poles.back() = ends[1];
        return c;
    }

    std::optional<Curve<double, Vector3>> SpaceCurve(const Edge3d &e, const std::array<Vector3, 2> &ends) {
        if (const std::optional<Curve<double, Vector3>> exact = ExactSpaceCurve(e, ends))
            return exact;
        std::vector<CurveOnFace> pieces;
        AddPieces(e, pieces);
        return FittedAlong(pieces, ends[0], ends[1]);
    }

    std::optional<Curve<double, Vector3>> SmoothRun(const std::vector<Edge3d> &run, const std::array<Vector3, 2> &ends) {
        std::vector<CurveOnFace> pieces;
        for (const Edge3d &e : run)
            if (e.IsLine() || e.Round() || !AddPieces(e, pieces))
                return std::nullopt;
        Course all;
        for (size_t k = 0; k < pieces.size(); ++k) {
            if (k > 0 && !all.GoesOnInto(pieces[k]))
                return std::nullopt;
            all.Add(pieces[k]);
        }
        return FittedAlong(pieces, ends[0], ends[1]);
    }

}
