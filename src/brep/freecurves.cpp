// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/freecurves.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>

#include "planex/curves/blend.hpp"

namespace planex2d {

    // to the stretch between the fractions a and b of the curve's own parameter: 16 samples, then Newton steps
    double FreeSpline3d::Distance(const Vector3 &p, double a, double b) const {
        const double span = curve.Last() - curve.First();
        return Norm(curve.At(curve.Project(p, curve.First() + span * a, curve.First() + span * b)) - p);
    }

    int FreeSpline3d::NearestSample(const Vector3 &p) const {
        int best = 0;
        for (int j = 1; j <= 64; ++j)
            if (Norm(PointAtFraction(j / 64.0) - p) < Norm(PointAtFraction(best / 64.0) - p))
                best = j;
        return best;
    }

    // to the whole curve: the nearest of 64 samples, then the stretch either side of it
    double FreeSpline3d::Distance(const Vector3 &p) const {
        const int best = NearestSample(p);
        const auto near = [&](int j) { return Distance(p, std::max(j - 1, 0) / 64.0, std::min(j + 1, 64) / 64.0); };
        // a closed curve ends where it starts: with its nearest sample at one end the point may lie just past the other
        return best == 0 || best == 64 ? std::min(near(0), near(64)) : near(best);
    }

    double FreeSpline3d::NearestParameter(const Vector3 &p) const {
        const double span = curve.Last() - curve.First();
        const auto near = [&](int j) { return curve.Project(p, curve.First() + span * (std::max(j - 1, 0) / 64.0), curve.First() + span * (std::min(j + 1, 64) / 64.0)); };
        const int best = NearestSample(p);
        if (best != 0 && best != 64)
            return near(best);
        const double a = near(0), b = near(64);
        return Norm(curve.At(a) - p) <= Norm(curve.At(b) - p) ? a : b;
    }

    namespace {

        Vector3 AxisAcross(const Vector3 &d) {
            const double x = std::abs(d.x), y = std::abs(d.y), z = std::abs(d.z);
            if (x <= y && x <= z)
                return {1.0, 0.0, 0.0};
            return y <= z ? Vector3{0.0, 1.0, 0.0} : Vector3{0.0, 0.0, 1.0};
        }

        double SizeOf(const std::vector<Vector3> &points) {
            double s = 0.0;
            for (const Vector3 &p : points)
                s = std::max({s, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
            return s;
        }

        // the normal from the largest triangle at the first point: Newell's sum cancels on a planar figure eight
        std::optional<AxisSystem> PlaneOf(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents) {
            const Vector3 &o = points.front();
            const double tol = Tol(SizeOf(points));
            size_t far = 1;
            for (size_t i = 2; i < points.size(); ++i)
                if (Norm(points[i] - o) > Norm(points[far] - o))
                    far = i;
            const Vector3 d = points[far] - o;
            Vector3 normal = Cross(d, AxisAcross(d));
            double widest = tol * Norm(d);
            for (const Vector3 &p : points)
                if (const Vector3 n = Cross(d, p - o); Norm(n) > widest) {
                    normal = n;
                    widest = Norm(n);
                }
            const Vector3 n = Normalized(normal);
            for (const Vector3 &p : points)
                if (std::abs(Dot(p - o, n)) > tol)
                    return std::nullopt;
            for (const auto &[i, t] : tangents)
                if (std::abs(Dot(Normalized(t), n)) > Tol(1.0))
                    return std::nullopt;
            return AxisSystem(o, normal, points[1] - o);
        }

    }

    Line3d FreeLine(const Vector3 &a, const Vector3 &b) {
        const Vector3 d = b - a;
        if (!(Norm(d) > Tol(SizeOf({a, b}))))
            throw std::invalid_argument("FreeLine: the ends " + PointText(a) + " and " + PointText(b) + " coincide");
        return {PlaneMap{AxisSystem(a, Cross(d, AxisAcross(d)), d)}, Line({0.0, 0.0}, {Norm(d), 0.0})};
    }

    Arc3d FreeArc(const Vector3 &a, const Vector3 &through, const Vector3 &b) {
        const double tol = Tol(SizeOf({a, through, b}));
        const auto points = [&] { return PointText(a) + ", " + PointText(through) + " and " + PointText(b); };
        if (!(Norm(through - a) > tol && Norm(b - through) > tol && Norm(b - a) > tol))
            throw std::invalid_argument("FreeArc: two of the points " + points() + " coincide");
        const Vector3 normal = Cross(through - a, b - a);
        if (!(Norm(normal) > tol * Norm(b - a)))
            throw std::invalid_argument("FreeArc: the points " + points() + " lie on one line");
        const Vector3 p = a - b, q = through - b, pq = Cross(p, q);
        const Vector3 centre = b + Cross(q * Dot(p, p) - p * Dot(q, q), pq) * (1.0 / (2.0 * Dot(pq, pq)));
        return FreeArcAbout(centre, normal, a, b);
    }

    Arc3d FreeArcAbout(const Vector3 &centre, const Vector3 &normal, const Vector3 &a, const Vector3 &b) {
        const AxisSystem frame(centre, normal, a - centre);
        return {PlaneMap{frame}, Arc({Norm(a - centre), 0.0}, frame.ToHV(b), {0.0, 0.0}, true)};
    }

    namespace {

        void CheckEnds(const Vector3 &a, const Vector3 &b, const char *call) {
            if (Norm(a - b) <= curveConfusion)
                throw std::invalid_argument(std::string(call) + ": its two ends are one point");
        }

    }

    Line3d FreeLineBetween(const Vector3 &a, const Vector3 &b) {
        CheckEnds(a, b, "Line");
        return FreeLine(a, b);
    }

    Arc3d FreeArcThrough(const Vector3 &a, const Vector3 &through, const Vector3 &b) {
        CheckEnds(a, b, "Arc");
        if (Norm(Cross(through - a, b - a)) <= curveAngular * Norm(through - a) * Norm(b - a))
            throw std::invalid_argument("Arc: its ends and through= lie on one line, which fixes no plane");
        return FreeArc(a, through, b);
    }

    // as in 2D, the end is where the ray from the center through b meets the circle through a
    Arc3d FreeArcAround(const Vector3 &a, const Vector3 &b, const Vector3 &center, bool longWay) {
        CheckEnds(a, b, "Arc");
        const Vector3 ca = a - center, cb = b - center;
        const double r = Norm(ca);
        if (r <= curveConfusion || Norm(cb) <= curveConfusion)
            throw std::invalid_argument("Arc: an end is its center");
        const Vector3 n = Cross(ca, cb);
        if (Norm(n) <= curveAngular * r * Norm(cb))
            throw std::invalid_argument("Arc: its ends and center= lie on one line, which fixes no plane: give it by its radius with normal=");
        return FreeArcAbout(center, longWay ? n * -1.0 : n, a, center + Normalized(cb) * r);
    }

    // the circle through a and b touching the tangent at a: its center the way the tangent turns towards b
    Arc3d FreeArcLeaving(const Vector3 &a, const Vector3 &tangent, const Vector3 &b) {
        CheckEnds(a, b, "Arc");
        const Vector3 chord = b - a;
        const double turn = AngleBetween(tangent, chord);
        if (Norm(tangent) <= curveConfusion || turn <= curveAngular || std::numbers::pi - turn <= curveAngular)
            throw std::invalid_argument("Arc: the tangent at its start runs along the line to its end, which fixes no plane");
        const Vector3 normal = Cross(tangent, chord), inward = Normalized(Cross(normal, tangent));
        return FreeArcAbout(a + inward * (Dot(chord, chord) / (2.0 * Dot(chord, inward))), normal, a, b);
    }

    // as in 2D: r > 0 runs counterclockwise about the normal the short way, r < 0 clockwise, longWay the other way round
    Arc3d FreeArcOfRadius(const Vector3 &a, const Vector3 &b, double r, const Vector3 &normal, bool longWay) {
        CheckEnds(a, b, "Arc");
        const Vector3 chord = b - a;
        const double half = 0.5 * Norm(chord), radius = std::abs(r);
        if (std::abs(Dot(chord, normal)) > curveConfusion)
            throw std::invalid_argument("Arc: normal= is not at right angles to the line between its ends");
        if (radius < half - curveConfusion)
            throw std::invalid_argument("Arc: the radius " + NumberText(radius) + " is below half the distance between its ends, " + NumberText(half));
        const double h = radius > half ? std::sqrt(radius * radius - half * half) : 0.0;
        const Vector3 left = Normalized(Cross(normal, chord));
        return FreeArcAbout(a + chord * 0.5 + left * ((r > 0.0) != longWay ? h : -h), r > 0.0 ? normal : normal * -1.0, a, b);
    }

    // points in one plane, no tangent leaving it: every pole in it (the basis sums to one), so the solve's rounding off it
    // (3e-11 at 1000 mm, far more where the points cluster) is dropped where a pole lies off it by more than the plane's
    // rounding (the other poles keep their bits, OCC's); a coordinate the same at every point is every pole's exactly
    Curve3d FreeSplineThrough(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                              SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings) {
        Curve<double, Vector3> c = InterpolatedCurve(points, tangents, periodic, tol, style, settings);
        if (const std::optional<AxisSystem> plane = PlaneOf(points, tangents))
            for (Vector3 &q : c.poles)
                if (!plane->IsOn(q))
                    q = q - plane->Normal() * plane->Height(q);
        for (double Vector3::*axis : {&Vector3::x, &Vector3::y, &Vector3::z}) {
            const double v = points.front().*axis;
            if (std::all_of(points.begin(), points.end(), [&](const Vector3 &p) { return p.*axis == v; }) &&
                std::all_of(tangents.begin(), tangents.end(), [&](const auto &t) { return t.second.*axis == 0.0; }))
                for (Vector3 &q : c.poles)
                    q.*axis = v;
        }
        return FreeSpline3d{std::move(c)};
    }

    Curve3d FreeConnect(const Vector3 &p0, const Vector3 &t0, const Vector3 &k0, const Vector3 &p1, const Vector3 &t1, const Vector3 &k1,
                        bool curvature, double tension0, double tension1) {
        if (curvature)
            return FreeSpline3d{G2Blend(p0, Normalized(t0), k0, p1, Normalized(t1), k1, tension0, tension1)};
        return FreeSpline3d{G1Blend<double, Vector3>(p0, Normalized(t0), p1, Normalized(t1), tension0, tension1)};
    }

    Circle3d FreeCircle(const Vector3 &centre, const Vector3 &normal, double radius) {
        if (!(radius > 0.0 && std::isfinite(radius)))
            throw std::invalid_argument("FreeCircle: the radius " + NumberText(radius) + " is not positive and finite");
        if (!(Norm(normal) > 0.0))
            throw std::invalid_argument("FreeCircle: the normal " + PointText(normal) + " has no length");
        return {PlaneMap{AxisSystem(centre, normal, Cross(AxisAcross(normal), normal))}, Circle({0.0, 0.0}, radius)};
    }

    Curve3d FreeSpline(const std::vector<Vector3> &points, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                       SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings) {
        CheckSpline(points, tangents, periodic, tol, settings);
        const std::optional<AxisSystem> plane = PlaneOf(points, tangents);
        if (!plane)
            return FreeSpline3d{InterpolatedCurve(points, tangents, periodic, tol, style, settings)};
        std::vector<Vertex> flat;
        for (const Vector3 &p : points)
            flat.push_back(plane->ToHV(p));
        std::map<size_t, Vertex> along;
        for (const auto &[i, t] : tangents)
            along[i] = {Dot(t, plane->XDirection()), Dot(t, plane->YDirection())};
        return Spline3d{PlaneMap{*plane}, Spline::Through(flat, periodic, tol, along, style, settings).front()};
    }

}
