// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/facereader.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/sweptmap.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    namespace {

        // an edge the file holds closed on the face is a seam: the direction its two pictures lie a range apart in is closed, its
        // first pole row the row both sides share (the last is the file's, within its tube)
        BSplineMap SeamedOf(BSplineMap m, const std::array<bool, 2> &held) {
            const std::array<bool, 2> isClosed{m.isUClosed || held[0], m.isVClosed || held[1]};
            if (isClosed[0] == m.isUClosed && isClosed[1] == m.isVClosed)
                return m;
            const size_t n = m.UCount(), k = m.VCount();
            for (size_t j = 0; isClosed[0] && !m.isUClosed && j < k; ++j) {
                m.poles[(n - 1) * k + j] = m.poles[j];
                if (!m.weights.empty())
                    m.weights[(n - 1) * k + j] = m.weights[j];
            }
            for (size_t i = 0; isClosed[1] && !m.isVClosed && i < n; ++i) {
                m.poles[i * k + k - 1] = m.poles[i * k];
                if (!m.weights.empty())
                    m.weights[i * k + k - 1] = m.weights[i * k];
            }
            return BSplineMap(m.uDegree, m.vDegree, std::move(m.uKnots), std::move(m.vKnots), std::move(m.poles), std::move(m.weights),
                              isClosed[0], isClosed[1]);
        }

        // a border pole row within the tube of its first pole is that point
        BSplineMap WithPoleRows(BSplineMap m) {
            const size_t n = m.UCount(), k = m.VCount();
            const auto settle = [&](size_t first, size_t step, size_t count) {
                bool isOne = true;
                for (size_t i = 1; i < count; ++i)
                    isOne = isOne && Norm(m.poles[first + i * step] - m.poles[first]) <= fileTube;
                for (size_t i = 1; isOne && i < count; ++i)
                    m.poles[first + i * step] = m.poles[first];
            };
            settle(0, 1, k);
            settle((n - 1) * k, 1, k);
            settle(0, k, n);
            settle(k - 1, k, n);
            return BSplineMap(m.uDegree, m.vDegree, std::move(m.uKnots), std::move(m.vKnots), std::move(m.poles), std::move(m.weights), m.isUClosed, m.isVClosed);
        }

        // the directions whose two border pole rows lie on each other
        std::array<bool, 2> ClosedByPoles(const BSplineMap &m) {
            const size_t n = m.UCount(), k = m.VCount();
            std::array<bool, 2> out{true, true};
            for (size_t j = 0; j < k; ++j)
                out[0] = out[0] && Norm(m.poles[j] - m.poles[(n - 1) * k + j]) <= fileTube;
            for (size_t i = 0; i < n; ++i)
                out[1] = out[1] && Norm(m.poles[i * k] - m.poles[i * k + k - 1]) <= fileTube;
            return out;
        }

    }

    FaceReader::FaceReader(const ReadBody &body, const ReadFace &face, const std::string &name) : body(body), face(face), range(face.range) {
        const ReadSurface &s = face.surface;
        hasPictures = face.HasPictures();
        if (!hasPictures) {
            const std::array<double, 2> v = s.kind == ReadSurface::Kind::Torus ? TubeRange() : SweptRange(name);
            range = {0.0, 1.0, v[0], v[1]};
        }
        const auto readOff = [&] {
            BSplineMap m = WithPoleRows(BSplineOfFace());
            m = SeamedOf(std::move(m), hasPictures ? face.isClosed : ClosedByPoles(m));
            if (s.isOffset)
                map = OffsetMap(std::move(m), s.offset);
            else
                map = std::move(m);
            std::visit([&](const auto &x) {
                if constexpr (requires { x.uScale; }) {
                    su = x.uScale;
                    sv = x.vScale;
                }
            }, map);
        };
        try {
            if (s.isOffset || s.kind == ReadSurface::Kind::BSpline) {
                readOff();
                return;
            }
            switch (s.kind) {
                case ReadSurface::Kind::Plane:
                    map = PlaneMap{s.frame.Axes()};
                    return;
                case ReadSurface::Kind::Cylinder:
                    su = s.radius;
                    sv = s.frame.Side();
                    map = CylinderMap{s.frame.Axes(), s.radius};
                    return;
                case ReadSurface::Kind::Sphere:
                    su = s.radius;
                    sv = s.radius * s.frame.Side();
                    map = SphereMap{s.frame.Axes(), s.radius};
                    return;
                case ReadSurface::Kind::Cone:
                    Cone();
                    return;
                case ReadSurface::Kind::Torus:
                    break;
                default:
                    if (!IsOwnKind())
                        readOff();
                    return;
            }
        } catch (const std::invalid_argument &e) {
            throw std::invalid_argument(name + ": " + e.what());
        }
        if (!(s.minorRadius < s.radius)) {
            Spindle(s.frame.Axes(), s.radius, s.minorRadius, s.frame.Side(), 0.0, name);
            return;
        }
        su = s.radius + s.minorRadius;
        sv = s.minorRadius * s.frame.Side();
        map = TorusMap{s.frame.Axes(), s.radius, s.minorRadius};
    }

    void FaceReader::Cone() {
        const ReadSurface &s = face.surface;
        sv = s.halfAngle > 0.0 ? 1.0 : -1.0;
        const Vector3 n = s.frame.normal * sv, x = s.frame.x;
        su = Dot(Cross(n, x), s.frame.y) > 0.0 ? 1.0 : -1.0;
        coneSine = std::sin(std::abs(s.halfAngle));
        coneStart = s.radius / coneSine;
        isSector = true;
        const AxisSystem frame(s.frame.origin, n, x);
        SetCone(ConeMap{frame, std::abs(s.halfAngle)});
    }

    // a torus of tube radius r at or above its radius R (the frame's x towards the tube's centre), the tube's angle way v + start: the part the
    // face's v range lies on, the inner one seen from across the axis (R negative, x turned round, the angle from pi backwards)
    void FaceReader::Spindle(const AxisSystem &frame, double R, double r, double way, double start, const std::string &name) {
        const double pi = std::numbers::pi, v0 = range[2], v1 = range[3], middle = way * 0.5 * (v0 + v1) + start, half = 0.5 * std::abs(v1 - v0);
        const bool isInner = R + r * std::cos(middle) < 0.0;
        const TorusMap torus = isInner ? TorusMap{AxisSystem(frame.Origin(), frame.Normal(), frame.XDirection() * -1.0), -R, r} : TorusMap{frame, R, r};
        const double own = isInner ? pi - middle : middle, turns = std::round(own / (2.0 * pi));
        if (std::abs(own - 2.0 * pi * turns) + half > torus.TubeEnd() / r + 1e-7)
            throw std::invalid_argument(name + " lies on both parts of a torus whose tube reaches over its axis (tube radius " + NumberText(r) + ", radius " +
                                        NumberText(R) + ")");
        su = torus.majorRadius + r;
        sv = r * (isInner ? -way : way);
        ov = r * ((isInner ? pi - start : start) - 2.0 * pi * turns);
        map = torus;
    }
    // a B-spline surface as it is, a surface of revolution or of extrusion as an exact B-spline over the face's range
    BSplineMap FaceReader::BSplineOfFace() {
        if (face.surface.kind == ReadSurface::Kind::BSpline)
            return face.surface.spline;
        SweptMap swept = SweptMapOf(face.surface, range[0], range[1], range[2], range[3]);
        isTurned = swept.isTurned;
        return std::move(swept.map);
    }

    // a line or a circle swept into one of the five kinds, the file's numbers deciding within the face's tolerance
    // (the swept curve off that kind by at most it over the face's range): an extruded line a plane, a circle
    // extruded along its axis a cylinder; a line turned about an axis it is parallel to a cylinder, about one it meets
    // at a right angle a plane, about one it meets otherwise a cone; a circle turned about an axis in its plane a
    // sphere where its centre is on the axis, else a torus where its radius is below the centre's distance
    bool FaceReader::IsOwnKind() {
        const ReadSurface &s = face.surface;
        if (s.curve.kind != ReadCurve::Kind::Line && s.curve.kind != ReadCurve::Kind::Circle)
            return false;
        const double tol = std::min(face.tolerance, 1e-7), reach = std::max(std::abs(range[2]), std::abs(range[3]));
        if (s.kind == ReadSurface::Kind::Extrusion)
            return IsOwnExtrusion(tol, reach);
        return s.curve.kind == ReadCurve::Kind::Line ? IsTurnedLine(tol, reach) : IsTurnedCircle(tol);
    }

    bool FaceReader::IsOwnExtrusion(double tol, double reach) {
        const ReadCurve &c = face.surface.curve;
        const Vector3 d = face.surface.frame.normal;
        if (c.kind == ReadCurve::Kind::Line) {
            const Vector3 l = c.frame.x, n = Cross(l, d);
            if (!(Norm(n) > 0.0))
                throw std::invalid_argument("its line is extruded along itself");
            shear = Dot(d, l);
            sv = Norm(n);
            map = PlaneMap{AxisSystem(c.frame.origin, n, l)};
            return true;
        }
        const Vector3 axis = c.frame.normal;
        const double side = Dot(d, axis) > 0.0 ? 1.0 : -1.0;
        if (Norm(d - axis * side) * reach > tol)
            return false;
        su = c.radius;
        sv = side;
        map = CylinderMap{c.frame.Axes(), c.radius};
        return true;
    }

    bool FaceReader::IsTurnedLine(double tol, double reach) {
        const ReadCurve &c = face.surface.curve;
        const Vector3 o = face.surface.frame.origin, a = face.surface.frame.normal;
        const double v0 = range[2], v1 = range[3];
        const Vector3 l = c.frame.x, w = c.frame.origin - o;
        const Vector3 out = w - a * Dot(w, a);
        const double along = Dot(l, a), side = along > 0.0 ? 1.0 : -1.0;
        if (Norm(l - a * side) * reach <= tol) {
            if (!(Norm(out) > tol))
                throw std::invalid_argument("its line lies on the axis it turns about");
            su = Norm(out);
            sv = side;
            map = CylinderMap{AxisSystem(o + a * Dot(w, a), a, out), Norm(out)};
            return true;
        }
        const Vector3 n = Cross(l, a);
        if (std::abs(Dot(w, n)) / Norm(n) > tol)
            return false;
        const double at = (along * Dot(w, a) - Dot(w, l)) / (1.0 - along * along), way = v0 + v1 > 2.0 * at ? 1.0 : -1.0;
        if ((v0 - at) * (v1 - at) < 0.0)
            throw std::invalid_argument("its line crosses the axis it turns about");
        const Vector3 tip = o + w + l * at, g = l * way;
        isSector = true;
        sv = way;
        coneStart = -way * at;
        if (std::abs(along) * std::max(std::abs(v0 - at), std::abs(v1 - at)) <= tol) {
            coneSine = 1.0;
            su = -1.0;
            map = PlaneMap{AxisSystem(tip, a, g)};
            return true;
        }
        const Vector3 up = a * (Dot(g, a) > 0.0 ? 1.0 : -1.0);
        coneSine = Norm(n);
        su = Dot(up, a) > 0.0 ? 1.0 : -1.0;
        const AxisSystem frame(tip, up, g);
        SetCone(ConeMap{frame, std::atan2(coneSine, std::abs(along))});
        return true;
    }

    bool FaceReader::IsTurnedCircle(double tol) {
        const ReadCurve &c = face.surface.curve;
        const Vector3 o = face.surface.frame.origin, a = face.surface.frame.normal;
        const double v0 = range[2], v1 = range[3];
        const Vector3 centre = c.frame.origin, across = c.frame.normal;
        const double r = c.radius;
        if (std::abs(Dot(across, a)) * (Norm(centre - o) + r) > tol || std::abs(Dot(o - centre, across)) > tol)
            return false;
        const Vector3 foot = o + a * Dot(centre - o, a), out = centre - foot, around = Cross(a, across);
        const double gamma = std::atan2(Dot(a, c.frame.y), Dot(a, c.frame.x));
        const double middle = 0.5 * (v0 + v1), quarter = 0.5 * std::numbers::pi, turnAngle = 2.0 * std::numbers::pi;
        if (!(Norm(out) > tol)) {
            const double way = std::cos(middle + quarter - gamma) >= 0.0 ? 1.0 : -1.0;
            const double turns = std::round((way * middle + quarter - way * gamma) / turnAngle);
            su = r;
            sv = r * way;
            ov = r * (quarter - way * gamma - turnAngle * turns);
            map = SphereMap{AxisSystem(centre, a, around * way), r};
            return true;
        }
        const double way = Dot(out, around) > 0.0 ? 1.0 : -1.0;
        if (!(r < Norm(out))) {
            Spindle(AxisSystem(foot, a, out), Norm(out), r, way, quarter - way * gamma, "it");
            return true;
        }
        su = Norm(out) + r;
        sv = r * way;
        ov = r * (quarter - way * gamma);
        map = TorusMap{AxisSystem(foot, a, out), Norm(out), r};
        return true;
    }

    // the least and the largest angle over the outline's points, each the turn of it nearest the one before (a loop's first
    // nearest the middle so far); angleAt: none where a point has no angle
    template <class F>
    std::array<double, 2> FaceReader::AnglesOver(const F &angleAt) const {
        constexpr double turn = 2.0 * std::numbers::pi;
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (const std::vector<ReadUse> &loop : face.loops) {
            std::optional<double> last = lo <= hi ? std::optional(0.5 * (lo + hi)) : std::nullopt;
            for (const ReadUse &use : loop)
                for (const Vector3 &p : body.CourseOf(use))
                    if (const std::optional<double> a = angleAt(p)) {
                        last = last ? *a + turn * std::round((*last - *a) / turn) : *a;
                        lo = std::min(lo, *last);
                        hi = std::max(hi, *last);
                    }
        }
        return {lo, hi};
    }

    // the tube's angles as the file counts them; on the inner part of a torus reaching over its axis seen from across it
    std::array<double, 2> FaceReader::TubeRange() const {
        const ReadSurface &s = face.surface;
        const AxisSystem frame = s.frame.Axes();
        bool isInner = false;
        if (!(s.minorRadius < s.radius))
            for (const std::vector<ReadUse> &loop : face.loops)
                for (const ReadUse &use : loop) {
                    const Vector3 p = body.CourseOf(use)[8];
                    const double out = Norm(frame.ToHV(p)), h = frame.Height(p);
                    isInner = isInner || std::abs(std::hypot(out + s.radius, h) - s.minorRadius) < std::abs(std::hypot(out - s.radius, h) - s.minorRadius);
                }
        const std::array<double, 2> own = AnglesOver([&](const Vector3 &p) {
            const double out = Norm(frame.ToHV(p));
            return std::optional(std::atan2(frame.Height(p), (isInner ? -out : out) - s.radius));
        });
        return s.frame.Side() > 0.0 ? own : std::array{-own[1], -own[0]};
    }

    // how far along its v the outline reaches: an extrusion's length, no less than it; a turned line's own parameter, a turned
    // circle's angle, on the side of the axis the curve's own frame lies on
    std::array<double, 2> FaceReader::SweptRange(const std::string &name) const {
        const ReadSurface &s = face.surface;
        const ReadCurve &c = s.curve;
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        const auto overOutline = [&](const auto &at) {
            for (const std::vector<ReadUse> &loop : face.loops)
                for (const ReadUse &use : loop)
                    for (const Vector3 &p : body.CourseOf(use)) {
                        lo = std::min(lo, at(p));
                        hi = std::max(hi, at(p));
                    }
        };
        const Vector3 o = s.frame.origin, a = s.frame.normal;
        if (s.kind == ReadSurface::Kind::Extrusion) {
            double low = 0.0, high = 0.0;
            if (c.kind == ReadCurve::Kind::BSpline) {
                const auto [least, most] = std::minmax_element(c.spline.poles.begin(), c.spline.poles.end(), [&](const Vector3 &p, const Vector3 &q) { return Dot(p, a) < Dot(q, a); });
                low = Dot(*least, a);
                high = Dot(*most, a);
            } else {
                const double reach = c.kind == ReadCurve::Kind::Line ? 0.0 : std::hypot(Dot(c.frame.x, a) * c.radius, Dot(c.frame.y, a) * std::max(c.radius, c.minorRadius));
                low = Dot(c.frame.origin, a) - reach;
                high = low + 2.0 * reach;
            }
            overOutline([&](const Vector3 &p) { return Dot(p, a); });
            return {lo - high, hi - low};
        }
        if (s.kind != ReadSurface::Kind::Revolution || (c.kind != ReadCurve::Kind::Line && c.kind != ReadCurve::Kind::Circle))
            return {0.0, 1.0};
        const Vector3 w = c.frame.origin - o;
        if (c.kind == ReadCurve::Kind::Line) {
            const double along = Dot(c.frame.x, a), across = std::sqrt(std::max(0.0, 1.0 - along * along)), at = across > 0.0 ? (along * Dot(w, a) - Dot(w, c.frame.x)) / (across * across) : 0.0;
            // the side of the axis the line's own range lies on, else its origin
            const double side = c.first < c.last ? 0.5 * (c.first + c.last) - at : -at;
            if (std::abs(along) > across)
                overOutline([&](const Vector3 &p) { return (Dot(p - o, a) - Dot(w, a)) / along; });
            else
                overOutline([&](const Vector3 &p) { return at + (side < 0.0 ? -1.0 : 1.0) * Norm(Cross(p - o, a)) / across; });
            return {lo, hi};
        }
        const Vector3 out = w - a * Dot(w, a);
        if (!(Norm(out) > std::min(face.tolerance, fileTube))) {
            if (!(c.first < c.last) || c.last - c.first > 1.5 * std::numbers::pi)
                throw std::invalid_argument(name + ": a whole circle turned about its own diameter: which half of it faces out is not told");
            return {c.first, c.last};
        }
        const Vector3 way = Normalized(out);
        return AnglesOver([&](const Vector3 &p) {
            const Vector3 q = way * Norm(Cross(p - o, a)) + a * Dot(p - o, a) - w;
            return std::optional(std::atan2(Dot(q, c.frame.y), Dot(q, c.frame.x)));
        });
    }

    // the cone's window: the middle of the face's angles about the axis, so that the turn nearest it is the face's
    void FaceReader::SetCone(ConeMap cone) {
        map = cone;
        cone.windowMiddle = hasPictures ? MiddleAngle() : MiddleOfWalk();
        map = cone;
    }

    double FaceReader::MiddleOfWalk() const {
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (const std::vector<ReadUse> &loop : face.loops)
            for (const std::vector<Vertex> &course : Walked(loop))
                for (const Vertex &w : course) {
                    lo = std::min(lo, w.x);
                    hi = std::max(hi, w.x);
                }
        return lo <= hi ? 0.5 * (lo + hi) : std::numbers::pi;
    }

    double FaceReader::MiddleAngle() const {
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (const std::vector<ReadUse> &loop : face.loops)
            for (const ReadUse &use : loop)
                for (const Vertex &p : use.picture->at) {
                    lo = std::min(lo, su * p.x);
                    hi = std::max(hi, su * p.x);
                }
        return 0.5 * (lo + hi);
    }

    Vertex FaceReader::Unrolled(const Vector3 &p, const Vertex &near) const {
        if (const ConeMap *c = std::get_if<ConeMap>(&map)) {
            const double turn = 2.0 * std::numbers::pi, angle = PositiveAngleOf(c->frame.ToHV(p));
            return {angle + turn * std::round((near.x - angle) / turn), Norm(c->ToUV(p))};
        }
        if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
            if (const std::optional<Vertex> foot = m->FootNear(p, near, fileTube))
                return NearestCopy(map, *foot, near);
        return NearestCopy(map, p, near);
    }

    Vertex FaceReader::Rolled(const Vertex &w) const {
        const ConeMap *c = std::get_if<ConeMap>(&map);
        if (!c)
            return w;
        const double phi = w.x * std::sin(c->halfAngle);
        return {w.y * std::cos(phi), -w.y * std::sin(phi)};
    }

    std::array<double, 2> FaceReader::Turns() const {
        if (std::holds_alternative<ConeMap>(map))
            return {2.0 * std::numbers::pi, 0.0};
        std::array<double, 2> out{0.0, 0.0};
        for (const Affine2 &g : Seams(map))
            out[g.t.x != 0.0 ? 0 : 1] = g.t.x != 0.0 ? g.t.x : g.t.y;
        return out;
    }

    std::vector<FaceReader::Pole> FaceReader::Poles() const {
        if (const ConeMap *c = std::get_if<ConeMap>(&map))
            return {{0, 0.0, false, c->frame.Origin()}};
        if (const SphereMap *m = std::get_if<SphereMap>(&map)) {
            const double end = 0.5 * std::numbers::pi * m->radius;
            const Vector3 up = m->frame.Normal() * m->radius;
            return {{0, -end, false, m->frame.Origin() - up}, {0, end, true, m->frame.Origin() + up}};
        }
        if (const TorusMap *m = std::get_if<TorusMap>(&map); m && m->IsSpindle())
            return {{0, -m->TubeEnd(), false, m->ToXYZ({0.0, -m->TubeEnd()})}, {0, m->TubeEnd(), true, m->ToXYZ({0.0, m->TubeEnd()})}};
        std::vector<Pole> out;
        const OffsetMap *moved = std::get_if<OffsetMap>(&map);
        const BSplineMap *m = moved ? &moved->base : std::get_if<BSplineMap>(&map);
        if (!m)
            return out;
        const double uEnd = (moved ? moved->uScale : m->uScale) * m->uKnots[m->UCount()], vEnd = (moved ? moved->vScale : m->vScale) * m->vKnots[m->VCount()];
        for (const BSplineMap::PoleRow &row : moved ? moved->PoleRows() : m->PoleRows())
            out.push_back({row.isAlongU ? size_t{0} : size_t{1}, row.at, row.at == (row.isAlongU ? vEnd : uEnd), row.point});
        return out;
    }

    std::optional<FaceReader::Pole> FaceReader::PoleAt(const Vector3 &p) const {
        for (const Pole &pole : Poles())
            if (Norm(pole.point - p) <= fileTube)
                return pole;
        return std::nullopt;
    }

    // the loop turns left round the face: along the surface's upper end against u, along its lower end with it, along the end of
    // u with v, along its start against it; the other way where the file's normal is not the map's. A full turn where it leaves
    // on the meridian it came by: the same edge, or another whose angle differs by the rounding of its points
    double FaceReader::PastPole(const Pole &pole, double from, double to, bool isSameEdge) const {
        const double turn = Turns()[pole.along], way = ((pole.along == 0) != pole.isHigh) != IsFlipped() ? 1.0 : -1.0;
        if (turn == 0.0)
            return to;
        double past = way * (to - from);
        past -= turn * std::floor(past / turn);
        return from + way * (isSameEdge || past <= 1e-9 * turn ? turn : past);
    }

    // a cone's lies as near its window's middle as whole turns allow. From a corner that is no pole where there is one. A point inside an edge has one copy near the one before; the first of the
    // loop is taken where the map reads it
    std::vector<std::vector<Vertex>> FaceReader::Walked(const std::vector<ReadUse> &loop) const {
        std::vector<std::vector<Vertex>> out(loop.size());
        std::vector<std::vector<Vector3>> courses;
        for (const ReadUse &u : loop)
            courses.push_back(body.edges[u.edge].isPole ? std::vector<Vector3>{} : body.CourseOf(u));
        size_t begin = loop.size();
        for (size_t k = loop.size(); k-- > 0;)
            if (!courses[k].empty() && (begin == loop.size() || !PoleAt(courses[k].front()) || PoleAt(courses[begin].front())))
                begin = k;
        std::optional<Vertex> last;
        std::optional<uint32_t> lastEdge;
        for (size_t n = 0; n < loop.size(); ++n) {
            const size_t k = (begin + n) % loop.size();
            const std::vector<Vector3> &course = courses[k];
            if (course.empty())
                continue;
            const ConeMap *cone = std::get_if<ConeMap>(&map);
            const Vertex beside = last ? *last : cone ? Vertex{cone->windowMiddle, 0.0} : ToUV(map, course[1]);
            Vertex next = Unrolled(course[1], beside);
            const auto onPole = [&](const Pole &pole, const Vertex &w) { return pole.along == 0 ? Vertex{w.x, pole.at} : Vertex{pole.at, w.y}; };
            const std::optional<Pole> start = PoleAt(course.front()), end = PoleAt(course.back());
            if (start && last) {
                const bool isAlongU = start->along == 0;
                (isAlongU ? next.x : next.y) = PastPole(*start, isAlongU ? last->x : last->y, isAlongU ? next.x : next.y, lastEdge == loop[k].edge);
            }
            std::vector<Vertex> &w = out[k];
            w.push_back(start ? onPole(*start, next) : last ? *last : Unrolled(course.front(), next));
            for (size_t i = 1; i + 1 < course.size(); ++i)
                w.push_back(i == 1 ? next : Unrolled(course[i], w.back()));
            w.push_back(end ? onPole(*end, w.back()) : Unrolled(course.back(), w.back()));
            last = w.back();
            lastEdge = loop[k].edge;
        }
        if (const ConeMap *cone = std::get_if<ConeMap>(&map)) {
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            for (const std::vector<Vertex> &w : out)
                for (const Vertex &p : w) {
                    lo = std::min(lo, p.x);
                    hi = std::max(hi, p.x);
                }
            const double turn = 2.0 * std::numbers::pi, turns = turn * std::round((cone->windowMiddle - 0.5 * (lo + hi)) / turn);
            for (std::vector<Vertex> &w : out)
                for (Vertex &p : w)
                    p.x += turns;
        }
        return out;
    }

    Vertex FaceReader::UV(const Vertex &q) const {
        if (isSector) {
            const double s = coneStart + sv * q.y, phi = su * q.x * coneSine;
            return {s * std::cos(phi), -s * std::sin(phi)};
        }
        const double u = isTurned[0] ? QuarterArcsAt(q.x) : q.x, v = isTurned[1] ? QuarterArcsAt(q.y) : q.y;
        return {su * u + shear * v, sv * v + ov};
    }

    // a B-spline face's (u, v) is the file's scaled, a plane's the file's mapped (UV): the picture of an edge is the file's
    // mapped, from a to b, on a plane where the edge bounds a B-spline face (no cut to fit it to). Where an angle runs
    // through quarter arcs only a line along u or v stays one; other pictures there, and on a sector, are fitted
    std::optional<Edge> FaceReader::StoredPicture(const ReadPicture &picture, const Vertex &turned, const Vertex &a, const Vertex &b, bool isBesideBSpline, const std::string &name) const {
        if (isSector || (!std::holds_alternative<BSplineMap>(map) && !std::holds_alternative<OffsetMap>(map) &&
                         !(isBesideBSpline && std::holds_alternative<PlaneMap>(map))))
            return std::nullopt;
        const bool isTurning = isTurned[0] || isTurned[1];
        if (picture.direction) {
            if (isTurning && picture.direction->x != 0.0 && picture.direction->y != 0.0)
                return std::nullopt;
            return Line(a, b);
        }
        if (isTurning || !picture.curve)
            return std::nullopt;
        Curve<double, Vertex> scaled = *picture.curve;
        for (Vertex &p : scaled.poles)
            p = UV(p) + turned;
        std::vector<Spline> pieces = Spline::FromCurve(scaled);
        if (pieces.size() != 1)
            throw std::invalid_argument(name + ": its pcurve is " + std::to_string(pieces.size()) + " splines, not one");
        pieces.front().Trim<true>(a, b);
        return pieces.front();
    }

    // a B-spline's poles in the plane's (u, v), exact, a conic's as well. In the plane where every pole is, within the file's tube: a curve lies
    // within its poles' hull, and one that is only seen as its picture from above has poles off the plane
    std::optional<Edge> FaceReader::LaidPicture(const ReadCurve &curve, const Vertex &a, const Vertex &b) const {
        const PlaneMap *plane = std::get_if<PlaneMap>(&map);
        if (!plane || curve.kind == ReadCurve::Kind::Line || curve.kind == ReadCurve::Kind::Other)
            return std::nullopt;
        const Curve<double, Vector3> s = curve.AsBSpline().spline;
        Curve<double, Vertex> flat;
        flat.degree = s.degree;
        flat.knots = s.knots;
        flat.weights = s.weights;
        for (const Vector3 &p : s.poles) {
            if (std::abs(plane->frame.Height(p)) > fileTube)
                return std::nullopt;
            flat.poles.push_back(plane->ToUV(p));
        }
        std::vector<Spline> pieces = Spline::FromCurve(flat);
        if (pieces.size() != 1)
            return std::nullopt;
        pieces.front().Trim<true>(a, b);
        return pieces.front();
    }

    // a cone's tip is (0, 0); at a sphere's pole every u is the vertex, so the pictures keep near's; on a B-spline
    // face's pole row likewise the coordinate along the row
    Vertex FaceReader::Corner(const Vector3 &p, const Vertex &near, bool isSingular) const {
        if (const SphereMap *s = std::get_if<SphereMap>(&map); s && isSingular)
            return {near.x, std::copysign(s->radius * std::numbers::pi / 2.0, s->frame.Height(p))};
        if (const TorusMap *t = std::get_if<TorusMap>(&map); t && isSingular)
            return {near.x, std::copysign(t->TubeEnd(), near.y)};
        if (isSingular && std::holds_alternative<ConeMap>(map))
            return {0.0, 0.0};
        if ((std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map)) && isSingular) {
            const BSplineMap::PoleRow row = PoleRowNear(p);
            return row.isAlongU ? Vertex{near.x, row.at} : Vertex{row.at, near.y};
        }
        return NearestCopy(map, p, near);
    }
    Vector3 FaceReader::SingularPoint(const Vector3 &p) const {
        if (const PlaneMap *s = std::get_if<PlaneMap>(&map))
            return s->frame.Origin();
        if (const SphereMap *s = std::get_if<SphereMap>(&map))
            return s->frame.Origin() + s->frame.Normal() * std::copysign(s->radius, s->frame.Height(p));
        if (const TorusMap *t = std::get_if<TorusMap>(&map))
            return t->ToXYZ({0.0, std::copysign(t->TubeEnd(), t->frame.Height(p))});
        if (std::holds_alternative<BSplineMap>(map) || std::holds_alternative<OffsetMap>(map))
            return PoleRowNear(p).point;
        return std::get<ConeMap>(map).frame.Origin();
    }
    // a pole's vertex on a B-spline face or its offset: the pole row nearest it (the file's point within its tolerance)
    BSplineMap::PoleRow FaceReader::PoleRowNear(const Vector3 &p) const {
        const OffsetMap *moved = std::get_if<OffsetMap>(&map);
        const std::vector<BSplineMap::PoleRow> rows = moved ? moved->PoleRows() : std::get<BSplineMap>(map).PoleRows();
        if (rows.empty())
            throw std::invalid_argument("a degenerated edge lies on a B-spline face none of whose border pole rows is one point");
        return *std::min_element(rows.begin(), rows.end(), [&](const BSplineMap::PoleRow &x, const BSplineMap::PoleRow &y) {
            return Norm(x.point - p) < Norm(y.point - p);
        });
    }

}
