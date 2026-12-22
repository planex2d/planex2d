// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <utility>

#include "planex/core/config.hpp"
#include "planex/core/vertex.hpp"
#include "planex/core/bbox.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    class Wire;

    class Arc {
        public:
            Properties props;
            Ends ends;
            bool fromSpline = false;

        private:
            bool ccw;
            Vertex start;
            Vertex end;
            Vertex center;
            double radius = 0.0;
            double sweep = 0.0;

            void Update() {
                radius = Norm(start - center);
                sweep = Param(end);
            }
            void Recenter(double moved, double rounding);
            // |p - center|^2 - radius^2 from the start: through the center the two cancel at the center's distance
            double Power(const Vertex &p) const {
                const Vertex w = p - start;
                return Dot(w, w) + 2.0 * Dot(w, start - center);
            }
            bool Covers(const Vertex &v) const {
                Vertex a = start - center;
                Vertex b = end - center;
                double ca = ccw ? Cross(a, v) : Cross(v, a);
                double cb = ccw ? Cross(v, b) : Cross(b, v);
                return sweep <= std::numbers::pi ? ca >= 0.0 && cb >= 0.0 : ca >= 0.0 || cb >= 0.0;
            }

        public:
            // ends not equally far from the center beyond rounding (data from elsewhere, e.g. an OCC edge) move the
            // center onto the chord's bisector: else the arc's end is off its own circle, and so are its offsets' ends
            Arc(const Vertex &start, const Vertex &end, const Vertex &center, bool ccw)
                : ccw(ccw), start(start), end(end), center(center) {
                IsFinite("Arc", {start.x, start.y, end.x, end.y, center.x, center.y});
                const double rs = Norm(start - center), re = Norm(end - center);
                const double off = std::abs(re - rs);
                if (off > Tol(NormInf(center) + std::max(rs, re)))
                    Recenter(off, off);
                Update();
            }
            const Vertex &Start() const { return start; }
            const Vertex &End() const { return end; }
            const Vertex &Center() const { return center; }
            double Radius() const { return radius; }
            bool CCW() const { return ccw; }
            bool CompletesCircle(const Arc &o, double tol) const {
                return ccw == o.ccw && center.IsClose(o.center, tol) && std::abs(radius - o.radius) <= tol && end.IsClose(o.start, tol) &&
                       o.end.IsClose(start, tol);
            }
            BBox Box() const;
            // a piece on the same center keeps the radius: a crossing near tangency moves by about radius / half the lens
            // times a change in it, so the pieces of one circle must decide with its radius bit for bit
            template <bool recomputeCenter = false>
            void Trim(const Vertex &a, const Vertex &b, double rounding = 0.0, double tol = 0.0) {
                if constexpr (recomputeCenter) {
                    if (a == start && b == end)
                        return;
                    const double moved = std::max(Norm(a - start), Norm(b - end));
                    const Vertex old = center;
                    start = a;
                    end = b;
                    Recenter(moved, std::max(rounding, Tol(NormInf(center) + radius)));
                    Update();
                    const double shift = Norm(center - old);
                    if (tol > 0.0 && shift > tol)
                        Warning() << "arc center moved by " << shift << ", farther than the tolerance " << tol
                                  << ", to keep its moved end on its circle (center now at (" << center.x << ", "
                                  << center.y << "))";
                } else {
                    start = a;
                    end = b;
                    sweep = Param(end);
                }
            }
            void Rotate(const Vertex &c, double cosVal, double sinVal) {
                start = Rotated(start, c, cosVal, sinVal);
                end = Rotated(end, c, cosVal, sinVal);
                center = Rotated(center, c, cosVal, sinVal);
                Update();
            }
            void Translate(const Vertex &d) {
                start = start + d;
                end = end + d;
                center = center + d;
                Update();
            }
            void Mirror(const Vertex &a, const Vertex &d) {
                start = Mirrored(start, a, d);
                end = Mirrored(end, a, d);
                center = Mirrored(center, a, d);
                ccw = !ccw;
                Update();
            }
            void Scale(const Vertex &c, double s) {
                start = Scaled(start, c, s);
                end = Scaled(end, c, s);
                center = Scaled(center, c, s);
                Update();
            }

            Arc Reversed() const {
                Arc r = *this;
                std::swap(r.start, r.end);
                r.ccw = !ccw;
                r.ends = Swapped(ends);
                r.Update();
                return r;
            }

            double Sweep() const { return sweep; }
            double Length() const { return radius * sweep; }
            std::array<Vertex, 2> RadialPoints(const Vertex &p) const {
                const Vertex u = Normalized(p - center) * radius;
                return {center + u, center - u};
            }
            // on an arc of less than a quarter turn from its start, as PointAt: through a far center the point rounds at
            // the center's distance
            Vertex NearestPoint(const Vertex &p) const {
                const Vertex q = p - center;
                if (const double l = Norm(q); l > 0.0 && IsInSweep(p))
                    return sweep < 0.5 * std::numbers::pi ? PointAt(Param(p)) : center + q * (radius / l);
                return Norm(p - start) <= Norm(p - end) ? start : end;
            }
            double Distance(const Vertex &q) const {
                if (IsInSweep(q))
                    return CarrierDistance(q);
                return std::min(Norm(q - start), Norm(q - end));
            }
            double SignedArea(const Vertex &o) const {
                return 0.5 * (Cross(center - o, end - start) + radius * radius * (ccw ? sweep : -sweep));
            }
            double LengthFraction(const Vertex &p) const {
                Location at = Locate(p, Tol(std::max(LengthScale(), NormInf(p))));
                if (at == Location::AtStart)
                    return 0.0;
                if (at == Location::AtEnd)
                    return 1.0;
                return std::clamp(Param(p) / sweep, 0.0, 1.0);
            }
            Vertex PointAtFraction(double t) const { return PointAt(sweep * t); }
            Vertex TangentAtFraction(double t) const {
                Vertex r = PointAt(sweep * t) - center;
                return Normalized(ccw ? Vertex{-r.y, r.x} : Vertex{r.y, -r.x});
            }
            std::optional<Arc> Joined(const Arc &b, const Vertex &v) const;
            // radians from start along the arc, in [0, 2pi)
            // the cross product with p - start: with p - center it cancels at the center's distance
            double Param(const Vertex &p) const {
                Vertex a = start - center;
                Vertex b = p - center;
                double c = Cross(a, p - start);
                double s = std::atan2(ccw ? c : -c, Dot(a, b));
                return s < 0.0 ? s + 2.0 * std::numbers::pi : s;
            }
            // an arc of less than a quarter turn from its start: the turn of start - center added to the start, cos t - 1
            // as -2 sin^2(t / 2), since turned about a far center the point rounds at the center's distance. A longer arc
            // has its center within its own size and turns about it, which keeps the points at right angles exact (a half
            // circle's middle from either end)
            Vertex PointAt(double t) const {
                if (sweep >= 0.5 * std::numbers::pi)
                    return Rotated(start, center, std::cos(t), ccw ? std::sin(t) : -std::sin(t));
                const Vertex a = start - center;
                const double h = std::sin(0.5 * t), s = ccw ? std::sin(t) : -std::sin(t);
                return start + Vertex{-a.y, a.x} * s - a * (2.0 * h * h);
            }
            Vertex MidPoint() const { return PointAt(0.5 * sweep); }
            // of an arc below half a turn
            double Sagitta() const {
                const double h = std::sin(0.25 * sweep);
                return 2.0 * radius * h * h;
            }
            // of an arc below half a turn: where the tangents at its two ends meet
            Vertex TangentCorner() const {
                const Vertex chord = end - start;
                const double h = 0.5 * std::tan(0.5 * sweep);
                return start + chord * 0.5 + Vertex{chord.y, -chord.x} * (ccw ? h : -h);
            }
            // the size of the arc's own coordinates: of less than a quarter turn from its start and length (its center lies
            // far outside it), else from the center, which lies within the arc's own size
            double LengthScale() const { return sweep < 0.5 * std::numbers::pi ? NormInf(start) + radius * sweep : NormInf(center) + radius; }
            double CarrierDistance(const Vertex &p) const { return std::abs(Power(p)) / (Norm(p - center) + radius); }
            bool OnCarrier(const Vertex &p, double tol) const {
                const double power = Power(p);
                return power <= tol * (2.0 * radius + tol) && (tol >= radius || power >= -tol * (2.0 * radius - tol));
            }
            Location Locate(const Vertex &p, double tol) const {
                if (p.IsClose(start, tol))
                    return Location::AtStart;
                if (p.IsClose(end, tol))
                    return Location::AtEnd;
                return OnCarrier(p, tol) && IsInSweep(p) ? Location::Inside : Location::Off;
            }
            // as Covers, each cross product from its own end: with p - center it cancels at the center's distance
            bool IsInSweep(const Vertex &p) const {
                const Vertex a = start - center, b = end - center;
                const double ca = ccw ? Cross(a, p - start) : Cross(p - start, a);
                const double cb = ccw ? Cross(p - end, b) : Cross(b, p - end);
                return sweep <= std::numbers::pi ? ca >= 0.0 && cb >= 0.0 : ca >= 0.0 || cb >= 0.0;
            }
            bool IsInside(const Vertex &p) const {
                double s = LengthScale();
                double q = NormInf(p);
                return Locate(p, Tol(s > q ? s : q)) != Location::Off;
            }
            template <bool check = true>
            Vertex Tangent(const Vertex &p) const {
                if constexpr (check) {
                    if (!IsInside(p))
                        return {0.0, 0.0};
                }
                Vertex r = p - center;
                Vertex t = ccw ? Vertex{-r.y, r.x} : Vertex{r.y, -r.x};
                return t * (1.0 / Norm(t));
            }

            Wire Offset(double d) const;
    };

}
