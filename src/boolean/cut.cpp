// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/boolean/cut.hpp"

#include <numbers>

namespace planex2d {

    // endpoints on the other carrier are used as they are (bit exact), the formula only without them
    Points Candidates(const Line &a, const Line &b, double tol) {
        Points c;
        Vertex r = a.End() - a.Start();
        Vertex s = b.End() - b.Start();
        const Line &longer = Dot(r, r) >= Dot(s, s) ? a : b;
        const Line &shorter = &longer == &a ? b : a;
        if (longer.OnCarrier(shorter.Start(), tol) && longer.OnCarrier(shorter.End(), tol)) {
            for (const Vertex &p : {b.Start(), b.End(), a.Start(), a.End()})
                c.Add(p, tol);
            return c;
        }
        AddEndpointsOn(a, b, tol, c);
        AddEndpointsOn(b, a, tol, c);
        double rs = Cross(r, s);
        if (c.Empty() && rs != 0.0)
            c.Add(a.Start() + r * (Cross(b.Start() - a.Start(), s) / rs), tol);
        return c;
    }

    namespace {

        // a line and an arc's circle from the foot of the arc's start on the line: from the line's far start the
        // crossings round at the line's length, through the center at the center's distance. They lie at
        // foot + u t with t^2 + 2 along t + power = 0
        struct LineAcrossCircle {
            Vertex u, n, foot;
            // side: the center's distance from the line along n; half2: the half chord squared, negative for a line apart
            double along, side, power, half2, radius;

            // the line along the unit direction that b's start lies e to the left of: e, not a point of the line, which
            // would round at the coordinates' size
            LineAcrossCircle(const Vertex &direction, double e, const Arc &b) : u(direction), n{-direction.y, direction.x}, radius(b.Radius()) {
                const Vertex rho = b.Start() - b.Center();
                foot = b.Start() - n * e;
                along = Dot(rho, u);
                side = Dot(rho, n) - e;
                power = e * (e - 2.0 * Dot(rho, n));
                half2 = along * along - power;
            }
            LineAcrossCircle(const Vertex &point, const Vertex &direction, const Arc &b)
                : LineAcrossCircle(direction, Dot(b.Start() - point, Vertex{-direction.y, direction.x}), b) {}
            LineAcrossCircle(const Line &a, const Arc &b) : LineAcrossCircle(a.Start(), (a.End() - a.Start()) / Norm(a.End() - a.Start()), b) {}
            Vertex CenterFoot() const { return foot - u * along; }
            // the line's distance from the circle, negative inside: |side| - radius cancels at the center's distance
            double Gap() const { return -half2 / (std::abs(side) + radius); }
            Vertex NearestOnCircle() const { return CenterFoot() - n * (std::copysign(1.0, side) * Gap()); }
            // the root next to the foot as power over the far one: as -along +- the half chord it cancels at the
            // center's distance
            std::array<Vertex, 2> Crossings() const {
                const double far = -(along + std::copysign(std::sqrt(half2), along));
                const double near = power / far;
                return {foot + u * std::min(far, near), foot + u * std::max(far, near)};
            }
        };

        // two arcs' circles from the arcs' starts: through the centres their gaps round at the centres' distance. With
        // pa = a's start - its centre, pb b's, e = b's start - a's and dc = b's centre - a's = e + pa - pb:
        // dc.dc - ra^2 - rb^2 = e.e + 2 e.(dc - e) - 2 pa.pb, and of ra rb + pa.pb and ra rb - pa.pb the lesser is
        // (pa x pb)^2 over the greater, pa x pb = pa x (e - dc)
        struct CircleAcrossCircle {
            // u: from a's centre to b's; dd: the centres' distance; difference: ra - rb
            // outer: how far the circles lie apart, inner: how far one lies inside the other; negative: they cross
            // radicalA, radicalB: from a's start and from b's along u to the line through the circles' crossings
            Vertex u;
            double dd, ra, rb, difference, outer, inner, radicalA, radicalB;

            CircleAcrossCircle(const Arc &a, const Arc &b) : ra(a.Radius()), rb(b.Radius()) {
                const Vertex pa = a.Start() - a.Center(), pb = b.Start() - b.Center(), e = b.Start() - a.Start(), dc = b.Center() - a.Center();
                const Vertex w = dc - e;
                dd = Norm(dc);
                u = dc / dd;
                // pa x pb as pa x w where both centres lie near: far ones then nearly align and their own cross product
                // cancels; else e is lost in dc
                const double x = std::max(NormInf(e), NormInf(dc)) < rb ? Cross(pa, w) : Cross(pa, pb);
                const double s = Dot(pa, pb), big = ra * rb + std::abs(s), small = x * x / big;
                const double local = Dot(e, e) + 2.0 * Dot(e, w), within = -(local + 2.0 * (s > 0.0 ? small : big));
                difference = Dot(w, pa + pb) / (ra + rb);
                outer = (local - 2.0 * (s > 0.0 ? big : small)) / (dd + ra + rb);
                // inner from the starts rounds at their distance squared over dd + |difference| (circles nearly on each
                // other), through the centres at the centres' own size: the one that rounds less
                const double fromStarts = (2.0 * NormInf(e) * (NormInf(e) + 2.0 * NormInf(w)) + 2.0 * (s > 0.0 ? small : big)) / (dd + std::abs(difference));
                inner = fromStarts <= NormInf(a.Center()) + NormInf(b.Center()) + NormInf(e) ? within / (dd + std::abs(difference)) : std::abs(difference) - dd;
                radicalA = Dot(e, e - pb * 2.0) / (2.0 * dd);
                radicalB = -Dot(e, e + pa * 2.0) / (2.0 * dd);
            }
            // the line of centres across the circle of an arc: [0] on the side away from u, [1] on u's
            std::array<Vertex, 2> OnLineOfCentres(const Arc &arc) const { return LineAcrossCircle(arc.Center(), u, arc).Crossings(); }
            // across the smaller circle: in the larger the line's half chord cancels at that circle's radius where the
            // other is far smaller (the line nearly touches it)
            LineAcrossCircle Radical(const Arc &a, const Arc &b) const {
                const Vertex across{-u.y, u.x};
                return ra <= rb ? LineAcrossCircle(across, radicalA, a) : LineAcrossCircle(across, radicalB, b);
            }
        };

    }

    Points Candidates(const Line &a, const Arc &b, double tol) {
        Points c;
        const LineAcrossCircle l(a, b);
        AddEndpointsOn(b, a, tol, c);
        AddEndpointsOn(a, b, tol, c);
        // tangency by distance: the half chord would split a double root into two points ~sqrt(eps) apart
        if (std::abs(l.Gap()) <= tol) {
            if (c.Empty())
                c.Add(l.CenterFoot(), tol);
            return c;
        }
        if (c.Size() == 1) {
            c.Add(l.CenterFoot() * 2.0 - c[0], tol);
        } else if (c.Empty() && l.half2 > 0.0) {
            for (const Vertex &x : l.Crossings())
                c.Add(x, tol);
        }
        return c;
    }

    Points Candidates(const Arc &a, const Arc &b, double tol) {
        Points c;
        const CircleAcrossCircle k(a, b);
        if (k.dd <= tol) {
            if (std::abs(k.difference) <= tol)
                for (const Vertex &p : {b.Start(), b.End(), a.Start(), a.End()})
                    c.Add(p, tol);
            return c;
        }
        AddEndpointsOn(b, a, tol, c);
        AddEndpointsOn(a, b, tol, c);
        const double outer = std::abs(k.outer), inner = std::abs(k.inner);
        const LineAcrossCircle radical = k.Radical(a, b);
        const std::array<Vertex, 2> crossings = radical.half2 > 0.0 ? radical.Crossings() : std::array<Vertex, 2>{};
        // nearly touching: the touch point, also next to endpoints within tol of both circles that lie off one of the
        // arcs. Where it lies off an arc itself, the arcs may still cross nearby (the circles within tol of each other
        // far along them): then the crossings. Not for circles that nearly coincide (centres a few tol apart), where
        // neither means anything
        if (outer <= tol || inner <= tol) {
            if (!c.Empty() && k.dd <= 1e3 * tol)
                return c;
            const Vertex touch = k.OnLineOfCentres(a)[inner < outer && k.difference < 0.0 ? 0 : 1];
            if (radical.half2 > 0.0 && (a.Locate(touch, tol) == Location::Off || b.Locate(touch, tol) == Location::Off)) {
                c.Add(crossings[1], tol);
                c.Add(crossings[0], tol);
            } else
                c.Add(touch, tol);
            return c;
        }
        if (radical.half2 <= 0.0)
            return c;
        // the circles stay within tol of each other for tol / sin(crossing angle) along them: where that is long they
        // nearly coincide and the endpoints on the other circle decide (an overlap)
        if (tol * k.ra * k.rb > 1e-3 * std::min(k.ra, k.rb) * k.dd * std::sqrt(radical.half2)) {
            if (c.Size() == 1) {
                // across the line of centres, taken through its point next to a's start
                const LineAcrossCircle centres(a.Center(), k.u, a);
                c.Add(c[0] - centres.n * (2.0 * Dot(c[0] - centres.foot, centres.n)), tol);
            } else if (c.Empty()) {
                c.Add(crossings[1], tol);
                c.Add(crossings[0], tol);
            }
            return c;
        }
        // each crossing besides the endpoints on the other carrier; Add keeps an endpoint within tol of it (bit exact)
        for (const Vertex &x : {crossings[1], crossings[0]})
            c.Add(x, tol);
        return c;
    }

    // x lies on e's carrier by the pair's decision: where along e, by the parameter alone. In an overlap (sameCarrier,
    // the pair is decided to share the carrier) an end within tol along it is that end, however far x lies across it (a
    // copy shifted by about tol: its corners are within tol of the carrier but just over tol apart)
    Location Position(const Line &e, const Vertex &x, double tol, bool sameCarrier) {
        if (x.IsClose(e.Start(), tol))
            return Location::AtStart;
        if (x.IsClose(e.End(), tol))
            return Location::AtEnd;
        const double l = e.Length();
        const double s = Dot(x - e.Start(), e.End() - e.Start()) / l;
        if (sameCarrier && std::abs(s) <= tol)
            return Location::AtStart;
        if (sameCarrier && std::abs(s - l) <= tol)
            return Location::AtEnd;
        return s > 0.0 && s < l ? Location::Inside : Location::Off;
    }

    Location Position(const Arc &e, const Vertex &x, double tol, bool sameCarrier) {
        if (x.IsClose(e.Start(), tol))
            return Location::AtStart;
        if (x.IsClose(e.End(), tol))
            return Location::AtEnd;
        const double t = e.Param(x);
        if (sameCarrier && std::min(t, 2.0 * std::numbers::pi - t) * e.Radius() <= tol)
            return Location::AtStart;
        if (sameCarrier && std::abs(t - e.Sweep()) * e.Radius() <= tol)
            return Location::AtEnd;
        return t > 0.0 && t < e.Sweep() ? Location::Inside : Location::Off;
    }

    PairDecision Decide(const Line &a, const Line &b, double tol) {
        PairDecision d;
        const Vertex r = a.End() - a.Start();
        const Vertex s = b.End() - b.Start();
        const Line &longer = Dot(r, r) >= Dot(s, s) ? a : b;
        const Line &shorter = &longer == &a ? b : a;
        if (longer.OnCarrier(shorter.Start(), tol) && longer.OnCarrier(shorter.End(), tol)) {
            const double rr = Dot(r, r);
            if (rr == 0.0)
                return d;
            const double t0 = Dot(b.Start() - a.Start(), r) / rr;
            const double t1 = Dot(b.End() - a.Start(), r) / rr;
            d.sameDirection = t0 <= t1;
            const double l = Norm(r);
            if (d.sameDirection)
                AddStretch(d, a, b, 1.0, l, t0, t1, b.Start(), b.End(), tol);
            else
                AddStretch(d, a, b, 1.0, l, t1, t0, b.End(), b.Start(), tol);
            return d;
        }
        const double rs = Cross(r, s);
        if (rs == 0.0)
            return d;
        const Vertex x = a.Start() + r * (Cross(b.Start() - a.Start(), s) / rs);
        AddMeeting(d, a, b, {x}, nullptr, PairKind::Crossing, tol);
        return d;
    }

    // via the foot of the center: a quadratic in the line parameter loses precision with the line length. Tangent where
    // the distance equals the radius within its own rounding (tol without k); a line apart from the circle by up to tol
    // touches it on the circle, the line takes the gap
    PairDecision Decide(const Line &a, const Arc &b, double tol) {
        PairDecision d;
        const LineAcrossCircle l(a, b);
        const double gap = l.Gap();
        if (gap >= -tol / config::state->k) {
            if (gap <= tol)
                AddMeeting(d, a, b, {l.NearestOnCircle()}, nullptr, PairKind::Touch, tol);
            return d;
        }
        const std::array<Vertex, 2> x = l.Crossings();
        AddCrossings(d, a, b, x[0], x[1], -gap, tol);
        return d;
    }

    // either way round the same points: the formulas below round differently with a and b swapped, and near tangency
    // the crossings move by about radius / half the lens times that
    PairDecision Decide(const Arc &a, const Arc &b, double tol) {
        const Vertex ca = a.Center(), cb = b.Center();
        if (cb.x < ca.x || (cb.x == ca.x && (cb.y < ca.y || (cb.y == ca.y && b.Radius() < a.Radius())))) {
            PairDecision d = Decide(b, a, tol);
            for (size_t k = 0; k < d.n; ++k)
                std::swap(d.pts[k].la, d.pts[k].lb);
            return d;
        }
        PairDecision d;
        const CircleAcrossCircle k(a, b);
        if (k.dd <= tol && std::abs(k.difference) <= tol) {
            d.sameDirection = a.CCW() == b.CCW();
            const double lo = a.Param(d.sameDirection ? b.Start() : b.End());
            const double hi = lo + b.Sweep();
            const Vertex &plo = d.sameDirection ? b.Start() : b.End();
            const Vertex &phi = d.sameDirection ? b.End() : b.Start();
            AddStretch(d, a, b, a.Sweep(), k.ra, lo, hi, plo, phi, tol);
            AddStretch(d, a, b, a.Sweep(), k.ra, lo - 2.0 * std::numbers::pi, hi - 2.0 * std::numbers::pi, plo, phi, tol);
            return d;
        }
        if (k.dd == 0.0)
            return d;
        // tangent where the distance equals the sum or difference of the radii within its own rounding (tol without k);
        // circles apart by up to tol touch on the arc of the smaller scale, the other takes the gap
        const double rounding = tol / config::state->k;
        if (k.outer >= -rounding || k.inner >= -rounding) {
            if (std::max(k.outer, k.inner) > tol)
                return d;
            const bool isOutside = k.outer >= k.inner, isAlong = isOutside || k.difference > 0.0;
            const Vertex onA = k.OnLineOfCentres(a)[isAlong ? 1 : 0];
            const Vertex onB = k.OnLineOfCentres(b)[!isOutside && isAlong ? 1 : 0];
            AddMeeting(d, a, b, {a.LengthScale() <= b.LengthScale() ? onA : onB}, nullptr, PairKind::Touch, tol);
            return d;
        }
        const LineAcrossCircle radical = k.Radical(a, b);
        if (radical.half2 <= 0.0) {
            AddMeeting(d, a, b, {radical.NearestOnCircle()}, nullptr, PairKind::Touch, tol);
            return d;
        }
        const std::array<Vertex, 2> x = radical.Crossings();
        AddCrossings(d, a, b, x[1], x[0], std::min(-k.outer, -k.inner), tol);
        return d;
    }

    void Intervals::Merge() {
        if (iv.empty())
            return;
        std::sort(iv.begin(), iv.end());
        size_t k = 0;
        for (size_t i = 1; i < iv.size(); ++i) {
            if (iv[i].t0 <= iv[k].t1)
                iv[k].t1 = iv[i].t1 > iv[k].t1 ? iv[i].t1 : iv[k].t1;
            else
                iv[++k] = iv[i];
        }
        iv.resize(k + 1);
    }

    // the points where the parts of a and b meet, as the pairs' decisions put them on a and on b, without the seams of
    // a circle's halves; a circle is cut at them (CutCircles)
    Meetings MeetingsOf(const Edge &a, const Edge &b, double tol) {
        Meetings m;
        std::visit([&](const auto &x, const auto &y) {
            ForEachPart(x, [&](const auto &pa) {
                ForEachPart(y, [&](const auto &pb) {
                    if (!pa.Box().Overlaps(pb.Box(), tol))
                        return;
                    const PairDecision d = Decide(pa, pb, tol);
                    for (size_t k = 0; k < d.n; ++k) {
                        const PairPoint &p = d.pts[k];
                        if (p.la == Location::Off || p.lb == Location::Off)
                            continue;
                        if (!IsSeam(p, p.la, p.lb))
                            m.a.push_back(p.at);
                        if (!IsSeam(p, p.lb, p.la))
                            m.b.push_back(p.at);
                    }
                });
            });
        }, a, b);
        return m;
    }

}
