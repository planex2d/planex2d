// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "planex/shape/measure.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/brep/ssi/polynomialbox.hpp"
#include "planex/brep/ssi/quadric.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d::ssi {

    // a computed point is known to a thousandfold rounding of its size
    inline double PointRounding(double size) { return 1e3 * std::numeric_limits<double>::epsilon() * (1.0 + size); }

    // two faces touching without crossing, along a curve or over an area, where a face is a B-spline (or fillet) face
    //: the cut of the pair is not traced
    struct Touching : std::invalid_argument {
        using std::invalid_argument::invalid_argument;
    };
    // the bound on a cut's picture against its exact curve (accuracy against speed); a span is resolved, an exact point
    // known, to a thousandth of it
    inline constexpr double fitTolerance = 1e-7;
    // a traced span shorter than this is refused
    inline constexpr double shortSpan = 1e-7;
    inline constexpr size_t none = (size_t)-1;

    inline double Nearest(double x, double to, double period) { return period > 0.0 ? x + period * std::round((to - x) / period) : x; }

    // a cut from one seed to the next in the flat face's (u, v); none: a cut closed on itself. Its spans: degree + 1 points each
    // at the Chebyshev points (1 - cos(pi j / degree)) / 2 of their own parameter, the last of one the first of the next; uv:
    // all of them in order; joints: the spans after which it crosses a B-spline face's patch border, where the face's own
    // (u, v) may turn (a knot's continuity): its picture fitted apart there
    struct SeededPiece {
        static constexpr size_t none = (size_t)-1;
        static constexpr size_t degree = 16;
        std::vector<Vertex> uv;
        size_t start = none, end = none;
        std::vector<std::vector<Vertex>> spans;
        std::vector<size_t> joints;
    };

    template <class F>
    double Bisected(const F &f, double lo, double hi) {
        const bool isLoAbove = f(lo) >= 0.0;
        for (int k = 0; k < halvings; ++k) {
            const double mid = 0.5 * (lo + hi);
            ((f(mid) >= 0.0) == isLoAbove ? lo : hi) = mid;
        }
        return 0.5 * (lo + hi);
    }

    struct BranchAt {
        size_t count = 0;
        int label = -1;
    };

    // a branch of a line cut over one stretch from u = from to u = to (to < from going back), its label telling it from
    // the stretch's other branches; at a fold end (isFold*) its v there (vFrom, vTo). Polynomial lines: the stretch's
    // root count, and at an end on another branch's event the line there may hold the next stretch's roots, among which
    // the branch has its label there (atFrom, atTo; fuzz seed 2023: a pair born below it took its label at the event). At
    // a fork end (fork*: the fork's index) its v the fork's, its branch there branch* (0 the steeper)
    struct LineRun {
        double from, to;
        int label;
        bool isFoldFrom, isFoldTo;
        double vFrom = 0.0, vTo = 0.0;
        size_t count = 0;
        BranchAt atFrom{}, atTo{};
        size_t forkFrom = none, forkTo = none;
        int branchFrom = 0, branchTo = 0;
        // an end where the cut leaves the other face, found as a point of its own: its v (vFrom, vTo). The line there holds it or not by its last bit
        bool isBorderFrom = false, isBorderTo = false;

        std::optional<double> BorderAt(double s) const {
            return s == from && isBorderFrom ? std::optional(vFrom) : s == to && isBorderTo ? std::optional(vTo) : std::nullopt;
        }

        double RootOf(const std::vector<double> &roots, double s) const {
            const BranchAt end = s == from ? atFrom : s == to ? atTo : BranchAt{};
            const int at = roots.size() == count ? label : roots.size() == end.count ? end.label : -1;
            return at >= 0 && (size_t)at < roots.size() ? roots[(size_t)at] : std::numeric_limits<double>::quiet_NaN();
        }
    };

    // a fork of the cut on the polynomial lines, in their own (u, v), t its line's own parameter: seed its index among the
    // seeds' points, isSeed where it is a seed (else on neither face: an event only); below, above: the search's proven
    // box across the lines about it; branches: per branch (the steeper in v along u first) v's slope along u and half its
    // second derivative, none where no branch is known (a B-spline face)
    struct LineFork {
        double u, v, t;
        size_t seed = none;
        bool isSeed = false;
        double below = 0.0, above = 0.0;
        std::optional<std::array<std::array<double, 2>, 2>> branches;
    };

    // closed: it ends where it starts, its u moved on by its last run's end less its first's start (a turn round the face;
    // 0 round a loop between folds)
    struct LinePath {
        std::vector<LineRun> runs;
        bool isClosed = false;
    };

    // a ruled face's lines against a quadric: a quadratic per ruling. Clean: the discriminant's zeros all simple (no
    // branches crossing, none touching). Between two folds (its zeros) each root keeps the sign of its slope along the
    // ruling, 2 a v + b = sign * sqrt(discriminant): that sign is a run's label
    // a ruled face's discriminant across its rulings (u through `Across` from `from` to `to`), a polynomial in s: its
    // monotone pieces' ends and its values there, its double zeros taken out (an extremum within the meeting of two
    // roots, the band or not told apart through rounding, between neighbours of one sign: set to its neighbour's
    // value), each kept with whether it is reached from above (two branches crossing, a fork) or from below (a touch).
    // isTouching: within the meeting of two roots all along, every ruling touches the other surface: a curve the faces
    // touch along, no fold and no point
    struct Discriminant {
        std::vector<double> c, derivative, at, y;
        double s0 = 0.0, s1 = 0.0;
        std::vector<std::pair<double, bool>> doubled;
        bool isTouching = false;

        double S(double x) const { return 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * x; }
    };

    template <class Along>
    Discriminant DiscriminantOf(const Along &along, const Across &across, double from, double to) {
        Discriminant d;
        d.s0 = across.S(from);
        d.s1 = across.S(to);
        std::vector<double> values(across.degree + 1);
        for (size_t i = 0; i <= across.degree; ++i) {
            const double si = Node(d.s0, d.s1, i, across.degree);
            values[i] = along(across.U(si)).Discriminant() * across.Lift(si);
        }
        d.c = ChebyshevOf(values);
        d.derivative = ChebyshevDerivative(d.c);
        d.at = MonotoneBreaks(d.derivative);
        d.y = ValuesAt(d.c, d.at);
        const auto isMeeting = [&](size_t k) {
            const double sk = d.S(d.at[k]);
            return std::abs(d.y[k]) <= along(across.U(sk)).rounding * across.Lift(sk);
        };
        d.isTouching = true;
        for (size_t k = 0; d.isTouching && k < d.at.size(); ++k)
            d.isTouching = isMeeting(k);
        if (d.isTouching)
            return d;
        for (size_t k = 1; k + 1 < d.at.size(); ++k) {
            const double sk = d.S(d.at[k]);
            if (!isMeeting(k) || (d.y[k - 1] > 0.0) != (d.y[k + 1] > 0.0))
                continue;
            d.doubled.emplace_back(across.U(sk), d.y[k + 1] > 0.0);
            d.y[k] = d.y[k - 1];
        }
        return d;
    }

    template <class Along>
    class QuadraticLines {
        private:
            const Along &along;
            Across across;
            double u0, span;
            bool isPeriodic;
            size_t n;
            double lo = 0.0, hi = 0.0;

            double FoldRoot(double u) const {
                const Quadratic q = along(u);
                return -0.5 * q.b / q.a;
            }
            LineRun RunOf(double a, double b, int sign, bool isFoldA, bool isFoldB) const {
                return {a, b, sign, isFoldA, isFoldB, isFoldA ? FoldRoot(a) : 0.0, isFoldB ? FoldRoot(b) : 0.0};
            }
            void Begin() {
                const double h = span / (double)n;
                lo = isPeriodic ? u0 : u0 - h;
                hi = isPeriodic ? u0 + span : u0 + span + h;
                across.middle = u0 + 0.5 * span;
            }
            // the equation along every sampled line a constant (its a and b within their rounding of 0) of one sign beyond
            // its rounding: parallel planes, coaxial cylinders, no cut (a constant read as two roots meeting gave the
            // pair up: fuzz seeds 5, 7, 9, a cylinder's caps)
            bool IsCutNowhere() const {
                const double h = span / (double)n;
                const bool isBelow = std::signbit(along(u0 - h).c);
                for (size_t k = 0; k < n + 3; ++k) {
                    const Quadratic q = along(u0 + h * ((double)k - 1.0));
                    if (std::abs(q.a) > q.errA || std::abs(q.b) > q.errB || std::abs(q.c) <= q.errC || std::signbit(q.c) != isBelow)
                        return false;
                }
                return true;
            }
            // the discriminant's zeros where it changes sign. Where it only reaches 0 from below, the surfaces touch
            // without crossing (a point; within its rounding of 0 on a line, its two roots one): left out, no fold
            //. None where it reaches 0 from above on the face: two branches crossing there, a fork
            std::optional<std::vector<double>> Folds() const {
                const double h = span / (double)n;
                std::vector<double> u(n + 3);
                for (size_t k = 0; k < u.size(); ++k)
                    u[k] = u0 + h * ((double)k - 1.0);
                // a line along which the equation is a constant is no touch: the cut runs along the lines (two cylinders
                // on parallel axes: rulings), not across them (fuzz seeds 13, 20, 85: taken for touches, the cut lost)
                for (double x : u)
                    if (const Quadratic q = along(x); std::abs(q.a) <= q.errA && std::abs(q.b) <= q.errB)
                        return std::nullopt;
                // the discriminant's zeros from its monotone pieces, none missed between rulings; a double zero no fold (a
                // touch, or two branches crossing: a fork, a junction from `SpecialPointsOf`)
                const Discriminant d = DiscriminantOf(along, across, u.front(), u.back());
                std::vector<double> out;
                if (d.isTouching)
                    return out;
                for (const Bracket &b : SignChanges(d.at, d.y))
                    if (const double x = across.U(d.S(MonotoneRoot(d.c, d.derivative, b))); !isPeriodic || (x >= lo && x < hi))
                        out.push_back(x);
                std::sort(out.begin(), out.end());
                return out;
            }

        public:
            QuadraticLines(const Along &along, Across across, double u0, double span, bool isPeriodic, size_t n)
                : along(along), across(across), u0(u0), span(span), isPeriodic(isPeriodic), n(n) {
                Begin();
                // where a full turn begins is free. A fold on its first line is found a rounding before it or after the turn's
                // end, once in both or in neither, and leaves an odd count: begun at the discriminant's break farthest from 0
                if (isPeriodic && IsDoubleAt(u0))
                    if (const Discriminant d = DiscriminantOf(along, this->across, u0 - span / (double)n, hi + span / (double)n); !d.isTouching) {
                        const auto size = [&](double x) { return std::abs(along(this->across.U(d.S(x))).Discriminant()); };
                        this->u0 = this->across.U(d.S(*std::ranges::max_element(d.at, {}, size)));
                        Begin();
                    }
            }
            bool IsPeriodic() const { return isPeriodic; }
            double Span() const { return span; }
            double From() const { return lo; }
            double To() const { return hi; }
            // the faces touch along a curve where every line's two roots meet: there its double root
            bool IsTouchingAlong() const {
                const double h = span / (double)n;
                for (size_t k = 0; k < n + 3; ++k)
                    if (const Quadratic q = along(u0 + h * ((double)k - 1.0)); std::abs(q.a) <= q.errA && std::abs(q.b) <= q.errB)
                        return false;
                return !IsCutNowhere() && DiscriminantOf(along, across, u0 - h, u0 + span + h).isTouching;
            }
            double ContactV(double u) const { return FoldRoot(u); }
            bool IsDoubleAt(double u) const {
                const Quadratic q = along(u);
                return std::abs(q.Discriminant()) <= q.rounding;
            }
            // a seed at a fold: its line's two roots meet (the discriminant within its rounding of 0) on the discriminant's
            // monotone piece that ends at the fold (a touch inside a run is an extremum of it: a break between)
            bool IsAtFold(double u, double fold) const {
                if (const Quadratic q = along(u); !(std::abs(q.Discriminant()) <= q.rounding))
                    return false;
                const double h = span / (double)n;
                const Discriminant d = DiscriminantOf(along, across, u0 - h, u0 + span + h);
                for (size_t k = 1; k + 1 < d.at.size(); ++k)
                    for (const double shift : {-span, 0.0, span})
                        if (const double b = across.U(d.S(d.at[k])) + (isPeriodic ? shift : 0.0); (b - u) * (b - fold) < 0.0)
                            return false;
                return true;
            }
            double Root(double u, const LineRun &run) const {
                const Quadratic q = along(u);
                const bool isUp = !std::signbit(q.b);
                const double r = std::sqrt(std::max(q.Discriminant(), 0.0)), m = -0.5 * (q.b + (isUp ? r : -r));
                return (run.label > 0) == isUp ? q.c / m : m / q.a;
            }
            std::optional<std::vector<LinePath>> Paths() const {
                static Timer quadratic("planex Shearing quadratic lines");
                Region reg(quadratic);
                if (IsCutNowhere())
                    return std::vector<LinePath>{};
                const std::optional<std::vector<double>> folds = Folds();
                if (!folds)
                    return std::nullopt;
                // two roots apart beyond their meeting (within it the line only touches the cut)
                const auto isApart = [&](double u) {
                    const Quadratic q = along(u);
                    return q.Discriminant() > q.rounding;
                };
                // on one line of the stretch: its middle, or where two branches cross or touch just there, the lines on which the discriminant turns
                const auto isCut = [&](double a, double b) {
                    if (isApart(0.5 * (a + b)))
                        return true;
                    const double h = span / (double)n;
                    const Discriminant d = DiscriminantOf(along, across, u0 - h, u0 + span + h);
                    return std::ranges::any_of(d.at, [&](double x) {
                        const double u = across.U(d.S(x));
                        const double held = isPeriodic ? u + span * std::ceil((a - u) / span) : u;
                        return held > a && held < b && isApart(u);
                    });
                };
                std::vector<LinePath> out;
                if (isPeriodic && folds->empty()) {
                    if (isCut(lo, hi))
                        for (int sign : {1, -1})
                            out.push_back({{RunOf(lo, hi, sign, false, false)}, true});
                    return out;
                }
                if (isPeriodic) {
                    if (folds->size() % 2 != 0)
                        return std::nullopt;
                    for (size_t k = 0; k < folds->size(); ++k) {
                        const double a = (*folds)[k], b = k + 1 < folds->size() ? (*folds)[k + 1] : folds->front() + span;
                        if (isCut(a, b))
                            out.push_back({{RunOf(a, b, 1, true, true), RunOf(b, a, -1, true, true)}, true});
                    }
                    return out;
                }
                std::vector<double> at{lo};
                at.insert(at.end(), folds->begin(), folds->end());
                at.push_back(hi);
                for (size_t k = 0; k + 1 < at.size(); ++k) {
                    const double a = at[k], b = at[k + 1];
                    const bool isFoldA = k > 0, isFoldB = k + 2 < at.size();
                    if (!isCut(a, b))
                        continue;
                    if (isFoldA && isFoldB)
                        out.push_back({{RunOf(a, b, 1, true, true), RunOf(b, a, -1, true, true)}, true});
                    else if (isFoldB)
                        out.push_back({{RunOf(a, b, 1, false, true), RunOf(b, a, -1, true, false)}, false});
                    else if (isFoldA)
                        out.push_back({{RunOf(b, a, 1, false, true), RunOf(a, b, -1, true, false)}, false});
                    else
                        for (int sign : {1, -1})
                            out.push_back({{RunOf(a, b, sign, false, false)}, false});
                }
                return out;
            }
    };

    // an event found by a search of its own: its u, the stretch lo to hi of u its box proved it the only one in, a fold's v
    // isAlong: where the cut leaves the other face it runs along the line there, as at a fold
    struct FoundEvent {
        double u = 0.0, lo = 0.0, hi = 0.0, v = 0.0;
        bool isAlong = false;
    };

    // the events between a face's lines and the branches joined across them, for lines whose roots Own gives: EventUs() (the
    // u of every event, sorted), CleanLine(u) (none where the line is not clean), Roots(u), Count(u) and CriticalNear(u, v);
    // lo to hi the range across the lines, round the face over span where isPeriodic
    template <class Own>
    class EventLines {
        protected:
            // a change of the roots between lines a rounding of u apart: grown or shrunk by two at each fold (each pair in
            // folds, meeting at its v in vs; two at one u where the cut is mirrored across the lines, fuzz seed 2040), by one
            // through the window's bottom or top or where the cut leaves the other face
            // at a fork (forks: their indices) the count kept, the pair from each of labels on meeting and crossing at its v in vs
            struct Event {
                double u;
                size_t left, right;
                std::vector<std::array<size_t, 2>> folds;
                std::vector<double> vs;
                // the side its folds are on, 0 the left
                size_t foldSide = 0;
                // per side (the left, the right) the roots that end there each on its own (the other face's border or the window's), no fold, each
                // with its place on the line where that is known
                std::array<std::vector<size_t>, 2> ended;
                std::array<std::vector<std::optional<FoundEvent>>, 2> endedAt;
                std::vector<size_t> forks, labels;
            };
            // extrema: the polynomial's values at its extrema inside the window, in order along the line; side: the equation's
            // sign all along a line without a root, 0 where that is within its rounding; isEndAbove: whether it is above 0 at the
            // window's two ends
            struct Line {
                double u;
                std::vector<double> roots;
                std::vector<double> extrema;
                int side = 0;
                std::array<bool, 2> isEndAbove{};
            };

            double lo = 0.0, hi = 0.0, span = 0.0;
            bool isPeriodic = false;

            const Own &Self() const { return static_cast<const Own &>(*this); }
            // the B-spline pairs' lines (a whole line's crossings search per root) counted apart from the others
            static constexpr bool IsAcross() { return requires(const Own &o) { o.AcrossRoot(0.0, 0.0, 0.0); }; }
            static void Counted(const Timer &t) { Profiler::Get().Record(t, Clock::now(), Clock::now()); }
            // the one of a's and b's roots lists that has more, without the run of k from i, as close to the other as can be
            // (each the nearest of a few known candidates)
            static size_t Dropped(const std::vector<double> &more, const std::vector<double> &fewer, size_t k) {
                size_t best = 0;
                double nearest = std::numeric_limits<double>::infinity();
                for (size_t i = 0; i + k <= more.size(); ++i) {
                    double off = 0.0;
                    for (size_t j = 0; j < fewer.size(); ++j)
                        off = std::max(off, std::abs(fewer[j] - more[j < i ? j : j + k]));
                    if (off < nearest) {
                        nearest = off;
                        best = i;
                    }
                }
                return best;
            }
            // the longer of a's and b's roots lists without m pairs of neighbours, as close to the shorter as can be (the
            // nearest of the few ways to leave them out): the pairs' first indices, ascending
            static void ChoosePairs(const std::vector<double> &more, const std::vector<double> &fewer, size_t m, size_t from, std::vector<size_t> &at,
                                    double &nearest, std::vector<size_t> &best) {
                if (at.size() == m) {
                    double off = 0.0;
                    size_t j = 0, p = 0;
                    for (size_t i = 0; i < more.size(); ++i) {
                        if (p < at.size() && i >= at[p]) {
                            if (i == at[p] + 1)
                                ++p;
                            continue;
                        }
                        off = std::max(off, std::abs(fewer[j++] - more[i]));
                    }
                    if (off < nearest) {
                        nearest = off;
                        best = at;
                    }
                    return;
                }
                for (size_t i = from; i + 1 < more.size(); ++i) {
                    at.push_back(i);
                    ChoosePairs(more, fewer, m, i + 2, at, nearest, best);
                    at.pop_back();
                }
            }
            static std::vector<size_t> PairsDropped(const std::vector<double> &more, const std::vector<double> &fewer, size_t m) {
                std::vector<size_t> at, best;
                double nearest = std::numeric_limits<double>::infinity();
                ChoosePairs(more, fewer, m, 0, at, nearest, best);
                return best;
            }
            // the points found by a search of their own where the cut leaves the other face or the window between two lines
            std::vector<FoundEvent> LeavingBetween(double ua, double ub) const {
                if constexpr (requires { Self().Leaving(ua, ub); })
                    return Self().Leaving(ua, ub);
                else
                    return {};
            }
            // each ends the root nearest it, on the line of the side that has the cut; none where there are more of them than roots
            bool Ended(const Line &a, const Line &b, const std::vector<FoundEvent> &leaving, Event &e) const {
                const std::array<const std::vector<double> *, 2> roots{&a.roots, &b.roots};
                for (const FoundEvent &x : leaving) {
                    double nearest = std::numeric_limits<double>::infinity();
                    size_t side = 0, at = 0;
                    for (size_t s = 0; s < 2; ++s)
                        for (size_t i = 0; i < roots[s]->size(); ++i)
                            if (const double off = std::abs((*roots[s])[i] - x.v);
                                off < nearest && std::find(e.ended[s].begin(), e.ended[s].end(), i) == e.ended[s].end()) {
                                nearest = off;
                                side = s;
                                at = i;
                            }
                    if (!std::isfinite(nearest))
                        return false;
                    e.ended[side].push_back(at);
                    e.endedAt[side].push_back(x);
                }
                return true;
            }
            // a count changed by an even number between two lines is folds: bisected towards them, a count in between
            // belongs to the far side (two meeting roots there closer than rounding tells apart: counted as one, they had
            // split one fold into two ends of a branch, fuzz seed 2047), the pairs read from the last lines with the full
            // counts
            // lines whose events were found by searches of their own (Found(ua, ub): the one between, none where not one):
            // the lines a small step either side of its u (within its box and within a and b) where their counts are a's and
            // b's, the event at its u, no halvings; else the halvings
            bool Located(Line a, Line b, std::vector<Event> &out) const {
                const Line a0 = a, b0 = b;
                const size_t na = a.roots.size(), nb = b.roots.size();
                if (na == nb) {
                    // one root leaving where another enters, at one u: known only by the points the cut leaves at
                    const std::vector<FoundEvent> leaving = LeavingBetween(a.u, b.u);
                    if (leaving.size() < 2)
                        return true;
                    const auto [first, last] = std::minmax_element(leaving.begin(), leaving.end(), [](const FoundEvent &x, const FoundEvent &y) { return x.u < y.u; });
                    const double step = std::ldexp(b.u - a.u, -40);
                    const Line l{first->u - step, Self().Roots(first->u - step)}, r{last->u + step, Self().Roots(last->u + step)};
                    Event e{0.5 * (first->u + last->u), na, nb};
                    if (l.roots.size() == na && r.roots.size() == nb && Ended(l, r, leaving, e) && e.ended[0].size() == e.ended[1].size())
                        out.push_back(e);
                    return true;
                }
                const bool isFold = (na > nb ? na - nb : nb - na) % 2 == 0;
                static const Timer locatedCount(IsAcross() ? "planex Shearing B-spline events located" : "planex Shearing events located", false),
                    foundLines(IsAcross() ? "planex Shearing B-spline event found lines" : "planex Shearing event found lines", false),
                    foundUsed(IsAcross() ? "planex Shearing B-spline event found used" : "planex Shearing event found used", false),
                    foundRefused(IsAcross() ? "planex Shearing B-spline event found refused" : "planex Shearing event found refused", false),
                    halvingLines(IsAcross() ? "planex Shearing B-spline event halving lines" : "planex Shearing event halving lines", false),
                    endLines(IsAcross() ? "planex Shearing B-spline event end lines" : "planex Shearing event end lines", false),
                    evenCount(IsAcross() ? "planex Shearing B-spline events located even" : "planex Shearing events located even", false);
                Counted(locatedCount);
                if (isFold)
                    Counted(evenCount);
                double ua = a.u, ub = b.u, full = b.u;
                std::optional<double> found, known;
                std::array<double, 2> knownBox{};
                if constexpr (requires { Self().Found(ua, ub); })
                    if (const std::optional<FoundEvent> e = Self().Found(a.u, b.u)) {
                        known = e->u;
                        knownBox = {e->lo, e->hi};
                        // 2^-40 of the gap: the roots matched across the two lines move only by it times their slopes, as
                        // across the bisection's last two lines (lines as far apart as the box's ends matched the wrong roots).
                        // Refused there (a fold's two roots beside it, or a root at the other face's border, too near to
                        // settle): 2^-30 and 2^-20 of the gap either side of the event's u, then the lines outside its box
                        // (the one event between a and b, so they bracket it); the counts the guard as before
                        enum class Place { inBox, free, outside };
                        for (const auto [power, place] : {std::pair{-40, Place::inBox}, std::pair{-30, Place::free}, std::pair{-20, Place::free},
                                                          std::pair{-40, Place::outside}}) {
                            const double step = std::ldexp(b.u - a.u, power);
                            const double ul = place == Place::inBox ? std::max(e->u - step, e->lo) : place == Place::free ? e->u - step : std::min(e->u - step, e->lo);
                            const double ur = place == Place::inBox ? std::min(e->u + step, e->hi) : place == Place::free ? e->u + step : std::max(e->u + step, e->hi);
                            if (!(ul > a.u && ur < b.u && ul < ur))
                                continue;
                            Counted(foundLines);
                            Counted(foundLines);
                            const Line l{ul, Self().Roots(ul)}, r{ur, Self().Roots(ur)};
                            if (l.roots.size() == na && r.roots.size() == nb) {
                                a = l;
                                b = r;
                                found = e->u;
                                Counted(foundUsed);
                                break;
                            }
                        }
                        if (!found)
                            Counted(foundRefused);
                    }
                for (int k = 0; k < halvings && !found; ++k) {
                    const double um = 0.5 * (ua + ub);
                    Counted(halvingLines);
                    const size_t nm = Self().Count(um);
                    if (nm == na)
                        ua = um;
                    else if (nm == nb) {
                        ub = um;
                        full = um;
                    } else if (isFold)
                        ub = um;
                    else {
                        const Line m{um, Self().Roots(um)};
                        return Located(ua == a.u ? a : Line{ua, Self().Roots(ua)}, m, out) && Located(m, full == b.u ? b : Line{full, Self().Roots(full)}, out);
                    }
                }
                if (!found && ua != a.u) {
                    Counted(endLines);
                    a = Line{ua, Self().Roots(ua)};
                }
                if (!found && full != b.u) {
                    Counted(endLines);
                    b = Line{full, Self().Roots(full)};
                }
                const bool isRight = b.roots.size() > a.roots.size();
                // the one event its own search found between the first two lines, where its lines a step either side could not
                // tell its counts (two roots 1e-13 past a fold too close to part): the halvings bracket it and tell the pairs, its
                // place (and its fold's v, `CriticalNear`) the found one's, not the bracket's middle (a point 2.5e-6 off the cut).
                // So too a fold's bracket inside its proven box whose line of fewer roots lies past the found u: the count misses
                // two roots still too close to part beyond the fold (4e-9 there, the bracket's middle 3.4e-7 off the cut). Past
                // the line of more roots the count is right and the found u off by its own rounding: the bracket's middle
                if (!found && known &&
                    ((*known > a.u && *known < b.u) || (isFold && a.u >= knownBox[0] && b.u <= knownBox[1] && (isRight ? *known <= a.u : *known >= b.u))))
                    found = known;
                Event e{found.value_or(0.5 * (a.u + b.u)), a.roots.size(), b.roots.size()};
                // the roots that end where the cut is known to leave taken out first, on both sides; what is left differs by folds
                if (!Ended(a, b, LeavingBetween(a0.u, b0.u), e) || (na - e.ended[0].size() + nb - e.ended[1].size()) % 2 != 0)
                    e.ended = {}, e.endedAt = {};
                std::array<std::vector<size_t>, 2> kept;
                std::array<std::vector<double>, 2> roots;
                for (size_t side = 0; side < 2; ++side) {
                    const std::vector<double> &all = (side == 0 ? a : b).roots;
                    for (size_t i = 0; i < all.size(); ++i)
                        if (std::find(e.ended[side].begin(), e.ended[side].end(), i) == e.ended[side].end()) {
                            kept[side].push_back(i);
                            roots[side].push_back(all[i]);
                        }
                }
                e.foldSide = roots[1].size() > roots[0].size() ? 1 : 0;
                const std::vector<double> &more = roots[e.foldSide], &fewer = roots[1 - e.foldSide];
                const std::vector<size_t> &index = kept[e.foldSide];
                const auto end = [&](size_t i) {
                    e.ended[e.foldSide].push_back(index[i]);
                    e.endedAt[e.foldSide].push_back(std::nullopt);
                };
                if ((more.size() - fewer.size()) % 2 == 0) {
                    // a pair is a fold where its two roots closed in on each other as the lines neared it (their gap below half
                    // the first line's; a found event's lines lie 2^-40 of the gap either side of it); two roots that kept apart
                    // end there each on its own (both at the other face's border
                    // on one line: a flat wing's leading and trailing edge at one height)
                    const std::vector<double> &before = (e.foldSide == 1 ? b0 : a0).roots;
                    for (const size_t i : PairsDropped(more, fewer, (more.size() - fewer.size()) / 2))
                        if (more[i + 1] - more[i] < 0.5 * (before[index[i + 1]] - before[index[i]])) {
                            e.folds.push_back({index[i], index[i + 1]});
                            e.vs.push_back(Self().CriticalNear(e.u, 0.5 * (more[i] + more[i + 1])));
                        } else {
                            end(i);
                            end(i + 1);
                        }
                } else if (more.size() == fewer.size() + 1)
                    end(Dropped(more, fewer, 1));
                else {
                    static const Timer refused("planex Shearing refused: an odd count change above one", false);
                    Counted(refused);
                    return false;
                }
                out.push_back(e);
                return true;
            }

        public:
            bool IsPeriodic() const { return isPeriodic; }
            double Span() const { return span; }
            // the branches joined across the events into paths: a fold turns one into its pair, the window's end and
            // the range's ends end them, round the face a turn on
            std::optional<std::vector<LinePath>> Paths() const {
                static Timer finding("planex Shearing events"), lining("planex Shearing lines between events"), locating("planex Shearing bisection to events");
                std::optional<Region> reg(std::in_place, finding);
                const std::vector<double> at = Self().EventUs();
                reg.emplace(lining);
                std::vector<double> us{lo};
                for (size_t k = 0; k + 1 < at.size(); ++k)
                    if (at[k + 1] > at[k]) {
                        if constexpr (requires { Self().IsBetweenForks(0.0, 0.0); })
                            if (Self().IsBetweenForks(at[k], at[k + 1]))
                                continue;
                        us.push_back(0.5 * (at[k] + at[k + 1]));
                    }
                us.push_back(hi);
                std::vector<Line> lines;
                static const Timer asked(IsAcross() ? "planex Shearing B-spline clean lines" : "planex Shearing clean lines", false);
                // where the lines are refused, each counted
                static const Timer unclean("planex Shearing refused: a line not clean", false), unmatched("planex Shearing refused: an event's counts", false),
                    unwalked("planex Shearing refused: a branch not walked", false);
                for (const double u : us) {
                    Counted(asked);
                    const std::optional<Line> line = Self().CleanLine(u);
                    if (!line) {
                        Counted(unclean);
                        return std::nullopt;
                    }
                    lines.push_back(*line);
                }
                if constexpr (requires { Self().NoteAlong(lines); })
                    Self().NoteAlong(lines);
                if constexpr (requires { Self().KeepWitnesses(lines); })
                    Self().KeepWitnesses(lines);
                reg.emplace(locating);
                std::vector<Event> events;
                for (size_t k = 0; k + 1 < lines.size(); ++k)
                    if (!Located(lines[k], lines[k + 1], events))
                        return std::nullopt;
                if constexpr (requires { Self().ForkEvents(lines, events); })
                    if (!Self().ForkEvents(lines, events))
                        return std::nullopt;
                reg.reset();
                std::sort(events.begin(), events.end(), [](const Event &a, const Event &b) { return a.u < b.u; });
                // stretches between the boundaries (non-periodic: the range's ends and the events; periodic: the events,
                // the last stretch a turn on to the first), each with its count of roots
                const size_t m = events.size();
                if (isPeriodic && m == 0) {
                    std::vector<LinePath> out;
                    for (size_t k = 0; k < lines.front().roots.size(); ++k)
                        out.push_back({{LineRun{lo, hi, (int)k, false, false, 0.0, 0.0, lines.front().roots.size()}}, true});
                    return out;
                }
                const size_t stretches = isPeriodic ? m : m + 1;
                std::vector<double> left(stretches), right(stretches);
                std::vector<size_t> count(stretches);
                for (size_t s = 0; s < stretches; ++s) {
                    left[s] = isPeriodic ? events[s].u : s == 0 ? lo : events[s - 1].u;
                    right[s] = isPeriodic ? (s + 1 < m ? events[s + 1].u : events[0].u + span) : s == m ? hi : events[s].u;
                    count[s] = isPeriodic ? events[s].right : s == 0 ? lines.front().roots.size() : events[s - 1].right;
                }
                // an end of a branch (stretch, label, side 0 left 1 right) joined to another end; a fold's v
                struct End {
                    size_t stretch;
                    size_t label;
                    int side;
                };
                struct Link {
                    bool isLinked = false;
                    End to{};
                    bool isFold = false;
                    double v = 0.0;
                    double shift = 0.0;
                    size_t fork = none;
                    int branch = 0;
                    // not linked, its v known: where the cut leaves (isFold: along the line there)
                    bool isBorder = false;
                };
                std::vector<std::vector<std::array<Link, 2>>> links(stretches);
                for (size_t s = 0; s < stretches; ++s)
                    links[s].resize(count[s]);
                const auto join = [&](End a, End b, bool isFold, double v, double shift, size_t fork = none, int branch = 0) {
                    links[a.stretch][a.label][a.side] = {true, b, isFold, v, shift, fork, branch};
                    links[b.stretch][b.label][b.side] = {true, a, isFold, v, -shift, fork, branch};
                };
                for (size_t k = 0; k < m; ++k) {
                    const Event &e = events[k];
                    const size_t l = isPeriodic ? (k + stretches - 1) % stretches : k, r = isPeriodic ? k : k + 1;
                    const double shift = isPeriodic && k == 0 ? span : 0.0;
                    if (count[l] != e.left || count[r] != e.right) {
                        Counted(unmatched);
                        return std::nullopt;
                    }
                    if (!e.forks.empty()) {
                        for (size_t j = 0; j < e.left; ++j) {
                            size_t to = j, fork = none;
                            int branch = 0;
                            double v = 0.0;
                            for (size_t q = 0; q < e.forks.size(); ++q)
                                if (j == e.labels[q] || j == e.labels[q] + 1) {
                                    fork = e.forks[q];
                                    v = e.vs[q];
                                    branch = j == e.labels[q] ? 0 : 1;
                                    to = j == e.labels[q] ? j + 1 : j - 1;
                                }
                            join({l, j, 1}, {r, to, 0}, false, v, shift, fork, branch);
                        }
                    } else {
                        const std::array<size_t, 2> at{l, r};
                        std::array<std::vector<bool>, 2> isDropped{std::vector<bool>(e.left, false), std::vector<bool>(e.right, false)};
                        const size_t f = e.foldSide;
                        const auto sideOf = [](size_t s) { return s == 0 ? 1 : 0; };
                        for (size_t q = 0; q < e.folds.size(); ++q) {
                            join({at[f], e.folds[q][0], sideOf(f)}, {at[f], e.folds[q][1], sideOf(f)}, true, e.vs[q], 0.0);
                            isDropped[f][e.folds[q][0]] = isDropped[f][e.folds[q][1]] = true;
                        }
                        std::array<std::vector<size_t>, 2> kept;
                        for (size_t s = 0; s < 2; ++s) {
                            for (size_t q = 0; q < e.ended[s].size(); ++q) {
                                isDropped[s][e.ended[s][q]] = true;
                                if (e.endedAt[s][q]) {
                                    Link &link = links[at[s]][e.ended[s][q]][sideOf(s)];
                                    link.isBorder = true;
                                    link.isFold = e.endedAt[s][q]->isAlong;
                                    link.v = e.endedAt[s][q]->v;
                                }
                            }
                            for (size_t j = 0; j < isDropped[s].size(); ++j)
                                if (!isDropped[s][j])
                                    kept[s].push_back(j);
                        }
                        if (kept[0].size() != kept[1].size()) {
                            Counted(unmatched);
                            return std::nullopt;
                        }
                        for (size_t j = 0; j < kept[0].size(); ++j)
                            join({l, kept[0][j], 1}, {r, kept[1][j], 0}, false, 0.0, shift);
                    }
                }
                // each path from a free end, then the closed ones; a link's shift moves the u on by a turn
                std::vector<std::vector<bool>> isUsed(stretches);
                for (size_t s = 0; s < stretches; ++s)
                    isUsed[s].assign(count[s], false);
                std::vector<LinePath> out;
                const auto walk = [&](End start) {
                    LinePath path;
                    End at = start;
                    double offset = 0.0;
                    const Link &in = links[start.stretch][start.label][start.side];
                    bool isFoldIn = in.isFold;
                    bool isBorderIn = in.isBorder;
                    double vIn = in.v;
                    size_t forkIn = in.isLinked ? in.fork : none;
                    int branchIn = in.branch;
                    BranchAt before = in.isLinked && !in.isFold && in.fork == none ? BranchAt{count[in.to.stretch], (int)in.to.label} : BranchAt{};
                    for (;;) {
                        isUsed[at.stretch][at.label] = true;
                        const int exit = 1 - at.side;
                        const Link &next = links[at.stretch][at.label][exit];
                        const double from = (at.side == 0 ? left[at.stretch] : right[at.stretch]) + offset;
                        const double to = (exit == 0 ? left[at.stretch] : right[at.stretch]) + offset;
                        const BranchAt after = next.isLinked && !next.isFold && next.fork == none ? BranchAt{count[next.to.stretch], (int)next.to.label} : BranchAt{};
                        path.runs.push_back({from, to, (int)at.label, isFoldIn, next.isFold, vIn, next.v, count[at.stretch], before, after, forkIn,
                                             next.isLinked ? next.fork : none, branchIn, next.branch, isBorderIn, next.isBorder});
                        if (!next.isLinked)
                            break;
                        offset += next.shift;
                        isFoldIn = next.isFold;
                        isBorderIn = false;
                        vIn = next.v;
                        forkIn = next.fork;
                        branchIn = next.branch;
                        before = next.isFold || next.fork != none ? BranchAt{} : BranchAt{count[at.stretch], (int)at.label};
                        at = next.to;
                        if (at.stretch == start.stretch && at.label == start.label && at.side == start.side) {
                            path.isClosed = true;
                            break;
                        }
                        if (isUsed[at.stretch][at.label])
                            return std::optional<LinePath>();
                    }
                    return std::optional<LinePath>(std::move(path));
                };
                for (size_t s = 0; s < stretches; ++s)
                    for (size_t k = 0; k < count[s]; ++k)
                        for (int side : {0, 1})
                            if (!isUsed[s][k] && !links[s][k][side].isLinked) {
                                const std::optional<LinePath> p = walk({s, k, side});
                                if (!p) {
                                    Counted(unwalked);
                                    return std::nullopt;
                                }
                                out.push_back(*p);
                            }
                for (size_t s = 0; s < stretches; ++s)
                    for (size_t k = 0; k < count[s]; ++k)
                        if (!isUsed[s][k]) {
                            const std::optional<LinePath> p = walk({s, k, 0});
                            if (!p || !p->isClosed) {
                                Counted(unwalked);
                                return std::nullopt;
                            }
                            out.push_back(*p);
                        }
                return out;
            }
    };

    // a face's lines against a surface whose equation along each line is a polynomial of a known degree in the line's
    // parameter t (a ruled face against a torus: a quartic in v; a sphere's meridian: t = tan(v / 2), degree 4 against a
    // quadric, 8 against a torus), held in Chebyshev form on the window w0 to w1 of t, its real roots there by the
    // derivative's roots, bisected between; v = toV(t). Clean: on the sampled lines no extremum of it within its rounding of 0 (no branches
    // crossing, none touching). Between two events (a fold, where two roots meet; a root through the window's end) a
    // point's label is its root's place in v order
    template <class Value, class Rounding, class ToV>
    class PolynomialLines : public EventLines<PolynomialLines<Value, Rounding, ToV>> {
        private:
            friend class EventLines<PolynomialLines>;
            using Line = typename EventLines<PolynomialLines>::Line;
            using Event = typename EventLines<PolynomialLines>::Event;

            const Value &value;
            const Rounding &rounding;
            const ToV &toV;
            size_t degree;
            Across across;
            double w0, w1, u0;
            size_t n;
            bool isPoleTouched;
            const std::vector<double> &folds;
            const std::vector<LineFork> &forks;
            mutable std::optional<Vertex> unresolved, along;
            mutable std::vector<double> alongs;
            // where a root crosses the window's lower and its upper end
            mutable std::array<std::vector<double>, 2> leaving;

            std::vector<double> Coefficients(double u) const {
                std::vector<double> values(degree + 1);
                for (size_t j = 0; j <= degree; ++j)
                    values[j] = value(u, 0.5 * (w0 + w1) + 0.5 * (w1 - w0) * std::cos(std::numbers::pi * (double)j / (double)degree));
                return ChebyshevOf(values);
            }
            double T(double x) const { return 0.5 * (w0 + w1) + 0.5 * (w1 - w0) * x; }
            bool IsNearZero(double u, const std::vector<double> &at, const std::vector<double> &y, size_t k) const {
                return std::abs(y[k]) <= rounding(u, T(at[k]));
            }
            bool IsTouch(double u, const std::vector<double> &at, const std::vector<double> &y, size_t k) const {
                return IsNearZero(u, at, y, k) && !IsNearZero(u, at, y, k - 1) && !IsNearZero(u, at, y, k + 1) && (y[k - 1] > 0.0) == (y[k + 1] > 0.0);
            }
            // a touch is left out here, so every line asked reads it alike: the sampled lines, the bisection to events, the
            // spans. On a turned sphere the breaks at a pole within the rounding of 0 as well: its cut about the common axis
            // is a circle, one at a pole has shrunk to it (fuzz seed 143: spheres touching)
            std::vector<double> Snapped(double u, const std::vector<double> &at, std::vector<double> y) const {
                for (size_t k = 1; k + 1 < at.size(); ++k)
                    if (IsTouch(u, at, y, k))
                        y[k] = y[k - 1];
                if (!isPoleTouched)
                    return y;
                size_t first = 0, last = at.size() - 1;
                while (first < last && IsNearZero(u, at, y, first))
                    ++first;
                while (last > first && IsNearZero(u, at, y, last))
                    --last;
                for (size_t k = 0; w0 == -1.0 && k < first; ++k)
                    y[k] = y[first];
                for (size_t k = last + 1; w1 == 1.0 && k < at.size(); ++k)
                    y[k] = y[last];
                return y;
            }
            // a line's polynomial, its derivative, the breaks and the values there (touches snapped), each computed once:
            // a count asks for no root, a run's root for its own bracket only
            struct Breaks {
                std::vector<double> c, derivative, at, y, snapped;
                std::vector<Bracket> changes;
            };
            Breaks BreaksAt(double u) const {
                Breaks b;
                b.c = Coefficients(u);
                b.derivative = ChebyshevDerivative(b.c);
                b.at = MonotoneBreaks(b.derivative);
                b.y = ValuesAt(b.c, b.at);
                b.snapped = Snapped(u, b.at, b.y);
                b.changes = SignChanges(b.at, b.snapped);
                return b;
            }
            double RootIn(const Breaks &b, size_t k) const { return toV(T(MonotoneRoot(b.c, b.derivative, b.changes[k]))); }
            std::vector<double> RootsOf(const Breaks &b) const {
                std::vector<double> out;
                for (size_t k = 0; k < b.changes.size(); ++k)
                    out.push_back(RootIn(b, k));
                return out;
            }
            std::vector<double> Roots(double u) const { return RootsOf(BreaksAt(u)); }
            size_t Count(double u) const { return BreaksAt(u).changes.size(); }
            std::optional<Line> CleanLine(double u) const {
                const Breaks b = BreaksAt(u);
                Line line{u, RootsOf(b), {}};
                for (size_t k = 1; k + 1 < b.at.size(); ++k) {
                    if (IsNearZero(u, b.at, b.snapped, k))
                        return std::nullopt;
                    line.extrema.push_back(b.y[k]);
                }
                if (line.roots.empty() && !IsNearZero(u, b.at, b.y, 0))
                    line.side = b.y.front() > 0.0 ? 1 : -1;
                line.isEndAbove = {b.snapped.front() > 0.0, b.snapped.back() > 0.0};
                return line;
            }
            // no line crosses a cut that runs along the lines: it lies between two neighbours without a root on which the
            // equation has opposite signs, on the line where the sign changes
            void NoteAlong(const std::vector<Line> &lines) const {
                alongs.clear();
                for (size_t k = 0; k + 1 < lines.size(); ++k)
                    if (lines[k].side * lines[k + 1].side < 0)
                        alongs.push_back(Bisected([&](double u) { return value(u, T(0.0)); }, lines[k].u, lines[k + 1].u));
            }
            // a fork's u round the face within the lines' range
            double ForkU(const LineFork &f) const {
                return this->isPeriodic ? this->lo + std::fmod(std::fmod(f.u - this->lo, this->span) + this->span, this->span) : f.u;
            }
            // the u of every event, sorted: the folds (given), the forks within the range and where a root crosses an end of
            // the window (the equation's zeros along it)
            std::vector<double> EventUs() const {
                std::vector<double> out = folds;
                for (const LineFork &f : forks)
                    if (const double u = ForkU(f); u > this->lo && u < this->hi)
                        out.push_back(u);
                const double s0 = across.S(this->lo), s1 = across.S(this->hi);
                for (const double x : {-1.0, 1.0}) {
                    std::vector<double> &end = leaving[x > 0.0];
                    end.clear();
                    std::vector<double> values(across.degree + 1);
                    for (size_t i = 0; i <= across.degree; ++i) {
                        const double s = Node(s0, s1, i, across.degree);
                        values[i] = value(across.U(s), T(x)) * across.Lift(s);
                    }
                    for (const double r : ChebyshevRoots(ChebyshevOf(values)))
                        end.push_back(across.U(0.5 * (s0 + s1) + 0.5 * (s1 - s0) * r));
                    out.insert(out.end(), end.begin(), end.end());
                }
                std::sort(out.begin(), out.end());
                return out;
            }
            // where a root crosses an end of the window from one line on to the next: it ends there on its own, no fold
            std::vector<FoundEvent> Leaving(double ua, double ub) const {
                std::vector<FoundEvent> out;
                for (size_t end = 0; end < 2; ++end)
                    for (const double u : leaving[end])
                        if (u >= ua && u < ub)
                            out.push_back({u, u, u, toV(end == 0 ? w0 : w1), false});
                return out;
            }
            // at an end of the window the equation changes its sign where a root crosses that end and nowhere else. A line whose
            // signs there are not those of its place among the crossings lies closer to one of them than rounding tells (two
            // crossings that are one place but for a mirror image's last digits): it says nothing of the roots, and goes. The
            // signs are read against the line most others agree with
            void KeepWitnesses(std::vector<Line> &lines) const {
                const auto isAgreeing = [&](const Line &a, const Line &b) {
                    for (size_t end = 0; end < 2; ++end) {
                        const auto isBetween = [&](double u) { return u >= std::min(a.u, b.u) && u < std::max(a.u, b.u); };
                        if ((a.isEndAbove[end] != b.isEndAbove[end]) != (std::count_if(leaving[end].begin(), leaving[end].end(), isBetween) % 2 != 0))
                            return false;
                    }
                    return true;
                };
                const auto agreeing = [&](const Line &a) { return std::count_if(lines.begin(), lines.end(), [&](const Line &b) { return isAgreeing(a, b); }); };
                const Line known = *std::max_element(lines.begin(), lines.end(), [&](const Line &a, const Line &b) { return agreeing(a) < agreeing(b); });
                std::erase_if(lines, [&](const Line &l) { return l.u != this->lo && l.u != this->hi && !isAgreeing(known, l); });
            }
            // a fork an event at its own u, the count kept across it (else refused: a fold or the window's end there); on the
            // line through it the pair meeting at it from the label of the roots below its break (the critical point
            // nearest it), the other roots passing; false where refused
            bool ForkEvents(const std::vector<Line> &lines, std::vector<Event> &events) const {
                const size_t found = events.size();
                for (size_t q = 0; q < forks.size(); ++q) {
                    const double u = ForkU(forks[q]);
                    if (!(u > this->lo && u < this->hi))
                        continue;
                    size_t j = 0;
                    while (j + 1 < lines.size() && lines[j + 1].u < u)
                        ++j;
                    if (j + 1 >= lines.size() || lines[j].roots.size() != lines[j + 1].roots.size())
                        return false;
                    const Breaks b = BreaksAt(u);
                    const double x = (2.0 * forks[q].t - w0 - w1) / (w1 - w0);
                    size_t at = 0;
                    for (size_t k = 1; k + 1 < b.at.size(); ++k)
                        if (at == 0 || std::abs(b.at[k] - x) < std::abs(b.at[at] - x))
                            at = k;
                    if (at == 0)
                        return false;
                    const size_t label = (size_t)std::count_if(b.changes.begin(), b.changes.end(), [&](const Bracket &c) { return c.hi < b.at[at]; });
                    if (label + 1 >= lines[j].roots.size())
                        return false;
                    size_t e = found;
                    while (e < events.size() && events[e].u != u)
                        ++e;
                    if (e == events.size())
                        events.push_back({u, lines[j].roots.size(), lines[j].roots.size()});
                    for (const size_t other : events[e].labels)
                        if (label + 1 >= other && other + 1 >= label)
                            return false;
                    events[e].forks.push_back(q);
                    events[e].labels.push_back(label);
                    events[e].vs.push_back(forks[q].v);
                }
                return true;
            }
            // at a fold the two roots meet where the equation's slope along the line is 0: the critical point nearest v
            double CriticalNear(double u, double v) const {
                double best = v, nearest = std::numeric_limits<double>::infinity();
                for (double x : ChebyshevRoots(ChebyshevDerivative(Coefficients(u))))
                    if (const double w = toV(T(x)); std::abs(w - v) < nearest) {
                        nearest = std::abs(w - v);
                        best = w;
                    }
                return best;
            }
        public:
            // folds: the u where two roots meet (`SpecialPointsOf`), found with the forks before the junctions are grouped;
            // forks: the cut's forks on the lines
            PolynomialLines(const Value &value, const Rounding &rounding, const ToV &toV, size_t degree, Across across, double w0, double w1, double u0,
                            double span, bool isPeriodic, size_t n, bool isPoleTouched, const std::vector<double> &folds, const std::vector<LineFork> &forks)
                : value(value), rounding(rounding), toV(toV), degree(degree), across(across), w0(w0), w1(w1), u0(u0), n(n), isPoleTouched(isPoleTouched),
                  folds(folds), forks(forks) {
                const double h = span / (double)n;
                this->span = span;
                this->isPeriodic = isPeriodic;
                this->lo = isPeriodic ? u0 : u0 - h;
                this->hi = isPeriodic ? u0 + span : u0 + span + h;
                this->across.middle = 0.5 * (this->lo + this->hi);
            }
            // not built for these lines: a seed is held to a fold by its quotient's rounding only
            bool IsAtFold(double, double) const { return false; }
            // the line's own parameter (v = toV(t)), in order along it
            std::vector<double> TouchesAt(double u) const {
                const Breaks b = BreaksAt(u);
                std::vector<double> out;
                for (size_t k = 1; k + 1 < b.at.size(); ++k)
                    if (IsTouch(u, b.at, b.y, k))
                        out.push_back(T(b.at[k]));
                return out;
            }
            // the line's own parameters of the breaks either side of the touch whose bracket holds t; none where no touch's
            // does (a pair rounding no longer tells apart at its fold)
            std::optional<std::pair<double, double>> TouchBracketAt(double u, double t) const {
                const Breaks b = BreaksAt(u);
                for (size_t k = 1; k + 1 < b.at.size(); ++k)
                    if (IsTouch(u, b.at, b.y, k) && T(b.at[k - 1]) <= t && t <= T(b.at[k + 1]))
                        return std::pair{T(b.at[k - 1]), T(b.at[k + 1])};
                return std::nullopt;
            }
            // on a run that ends at a fork, inside the fork's proven box, a root its line does not resolve (the two
            // branches' roots closer than its rounding tells apart) from the run's branch through the fork to second order;
            // outside the box, or with no branch known, kept as the place not resolved
            double Root(double u, const LineRun &run) const {
                const Breaks b = BreaksAt(u);
                const size_t count = b.changes.size();
                const BranchAt end = u == run.from ? run.atFrom : u == run.to ? run.atTo : BranchAt{};
                const int label = count == run.count ? run.label : count == end.count ? end.label : -1;
                if (label >= 0 && (size_t)label < count)
                    return RootIn(b, (size_t)label);
                for (const bool isTo : {true, false}) {
                    const size_t k = isTo ? run.forkTo : run.forkFrom;
                    if (k == none)
                        continue;
                    const LineFork &f = forks[k];
                    const double d = u - (isTo ? run.to : run.from);
                    if (!f.branches || d < f.below || d > f.above) {
                        unresolved = Vertex{u, f.v};
                        continue;
                    }
                    static Timer used("planex Shearing fork branch points");
                    Region reg(used);
                    const std::array<double, 2> &branch = (*f.branches)[isTo ? run.branchTo : run.branchFrom];
                    return f.v + d * (branch[0] + d * branch[1]);
                }
                return std::numeric_limits<double>::quiet_NaN();
            }
            // the last point next to a fork whose place on its line was not resolved
            std::optional<Vertex> UnresolvedAt() const { return unresolved; }
            // a point inside both faces of a cut that runs along a line, asked at 16 stretches of the line
            template <class Inside>
            bool IsAlong(const Inside &isInside) const {
                for (const double u : alongs)
                    for (int k = 0; k < 16; ++k) {
                        const auto on = [&](double share) { return Vertex{u, toV(T(((double)k + share) / 8.0 - 1.0))}; };
                        if (isInside(std::vector<Vertex>{on(0.25), on(0.5), on(0.75)}) != Where::Inside)
                            continue;
                        along = on(0.5);
                        return true;
                    }
                return false;
            }
            std::optional<Vertex> AlongAt() const { return along; }
    };

    // the cut along the lines from one seed to the next, each point the root of its own line, every point placed to the band
    // (not where the surfaces cross at a tiny angle)
    template <class Lines, class Placed, class At, class Equation, class Rounding>
    class LineCut {
        private:
            struct Position {
                size_t seed = none, run = 0;
                double t = 0.0, u = 0.0;
            };

            const Lines &lines;
            const Placed &placedTo;
            const At &at;
            const Equation &equation;
            const Rounding &rounding;

            // the B-spline pairs' lines (a whole line's crossings search per root) counted apart from the others
            static constexpr bool isAcross = requires(const Lines &l) { l.AcrossRoot(0.0, 0.0, 0.0); };
            static void Counted(const Timer &t) { Profiler::Get().Record(t, Clock::now(), Clock::now()); }

            // on the run that passes nearest it in the lines' own (u, v): each run's point at the seed's u held to the run's
            // own stretch (it lies on one, but within rounding of a fold or the range's end), its v the fold's own at a fold
            // end (the line there has its two roots as one). Not by the line's root labels nor by how far its u lies past a
            // run first: a seed's u is known to its junction's precision, a rounding past a fold, so the run of the next
            // circle over that holds that u took it (fuzz seeds 4000, 4104, 4040: a plane 1e-7 or 1e-2 into a torus, both
            // seeds on one of its two circles). Not in space either: a seed's copies a turn on (round a face) are one point.
            // A seed at a fold is held to it where its line knows it (a junction on a cut circle's tangent line, its u
            // 1e-15 to 1e-12 short of the fold's: the stretch's end no fold, its span did not resolve)
            std::optional<std::pair<size_t, Position>> PositionOf(const std::vector<LinePath> &paths, const Vertex &seed, size_t index) const {
                std::optional<std::pair<size_t, Position>> best;
                double nearest = std::numeric_limits<double>::infinity();
                for (size_t p = 0; p < paths.size(); ++p)
                    for (size_t r = 0; r < paths[p].runs.size(); ++r) {
                        const LineRun &run = paths[p].runs[r];
                        const double u = Nearest(seed.x, 0.5 * (run.from + run.to), lines.IsPeriodic() ? lines.Span() : 0.0),
                                     t = (u - run.from) / (run.to - run.from);
                        // t is known to its quotient's rounding only: within it of the run's end it is the end (a seed on a
                        // closed path's seam came out a rounding short of it: a sliver of a stretch before the turn, a span
                        // of no length, fuzz seed 141)
                        const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * std::max({std::abs(u), std::abs(run.from), std::abs(run.to)}) /
                                                std::abs(run.to - run.from);
                        // a seed on the border the cut leaves by is the point it leaves at (each found by a search of its own)
                        const auto isLeaving = [&](bool isBorder, double end, double v) { return isBorder && Norm(at(end, v) - at(u, seed.y)) <= fitTolerance; };
                        const double held = t > 1.0 - rounding || (run.isFoldTo && lines.IsAtFold(u, run.to)) || isLeaving(run.isBorderTo, run.to, run.vTo) ? 1.0
                                            : t < rounding || (run.isFoldFrom && lines.IsAtFold(u, run.from)) || isLeaving(run.isBorderFrom, run.from, run.vFrom) ? 0.0
                                                                                                                                                                  : t,
                                     uHeld = held == 1.0 ? run.to : run.from + (run.to - run.from) * held;
                        static const Timer seedLines(isAcross ? "planex Shearing B-spline seed lines" : "planex Shearing seed lines", false);
                        if (!(held == 0.0 && run.isFoldFrom) && !(held == 1.0 && run.isFoldTo))
                            Counted(seedLines);
                        const double v = held == 0.0 && run.isFoldFrom ? run.vFrom : held == 1.0 && run.isFoldTo ? run.vTo : lines.Root(uHeld, run);
                        if (!std::isfinite(v))
                            continue;
                        if (const double d = std::sqrt((u - uHeld) * (u - uHeld) + (seed.y - v) * (seed.y - v)); d < nearest) {
                            nearest = d;
                            best = std::pair<size_t, Position>{p, Position{index, r, held, u}};
                        }
                    }
                return best;
            }
            // a run from ta to tb of its own (0 to 1), its u moved on by offset
            struct Leg {
                const LineRun *run;
                double ta, tb, offset;

                double Length() const { return (tb - ta) * std::abs(run->to - run->from); }
            };
            // u the run's own
            struct LegPoint {
                const LineRun *run;
                double u, offset;
            };
            // the cut from a seed or a fold to the next. A run's end that is no fold (the start of a turn round the face,
            // another branch's event) is nothing on the cut: its legs are joined there, ends each leg's end as a share of the
            // stretch. At a fold end u moves with tau squared: the cut turns there like a square root of u, so v is smooth
            // in tau. A stretch that begins or ends beside a fold (a seed there) lies on that same square root: its start and end
            // as lengths of u along the runs from the one fold (0) to the other (whole)
            struct Stretch {
                std::vector<Leg> legs;
                std::vector<double> ends;
                double start = 0.0, end = 0.0, whole = 0.0;

                bool IsFoldA() const { return legs.front().ta == 0.0 && legs.front().run->isFoldFrom; }
                bool IsFoldB() const { return legs.back().tb == 1.0 && legs.back().run->isFoldTo; }
                bool IsForkA() const { return legs.front().ta == 0.0 && legs.front().run->forkFrom != none; }
                bool IsForkB() const { return legs.back().tb == 1.0 && legs.back().run->forkTo != none; }
                bool IsBesideA() const { return start > 0.0 && legs.front().run->isFoldFrom; }
                bool IsBesideB() const { return end < whole && legs.back().run->isFoldTo; }
                double Length() const {
                    double length = 0.0;
                    for (const Leg &leg : legs)
                        length += leg.Length();
                    return length;
                }
                void SetEnds() {
                    const double length = Length();
                    double sum = 0.0;
                    for (const Leg &leg : legs) {
                        sum += leg.Length();
                        ends.push_back(sum / length);
                    }
                    ends.back() = 1.0;
                    const Leg &first = legs.front(), &last = legs.back();
                    start = first.ta * std::abs(first.run->to - first.run->from);
                    end = start + length;
                    whole = last.tb == 1.0 ? end : end + (1.0 - last.tb) * std::abs(last.run->to - last.run->from);
                }
                // the share of the stretch's u done at tau
                double ShareAt(double tau) const {
                    const bool a = IsFoldA(), b = IsFoldB();
                    if ((!IsBesideA() && !IsBesideB()) || tau == 0.0 || tau == 1.0)
                        return a && b ? tau * tau * (3.0 - 2.0 * tau) : a ? tau * tau : b ? 1.0 - (1.0 - tau) * (1.0 - tau) : tau;
                    const auto between = [&](double x, double y) { return x + (y - x) * tau; };
                    const bool isBefore = a || IsBesideA(), isAfter = b || IsBesideB();
                    double at;
                    if (isBefore && isAfter)
                        at = whole * std::pow(std::sin(between(std::asin(std::sqrt(start / whole)), std::asin(std::min(1.0, std::sqrt(end / whole))))), 2);
                    else if (isBefore)
                        at = std::pow(between(std::sqrt(start), std::sqrt(end)), 2);
                    else
                        at = whole - std::pow(between(std::sqrt(whole - start), std::sqrt(whole - end)), 2);
                    return std::clamp((at - start) / (end - start), 0.0, 1.0);
                }
                LegPoint PointAt(double tau) const {
                    const double g = ShareAt(tau);
                    size_t k = 0;
                    while (k + 1 < legs.size() && g > ends[k])
                        ++k;
                    const Leg &leg = legs[k];
                    const double before = k > 0 ? ends[k - 1] : 0.0;
                    const double t = leg.ta + (leg.tb - leg.ta) * ((g - before) / (ends[k] - before));
                    return {leg.run, t == 1.0 ? leg.run->to : leg.run->from + (leg.run->to - leg.run->from) * t, leg.offset};
                }
            };

            // the largest of the last three Chebyshev coefficients of the polynomial through values at the Chebyshev points
            static double Tail(const std::array<double, SeededPiece::degree + 1> &values) {
                const size_t d = SeededPiece::degree;
                double tail = 0.0;
                for (size_t k = d - 2; k <= d; ++k) {
                    double c = 0.0;
                    for (size_t j = 0; j <= d; ++j)
                        c += (j == 0 || j == d ? 0.5 : 1.0) * values[j] * std::cos(std::numbers::pi * (double)(j * k % (2 * d)) / (double)d);
                    tail = std::max(tail, std::abs(2.0 * c / (double)d));
                }
                return tail;
            }
            // a span taken across the lines: at a fold, and beside one where the cut runs more along the lines than across them
            bool IsAcrossAt(const Stretch &s, double alpha, double beta) const {
                if ((alpha == 0.0 && s.IsFoldA()) || (beta == 1.0 && s.IsFoldB()))
                    return true;
                if (!(alpha == 0.0 && s.IsBesideA()) && !(beta == 1.0 && s.IsBesideB()))
                    return false;
                const LegPoint a = s.PointAt(alpha), b = s.PointAt(beta);
                const double va = lines.Root(a.u, *a.run), vb = lines.Root(b.u, *b.run);
                if (!std::isfinite(va) || !std::isfinite(vb))
                    return false;
                const Vector3 x = at(a.u, va);
                return Norm(at(a.u, vb) - x) > Norm(at(b.u, va) - x);
            }
            // a span's (u, v) at the Chebyshev points of tau in [alpha, beta]: along the lines each u's root on its line;
            // next to a fold end across them, v from the span's one end to its other, each u bisected on the equation
            // along that v's line: there two roots meet on a line, each known only to the equation's rounding over its
            // slope along the line, which goes to 0 (fuzz seeds 29, 2029: no span resolved), while the cut crosses the v
            // lines at a simple root. None across where the equation keeps its sign between the two ends' u (v turns on
            // the span: halved); an end where the equation lies within its rounding of 0 at that v is the point
            std::optional<std::vector<Vertex>> PointsOf(const Stretch &s, double alpha, double beta, bool isAcrossLines,
                                                        std::array<double, SeededPiece::degree + 1> &offset) const {
                const size_t d = SeededPiece::degree;
                const auto fraction = [&](size_t j) { return 0.5 * (1.0 - std::cos(std::numbers::pi * (double)j / (double)d)); };
                static const Timer spanLines(isAcross ? "planex Shearing B-spline span lines" : "planex Shearing span lines", false),
                    acrossLines(isAcross ? "planex Shearing B-spline span across lines" : "planex Shearing span across lines", false);
                const auto vAt = [&](double tau, const LegPoint &p) {
                    if (!(tau == 0.0 && (s.IsFoldA() || s.IsForkA())) && !(tau == 1.0 && (s.IsFoldB() || s.IsForkB())))
                        Counted(spanLines);
                    return tau == 0.0 && (s.IsFoldA() || s.IsForkA())   ? p.run->vFrom
                           : tau == 1.0 && (s.IsFoldB() || s.IsForkB()) ? p.run->vTo
                                                                        : lines.Root(p.u, *p.run);
                };
                std::vector<Vertex> uv(d + 1);
                if (!isAcrossLines) {
                    for (size_t j = 0; j <= d; ++j) {
                        const double tau = j == 0 ? alpha : j == d ? beta : alpha + (beta - alpha) * fraction(j);
                        const LegPoint p = s.PointAt(tau);
                        uv[j] = Vertex{p.u, vAt(tau, p)};
                        offset[j] = p.offset;
                    }
                    return uv;
                }
                const bool isFoldA = alpha == 0.0 && (s.IsFoldA() || (s.IsBesideA() && !(beta == 1.0 && s.IsFoldB())));
                const LegPoint a = s.PointAt(alpha), b = s.PointAt(beta), fold = isFoldA ? a : b;
                // across the fold in the u of the fold's own leg
                const double ua = a.u + (a.offset - fold.offset), ub = b.u + (b.offset - fold.offset);
                uv.front() = Vertex{ua, vAt(alpha, a)};
                uv.back() = Vertex{ub, vAt(beta, b)};
                offset.fill(fold.offset);
                if (!std::isfinite(uv.front().y) || !std::isfinite(uv.back().y))
                    return uv;
                const double uFold = isFoldA ? ua : ub, uOther = isFoldA ? ub : ua;
                for (size_t j = 1; j < d; ++j) {
                    const double v = uv.front().y + (uv.back().y - uv.front().y) * fraction(j);
                    // lines with no equation across them (a B-spline face against a B-spline face): the cross line's one root
                    if constexpr (requires { lines.AcrossRoot(v, uFold, uOther); }) {
                        Counted(acrossLines);
                        const std::optional<double> u = lines.AcrossRoot(v, uFold, uOther);
                        if (!u)
                            return std::nullopt;
                        uv[j] = Vertex{*u, v};
                    } else {
                        const auto f = [&](double u) { return equation(u, v); };
                        if ((f(uFold) >= 0.0) != (f(uOther) >= 0.0))
                            uv[j] = Vertex{Bisected(f, uFold, uOther), v};
                        else if (std::abs(f(uFold)) <= rounding(uFold, v))
                            uv[j] = Vertex{uFold, v};
                        else if (std::abs(f(uOther)) <= rounding(uOther, v))
                            uv[j] = Vertex{uOther, v};
                        else
                            return std::nullopt;
                    }
                }
                return uv;
            }
            // a span: its points, where the polynomials through the coordinate solved for (v along the lines, u across
            // them) and through the 3D point both resolve below a thousandth of the band; else its two halves,
            // down to 2^-30 of the stretch. False where a point is not placed
            bool Spanned(const Stretch &s, double alpha, double beta, int depth, std::vector<std::vector<Vertex>> &out) const {
                const size_t d = SeededPiece::degree;
                static const Timer spans(isAcross ? "planex Shearing B-spline spans asked" : "planex Shearing spans asked", false),
                    halved(isAcross ? "planex Shearing B-spline spans halved" : "planex Shearing spans halved", false);
                Counted(spans);
                std::array<double, SeededPiece::degree + 1> offset{};
                const bool isAcrossLines = IsAcrossAt(s, alpha, beta);
                std::optional<std::vector<Vertex>> span = PointsOf(s, alpha, beta, isAcrossLines, offset);
                bool isResolved = span.has_value();
                if (span) {
                    std::array<std::array<double, SeededPiece::degree + 1>, 4> values;
                    double known = 0.0;
                    for (size_t j = 0; j <= d; ++j) {
                        const double u = (*span)[j].x, v = (*span)[j].y;
                        if (!std::isfinite(v))
                            return false;
                        // a fork's place is known by its own search: both slopes that would place it are 0 there
                        const double off = (j == 0 && alpha == 0.0 && s.IsForkA()) || (j == d && beta == 1.0 && s.IsForkB()) ? 0.0 : placedTo(u, v);
                        if (!std::isfinite(off)) {
                            return false;
                        }
                        known = std::max(known, off);
                        const Vector3 x = at(u, v);
                        (*span)[j].x = u + offset[j];
                        values[0][j] = isAcrossLines ? u : v;
                        values[1][j] = x.x;
                        values[2][j] = x.y;
                        values[3][j] = x.z;
                    }
                    // no polynomial through points known only to their rounding resolves below it: the target the larger
                    // of a thousandth of the band and twice the worst point's (what a rounding adds to a Chebyshev
                    // coefficient at most)
                    const double target = std::max(1e-3 * fitTolerance, 2.0 * known);
                    for (const auto &c : values)
                        isResolved = isResolved && Tail(c) <= target;
                }
                if (isResolved) {
                    out.push_back(std::move(*span));
                    return true;
                }
                const double mid = 0.5 * (alpha + beta);
                Counted(halved);
                return depth < 30 && Spanned(s, alpha, mid, depth + 1, out) && Spanned(s, mid, beta, depth + 1, out);
            }
            // from one seed to the next along the path (round it where the next lies behind); a closed path without
            // seeds from its start round to it. Empty where it lies outside either face, none where a span does not
            // resolve
            template <class Inside>
            std::optional<std::optional<SeededPiece>> Between(const LinePath &path, const Position &from, const Position &to, const std::vector<Vertex> &seeds,
                                                              const Inside &isInside) const {
                const double shift = path.isClosed ? path.runs.back().to - path.runs.front().from : 0.0;
                bool isAround = path.isClosed && (to.run < from.run || (to.run == from.run && to.t <= from.t));
                std::vector<Stretch> stretches;
                size_t r = from.run;
                double t = from.t, offset = 0.0;
                bool isJoined = false;
                for (;;) {
                    const bool isLast = r == to.run && !isAround;
                    if ((isLast ? to.t : 1.0) > t) {
                        if (!isJoined)
                            stretches.emplace_back();
                        stretches.back().legs.push_back({&path.runs[r], t, isLast ? to.t : 1.0, offset});
                        isJoined = !path.runs[r].isFoldTo && path.runs[r].forkTo == none;
                    }
                    if (isLast)
                        break;
                    t = 0.0;
                    if (++r == path.runs.size()) {
                        r = 0;
                        offset += shift;
                        isAround = false;
                    }
                }
                if (stretches.empty())
                    return std::optional<SeededPiece>();
                for (Stretch &s : stretches)
                    s.SetEnds();
                // three points on the piece's longest stretch: one may lie on a seam, which the faces' classifiers count as
                // their boundary (fuzz seed 44: a loop round the seam, its middle on it); a seed a rounding short of a closed
                // path's end leaves a sliver before the turn, all its points on the seam (fuzz seed 92: the piece dropped)
                size_t longest = 0;
                for (size_t k = 1; k < stretches.size(); ++k)
                    if (stretches[k].Length() > stretches[longest].Length())
                        longest = k;
                const Stretch &inner = stretches[longest];
                static const Timer probeLines(isAcross ? "planex Shearing B-spline probe lines" : "planex Shearing probe lines", false);
                const auto probeAt = [&](double f) -> std::optional<Vertex> {
                    const LegPoint p = inner.PointAt(f);
                    Counted(probeLines);
                    const double vm = lines.Root(p.u, *p.run);
                    if (!std::isfinite(vm))
                        return std::nullopt;
                    return Vertex{p.u + p.offset, vm};
                };
                std::vector<Vertex> probes;
                for (double f : {0.25, 0.5, 0.75}) {
                    const std::optional<Vertex> q = probeAt(f);
                    if (!q)
                        return std::optional<SeededPiece>();
                    probes.push_back(*q);
                }
                // all three may lie where the cut only touches a face's border (a circle touching its face's sides at the
                // quarter turns): pairs of other points about the same middle. A piece whose every point is on a border
                // runs along a face's edge: dropped, the edge carries it (stacked boxes)
                Where where = isInside(probes);
                for (const auto &[a, b] : {std::pair{0.125, 0.875}, std::pair{0.375, 0.625}, std::pair{0.0625, 0.9375}, std::pair{0.4375, 0.5625}}) {
                    if (where != Where::Boundary)
                        break;
                    const std::optional<Vertex> qa = probeAt(a), qb = probeAt(b);
                    if (qa && qb)
                        where = isInside(std::vector<Vertex>{*qa, probes[1], *qb});
                }
                if (where != Where::Inside)
                    return std::optional<SeededPiece>();
                SeededPiece piece{{}, from.seed, to.seed, {}};
                for (const Stretch &s : stretches)
                    if (!Spanned(s, 0.0, 1.0, 0, piece.spans))
                        return std::nullopt;
                if (from.seed != none)
                    piece.spans.front().front() = Vertex{from.u, seeds[from.seed].y};
                // a turn on where the piece went round to reach it (round to its own seed: its end a turn past its start,
                // fuzz seed 92)
                if (to.seed != none)
                    piece.spans.back().back() = Vertex{to.u + offset, seeds[to.seed].y};
                piece.uv.push_back(piece.spans.front().front());
                for (const std::vector<Vertex> &span : piece.spans)
                    piece.uv.insert(piece.uv.end(), span.begin() + 1, span.end());
                return std::optional<SeededPiece>(std::move(piece));
            }

        public:
            LineCut(const Lines &lines, const Placed &placedTo, const At &at, const Equation &equation, const Rounding &rounding)
                : lines(lines), placedTo(placedTo), at(at), equation(equation), rounding(rounding) {}

            // a seed that is a fork placed by its identity on each run that ends at it; a fork on neither face no seed
            template <class Inside>
            std::optional<std::vector<SeededPiece>> Pieces(const std::vector<Vertex> &seeds, const std::vector<LineFork> &forks, const Inside &isInside) const {
                static Timer lining("planex Shearing lines"), spanning("planex Shearing spans");
                std::optional<std::vector<LinePath>> paths;
                {
                    Region reg(lining);
                    paths = lines.Paths();
                }
                if (!paths)
                    return std::nullopt;
                Region reg(spanning);
                if constexpr (requires { lines.IsAlong(isInside); })
                    if (lines.IsAlong(isInside))
                        return std::nullopt;
                // no cut: its junctions are touches (an edge touching the other face), left out
                if (paths->empty())
                    return std::vector<SeededPiece>{};
                std::vector<std::vector<Position>> on(paths->size());
                for (size_t k = 0; k < seeds.size(); ++k) {
                    size_t q = 0;
                    while (q < forks.size() && forks[q].seed != k)
                        ++q;
                    if (q < forks.size() && !forks[q].isSeed)
                        continue;
                    bool isPlaced = false;
                    for (size_t p = 0; q < forks.size() && p < paths->size(); ++p)
                        for (size_t r = 0; r < (*paths)[p].runs.size(); ++r)
                            if ((*paths)[p].runs[r].forkTo == q) {
                                on[p].push_back({k, r, 1.0, (*paths)[p].runs[r].to});
                                isPlaced = true;
                            }
                    if (isPlaced)
                        continue;
                    // a fork on lines with no events (their roots in closed form, `QuadraticLines`): its line's two roots one
                    // there, the seed on every run through it (the branch crossing there goes on in the other run: two
                    // rounds crossing to the point where both touch a plane, the cut's piece ending at the fork)
                    if constexpr (requires { lines.IsDoubleAt(0.0); })
                        if (q < forks.size() && lines.IsDoubleAt(seeds[k].x)) {
                            for (size_t p = 0; p < paths->size(); ++p)
                                if (const std::optional<std::pair<size_t, Position>> at = PositionOf(std::vector<LinePath>{(*paths)[p]}, seeds[k], k))
                                    on[p].push_back(at->second);
                            continue;
                        }
                    const std::optional<std::pair<size_t, Position>> at = PositionOf(*paths, seeds[k], k);
                    if (!at) {
                        static const Timer unplaced("planex Shearing refused: a seed on no run", false);
                        Counted(unplaced);
                        return std::nullopt;
                    }
                    on[at->first].push_back(at->second);
                }
                std::vector<SeededPiece> out;
                for (size_t p = 0; p < paths->size(); ++p) {
                    const LinePath &path = (*paths)[p];
                    std::vector<Position> &at = on[p];
                    std::sort(at.begin(), at.end(), [](const Position &a, const Position &b) { return a.run < b.run || (a.run == b.run && a.t < b.t); });
                    // a loop between folds with no seed touches no outline and no pierce (a dip):
                    // its folds are its seeds, a piece from each to the next with a corner at each (one closed edge round a
                    // seam lost the face's corner there in the curved split, fuzz seed 44). A turn round the face without
                    // a seed: one closed piece from its start
                    if (at.empty() && path.isClosed && path.runs.back().to == path.runs.front().from) {
                        for (size_t r = 0; r < path.runs.size(); ++r)
                            if (path.runs[r].isFoldFrom)
                                at.push_back({none, r, 0.0, path.runs[r].from});
                    } else if (at.empty() && path.isClosed)
                        at.push_back({none, 0, 0.0, path.runs.front().from});
                    const size_t count = path.isClosed ? at.size() : at.empty() ? 0 : at.size() - 1;
                    for (size_t k = 0; k < count; ++k) {
                        const std::optional<std::optional<SeededPiece>> piece = Between(path, at[k], at[(k + 1) % at.size()], seeds, isInside);
                        if (!piece) {
                            static const Timer unspanned("planex Shearing refused: a piece between two seeds", false);
                            Counted(unspanned);
                            return std::nullopt;
                        }
                        if (*piece)
                            out.push_back(std::move(**piece));
                    }
                }
                return out;
            }
    };

}
