// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <cstddef>
#include <map>
#include <optional>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/normalsweepmap.hpp"
#include "planex/brep/offsetmap.hpp"
#include "planex/brep/ssi/ballcrossings.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"

namespace planex2d::ssi {

    // det(S_t, B_U, B_V) of a patch's lines (their slope S_t of the degree given over span) and another patch, 0 within its rounding: each slope known to the
    // rounding of its poles' sum (64 eps, the basis' slope p / span, the hull's corner size, the weights squared), the determinant to the sum of each
    // factor's rounding times the other two
    class TangentRounding {
        private:
            double alongT, alongU, alongV;

        public:
            TangentRounding(const BSplineMap &flat, const BSplineMap::Patch &patch, size_t degree, double span, const BSplineMap &other, const BSplineMap::Patch &on,
                            double spanU, double spanV);
            bool IsZero(const Vector3 &t, const Vector3 &u, const Vector3 &v) const {
                const double nt = Norm(t), nu = Norm(u), nv = Norm(v);
                return std::abs(Dot(t, Cross(u, v))) <= alongT * nu * nv + nt * alongU * nv + nt * nu * alongV;
            }
    };

    // a B-spline patch's lines against another B-spline surface (the shearing): the line at s across
    // runs along t from w0 to w1 on the patch's own polynomial (along U where isAlongU), its roots the other surface's
    // crossings by the box search in (t, U, V) on the other's patches within the line's own hull, in order along it. Events:
    // the folds given (each with its box and its point's t), where a crossing passes an end of the window (the box search
    // on that end's line) and where the cut leaves the other surface (the box search of each border of its range in an open
    // direction against the patch), each used as found. A sampled line whose crossings do not settle runs in the other surface or
    // touches it along a stretch: a contact, refused
    class CrossingLines : public EventLines<CrossingLines> {
        private:
            friend class EventLines<CrossingLines>;
            using Line = EventLines<CrossingLines>::Line;

            const BSplineMap &flat;
            // none where the other is a fillet face's surface (`ball`)
            const BSplineMap *other;
            // where the other is a moved surface (other its base): its crossings by its own search; no leaving events (the
            // bisection finds where the cut leaves it)
            const OffsetMap *moved;
            // where this one is a moved surface as well (flat its base): its lines moved, a length more
            const OffsetMap *flatMoved;
            // where the other is a thickened surface's side face (other its base): its crossings by its own search in (t,
            // x, w, mu); its leaving events where its w0 and w1 lines (the base's line moved) and its straight end lines
            // cross the patch
            const NormalSweepMap *swept;
            // where this one is a side face as well (flat its base, the patch in its own (x, w), basePatch the base's): its lines straight along w,
            // or along x the base's line moved by side w
            const NormalSweepMap *flatSwept;
            std::optional<BSplineMap::Patch> basePatch;
            // where the other is a fillet face's surface: its crossings by its own search in (t, c) (`BallCrossingsOf`); its
            // leaving events where its contact lines and an open centre line's end sections cross the patch
            const RollingBallSurface *ball;
            BSplineMap::Patch patch;
            bool isAlongU;
            size_t degree, acrossDegree;
            double w0, w1;
            BBox3 reach;
            std::vector<FoundEvent> folds, borders, leaving;
            // the cut's forks on the lines, each an event at its own u
            std::vector<LineFork> forks;
            // each line's crossings by its s, once: a line asked again (a seed against each run, a probe at a span's node, a
            // halved span's ends) read from here
            mutable std::map<double, BSplineMap::Crossings> asked;

            // the patch's line at fixed, along t where isAlongT, else across at t = fixed
            BSplineMap::PatchLine LineAt(double fixed, bool isAlongT) const { return {flat, patch, isAlongT != isAlongU, fixed}; }
            // the patch's line at fixed from a to b, along t where isAlongT, else across at t = fixed
            BBox3 HullOf(double fixed, double a, double b, bool isAlongT) const;
            BSplineMap::Crossings Along(double s) const;
            BSplineMap::Crossings OtherCrossings(const BSplineMap::PatchLine &line, size_t d, double a, double b, const BBox3 &hull) const {
                if (ball)
                    return flatMoved ? BallCrossingsOf(*ball, *flatMoved, line, a, b, hull) : BallCrossingsOf(*ball, line, d, a, b, hull);
                if (swept)
                    return flatMoved ? swept->CrossingsOf(*flatMoved, line, a, b, hull) : swept->CrossingsOf(line, d, a, b, hull);
                if (flatMoved)
                    return moved->CrossingsOf(*flatMoved, line, a, b, hull);
                return moved ? moved->CrossingsOf(line, d, a, b, hull) : other->CrossingsOf(line, d, a, b, hull);
            }
            // the line at fixed from a to b, along t where isAlongT, else across at t = fixed, against the other surface
            BSplineMap::Crossings CrossingsAt(double fixed, double a, double b, bool isAlongT) const;
            std::vector<double> Roots(double s) const;
            size_t Count(double s) const { return Roots(s).size(); }
            std::optional<Line> CleanLine(double s) const;
            std::vector<double> EventUs() const;
            // two forks at one u (each known to its point's rounding): a fork keeps the count, no line is needed between them, and none settles there
            bool IsBetweenForks(double ua, double ub) const;
            // a fork's pair the two adjacent roots, on the lines a small step either side of it, nearest to where its branches lie there by their slopes; false
            // where refused
            bool ForkEvents(const std::vector<Line> &lines, std::vector<EventLines<CrossingLines>::Event> &events) const;
            // at a fold given: its point's t; else the two meeting roots' middle
            double CriticalNear(double u, double t) const;

        public:
            CrossingLines(const BSplineMap &flat, const BSplineMap::Patch &patch, bool isAlongU, const BSplineMap *other, const OffsetMap *moved,
                          const OffsetMap *flatMoved, const NormalSweepMap *swept, const NormalSweepMap *flatSwept, const std::optional<BSplineMap::Patch> &basePatch,
                          const RollingBallSurface *ball, const BBox3 &reach, double w0, double w1, double first, double span, size_t n, std::vector<FoundEvent> folds,
                          std::vector<LineFork> forks);
            bool IsAtFold(double, double) const { return false; }
            // the one u of the folds and border crossings between ua and ub (the first there); none where they are at several
            std::optional<FoundEvent> Found(double ua, double ub) const;
            double Root(double s, const LineRun &run) const {
                const std::optional<double> border = run.BorderAt(s);
                return border ? *border : run.RootOf(Roots(s), s);
            }
            // where the cut leaves the other surface or the window between ua and ub
            std::vector<FoundEvent> Leaving(double ua, double ub) const;
            // the line across at t from s0 to s1: its one crossing, none where it has another count
            std::optional<double> AcrossRoot(double t, double s0, double s1) const;
    };

    // what a pair of B-spline faces whose search does not settle raises: taken as touching without crossing (left uncut, told); with a
    // moved face or a thickened sheet's side refused, as nothing shows that the faces do not cross as well
    Touching Unsettled(bool isMoved);

}
