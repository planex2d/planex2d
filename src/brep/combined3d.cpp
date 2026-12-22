// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/combined3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "planex/brep/cutcurves3d.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/spacecurve.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/config.hpp"
#include "planex/curves/line.hpp"
#include "planex/wire/chain.hpp"

namespace planex2d {

    namespace {

        using Curves = std::vector<Curve<double, Vector3>>;

        struct Span {
            double lo = std::numeric_limits<double>::infinity(), hi = -std::numeric_limits<double>::infinity();

            void Grow(double x) {
                lo = std::min(lo, x);
                hi = std::max(hi, x);
            }
        };

        Span SpanAlong(const Curves &curves, const Vector3 &d) {
            Span s;
            for (const Curve<double, Vector3> &c : curves)
                for (const Vector3 &p : c.poles)
                    s.Grow(Dot(p, d));
            return s;
        }

        // the view's curve moved along its direction from `span.lo` to `span.hi`
        Shape3d SheetOf(const CurveView &view, const Span &span, const std::string &call) {
            const Vector3 &d = view.direction;
            if (const Wire *flat = std::get_if<Wire>(&view.curve)) {
                Wire low = *flat;
                const AxisSystem plane = flat->Axes();
                low.SetAxes(AxisSystem(plane.Origin() + d * span.lo, plane.Normal(), plane.XDirection()));
                Wire path(AxisSystem({}, Normalized(Cross(d, std::abs(d.x) < 0.5 ? Vector3{1.0, 0.0, 0.0} : Vector3{0.0, 1.0, 0.0})), d));
                path.Add(Line({0.0, 0.0}, {span.hi - span.lo, 0.0}));
                SweepTurn turn;
                turn.isFixed = true;
                return SweptSurface(low, path, turn, call);
            }
            Chain3 low{std::get<Curves>(view.curve)}, high = low;
            for (Curve<double, Vector3> &c : low.pieces)
                for (Vector3 &p : c.poles)
                    p = p + d * span.lo;
            for (Curve<double, Vector3> &c : high.pieces)
                for (Vector3 &p : c.poles)
                    p = p + d * span.hi;
            return Loft({low, high}, false, LoftCoupling::Auto, true, {}, {}, std::nullopt, call);
        }

        // the pieces of a view that run at one height, by their poles: the heights
        std::vector<double> LevelsOf(const Curves &curves, const Vector3 &n, double rounding) {
            std::vector<double> out;
            for (const Curve<double, Vector3> &c : curves)
                if (const Span s = SpanAlong({c}, n); s.hi - s.lo <= rounding)
                    out.push_back(s.lo);
            return out;
        }

        // how far along the view's curves (pieces, then the piece's share) the point lies, both seen along the direction
        double PlaceAlong(const Curves &curves, const Vector3 &d, const Vector3 &p) {
            const Vector3 seen = p - d * Dot(p, d);
            double best = 0.0, nearest = std::numeric_limits<double>::infinity();
            for (size_t k = 0; k < curves.size(); ++k) {
                Curve<double, Vector3> c = curves[k];
                for (Vector3 &q : c.poles)
                    q = q - d * Dot(q, d);
                const double u = FreeSpline3d{c}.NearestParameter(seen);
                if (const double off = Norm(c.At(u) - seen); off < nearest) {
                    nearest = off;
                    best = (double)k + (u - c.First()) / (c.Last() - c.First());
                }
            }
            return best;
        }

        // the cut's edges as connected runs, each end to end along the first view's curves, the runs in their order there
        std::vector<std::vector<Edge3d>> RunsAlong(const Shape3d &cut, const Curves &curves, const Vector3 &d) {
            std::vector<std::pair<double, std::vector<Edge3d>>> runs;
            const auto placeOf = [&](const Edge3d &e, double t) { return PlaceAlong(curves, d, e.PointAtFraction(t)); };
            for (std::vector<Edge3d> &run : ConnectedRuns(cut)) {
                if (placeOf(run.front(), 0.75) < placeOf(run.front(), 0.25)) {
                    std::reverse(run.begin(), run.end());
                    for (Edge3d &e : run)
                        e = Reversed(e);
                }
                const double at = placeOf(run.front(), 0.5);
                runs.push_back({at, std::move(run)});
            }
            std::sort(runs.begin(), runs.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
            std::vector<std::vector<Edge3d>> out;
            for (auto &[at, run] : runs)
                out.push_back(std::move(run));
            return out;
        }

    }

    // a point of the result is a + s d1 = b + t d2: with n = d1 x d2 its height n . a = n . b, s = ((b - a) x d2) . n / |n|^2,
    // t = ((b - a) x d1) . n / |n|^2, linear in a and b, so their extremes over the poles bound the sheets
    Shape3d CombinedCurve(const std::array<CurveView, 2> &views, const std::string &call) {
        const double eps = std::numeric_limits<double>::epsilon();
        const Vector3 &d1 = views[0].direction, &d2 = views[1].direction, n = Cross(d1, d2);
        const double n2 = Dot(n, n);
        if (std::sqrt(n2) <= 8.0 * eps)
            throw std::invalid_argument(call + "(directions=): the two curves are seen along parallel directions, which gives no curve in space; give two views from "
                                        "different sides");
        std::array<Curves, 2> curves;
        BBox3 box;
        double size = 0.0;
        for (size_t k = 0; k < 2; ++k) {
            const Wire *flat = std::get_if<Wire>(&views[k].curve);
            curves[k] = flat ? PiecesOf(*flat) : std::get<Curves>(views[k].curve);
            if (flat && std::abs(Dot(views[k].direction, flat->Axes().Normal())) <= 8.0 * eps)
                throw std::invalid_argument(call + "(directions=): the " + (k == 0 ? "first" : "second") + " curve's direction runs in its own plane, so the view shows a line; "
                                            "give a direction that leaves the plane");
            for (const Curve<double, Vector3> &c : curves[k])
                for (const Vector3 &p : c.poles) {
                    box.Grow(p);
                    size = std::max(size, Norm(p));
                }
        }
        const Vector3 up = n * (1.0 / std::sqrt(n2));
        const double rounding = 32.0 * eps * size;
        for (const double a : LevelsOf(curves[0], up, rounding))
            for (const double b : LevelsOf(curves[1], up, rounding))
                if (std::abs(a - b) <= rounding)
                    throw std::invalid_argument(call + ": both views run level at the height " + NumberText(a) + " (along the line their planes meet in), where any curve between "
                                                "the ends has these views; leave that piece out of one of them");
        const Span high0 = SpanAlong(curves[0], up), high1 = SpanAlong(curves[1], up);
        const double overlap = std::min(high0.hi, high1.hi) - std::max(high0.lo, high1.lo);
        if (overlap < -rounding)
            throw std::invalid_argument(call + ": the two views do not meet: along the line their planes meet in they lie " + LengthText(-overlap) + " apart");
        if (overlap <= rounding && high0.hi - high0.lo > rounding && high1.hi - high1.lo > rounding)
            throw std::invalid_argument(call + ": the two views meet in one point only, no curve");
        const double margin = Norm(box.hi - box.lo);
        const auto reach = [&](const Curves &from, const Curves &to, const Vector3 &other, double sign) {
            const Vector3 f = Cross(other, n) * (sign / n2);
            const Span a = SpanAlong(from, f), b = SpanAlong(to, f);
            return Span{b.lo - a.hi - margin, b.hi - a.lo + margin};
        };
        const Shape3d cut = SectionOf(SheetOf(views[0], reach(curves[0], curves[1], d2, 1.0), call), SheetOf(views[1], reach(curves[1], curves[0], d1, -1.0), call), call);
        const std::vector<std::vector<Edge3d>> runs = RunsAlong(cut, curves[0], d1);
        if (runs.empty())
            throw std::invalid_argument(call + ": the two views meet in points only, no curve");
        if (runs.size() > 1)
            Warning() << call << ": the two views give " << runs.size() << " separate curves, all of them kept";
        Shape3d out;
        std::vector<std::optional<uint32_t>> vertexOf(cut.Vertices().size());
        const auto vertex = [&](uint32_t v) {
            if (!vertexOf[v])
                vertexOf[v] = out.AddVertex(cut.Vertices()[v].point);
            return *vertexOf[v];
        };
        for (const std::vector<Edge3d> &run : runs) {
            // the sheets' own knot lines cut a smooth curve in pieces nobody drew
            if (run.size() > 1 && run.front().start != run.back().end)
                if (const std::optional<Curve<double, Vector3>> one = SmoothRun(run, {cut.Vertices()[run.front().start].point, cut.Vertices()[run.back().end].point})) {
                    const uint32_t start = vertex(run.front().start), end = vertex(run.back().end);
                    out.Add(Edge3d{FreeSpline3d{*one}, start, end});
                    continue;
                }
            for (const Edge3d &e : run) {
                const uint32_t start = vertex(e.start), end = vertex(e.end);
                out.Add(Edge3d{e.curve, start, end});
            }
        }
        return out;
    }

}
