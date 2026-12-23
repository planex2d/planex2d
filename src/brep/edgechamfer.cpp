// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/edgechamfer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "planex/brep/quintichermite.hpp"
#include "planex/brep/ssi/chebyshev.hpp"
#include "planex/brep/ssi/implicit.hpp"
#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/rollingball.hpp"
#include "planex/core/properties.hpp"
#include "planex/curves/interpolate.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    namespace {

        // a fifth of the 5e-8: the face's borders and their pictures on the neighbours add up within the check's 1e-7
        constexpr double borderFit = 1e-8;
        constexpr size_t mostSpans = 4096;

        // the (x, y) with r0 = m0 . (x, y), r1 = m1 . (x, y); none where the rows are parallel
        std::optional<Vertex> Solved(const Vertex &m0, const Vertex &m1, double r0, double r1) {
            const double det = Cross(m0, m1);
            if (!(det != 0.0) || !std::isfinite(det))
                return std::nullopt;
            return Vertex{(r0 * m1.y - r1 * m0.y) / det, (m0.x * r1 - m1.x * r0) / det};
        }

    }

    // Newton in the face's (u, v) from the foot of the point the length into the face. With W = X - E and k, t the edge's
    // curvature and third derivative at E: W . T = 0 and W . W = d^2 differentiated along the edge give X' . T = 1 - W . k,
    // X' . W = 0, then X'' . T = -2 W' . k - W . t, X'' . W = k . W - W' . W'
    std::optional<EdgeChamfer::Border> EdgeChamfer::BorderAt(const ssi::CutPoint &e, size_t side) const {
        const SurfaceMap &map = side == 0 ? a : b;
        const double d = lengths[side];
        const Vector3 &t = e.tangent, into = Normalized(Cross(planex2d::Normal(map, ToUV(map, e.x)), t)) * sides[side];
        Vertex uv = ToUV(map, e.x + into * d);
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0;; ++k) {
            const Vector3 w = ToXYZ(map, uv) - e.x;
            const SurfacePartials p = planex2d::Partials(map, uv);
            const std::optional<Vertex> step = Solved({Dot(p.u, t), Dot(p.v, t)}, {Dot(p.u, w), Dot(p.v, w)}, Dot(w, t), 0.5 * (Dot(w, w) - d * d));
            if (!step || k == 16)
                return std::nullopt;
            uv = uv - *step;
            const double length = Norm(p.u * step->x + p.v * step->y);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(e.x)) || length >= 0.5 * previous)
                break;
            previous = length;
        }
        const Vector3 x = ToXYZ(map, uv), w = x - e.x;
        const double rounding = ssi::PointRounding(Norm(x));
        if (!(std::abs(Dot(w, t)) <= rounding && std::abs(Norm(w) - d) <= rounding && Dot(w, into) > 0.0))
            return std::nullopt;
        const SurfacePartials p = planex2d::Partials(map, uv);
        const Vertex rowT{Dot(p.u, t), Dot(p.v, t)}, rowW{Dot(p.u, w), Dot(p.v, w)};
        const double advance = 1.0 - Dot(w, e.curvature);
        const std::optional<Vertex> c1 = Solved(rowT, rowW, advance, 0.0);
        if (!c1)
            return std::nullopt;
        const Vector3 d1 = p.u * c1->x + p.v * c1->y, w1 = d1 - t;
        const Vector3 bend = p.uu * (c1->x * c1->x) + p.uv * (2.0 * c1->x * c1->y) + p.vv * (c1->y * c1->y);
        const std::optional<Vertex> c2 = Solved(rowT, rowW, -2.0 * Dot(w1, e.curvature) - Dot(w, e.third) - Dot(bend, t),
                                                Dot(e.curvature, w) - Dot(w1, w1) - Dot(bend, w));
        if (!c2)
            return std::nullopt;
        return Border{x, d1, p.u * c2->x + p.v * c2->y + bend, advance};
    }

    // the guide's parameter whose normal plane holds p, from the nearest of its nodes
    double EdgeChamfer::GuideParam(const Vector3 &p) const {
        double s = guide.params.front(), least = std::numeric_limits<double>::infinity();
        for (const double node : guide.params)
            if (const double off = Norm(guide.At(node) - p); off < least) {
                least = off;
                s = node;
            }
        const double first = guide.params.front(), last = guide.params.back();
        for (int k = 0; k < 30; ++k) {
            const Vector3 off = p - guide.At(s), g1 = guide.At(s, 1);
            const double step = Dot(off, g1) / (Dot(g1, g1) - Dot(off, guide.At(s, 2)));
            s = std::clamp(s + step, first, last);
            if (std::abs(step) <= 4.0 * std::numeric_limits<double>::epsilon() * (last - first))
                break;
        }
        return s;
    }

    ssi::CutPoint EdgeChamfer::EdgeAt(double s) const {
        const std::optional<ssi::CutPoint> e = ssi::CutPointNear(a, b, guide.At(s), guide.At(s, 1));
        if (!e)
            throw std::invalid_argument("Chamfer: the edge's two faces touch along it near " + PointText(guide.At(s)));
        return *e;
    }

    // the edge's point whose normal plane holds p, from the guide's at s
    ssi::CutPoint EdgeChamfer::EdgeOpposite(const Vector3 &p, double s) const {
        ssi::CutPoint e = EdgeAt(s);
        double previous = std::numeric_limits<double>::infinity();
        for (int k = 0; k < 16; ++k) {
            const Vector3 w = p - e.x;
            const double step = Dot(w, e.tangent) / (1.0 - Dot(w, e.curvature)), length = std::abs(step);
            if (length <= 4.0 * std::numeric_limits<double>::epsilon() * (1.0 + Norm(e.x)) || length >= 0.5 * previous)
                break;
            previous = length;
            const std::optional<ssi::CutPoint> next = ssi::CutPointNear(a, b, e.x + e.tangent * step + e.curvature * (0.5 * step * step), e.tangent);
            if (!next)
                break;
            e = *next;
        }
        return e;
    }

    // both borders at the same nodes, a span halved where, a quarter, half and three quarters along it, the straight line between them is off
    // the true one (of the edge's point opposite its middle) by more than borderFit
    EdgeChamfer::EdgeChamfer(SurfaceMap first, SurfaceMap second, const std::array<double, 2> &lengths, const std::array<Vector3, 2> &into, const std::vector<ssi::CutPoint> &edge,
                             size_t before, size_t after, bool isClosed, const std::string &named)
        : a(std::move(first)), b(std::move(second)), lengths(lengths), isClosed(isClosed) {
        for (size_t side = 0; side < 2; ++side) {
            const SurfaceMap &map = side == 0 ? a : b;
            const ssi::CutPoint &e = edge[before];
            sides[side] = Dot(Cross(planex2d::Normal(map, ToUV(map, e.x)), e.tangent), into[side]) < 0.0 ? -1.0 : 1.0;
        }
        struct Node {
            ssi::CutPoint edge;
            std::array<Border, 2> border;
        };
        const auto nodeAt = [&](const ssi::CutPoint &e, bool isBeyond) -> std::optional<Node> {
            Node n{e, {}};
            for (size_t side = 0; side < 2; ++side) {
                const std::optional<Border> x = BorderAt(e, side);
                if (x && x->advance > 0.0)
                    n.border[side] = *x;
                else if (isBeyond)
                    return std::nullopt;
                else
                    throw std::invalid_argument("Chamfer: length " + NumberText(lengths[side]) + " at " + named + " near " + PointText(e.x) +
                                                (x ? " reaches past the edge's centre of curvature: the chamfer would fold there" : ": no point of the face lies that far across the edge"));
            }
            return n;
        };
        std::vector<Node> nodes;
        size_t dropped = 0;
        for (size_t k = 0; k < edge.size(); ++k) {
            const bool isBefore = k < before, isAfter = k + after >= edge.size();
            const std::optional<Node> n = nodeAt(edge[k], isBefore || isAfter);
            if (n)
                nodes.push_back(*n);
            else if (isAfter)
                break;
            else {
                dropped += nodes.size() + 1;
                nodes.clear();
            }
        }
        const size_t startNode = before - dropped, endNode = startNode + (edge.size() - before - after) - 1;
        std::vector<Vector3> points, d1, d2, d3;
        std::vector<double> params{0.0};
        for (size_t k = 0; k < nodes.size(); ++k) {
            const ssi::CutPoint &e = nodes[k].edge;
            points.push_back(e.x);
            d1.push_back(e.tangent);
            d2.push_back(e.curvature);
            d3.push_back(e.third);
            if (k > 0)
                params.push_back(params.back() + ssi::PieceLength(nodes[k - 1].edge, e));
        }
        guide = SepticHermite(points, params, d1, d2, d3);
        start = params[startNode];
        end = params[endNode];
        std::vector<char> isSettled(nodes.size() - 1, 0);
        for (;;) {
            for (size_t side = 0; side < 2; ++side) {
                std::vector<std::array<Vector3, 3>> at;
                for (const Node &n : nodes)
                    at.push_back({n.border[side].x, n.border[side].d1, n.border[side].d2});
                borders[side] = QuinticHermite(params, at);
            }
            std::vector<double> denser{params.front()};
            std::vector<Node> more{nodes.front()};
            std::vector<char> settled;
            for (size_t k = 0; k + 1 < nodes.size(); ++k) {
                bool isWithin = true;
                for (const double f : {0.25, 0.5, 0.75}) {
                    if (isSettled[k] || !isWithin)
                        continue;
                    const double s = params[k] + (params[k + 1] - params[k]) * f;
                    const std::array<Vector3, 2> x{borders[0].At(s), borders[1].At(s)};
                    const ssi::CutPoint e = EdgeOpposite((x[0] + x[1]) * 0.5, s);
                    for (size_t side = 0; side < 2; ++side) {
                        const std::optional<Border> exact = BorderAt(e, side);
                        isWithin = isWithin && exact && Norm(exact->x - x[side]) <= borderFit;
                    }
                }
                if (!isWithin) {
                    const double s = 0.5 * (params[k] + params[k + 1]);
                    denser.push_back(s);
                    more.push_back(*nodeAt(EdgeAt(s), false));
                    settled.push_back(0);
                }
                settled.push_back(isWithin ? 1 : 0);
                denser.push_back(params[k + 1]);
                more.push_back(nodes[k + 1]);
            }
            if (denser.size() == params.size())
                break;
            if (denser.size() > mostSpans + 1)
                throw std::invalid_argument("Chamfer: the chamfer face at " + named + " is not fitted within its tolerance in " + std::to_string(mostSpans) + " spans");
            params = std::move(denser);
            nodes = std::move(more);
            isSettled = std::move(settled);
        }
        std::vector<Vector3> poles;
        for (size_t i = 0; i < borders[0].poles.size(); ++i)
            poles.insert(poles.end(), {borders[0].poles[i], borders[1].poles[i]});
        face = BSplineMap(5, 1, borders[0].knots, {0.0, 0.0, 1.0, 1.0}, std::move(poles), {}, isClosed, false);
    }

    std::optional<Vector3> EdgeChamfer::PointOpposite(const Vector3 &p, size_t side) const {
        const std::optional<Border> x = BorderAt(EdgeOpposite(p, GuideParam(p)), side);
        return x ? std::optional<Vector3>(x->x) : std::nullopt;
    }

    Vector3 EdgeChamfer::Further(const Vector3 &p, size_t side, double s) const {
        const std::optional<Border> x = BorderAt(EdgeAt(std::clamp(GuideParam(p) + s, guide.params.front(), guide.params.back())), side);
        if (!x)
            throw std::invalid_argument("Chamfer: the face has no point at the chamfer's length across the edge near " + PointText(p));
        return x->x;
    }

    // the fitted border's crossings with the surface, span by span (one of the five kinds' equations along it a polynomial of
    // degree 20 at most, a touch counted as a crossing; a B-spline surface by its own search), each then polished on the
    // true border
    std::vector<Vector3> EdgeChamfer::CrossingsOn(const SurfaceMap &ending, size_t side, bool isStart) const {
        const BSplineMap *spline = std::get_if<BSplineMap>(&ending);
        if (!spline && ssi::IsParametric(ending))
            throw std::invalid_argument("Chamfer: a chamfer ending on an offset or side face is not built yet");
        const Curve<double, Vector3> &border = borders[side];
        const double middle = 0.5 * (start + end);
        std::vector<double> found;
        for (size_t k = 0; k + 1 < border.params.size(); ++k) {
            const double s0 = border.params[k], s1 = border.params[k + 1];
            if (isStart ? s0 >= middle : s1 <= middle)
                continue;
            if (spline) {
                BBox3 box;
                for (size_t i = 5 * k; i <= 5 * k + 5; ++i)
                    box.Grow(border.poles[i]);
                const BSplineMap::Crossings at = spline->CrossingsOf([&](double s) { return border.At(s); }, 5, s0, s1, box);
                if (!at.isSettled)
                    throw std::invalid_argument("Chamfer: the chamfer's border runs in the B-spline face at an end, or touches it: not built yet");
                for (const BSplineMap::Crossing &c : at.at)
                    found.push_back(c.t);
                continue;
            }
            const auto paramAt = [&](double x) { return 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * x; };
            std::vector<double> values;
            for (size_t j = 0; j <= 20; ++j)
                values.push_back(ssi::ImplicitOf(ending, border.At(paramAt(std::cos(std::numbers::pi * (double)j / 20.0)))).value);
            const std::vector<double> form = ssi::ChebyshevOf(values);
            double size = 0.0;
            for (const double c : form)
                size += std::abs(c);
            for (const double x : ssi::ChebyshevRoots(form))
                found.push_back(paramAt(x));
            for (const double x : ssi::ChebyshevRoots(ssi::ChebyshevDerivative(form)))
                if (std::abs(ssi::ChebyshevAt(form, x)) <= 1e3 * std::numeric_limits<double>::epsilon() * size)
                    found.push_back(paramAt(x));
            // where two spans meet
            for (const double x : {-1.0, 1.0})
                if (std::abs(ssi::ChebyshevAt(form, x)) <= 1e3 * std::numeric_limits<double>::epsilon() * size)
                    found.push_back(paramAt(x));
        }
        std::erase_if(found, [&](double s) { return isStart ? s >= middle : s <= middle; });
        std::sort(found.begin(), found.end(), [&](double x, double y) { return isStart ? x > y : x < y; });
        std::vector<Vector3> out;
        for (double s : found) {
            std::optional<Border> x = BorderAt(EdgeOpposite(border.At(s), s), side);
            for (int k = 0; x && k < 8; ++k) {
                const ssi::Implicit f = ssi::EquationNear(ending, x->x);
                const double slope = Dot(f.gradient, x->d1);
                if (!(std::abs(f.value) > ssi::PointRounding(0.0) * Norm(f.gradient)) || slope == 0.0)
                    break;
                s -= f.value / slope;
                if (!(s >= guide.params.front() && s <= guide.params.back()))
                    return out;
                x = BorderAt(EdgeAt(s), side);
            }
            if (x)
                out.push_back(x->x);
        }
        return out;
    }

    // through the true border's points with their derivatives in the face's own (u, v) (X' = J c', X'' = J c'' + the second partials), a span
    // halved where the picture leaves the chamfer face's border by more than borderFit
    std::optional<Edge> EdgeChamfer::PictureOn(const SurfaceMap &on, size_t side, const Vector3 &from, const Vector3 &to, bool isWhole) const {
        const double first = guide.params.front(), last = guide.params.back();
        double s0 = GuideParam(from), s1 = GuideParam(to);
        if (isWhole) {
            s0 = first;
            s1 = last;
        } else if (isClosed) {
            // an end at the closed border's start reads as either end: the one towards the other
            const double reach = 1e-6 * (last - first);
            if (s0 >= last - reach && s1 < s0)
                s0 = first;
            if (s1 <= first + reach && s0 > s1)
                s1 = last;
        }
        // a node beside an end (an edge's vertex read back to rounding) would leave a span of no length
        const double beside = 1e-3 * (last - first) / (double)borders[side].params.size();
        std::vector<double> params{s0};
        for (const double s : borders[side].params)
            if (s > std::min(s0, s1) + beside && s < std::max(s0, s1) - beside)
                params.push_back(s);
        params.push_back(s1);
        std::sort(params.begin(), params.end());
        std::vector<std::array<Vertex, 3>> at;
        const auto pictureAt = [&](double s, const Vector3 &x, const std::optional<Vertex> &near) -> std::optional<std::array<Vertex, 3>> {
            const std::optional<Border> border = BorderAt(EdgeAt(s), side);
            if (!border)
                return std::nullopt;
            const Vertex uv = near ? NearestCopy(on, x, *near) : ToUV(on, x);
            const SurfacePartials p = planex2d::Partials(on, uv);
            const auto solve = [&](const Vector3 &r) { return Solved({Dot(p.u, p.u), Dot(p.u, p.v)}, {Dot(p.u, p.v), Dot(p.v, p.v)}, Dot(r, p.u), Dot(r, p.v)); };
            const std::optional<Vertex> c1 = solve(border->d1);
            if (!c1)
                return std::nullopt;
            const std::optional<Vertex> c2 = solve(border->d2 - (p.uu * (c1->x * c1->x) + p.uv * (2.0 * c1->x * c1->y) + p.vv * (c1->y * c1->y)));
            if (!c2)
                return std::nullopt;
            return std::array<Vertex, 3>{uv, *c1, *c2};
        };
        const bool isForward = s0 < s1;
        const auto exactAt = [&](double s) -> std::optional<Vector3> {
            if (s == s0 || s == s1)
                return s == s0 ? from : to;
            const std::optional<Border> x = BorderAt(EdgeAt(s), side);
            return x ? std::optional<Vector3>(x->x) : std::nullopt;
        };
        for (const double s : params) {
            const std::optional<Vector3> x = exactAt(s);
            const std::optional<std::array<Vertex, 3>> p = x ? pictureAt(s, *x, at.empty() ? std::nullopt : std::optional<Vertex>(at.back()[0])) : std::nullopt;
            if (!p)
                return std::nullopt;
            at.push_back(*p);
        }
        for (;;) {
            const Curve<double, Vertex> c = QuinticHermite(params, at);
            std::vector<double> denser{params.front()};
            std::vector<std::array<Vertex, 3>> more{at.front()};
            for (size_t k = 0; k + 1 < params.size(); ++k) {
                const double s = 0.5 * (params[k] + params[k + 1]);
                bool isWithin = true;
                for (const double f : {0.25, 0.5, 0.75}) {
                    const double t = params[k] + (params[k + 1] - params[k]) * f;
                    // beside the border, not along it: between two nodes the face's U runs off the edge's length by more than the fit
                    const Vector3 off = ToXYZ(on, c.At(t)) - borders[side].At(t), along = borders[side].At(t, 1);
                    isWithin = isWithin && Norm(off - along * (Dot(off, along) / Dot(along, along))) <= 2.0 * borderFit;
                }
                if (!isWithin) {
                    const std::optional<Vector3> x = exactAt(s);
                    const std::optional<std::array<Vertex, 3>> p = x ? pictureAt(s, *x, at[k][0]) : std::nullopt;
                    if (!p)
                        return std::nullopt;
                    denser.push_back(s);
                    more.push_back(*p);
                }
                denser.push_back(params[k + 1]);
                more.push_back(at[k + 1]);
            }
            if (denser.size() == params.size()) {
                Curve<double, Vertex> picture = c;
                if (!isForward) {
                    std::reverse(picture.poles.begin(), picture.poles.end());
                    std::reverse(picture.knots.begin(), picture.knots.end());
                    for (double &k : picture.knots)
                        k = params.back() + params.front() - k;
                }
                const bool isLoop = picture.poles.front() == picture.poles.back();
                const double u0 = picture.First(), u1 = picture.Last();
                const std::vector<double> u = isLoop ? std::vector<double>{u0, 0.5 * (u0 + u1), u1} : std::vector<double>{u0, u1};
                std::vector<Vertex> nodes;
                for (const double x : u)
                    nodes.push_back(picture.At(x));
                return Spline::FromNodes(picture, u, nodes).front();
            }
            if (denser.size() > mostSpans + 1)
                return std::nullopt;
            params = std::move(denser);
            at = std::move(more);
        }
    }

}
