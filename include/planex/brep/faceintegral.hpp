// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#include <numbers>
#include <variant>
#include <vector>

#include "planex/brep/surfacemap.hpp"
#include "planex/core/config.hpp"
#include "planex/shape/face.hpp"

namespace planex2d {

    struct KronrodRule {
        // the Kronrod nodes from the middle out, their weights, and the Gauss weights of the even ones
        static constexpr std::array<double, 8> node = {0.0, 0.207784955007898467600689403773245, 0.405845151377397166906606412076961,
                                                      0.586087235467691130294144845693013, 0.741531185599394439863864773280788,
                                                      0.864864423359769072789712788640926, 0.949107912342758524526189684047851,
                                                      0.991455371120812639206854697526329};
        static constexpr std::array<double, 8> kronrod = {0.209482141084727828012999174891714, 0.204432940075298892414161999234649,
                                                         0.190350578064785409913256402421014, 0.169004726639267902826583426598550,
                                                         0.140653259715525918745189590510238, 0.104790010322250183839876322541518,
                                                         0.063092092629978553290700663189204, 0.022935322010529224963732008058970};
        static constexpr std::array<double, 4> gauss = {0.417959183673469387755102040816327, 0.381830050505118944950369775488975,
                                                       0.279705391489276667901467771423780, 0.129484966168869693270611432679082};
        static constexpr int maxDepth = 30;
        static constexpr double relative = 1e-12;
        // enough to tell most integrals' signs
        static constexpr double rough = 1e-3;
    };

    // the outer loop counterclockwise; the error to share (1e-12) of size (a bound of |f|) times the domain's box; at a
    // larger share no rule is started at a knot line. measure.cpp
    // keeps an OCC copy until px3 runs on its own B-rep. A cone's (u, v) is polar about its tip and wraps outside the
    // face's sector: integrated along rays from the tip, which stay in it. N values at once (f gives an array, each
    // its own size): an interval halved when any of them misses its error
    template <class F, size_t N = 1>
    class FaceIntegral : private KronrodRule {
        private:
            using Values = std::array<double, N>;
            // an interval's Kronrod points: its middle, then each node's left and right
            static constexpr size_t points = 2 * node.size() - 1;
            using Points = std::array<double, points>;

            // values of f: an f that is only rounding on a face (no rule tells it from a rough one) halves no further
            static constexpr size_t budget = 1 << 20;

            // left: what the two rules still differ by where the budget stopped the halving
            struct Rounded {
                Values value{}, rounding{}, left{};

                void Scale(double w) {
                    for (size_t i = 0; i < N; ++i) {
                        value[i] *= w;
                        rounding[i] *= std::abs(w);
                        left[i] *= std::abs(w);
                    }
                }
            };

            const SurfaceMap &map;
            const F &f;
            const bool isPolar;
            Vertex corner;
            double from = 0.0;
            // the error allowed per unit length across u, and per unit parameter along the loops' edges
            Values acrossTol{}, alongTol{};
            // a B-spline face's knot lines across u and along v, as offsets from the corner: its (u, v) may turn there (a
            // knot's continuity), the rules across and along started on each side
            std::vector<double> uBreaks, vBreaks;
            const bool isCoarse;
            double widest = 0.0;
            size_t evaluations = 0;
            Rounded sum;

            // the knot lines of one direction inside (lo, hi), as offsets from the corner's coordinate from
            static std::vector<double> KnotLines(const std::vector<double> &knots, size_t degree, size_t count, bool isClosed, double scale, double lo,
                                                 double hi, double from) {
                std::vector<double> out;
                const double period = scale * (knots[count] - knots[degree]);
                for (size_t k = isClosed ? degree : degree + 1; k < count; ++k) {
                    const double knot = scale * knots[k];
                    for (double x = isClosed ? knot + period * std::floor((lo - knot) / period) : knot; x < hi; x += period) {
                        if (x > lo)
                            out.push_back(x - from);
                        if (!isClosed)
                            break;
                    }
                }
                std::sort(out.begin(), out.end());
                return out;
            }

            // at the offsets (s, t) of an interval's points, the map evaluated on all of them at once
            std::array<Rounded, points> At(const std::array<Vertex, points> &st) {
                evaluations += points;
                std::vector<Vertex> uv;
                for (const Vertex &q : st)
                    uv.push_back({corner.x + q.x, corner.y + q.y});
                const std::vector<std::tuple<Vector3, Vector3, double>> pna = PointNormalArea(map, uv);
                std::array<Rounded, points> out{};
                for (size_t k = 0; k < points; ++k) {
                    const auto &[p, n, area] = pna[k];
                    if constexpr (N == 1)
                        out[k].value[0] = f(p, n) * area;
                    else {
                        out[k].value = f(p, n);
                        for (double &x : out[k].value)
                            x *= area;
                    }
                    for (size_t i = 0; i < N; ++i)
                        out[k].rounding[i] = 4.0 * std::numeric_limits<double>::epsilon() * std::abs(out[k].value[i]);
                }
                return out;
            }

            // tol: the error allowed per unit length of the interval
            // the two rules differ by up to their values' rounding however short the interval: no halving below it
            // g gives the values at all the interval's points at once
            template <class G>
            void Add(const G &g, double a, double b, const Values &tol, int depth, Rounded &out) {
                const double c = 0.5 * (a + b), h = 0.5 * (b - a);
                Points at{};
                for (size_t i = 0; i < node.size(); ++i) {
                    at[i == 0 ? 0 : 2 * i - 1] = c - h * node[i];
                    if (i > 0)
                        at[2 * i] = c + h * node[i];
                }
                const std::array<Rounded, points> values = g(at);
                Values k{}, gs{}, r{}, l{};
                for (size_t i = 0; i < node.size(); ++i) {
                    const Rounded &x = values[i == 0 ? 0 : 2 * i - 1];
                    const Rounded y = i == 0 ? Rounded{} : values[2 * i];
                    for (size_t j = 0; j < N; ++j) {
                        k[j] += kronrod[i] * (x.value[j] + y.value[j]);
                        r[j] += kronrod[i] * (x.rounding[j] + y.rounding[j]);
                        l[j] += kronrod[i] * (x.left[j] + y.left[j]);
                        if (i % 2 == 0)
                            gs[j] += gauss[i / 2] * (x.value[j] + y.value[j]);
                    }
                }
                Values error{};
                std::array<bool, N> isRough{};
                bool isAnyRough = false;
                for (size_t j = 0; j < N; ++j) {
                    error[j] = std::abs(h * (k[j] - gs[j]));
                    isRough[j] = error[j] > std::max(tol[j] * std::abs(b - a), 2.0 * std::abs(h) * r[j]);
                    isAnyRough = isAnyRough || isRough[j];
                }
                if (isAnyRough && depth < maxDepth && evaluations < budget) {
                    Add(g, a, c, tol, depth + 1, out);
                    Add(g, c, b, tol, depth + 1, out);
                    return;
                }
                for (size_t j = 0; j < N; ++j) {
                    out.value[j] += h * k[j];
                    out.rounding[j] += std::abs(h) * r[j];
                    out.left[j] += std::abs(h) * l[j] + (isRough[j] && evaluations >= budget ? error[j] : 0.0);
                }
            }

            Rounded Across(const Vertex &p) {
                Rounded out;
                if (!isPolar) {
                    const auto g = [&](const Points &s) {
                        std::array<Vertex, points> st;
                        for (size_t k = 0; k < points; ++k)
                            st[k] = {s[k], p.y};
                        return At(st);
                    };
                    double a = 0.0;
                    for (const double b : uBreaks)
                        if (b > a && b < p.x) {
                            Add(g, a, b, acrossTol, 0, out);
                            a = b;
                        }
                    Add(g, a, p.x, acrossTol, 0, out);
                    return out;
                }
                const double r = Norm(p);
                const Vertex q = r > 0.0 ? p * (1.0 / r) : Vertex{0.0, 0.0};
                Add([&](const Points &t) {
                    std::array<Vertex, points> st;
                    for (size_t k = 0; k < points; ++k)
                        st[k] = {q.x * t[k], q.y * t[k]};
                    std::array<Rounded, points> x = At(st);
                    for (size_t k = 0; k < points; ++k)
                        x[k].Scale(t[k]);
                    return x;
                }, from, r, acrossTol, 0, out);
                return out;
            }

            template <class P>
            void Along(const P &point, const std::vector<double> &at, size_t edges) {
                Values tol{};
                for (size_t j = 0; j < N; ++j)
                    tol[j] = alongTol[j] / ((double)edges * std::max(at.back() - at.front(), std::numeric_limits<double>::min()));
                const auto g = [&](const Points &ts) {
                    std::array<Rounded, points> out;
                    for (size_t k = 0; k < points; ++k) {
                        const auto [p, d] = point(ts[k]);
                        out[k] = Across(p);
                        const double r2 = Dot(p, p);
                        out[k].Scale(!isPolar ? d.y : r2 > 0.0 ? Cross(p, d) / r2 : 0.0);
                    }
                    return out;
                };
                for (size_t k = 0; k + 1 < at.size(); ++k)
                    Add(g, at[k], at[k + 1], tol, 0, sum);
            }

            // each span between a spline's knots started on its own, or a sharp turn between two first points passes
            // unseen
            // a line started again where it crosses a knot line along v
            void AlongEdge(const Edge &e, size_t edges) {
                std::visit([&](const auto &c) {
                    using C = std::decay_t<decltype(c)>;
                    if constexpr (std::is_same_v<C, Spline>) {
                        const Curve<double, Vertex> s = c.Segment();
                        std::vector<double> at{s.First()};
                        for (double k : s.knots)
                            if (!isCoarse && k > at.back() && k < s.Last())
                                at.push_back(k);
                        at.push_back(s.Last());
                        Along([&](double t) { return std::pair{s.At(t), s.Derivative(t)}; }, at, edges);
                    } else {
                        if constexpr (std::is_same_v<C, Line>)
                            if (!isPolar && c.End().y == c.Start().y)
                                return;
                        std::vector<double> at{0.0};
                        if constexpr (std::is_same_v<C, Line>)
                            for (const double b : vBreaks)
                                if (const double t = (b - c.Start().y) / (c.End().y - c.Start().y); t > 0.0 && t < 1.0)
                                    at.push_back(t);
                        std::sort(at.begin(), at.end());
                        at.push_back(1.0);
                        const double length = c.Length();
                        Along([&](double t) { return std::pair{c.PointAtFraction(t), c.TangentAtFraction(t) * length}; }, at, edges);
                    }
                }, e);
            }

        public:
            // the loops as offsets from the box's corner (a cone's from its tip), each coordinate rounded once: far from
            // (u, v)'s origin their points carry eps of their size, above the target, and the rule along them halves to
            // maxDepth
            FaceIntegral(const SurfaceMap &map, const Face &domain, const F &f, const Values &size, double share = KronrodRule::relative)
                : map(map), f(f), isPolar(std::holds_alternative<ConeMap>(map)), isCoarse(share > KronrodRule::relative) {
                const BBox box = domain.Box();
                corner = isPolar ? Vertex{0.0, 0.0} : Vertex{box.x0, box.y0};
                from = Norm(Vertex{std::max({box.x0, 0.0, -box.x1}), std::max({box.y0, 0.0, -box.y1})});
                // the polar rule's angle weighs the across integral by 1 / r
                const double far = Norm(Vertex{std::max(std::abs(box.x0), std::abs(box.x1)), std::max(std::abs(box.y0), std::abs(box.y1))});
                for (size_t j = 0; j < N; ++j)
                    acrossTol[j] = share * size[j] * (isPolar ? far : 1.0);
                widest = isPolar ? (far - from) * 2.0 * std::numbers::pi : (box.x1 - box.x0) * (box.y1 - box.y0);
                if (const BSplineMap *m = std::get_if<BSplineMap>(&map); m && !isCoarse) {
                    uBreaks = KnotLines(m->uKnots, m->uDegree, m->UCount(), m->isUClosed, m->uScale, box.x0, box.x1, corner.x);
                    vBreaks = KnotLines(m->vKnots, m->vDegree, m->VCount(), m->isVClosed, m->vScale, box.y0, box.y1, corner.y);
                }
                for (size_t j = 0; j < N; ++j)
                    alongTol[j] = share * size[j] * std::max((box.x1 - box.x0) * (box.y1 - box.y0), std::numeric_limits<double>::min());
                Face local = domain;
                local.Translate(Vertex{-corner.x, -corner.y});
                const WireList loops = local.Loops();
                size_t edges = 0;
                for (const Wire &loop : loops)
                    edges += loop.Edges().size();
                for (const Wire &loop : loops)
                    for (const Edge &e : loop.Edges())
                        AlongEdge(e, edges);
                for (size_t j = 0; j < N && evaluations >= budget; ++j)
                    if (sum.left[j] > 0.0) {
                        const Properties &p = domain.Props();
                        Warning() << "face integral: on face " << (p && p->id ? *p->id : std::string("(no id)")) << " the halving stopped at its budget of "
                                  << budget << " values; the estimate " << sum.value[j] << " may be off by " << sum.left[j];
                    }
            }
            // how far off the value may be: what the rules across and along were each allowed, and what the budget left
            double Open() const {
                double out = 0.0;
                for (size_t j = 0; j < N; ++j)
                    out = std::max(out, alongTol[j] + acrossTol[j] * widest + sum.left[j]);
                return out;
            }
            auto Value() const {
                if constexpr (N == 1)
                    return sum.value[0];
                else
                    return sum.value;
            }
    };

}
