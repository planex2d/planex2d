// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/setbackpatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <optional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace planex2d {

    namespace {

        constexpr size_t degree = 5;

        using Homogeneous = std::array<double, 4>;

        Homogeneous Lifted(const Vector3 &p, double w) { return {p.x * w, p.y * w, p.z * w, w}; }

        Homogeneous Mix(const Homogeneous &a, double s, const Homogeneous &b, double t) {
            return {s * a[0] + t * b[0], s * a[1] + t * b[1], s * a[2] + t * b[2], s * a[3] + t * b[3]};
        }

        // a conic's halves, each scaled to end weights 1
        std::array<std::vector<Homogeneous>, 2> ConicHalvesOf(const std::array<Vector3, 3> &points, double weight) {
            const Homogeneous h0 = Lifted(points[0], 1.0), h1 = Lifted(points[1], weight), h2 = Lifted(points[2], 1.0);
            const Homogeneous a = Mix(h0, 0.5, h1, 0.5), b = Mix(h1, 0.5, h2, 0.5), m = Mix(a, 0.5, b, 0.5);
            std::array<std::vector<Homogeneous>, 2> halves{std::vector<Homogeneous>{h0, a, m}, std::vector<Homogeneous>{m, b, h2}};
            for (std::vector<Homogeneous> &h : halves) {
                const double w0 = h.front()[3], k = std::sqrt(h.back()[3] / w0);
                for (size_t i = 0; i < h.size(); ++i)
                    h[i] = Mix(h[i], std::pow(k, -(double)i) / w0, h[i], 0.0);
            }
            return halves;
        }

        std::vector<Homogeneous> Raised(std::vector<Homogeneous> h) {
            while (h.size() <= degree) {
                const size_t n = h.size() - 1;
                std::vector<Homogeneous> raised{h.front()};
                for (size_t i = 1; i <= n; ++i)
                    raised.push_back(Mix(h[i - 1], (double)i / (double)(n + 1), h[i], 1.0 - (double)i / (double)(n + 1)));
                raised.push_back(h.back());
                h = std::move(raised);
            }
            return h;
        }

        std::array<double, degree + 1> Bernstein(double t) {
            std::array<double, degree + 1> b{};
            for (size_t i = 0; i <= degree; ++i) {
                double c = 1.0;
                for (size_t k = 0; k < i; ++k)
                    c = c * (double)(degree - k) / (double)(k + 1);
                b[i] = c * std::pow(t, (double)i) * std::pow(1.0 - t, (double)(degree - i));
            }
            return b;
        }

        std::array<double, degree + 1> BernsteinSlope(double t) {
            std::array<double, degree + 1> d{};
            for (size_t i = 0; i <= degree; ++i) {
                double c = 1.0;
                for (size_t k = 0; k < i; ++k)
                    c = c * (double)(degree - k) / (double)(k + 1);
                const double a = i == 0 ? 0.0 : (double)i * std::pow(t, (double)i - 1.0) * std::pow(1.0 - t, (double)(degree - i));
                const double b = i == degree ? 0.0 : (double)(degree - i) * std::pow(t, (double)i) * std::pow(1.0 - t, (double)(degree - i) - 1.0);
                d[i] = c * (a - b);
            }
            return d;
        }

        std::vector<double> LeastSquares(std::vector<std::vector<double>> a, std::vector<double> b, size_t n) {
            const size_t m = a.size();
            for (size_t j = 0; j < n; ++j) {
                double norm = 0.0;
                for (size_t i = j; i < m; ++i)
                    norm += a[i][j] * a[i][j];
                norm = std::sqrt(norm);
                if (norm == 0.0)
                    continue;
                const double alpha = a[j][j] > 0.0 ? -norm : norm;
                std::vector<double> v(m - j);
                for (size_t i = j; i < m; ++i)
                    v[i - j] = a[i][j];
                v[0] -= alpha;
                double vv = 0.0;
                for (const double x : v)
                    vv += x * x;
                if (vv == 0.0)
                    continue;
                for (size_t k = j; k < n; ++k) {
                    double s = 0.0;
                    for (size_t i = j; i < m; ++i)
                        s += v[i - j] * a[i][k];
                    s *= 2.0 / vv;
                    for (size_t i = j; i < m; ++i)
                        a[i][k] -= s * v[i - j];
                }
                double s = 0.0;
                for (size_t i = j; i < m; ++i)
                    s += v[i - j] * b[i];
                s *= 2.0 / vv;
                for (size_t i = j; i < m; ++i)
                    b[i] -= s * v[i - j];
            }
            std::vector<double> x(n, 0.0);
            for (size_t j = n; j-- > 0;) {
                double s = b[j];
                for (size_t k = j + 1; k < n; ++k)
                    s -= a[j][k] * x[k];
                x[j] = a[j][j] == 0.0 ? 0.0 : s / a[j][j];
            }
            return x;
        }

        // one half of a border on a curved face: the conic of the face's (u, v), its homogeneous points h (u w, v w, 0, w)
        struct FaceHalf {
            const SurfaceMap *map = nullptr;
            std::vector<Homogeneous> h;

            // the weight and the point times it, with their derivatives along t; the face's unit normal
            struct Place {
                double w = 0.0, w1 = 0.0;
                Vector3 x, p, p1, normal;
            };
            Place At(double t) const {
                const std::array<double, 3> b{(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t}, d{2.0 * t - 2.0, 2.0 - 4.0 * t, 2.0 * t};
                Homogeneous q{}, q1{};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t k = 0; k < 4; ++k) {
                        q[k] += b[i] * h[i][k];
                        q1[k] += d[i] * h[i][k];
                    }
                const Vertex uv{q[0] / q[3], q[1] / q[3]}, uv1{(q1[0] - uv.x * q1[3]) / q[3], (q1[1] - uv.y * q1[3]) / q[3]};
                const Vector3 x = planex2d::ToXYZ(*map, uv);
                const SurfacePartials s = planex2d::Partials(*map, uv);
                return {q[3], q1[3], x, x * q[3], x * q1[3] + (s.u * uv1.x + s.v * uv1.y) * q[3], Normalized(planex2d::Normal(*map, uv))};
            }
            // of degree 5: the weights exact, the points the exact ones at both ends with their first derivatives, between them the
            // nearest over 33 places
            std::vector<Homogeneous> Fitted() const {
                std::vector<Homogeneous> out = Raised(h);
                const Place a = At(0.0), b = At(1.0);
                const double p = (double)degree;
                std::array<Vector3, degree + 1> x{a.p, a.p + a.p1 * (1.0 / p), {}, {}, b.p - b.p1 * (1.0 / p), b.p};
                double aa = 0.0, ab = 0.0, bb = 0.0;
                Vector3 ra, rb;
                for (size_t k = 1; k < 32; ++k) {
                    const double t = 0.5 - 0.5 * std::cos(std::numbers::pi * (double)k / 32.0);
                    const std::array<double, degree + 1> f = Bernstein(t);
                    const Vector3 rest = At(t).p - x[0] * f[0] - x[1] * f[1] - x[4] * f[4] - x[5] * f[5];
                    aa += f[2] * f[2];
                    ab += f[2] * f[3];
                    bb += f[3] * f[3];
                    ra = ra + rest * f[2];
                    rb = rb + rest * f[3];
                }
                const double det = aa * bb - ab * ab;
                x[2] = (ra * bb - rb * ab) * (1.0 / det);
                x[3] = (rb * aa - ra * ab) * (1.0 / det);
                for (size_t i = 0; i <= degree; ++i)
                    out[i] = {x[i].x, x[i].y, x[i].z, out[i][3]};
                return out;
            }
        };

        // count 0: a fixed point; 1 or 2: moved along the tangency rule's directions; 3: free
        struct Spec {
            Vector3 base;
            std::array<Vector3, 3> directions{};
            std::array<size_t, 3> columns{};
            size_t count = 0;
        };

        struct Expression {
            std::array<std::vector<double>, 3> rows;
            std::array<double, 3> constant{};
            double weight = 0.0;
        };

        using Grid = std::array<std::array<double, degree + 1>, degree + 1>;

        struct SpokeJoin {
            double alphaAtBorder = 1.0, alphaAtCentre = 1.0, betaAtCentre = 0.0;
        };

        class PatchSolve {
            public:
                PatchSolve(const std::vector<SetbackBorder> &border, const Vector3 &centre, const Vector3 &normal);
                SetbackPatch Result() const;

            private:
                const std::vector<SetbackBorder> &border;
                Vector3 centre, normal;
                size_t n = 0, unknowns = 0;
                std::vector<std::array<std::vector<Homogeneous>, 2>> halves;
                // per border curve on a curved face its true halves
                std::vector<std::optional<std::array<FaceHalf, 2>>> onFace;
                // per border curve what its halves' weights were scaled by per index (`Weigh`): the first towards its middle, the second from its end
                std::vector<double> first, second;
                std::vector<Vector3> middles, star;
                std::vector<Grid> grids;
                std::vector<SpokeJoin> joins;
                std::vector<std::vector<Spec>> spokes;
                std::vector<std::vector<std::vector<Spec>>> nets;
                std::vector<double> solution;

                Spec Fixed(const Vector3 &p) const { return Spec{p, {}, {}, 0}; }
                Spec Along(const Vector3 &p, const std::vector<Vector3> &directions);
                Spec Free();
                Vector3 Inward(size_t k, const Vector3 &at) const;
                Expression Sum(const std::vector<const Spec *> &specs, const std::array<double, degree + 1> &w, const std::array<double, degree + 1> &c) const;
                Vector3 Solved(const Spec &s) const;
                void Weigh();
                double Star();
                void Join(size_t k);
                void AddTangency(size_t k, std::vector<std::vector<double>> &rows, std::vector<double> &rhs) const;
                BSplineMap OnFace(size_t k) const;
                // the place on piece k's border on a curved face at the piece's own parameter t along it
                FaceHalf::Place PlaceOn(size_t k, double t) const;
                void Solve();
        };

        Spec PatchSolve::Along(const Vector3 &p, const std::vector<Vector3> &directions) {
            Spec s{p, {}, {}, directions.size()};
            for (size_t i = 0; i < directions.size(); ++i) {
                s.directions[i] = directions[i];
                s.columns[i] = unknowns++;
            }
            return s;
        }

        Spec PatchSolve::Free() { return Along({0.0, 0.0, 0.0}, {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}); }

        Vector3 PatchSolve::Inward(size_t k, const Vector3 &at) const {
            const SetbackBorder &c = border[k];
            if (c.isArc)
                return c.normal;
            const Vector3 d = Normalized(Cross(c.normal, c.points[2] - c.points[0]));
            return Dot(d, centre - at) > 0.0 ? d : d * -1.0;
        }

        Expression PatchSolve::Sum(const std::vector<const Spec *> &specs, const std::array<double, degree + 1> &w, const std::array<double, degree + 1> &c) const {
            Expression e;
            for (std::vector<double> &row : e.rows)
                row.assign(unknowns, 0.0);
            for (size_t i = 0; i < specs.size(); ++i) {
                const double f = c[i] * w[i];
                e.weight += f;
                e.constant[0] += f * specs[i]->base.x;
                e.constant[1] += f * specs[i]->base.y;
                e.constant[2] += f * specs[i]->base.z;
                for (size_t d = 0; d < specs[i]->count; ++d) {
                    const Vector3 &dir = specs[i]->directions[d];
                    e.rows[0][specs[i]->columns[d]] += f * dir.x;
                    e.rows[1][specs[i]->columns[d]] += f * dir.y;
                    e.rows[2][specs[i]->columns[d]] += f * dir.z;
                }
            }
            return e;
        }

        Vector3 PatchSolve::Solved(const Spec &s) const {
            Vector3 p = s.base;
            for (size_t d = 0; d < s.count; ++d)
                p = p + s.directions[d] * solution[s.columns[d]];
            return p;
        }

        void PatchSolve::Weigh() {
            const size_t p = degree;
            std::vector<double> ends(n, 1.0);
            first.assign(n, 1.0);
            second.assign(n, 1.0);
            for (size_t k = 0; k < n; ++k) {
                if (border[k].isArc == border[(k + 1) % n].isArc)
                    throw std::invalid_argument("Fillet: a setback corner's border alternates end arcs and face borders");
                if (!border[k].isArc)
                    continue;
                const size_t before = (k + n - 1) % n, after = (k + 1) % n;
                const double a = halves[before][1][p - 1][3], b = halves[after][0][1][3], g = std::sqrt(a * b);
                second[before] = g / a;
                first[after] = g / b;
            }
            for (size_t k = 1; k < n; ++k)
                ends[k] = ends[k - 1] * std::pow(second[k - 1] / first[k], (double)p);
            if (std::abs(ends[n - 1] * std::pow(second[n - 1] / first[0], (double)p) - ends[0]) > 1e-12)
                throw std::logic_error("Fillet: the setback patch's corner weights do not close round the centre");
            std::vector<std::array<double, degree + 1>> spoke(n);
            for (size_t k = 0; k < n; ++k) {
                spoke[k][0] = 1.0;
                for (size_t j = 1; j <= p; ++j)
                    spoke[k][j] = std::sqrt(halves[(k + n - 1) % n][1][p - j][3] * halves[(k + 1) % n][0][j][3]) * std::pow(ends[k], (double)(j - 1) / (double)(p - 1));
            }
            for (size_t k = 0; k < n; ++k) {
                const size_t b = (k + n - 1) % n;
                std::array<double, degree + 1> bottom{}, left{}, right{}, top{};
                for (size_t i = 0; i <= p; ++i) {
                    bottom[i] = halves[k][0][i][3] * std::pow(first[k], (double)i);
                    left[i] = halves[b][1][p - i][3] * std::pow(second[b], (double)i);
                    right[i] = std::pow(first[k], (double)p) * spoke[k][i];
                    top[i] = std::pow(second[b], (double)p) * spoke[b][i];
                }
                if (std::abs(right[p] - top[p]) > 1e-12 * right[p])
                    throw std::logic_error("Fillet: the setback patch's piece " + std::to_string(k) + " has two weights at the centre");
                Grid w{};
                for (size_t i = 0; i <= p; ++i)
                    for (size_t j = 0; j <= p; ++j) {
                        const double u = (double)i / (double)p, v = (double)j / (double)p;
                        const double sides = (1.0 - v) * std::log(bottom[i]) + v * std::log(top[i]) + (1.0 - u) * std::log(left[j]) + u * std::log(right[j]);
                        const double corners = u * (1.0 - v) * std::log(bottom[p]) + (1.0 - u) * v * std::log(left[p]) + u * v * std::log(right[p]);
                        w[i][j] = std::exp(sides - corners);
                    }
                for (size_t i = 0; i <= p; ++i) {
                    if (border[k].isArc)
                        w[i][1] = left[1] * bottom[i];
                    if (border[b].isArc)
                        w[1][i] = bottom[1] * left[i];
                }
                if (std::abs(w[p][1] - right[1]) > 1e-12 * right[1] || std::abs(w[1][p] - top[1]) > 1e-12 * top[1])
                    throw std::logic_error("Fillet: the setback patch's piece " + std::to_string(k) + " breaks the end arc's weight rule at a spoke");
                for (size_t i = 0; i <= p; ++i) {
                    w[i][0] = bottom[i];
                    w[0][i] = left[i];
                    w[p][i] = right[i];
                    w[i][p] = top[i];
                }
                grids.push_back(w);
            }
        }

        // an affine image of a regular star keeps s_{k-1} + s_{k+1} a multiple of s_k: the pieces' twists at the centre
        // stay solvable (the spokes' own directions folded the pieces)
        double PatchSolve::Star() {
            const Vector3 axis = std::abs(normal.z) < 0.9 ? Vector3{0.0, 0.0, 1.0} : Vector3{1.0, 0.0, 0.0};
            const Vector3 ex = Normalized(Cross(normal, axis)), ey = Cross(normal, ex);
            std::vector<double> angles;
            for (const Vector3 &m : middles)
                angles.push_back(std::atan2(Dot(m - centre, ey), Dot(m - centre, ex)));
            const double step = 2.0 * std::numbers::pi / (double)n, turn = 2.0 * std::numbers::pi;
            const double sign = std::fmod(angles[1] - angles[0] + 2.0 * turn, turn) > 0.5 * turn ? -1.0 : 1.0;
            std::array<double, 4> map{};
            double length = 0.0;
            for (size_t k = 0; k < n; ++k) {
                const double c = std::cos(sign * (double)k * step), s = std::sin(sign * (double)k * step);
                map[0] += std::cos(angles[k]) * c;
                map[1] += std::cos(angles[k]) * s;
                map[2] += std::sin(angles[k]) * c;
                map[3] += std::sin(angles[k]) * s;
                length += Norm(middles[k] - centre);
            }
            for (double &a : map)
                a *= 2.0 / (double)n;
            for (size_t k = 0; k < n; ++k) {
                const double c = std::cos(sign * (double)k * step), s = std::sin(sign * (double)k * step);
                star.push_back(ex * (map[0] * c + map[1] * s) + ey * (map[2] * c + map[3] * s));
            }
            return length / (double)(n * degree);
        }

        void PatchSolve::Join(size_t k) {
            const size_t p = degree, after = (k + 1) % n;
            const Grid &a = grids[k], &b = grids[after];
            const auto pointOf = [](const Homogeneous &h) { return Vector3{h[0], h[1], h[2]} * (1.0 / h[3]); };
            const Vector3 u = (pointOf(halves[k][0][p]) - pointOf(halves[k][0][p - 1])) * (a[p - 1][0] / a[p][0]);
            const Vector3 v = (pointOf(halves[k][1][0]) - pointOf(halves[k][1][1])) * (b[0][p - 1] / b[0][p]);
            const auto ratio = [&](size_t s) { return grids[s][p][p - 1] / grids[s][p][p]; };
            const Vector3 x = star[(k + n - 1) % n] * ratio((k + n - 1) % n), y = star[after] * ratio(after), z = star[k] * ratio(k);
            const double yy = Dot(y, y), yz = Dot(y, z), zz = Dot(z, z), xy = Dot(x, y), xz = Dot(x, z), det = yy * zz - yz * yz;
            SpokeJoin join;
            join.alphaAtBorder = -Dot(u, v) / Dot(v, v);
            join.alphaAtCentre = (-xy * zz + xz * yz) / det;
            join.betaAtCentre = (xz * yy - xy * yz) / det;
            if (!(join.alphaAtBorder > 0.0) || !(join.alphaAtCentre > 0.0))
                throw std::invalid_argument("Fillet: the setback patch's spoke " + std::to_string(k) + " has no join with its pieces on either side");
            joins.push_back(join);
        }

        PatchSolve::PatchSolve(const std::vector<SetbackBorder> &border, const Vector3 &centre, const Vector3 &normal)
            : border(border), centre(centre), normal(Normalized(normal)), n(border.size()) {
            const size_t p = degree;
            for (const SetbackBorder &c : border) {
                if (!c.face) {
                    const std::array<std::vector<Homogeneous>, 2> h = ConicHalvesOf(c.points, c.weight);
                    halves.push_back({Raised(h[0]), Raised(h[1])});
                    onFace.push_back(std::nullopt);
                    continue;
                }
                std::array<std::vector<Homogeneous>, 2> h = ConicHalvesOf({Vector3{c.uv[0].x, c.uv[0].y, 0.0}, Vector3{c.uv[1].x, c.uv[1].y, 0.0}, Vector3{c.uv[2].x, c.uv[2].y, 0.0}},
                                                                        c.weight);
                onFace.push_back(std::array<FaceHalf, 2>{FaceHalf{c.face.get(), std::move(h[0])}, FaceHalf{c.face.get(), std::move(h[1])}});
                halves.push_back({(*onFace.back())[0].Fitted(), (*onFace.back())[1].Fitted()});
            }
            Weigh();
            for (const auto &h : halves)
                middles.push_back(Vector3{h[0][p][0], h[0][p][1], h[0][p][2]} * (1.0 / h[0][p][3]));
            const double length = Star();
            for (size_t k = 0; k < n; ++k)
                Join(k);
            for (size_t k = 0; k < n; ++k) {
                const Vector3 &m = middles[k];
                const Vector3 d = Inward(k, m);
                std::vector<Spec> s{Fixed(m), border[k].isArc ? Along(m, {d}) : Along(m, {d, Cross(border[k].normal, d)})};
                for (size_t j = 2; j + 1 < p; ++j)
                    s.push_back(Free());
                s.push_back(Fixed(centre + star[k] * length));
                s.push_back(Fixed(centre));
                spokes.push_back(std::move(s));
            }
            for (size_t k = 0; k < n; ++k) {
                const size_t b = (k + n - 1) % n;
                std::vector<std::vector<Spec>> net(p + 1, std::vector<Spec>(p + 1));
                std::vector<Vector3> A, B;
                for (size_t i = 0; i <= p; ++i) {
                    const Homogeneous &a = halves[k][0][i], &c = halves[b][1][p - i];
                    A.push_back(Vector3{a[0], a[1], a[2]} * (1.0 / a[3]));
                    B.push_back(Vector3{c[0], c[1], c[2]} * (1.0 / c[3]));
                }
                for (size_t i = 0; i <= p; ++i) {
                    net[i][0] = Fixed(A[i]);
                    net[0][i] = Fixed(B[i]);
                    net[p][i] = spokes[k][i];
                    net[i][p] = spokes[b][i];
                }
                net[1][1] = border[k].isArc ? Along(A[1], {border[k].normal}) : Along(B[1], {border[b].normal});
                for (size_t i = 2; i < p; ++i) {
                    const Vector3 da = Inward(k, A[i]), db = Inward(b, B[i]);
                    net[i][1] = border[k].isArc ? Along(A[i], {da}) : onFace[k] ? Free() : Along(A[i], {da, Cross(border[k].normal, da)});
                    net[1][i] = border[b].isArc ? Along(B[i], {db}) : onFace[b] ? Free() : Along(B[i], {db, Cross(border[b].normal, db)});
                }
                for (size_t i = 2; i < p; ++i)
                    for (size_t j = 2; j < p; ++j)
                        net[i][j] = Free();
                nets.push_back(std::move(net));
            }
            Solve();
        }

        void PatchSolve::Solve() {
            const size_t p = degree;
            std::vector<std::vector<double>> rows;
            std::vector<double> rhs;
            for (size_t k = 0; k < n; ++k) {
                const size_t after = (k + 1) % n;
                const std::vector<std::vector<Spec>> &a = nets[k], &b = nets[after];
                // 25 points along the spoke, its two ends left out (there the join holds by the border and the star)
                for (size_t sample = 0; sample < 25; ++sample) {
                    const double t = 0.02 + 0.96 * (double)sample / 24.0;
                    const std::array<double, degree + 1> bt = Bernstein(t), dt = BernsteinSlope(t);
                    std::vector<const Spec *> colP, colQ, rowP, rowQ;
                    std::array<double, degree + 1> wP{}, wQ{}, vP{}, vQ{};
                    for (size_t j = 0; j <= p; ++j) {
                        colP.push_back(&a[p][j]);
                        colQ.push_back(&a[p - 1][j]);
                        rowP.push_back(&b[j][p]);
                        rowQ.push_back(&b[j][p - 1]);
                        wP[j] = grids[k][p][j];
                        wQ[j] = grids[k][p - 1][j];
                        vP[j] = grids[after][j][p];
                        vQ[j] = grids[after][j][p - 1];
                    }
                    const Expression hp = Sum(colP, wP, bt), hq = Sum(colQ, wQ, bt), ha = Sum(colP, wP, dt);
                    const Expression gp = Sum(rowP, vP, bt), gq = Sum(rowQ, vQ, bt);
                    const double alpha = ((1.0 - t) * joins[k].alphaAtBorder + t * joins[k].alphaAtCentre) * hp.weight / gp.weight;
                    const double beta = joins[k].betaAtCentre * t;
                    const double hcW = (double)p * (hp.weight - hq.weight), gcW = (double)p * (gp.weight - gq.weight);
                    const double gamma = (alpha * gcW + hcW - beta * ha.weight) / hp.weight;
                    for (size_t x = 0; x < 3; ++x) {
                        std::vector<double> row(unknowns);
                        for (size_t c = 0; c < unknowns; ++c)
                            row[c] = alpha * (double)p * (gp.rows[x][c] - gq.rows[x][c]) + (double)p * (hp.rows[x][c] - hq.rows[x][c]) - beta * ha.rows[x][c] - gamma * hp.rows[x][c];
                        const double constant = alpha * (double)p * (gp.constant[x] - gq.constant[x]) + (double)p * (hp.constant[x] - hq.constant[x]) - beta * ha.constant[x] - gamma * hp.constant[x];
                        rows.push_back(std::move(row));
                        rhs.push_back(-constant);
                    }
                }
            }
            for (size_t k = 0; k < n; ++k)
                AddTangency(k, rows, rhs);
            // fairness: the second differences' weight against the joins (lower lets skewed corners fold); ridge: fixes an
            // unknown no row holds
            constexpr double fairness = 1e-4, ridge = 1e-10;
            for (const std::vector<std::vector<Spec>> &net : nets)
                for (size_t i = 0; i <= p; ++i)
                    for (size_t j = 0; j <= p; ++j)
                        for (const std::array<size_t, 2> &d : {std::array<size_t, 2>{1, 0}, std::array<size_t, 2>{0, 1}}) {
                            if (!((d[0] == 1 && i > 0 && i < p) || (d[1] == 1 && j > 0 && j < p)))
                                continue;
                            const Expression e = Sum({&net[i - d[0]][j - d[1]], &net[i][j], &net[i + d[0]][j + d[1]]}, {1.0, 1.0, 1.0}, {1.0, -2.0, 1.0});
                            for (size_t x = 0; x < 3; ++x) {
                                std::vector<double> row(e.rows[x]);
                                for (double &v : row)
                                    v *= fairness;
                                rows.push_back(std::move(row));
                                rhs.push_back(-fairness * e.constant[x]);
                            }
                        }
            for (size_t c = 0; c < unknowns; ++c) {
                std::vector<double> row(unknowns, 0.0);
                row[c] = ridge;
                rows.push_back(std::move(row));
                rhs.push_back(0.0);
            }
            solution = LeastSquares(std::move(rows), std::move(rhs), unknowns);
        }

        // weights scaled by f^i move the parameter: t reads as f t / (1 - t + f t)
        FaceHalf::Place PatchSolve::PlaceOn(size_t k, double t) const {
            const size_t b = (k + n - 1) % n;
            const double f = onFace[k] ? first[k] : second[b], x = f * t / (1.0 - t + f * t);
            return onFace[k] ? (*onFace[k])[0].At(x) : (*onFace[b])[1].At(1.0 - x);
        }

        // piece k's border on a curved face, at 25 places: the derivative across it square to the face's normal. The second
        // row q with its weights w1 and the border's point x: (sum of w1 q - x times the sum of w1) . normal = 0
        void PatchSolve::AddTangency(size_t k, std::vector<std::vector<double>> &rows, std::vector<double> &rhs) const {
            const size_t p = degree, b = (k + n - 1) % n;
            if (!onFace[k] && !onFace[b])
                return;
            const bool isFirst = onFace[k].has_value();
            std::vector<const Spec *> next;
            std::array<double, degree + 1> w{};
            for (size_t i = 0; i <= p; ++i) {
                next.push_back(isFirst ? &nets[k][i][1] : &nets[k][1][i]);
                w[i] = isFirst ? grids[k][i][1] : grids[k][1][i];
            }
            // against the joins' rows of the spokes: what is left of it here is put right by moving the row beside the border, which the arc and
            // the spoke at its ends feel
            constexpr double tangency = 10.0;
            for (size_t sample = 0; sample < 25; ++sample) {
                const double t = 0.02 + 0.96 * (double)sample / 24.0;
                const FaceHalf::Place at = PlaceOn(k, t);
                const Expression e = Sum(next, w, Bernstein(t));
                std::vector<double> row(unknowns);
                for (size_t c = 0; c < unknowns; ++c)
                    row[c] = tangency * (e.rows[0][c] * at.normal.x + e.rows[1][c] * at.normal.y + e.rows[2][c] * at.normal.z);
                rows.push_back(std::move(row));
                rhs.push_back(tangency * (e.weight * Dot(at.x, at.normal) - (e.constant[0] * at.normal.x + e.constant[1] * at.normal.y + e.constant[2] * at.normal.z)));
            }
        }

        // piece k with its border put on the curved face: spans along the border doubled until it lies on the face's conic within
        // borderFit. Of the rows across it only the first two change, the border's own and the next, by what the border moves and
        // by what is left of the derivative across it along the face's normal: at both ends of the border these vanish with it, so
        // the arc and the spoke there keep their tangent planes
        BSplineMap PatchSolve::OnFace(size_t k) const {
            constexpr double borderFit = 1e-8;
            const size_t p = degree;
            const bool isFirst = onFace[k].has_value();
            // [across][along]
            std::vector<std::vector<Homogeneous>> net(p + 1, std::vector<Homogeneous>(p + 1));
            for (size_t c = 0; c <= p; ++c)
                for (size_t a = 0; a <= p; ++a)
                    net[c][a] = isFirst ? Lifted(Solved(nets[k][a][c]), grids[k][a][c]) : Lifted(Solved(nets[k][c][a]), grids[k][c][a]);
            const auto valueOf = [&](const std::vector<Homogeneous> &row, double t) {
                const std::array<double, degree + 1> f = Bernstein(t);
                Homogeneous out{};
                for (size_t i = 0; i <= p; ++i)
                    for (size_t x = 0; x < 4; ++x)
                        out[x] += f[i] * row[i][x];
                return out;
            };
            // a row's polynomial on [s0, s1]: the blossoms by de Casteljau
            const auto between = [&](const std::vector<Homogeneous> &row, double s0, double s1) {
                std::vector<Homogeneous> out;
                for (size_t i = 0; i <= p; ++i) {
                    std::vector<Homogeneous> q = row;
                    for (size_t r = 0; r < p; ++r)
                        for (size_t j = 0; j + r + 1 <= p; ++j)
                            q[j] = Mix(q[j], 1.0 - (r < i ? s1 : s0), q[j + 1], r < i ? s1 : s0);
                    out.push_back(q[0]);
                }
                return out;
            };
            std::vector<std::vector<double>> through;
            for (size_t i = 0; i <= p; ++i) {
                const std::array<double, degree + 1> f = Bernstein((double)i / (double)p);
                through.emplace_back(f.begin(), f.end());
            }
            const auto interpolated = [&](const std::vector<Vector3> &values) {
                std::array<std::vector<double>, 3> x;
                for (size_t d = 0; d < 3; ++d) {
                    std::vector<double> rhs;
                    for (const Vector3 &v : values)
                        rhs.push_back(d == 0 ? v.x : d == 1 ? v.y : v.z);
                    x[d] = LeastSquares(through, rhs, p + 1);
                }
                std::vector<Vector3> out;
                for (size_t i = 0; i <= p; ++i)
                    out.push_back({x[0][i], x[1][i], x[2][i]});
                return out;
            };
            for (size_t spans = 1; spans <= 64; spans *= 2) {
                std::vector<std::vector<Homogeneous>> rows(p + 1);
                bool isWithin = true;
                for (size_t s = 0; s < spans; ++s) {
                    const double s0 = (double)s / (double)spans, s1 = (double)(s + 1) / (double)spans;
                    std::vector<std::vector<Homogeneous>> piece;
                    for (const std::vector<Homogeneous> &row : net)
                        piece.push_back(between(row, s0, s1));
                    std::vector<Vector3> border, turn;
                    for (size_t i = 0; i <= p; ++i) {
                        const double t = (double)i / (double)p;
                        const FaceHalf::Place at = PlaceOn(k, s0 + (s1 - s0) * t);
                        const Homogeneous r0 = valueOf(piece[0], t), r1 = valueOf(piece[1], t);
                        const Vector3 across = Vector3{r1[0] - r0[0], r1[1] - r0[1], r1[2] - r0[2]} - at.x * (r1[3] - r0[3]);
                        border.push_back(at.x * r0[3]);
                        turn.push_back(at.x * r0[3] - Vector3{r0[0], r0[1], r0[2]} - at.normal * Dot(across, at.normal));
                    }
                    const std::vector<Vector3> own = interpolated(border), moved = interpolated(turn);
                    for (size_t i = 0; i <= p; ++i) {
                        piece[0][i] = {own[i].x, own[i].y, own[i].z, piece[0][i][3]};
                        piece[1][i] = {piece[1][i][0] + moved[i].x, piece[1][i][1] + moved[i].y, piece[1][i][2] + moved[i].z, piece[1][i][3]};
                    }
                    for (size_t i = 0; i < 2 * p; ++i) {
                        const double t = ((double)i + 0.5) / (double)(2 * p);
                        const Homogeneous r = valueOf(piece[0], t);
                        isWithin = isWithin && Norm(Vector3{r[0], r[1], r[2]} * (1.0 / r[3]) - PlaceOn(k, s0 + (s1 - s0) * t).x) <= borderFit;
                    }
                    for (size_t c = 0; c <= p; ++c)
                        rows[c].insert(rows[c].end(), piece[c].begin() + (s == 0 ? 0 : 1), piece[c].end());
                }
                if (!isWithin)
                    continue;
                std::vector<double> along(p + 1, 0.0), across(p + 1, 0.0);
                for (size_t s = 1; s < spans; ++s)
                    along.insert(along.end(), p, (double)s / (double)spans);
                along.insert(along.end(), p + 1, 1.0);
                across.insert(across.end(), p + 1, 1.0);
                std::vector<Vector3> poles;
                std::vector<double> w;
                const size_t count = rows[0].size();
                for (size_t i = 0; i < (isFirst ? count : p + 1); ++i)
                    for (size_t j = 0; j < (isFirst ? p + 1 : count); ++j) {
                        const Homogeneous &h = isFirst ? rows[j][i] : rows[i][j];
                        poles.push_back(Vector3{h[0], h[1], h[2]} * (1.0 / h[3]));
                        w.push_back(h[3]);
                    }
                return isFirst ? BSplineMap(p, p, along, across, std::move(poles), std::move(w), false, false) : BSplineMap(p, p, across, along, std::move(poles), std::move(w), false, false);
            }
            throw std::invalid_argument("Fillet: a setback corner's border on a curved face is not fitted within its tolerance in 64 spans");
        }

        SetbackPatch PatchSolve::Result() const {
            const size_t p = degree;
            SetbackPatch out{{}, middles, centre};
            std::vector<double> knots(p + 1, 0.0);
            knots.insert(knots.end(), p + 1, 1.0);
            for (size_t k = 0; k < n; ++k) {
                if (onFace[k] || onFace[(k + n - 1) % n]) {
                    out.pieces.push_back(OnFace(k));
                    continue;
                }
                std::vector<Vector3> poles;
                std::vector<double> w;
                for (size_t i = 0; i <= p; ++i)
                    for (size_t j = 0; j <= p; ++j) {
                        poles.push_back(Solved(nets[k][i][j]));
                        w.push_back(grids[k][i][j]);
                    }
                out.pieces.emplace_back(p, p, knots, knots, std::move(poles), std::move(w), false, false);
            }
            return out;
        }

    }

    Vector3 SetbackBorder::PointAt(double t) const {
        const double a = (1.0 - t) * (1.0 - t), b = 2.0 * t * (1.0 - t) * weight, c = t * t;
        if (face)
            return ToXYZ(*face, (uv[0] * a + uv[1] * b + uv[2] * c) * (1.0 / (a + b + c)));
        return (points[0] * a + points[1] * b + points[2] * c) * (1.0 / (a + b + c));
    }

    SetbackPatch SetbackPatchOf(const std::vector<SetbackBorder> &border, const Vector3 &centre, const Vector3 &normal) {
        if (border.size() < 4 || border.size() % 2 != 0)
            throw std::invalid_argument("Fillet: a setback corner's border alternates end arcs and face borders: " + std::to_string(border.size()) + " curves");
        SetbackPatch patch = PatchSolve(border, centre, normal).Result();
        // the seams between the pieces within 1e-4 rad
        constexpr double seamAngle = 1e-4;
        const size_t n = patch.pieces.size();
        for (size_t k = 0; k < n; ++k) {
            const BSplineMap &a = patch.pieces[k], &b = patch.pieces[(k + 1) % n];
            for (int i = 0; i <= 40; ++i) {
                const double t = std::min(i / 40.0, 0.999);
                const double angle = std::asin(std::min(1.0, Norm(Cross(a.Normal({a.uScale, t * a.vScale}), b.Normal({t * b.uScale, b.vScale})))));
                if (!(angle <= seamAngle))
                    throw std::invalid_argument("Fillet: the setback corner's patch would meet itself at " + NumberText(angle) + " rad across a spoke, more than the " +
                                                NumberText(seamAngle) + " allowed: a corner this skewed is not built yet");
            }
        }
        // on a curved face the pieces' tangent planes along the face and along the end arcs beside it are fitted: within the
        // same angle (an arc's fillet face has its plane's normal in its tangent plane)
        for (size_t k = 0; k < n; ++k) {
            const size_t b = (k + n - 1) % n;
            const SetbackBorder &onFace = border[k].face ? border[k] : border[b], &arc = border[k].face ? border[b] : border[k];
            if (!onFace.face)
                continue;
            const BSplineMap &piece = patch.pieces[k];
            const bool isFirst = border[k].face != nullptr;
            for (int i = 0; i <= 40; ++i) {
                const double t = i / 40.0;
                const Vertex alongFace = isFirst ? Vertex{t * piece.uScale, 0.0} : Vertex{0.0, t * piece.vScale}, alongArc = isFirst ? Vertex{0.0, t * piece.vScale} : Vertex{t * piece.uScale, 0.0};
                const Vector3 normal = Normal(*onFace.face, ToUV(*onFace.face, piece.ToXYZ(alongFace)));
                const double angle = std::max(std::asin(std::min(1.0, Norm(Cross(Normalized(piece.Normal(alongFace)), Normalized(normal))))),
                                              std::asin(std::min(1.0, std::abs(Dot(Normalized(piece.Normal(alongArc)), Normalized(arc.normal))))));
                if (!(angle <= seamAngle))
                    throw std::invalid_argument("Fillet: the setback corner's patch would meet its curved neighbour at " + NumberText(angle) + " rad, more than the " +
                                                NumberText(seamAngle) + " allowed: not built yet");
            }
        }
        return patch;
    }

}
