// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/offsetmap.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/freecurves.hpp"
#include "planex/brep/ssi/chebyshev2.hpp"
#include "planex/core/timer.hpp"
#include "planex/shape/measure.hpp"

namespace planex2d {

    namespace {

        constexpr size_t jetOrder = 3;
        constexpr double factorial[] = {1.0, 1.0, 2.0, 6.0, 24.0};

        // a truncated Taylor polynomial in (U, V) about a point: c[k][l] the coefficient of dU^k dV^l, k + l up to jetOrder
        template <class T>
        struct Jet {
            std::array<std::array<T, jetOrder + 1>, jetOrder + 1> c{};
        };

        template <class A, class B, class Op>
        auto Product(const Jet<A> &a, const Jet<B> &b, Op op) {
            Jet<decltype(op(a.c[0][0], b.c[0][0]))> out;
            for (size_t k = 0; k <= jetOrder; ++k)
                for (size_t l = 0; k + l <= jetOrder; ++l)
                    for (size_t i = 0; i <= k; ++i)
                        for (size_t j = 0; j <= l; ++j)
                            out.c[k][l] = out.c[k][l] + op(a.c[i][j], b.c[k - i][l - j]);
            return out;
        }

        // S's Taylor polynomial shifted by (du, dv) derivatives along U and V, from the base's partials up to order 4
        Jet<Vector3> JetOf(const BSplineMap::Derivatives &d, size_t du, size_t dv) {
            Jet<Vector3> out;
            for (size_t k = 0; k <= jetOrder; ++k)
                for (size_t l = 0; k + l <= jetOrder; ++l)
                    if (k + du + l + dv <= 4)
                        out.c[k][l] = d[k + du][l + dv] * (1.0 / (factorial[k] * factorial[l]));
            return out;
        }

        // S + distance n with n = N / |N|, N = u x v (S_U x S_V, or each over its distance from a pole row): 1 / |N| as
        // (q0 + h)^(-1/2), q = N.N, by its series to h^3
        Jet<Vector3> MovedJet(const BSplineMap::Derivatives &d, const Jet<Vector3> &u, const Jet<Vector3> &v, double distance) {
            const Jet<Vector3> n = Product(u, v, [](const Vector3 &a, const Vector3 &b) { return Cross(a, b); });
            Jet<double> h = Product(n, n, [](const Vector3 &a, const Vector3 &b) { return Dot(a, b); });
            const double q0 = h.c[0][0], f0 = 1.0 / std::sqrt(q0);
            h.c[0][0] = 0.0;
            const auto times = [](const Jet<double> &a, const Jet<double> &b) { return Product(a, b, [](double x, double y) { return x * y; }); };
            const Jet<double> h2 = times(h, h), h3 = times(h2, h);
            const std::array<double, 4> f{f0, -0.5 * f0 / q0, 0.375 * f0 / (q0 * q0), -0.3125 * f0 / (q0 * q0 * q0)};
            Jet<double> g;
            for (size_t k = 0; k <= jetOrder; ++k)
                for (size_t l = 0; k + l <= jetOrder; ++l)
                    g.c[k][l] = f[1] * h.c[k][l] + f[2] * h2.c[k][l] + f[3] * h3.c[k][l];
            g.c[0][0] = f0;
            Jet<Vector3> out = Product(g, n, [](double x, const Vector3 &v) { return v * x; });
            const Jet<Vector3> s = JetOf(d, 0, 0);
            for (size_t k = 0; k <= jetOrder; ++k)
                for (size_t l = 0; k + l <= jetOrder; ++l)
                    out.c[k][l] = s.c[k][l] + out.c[k][l] * distance;
            return out;
        }

        // with a = w^2 S_U, b = w^2 S_V, N~ = w^3 S_U x S_V and l, m, v = w S_UU.N~, w S_UV.N~, w S_VV.N~ (polynomials of
        // the patch: w^3 S_U x S_V = w P_U x P_V - w_U P x P_V - w_V P_U x P, w^4 S_UU.(S_U x S_V) the determinant of the
        // homogeneous P, P_U, P_V, P_UU): Q = |N~|^2, alpha = d w (b.b l + a.a v - 2 a.b m), beta = d^2 w^4 (l v - m^2), each
        // w^k times its unweighted form (Q w^6, alpha w^9, beta w^12). The principal factors x = 1 - d k1 and y = 1 - d k2
        // then have x + y = 2 - A and x y = 1 - A + B with A = alpha / |N~|^3 and B = beta / |N~|^4: the move is free of a
        // cusp where both are positive
        std::array<double, 3> CuspFormsOf(const BSplineMap::Derivatives &s, double w, double d) {
            const double w2 = w * w;
            const Vector3 a = s[1][0] * w2, b = s[0][1] * w2, n = Cross(s[1][0], s[0][1]) * (w2 * w);
            const double l = Dot(s[2][0], n) * w, m = Dot(s[1][1], n) * w, v = Dot(s[0][2], n) * w;
            return {Dot(n, n), d * w * (Dot(b, b) * l + Dot(a, a) * v - 2.0 * Dot(a, b) * m), d * d * w2 * w2 * (l * v - m * m)};
        }

        std::array<double, 3> CuspFormsAt(const BSplineMap &base, const BSplineMap::Patch &patch, double U, double V, double d) {
            const auto [s, w] = base.DerivativesOn(patch, U, V, 2);
            return CuspFormsOf(s, w, d);
        }

        // `CuspFormsAt`'s roundings: each form a sum of products of the S_kl and w (Q 10 factors, alpha 14, beta 18), each
        // known within r of its size (`RoundingOn`), so within (factors r + its operations eps) of the sum of the terms'
        // sizes; operations along a term: Q 11, alpha and beta 24 at most
        std::array<double, 3> CuspRoundingsAt(const BSplineMap &base, const BSplineMap::Patch &patch, double U, double V, double d) {
            const BSplineMap::Rounding b = base.RoundingOn(patch, U, V, 2);
            const double eps = std::numeric_limits<double>::epsilon(), r = b.relative, w = b.weight, w3 = w * w * w;
            const auto &s = b.size;
            const double n = w3 * s[1][0] * s[0][1], w6 = w3 * w3;
            return {n * n * (10.0 * r + 11.0 * eps),
                    std::abs(d) * w6 * n * (s[0][1] * s[0][1] * s[2][0] + s[1][0] * s[1][0] * s[0][2] + 2.0 * s[1][0] * s[0][1] * s[1][1]) * (14.0 * r + 24.0 * eps),
                    d * d * w6 * n * n * (s[2][0] * s[0][2] + s[1][1] * s[1][1]) * (18.0 * r + 24.0 * eps)};
        }

        // the degrees of Q, alpha and beta along one direction of degree p (weighted: the weight's degree p again); the
        // same sums along either direction (a and b, S_UU and S_VV trade places)
        std::array<size_t, 3> CuspDegrees(size_t p, bool isRational) {
            const long own = (long)p, pw = isRational ? own : 0;
            const auto at0 = [](long x) { return std::max(x, 0L); };
            const long a = own - 1 + pw, b = own + pw, n = 2 * own - 1 + pw;
            const long l = at0(own - 2) + n, m = at0(own - 1) + n, v = own + n;
            const long alpha = std::max({2 * b + l, 2 * a + v, a + b + m}) + pw, beta = std::max(l + v, 2 * m) + 4 * pw;
            return {(size_t)std::max(2 * n, 1L), (size_t)std::max(alpha, 1L), (size_t)std::max(beta, 1L)};
        }

        struct Cell {
            const BSplineMap::Patch *patch = nullptr;
            double U0 = 0.0, U1 = 0.0, V0 = 0.0, V1 = 0.0;
            // the domain's picture of the box: its (U, V) plus these
            double uShift = 0.0, vShift = 0.0;
        };

        // on a box of a patch the move's factors x = 1 - d k1, y = 1 - d k2 as polynomial conditions in (U, V, lambda),
        // lambda = 1 / |N~| within its range from Q's (none where Q's range reaches 0: a box too large to tell, or the
        // normal vanishing). With x + y = 2 - A, x y = 1 - A + B, A = alpha lambda^3, B = beta lambda^4 and lambda^2 Q = 1,
        // Q^2 times x + y and x y are a Q^2 + b alpha Q lambda + c beta: of degree 1 in lambda, their
        // forms Q's, alpha's and beta's composed. A condition not proven names the direction its form varies most along
        // (lambda's term along Q's), the one to halve the box in
        struct CuspForms {
            ssi::Bounded qq, alphaQ, beta;
            std::optional<std::array<double, 2>> lambda;
            double qAlongU = 0.0, qAlongV = 0.0;

            CuspForms(const ssi::Bounded &q, const ssi::Bounded &alpha, ssi::Bounded beta)
                : qq(q.Product(q)), alphaQ(alpha.Product(q)), beta(std::move(beta)), qAlongU(q.f.MassAlongS()), qAlongV(q.f.MassAlongX()) {
                const double eps = std::numeric_limits<double>::epsilon();
                if (const ssi::Range r = q.Values(); r.lo > 0.0)
                    lambda = std::array<double, 2>{(1.0 - 4.0 * eps) / std::sqrt(r.hi), (1.0 + 4.0 * eps) / std::sqrt(r.lo)};
            }

            // a Q^2 + b alpha Q lambda + c beta > 0 over the box and lambda's range: lambda = m + r t, t in [-1, 1] a third
            // variable of the form, its T_1 term the alpha Q one times b r. None where proven, else whether to halve along U
            std::optional<bool> Unproven(double a, double b, double c) const {
                const double eps = std::numeric_limits<double>::epsilon();
                const double m = 0.5 * ((*lambda)[0] + (*lambda)[1]), r = 0.5 * ((*lambda)[1] - (*lambda)[0]) * (1.0 + 4.0 * eps);
                const ssi::Bounded none{ssi::Chebyshev2(1, 1), ssi::Chebyshev2(1, 1)};
                const ssi::Bounded f = none.Plus(qq, a, 4.0 * eps * std::abs(a)).Plus(alphaQ, b * m, 4.0 * eps * std::abs(b * m)).Plus(beta, c, 4.0 * eps * std::abs(c));
                const double across = std::abs(b) * r * (alphaQ.f.Mass() + alphaQ.r.Mass()) * (1.0 + 4.0 * eps);
                if (f.Values().lo - across > 0.0)
                    return std::nullopt;
                const double share = qAlongU + qAlongV > 0.0 ? qAlongU / (qAlongU + qAlongV) : 0.5;
                return f.f.MassAlongS() + across * share >= f.f.MassAlongX() + across * (1.0 - share);
            }
            // x + y > 0 and x y > 0
            std::optional<bool> UnprovenFree() const {
                const std::optional<bool> sum = Unproven(2.0, -1.0, 0.0);
                return sum ? sum : Unproven(1.0, -1.0, 1.0);
            }
        };

        // `CuspFormsAt`'s three forms on the box in Chebyshev form, each read from its values at the tensor of Chebyshev
        // points of its own degrees (exact for them) with their roundings (`Bounded::FromValues`; a larger grid carries more
        // rounding). The points of the largest degrees first, the derivatives in lanes; a form whose degrees divide those
        // takes its values there (the extreme points of degree d lie among those of degree k d), else its own points
        CuspForms CuspFormsOn(const BSplineMap &base, const Cell &b, double d) {
            static const Timer timer("planex brep offset stretch forms");
            Region timed(timer);
            const bool isRational = !base.weights.empty();
            const std::array<size_t, 3> du = CuspDegrees(base.uDegree, isRational), dv = CuspDegrees(base.vDegree, isRational);
            const auto grid = [&](size_t mu, size_t mv) {
                std::vector<Vertex> at;
                for (size_t i = 0; i <= mu; ++i)
                    for (size_t j = 0; j <= mv; ++j)
                        at.push_back({ssi::Node(b.U0, b.U1, i, mu), ssi::Node(b.V0, b.V1, j, mv)});
                const std::vector<std::pair<BSplineMap::Derivatives, double>> derivatives = base.DerivativesOn(*b.patch, at, 2);
                std::vector<std::array<double, 6>> out;
                for (size_t k = 0; k < at.size(); ++k) {
                    const std::array<double, 3> forms = CuspFormsOf(derivatives[k].first, derivatives[k].second, d),
                                                rounding = CuspRoundingsAt(base, *b.patch, at[k].x, at[k].y, d);
                    out.push_back({forms[0], forms[1], forms[2], rounding[0], rounding[1], rounding[2]});
                }
                return out;
            };
            const size_t largest = du[2] >= du[0] && du[2] >= du[1] && dv[2] >= dv[0] && dv[2] >= dv[1] ? 2 : du[1] >= du[0] && dv[1] >= dv[0] ? 1 : 0;
            const size_t mu = du[largest], mv = dv[largest];
            const std::vector<std::array<double, 6>> first = grid(mu, mv);
            std::array<std::optional<ssi::Bounded>, 3> forms;
            for (size_t f = 0; f < 3; ++f) {
                const bool isNested = mu % du[f] == 0 && mv % dv[f] == 0;
                const std::vector<std::array<double, 6>> own = isNested ? std::vector<std::array<double, 6>>() : grid(du[f], dv[f]);
                ssi::Chebyshev2 values(du[f] + 1, dv[f] + 1), roundings(du[f] + 1, dv[f] + 1);
                for (size_t i = 0; i <= du[f]; ++i)
                    for (size_t j = 0; j <= dv[f]; ++j) {
                        const std::array<double, 6> &x = isNested ? first[i * (mu / du[f]) * (mv + 1) + j * (mv / dv[f])] : own[i * (dv[f] + 1) + j];
                        values.At(i, j) = x[f];
                        roundings.At(i, j) = x[3 + f];
                    }
                forms[f] = ssi::Bounded::FromValues(values, roundings, ssi::ChebyshevWeights(du[f]), ssi::ChebyshevWeights(dv[f]));
            }
            return {*forms[0], *forms[1], *forms[2]};
        }

        // A and B at a point
        std::array<double, 2> FactorsAt(const BSplineMap &base, const BSplineMap::Patch &patch, double U, double V, double d) {
            const std::array<double, 3> forms = CuspFormsAt(base, patch, U, V, d);
            const double r = std::sqrt(forms[0]);
            return {forms[1] / (r * r * r), forms[2] / (forms[0] * forms[0])};
        }

        // halved along U or V as an unproven condition names, else (lambda's range not known) quartered
        std::vector<Cell> Parts(const Cell &b, std::optional<bool> isAlongU) {
            const auto halves = [](const Cell &c, bool alongU) {
                const double U = 0.5 * (c.U0 + c.U1), V = 0.5 * (c.V0 + c.V1);
                return alongU ? std::array<Cell, 2>{Cell{c.patch, c.U0, U, c.V0, c.V1, c.uShift, c.vShift}, Cell{c.patch, U, c.U1, c.V0, c.V1, c.uShift, c.vShift}}
                                : std::array<Cell, 2>{Cell{c.patch, c.U0, c.U1, c.V0, V, c.uShift, c.vShift}, Cell{c.patch, c.U0, c.U1, V, c.V1, c.uShift, c.vShift}};
            };
            if (isAlongU) {
                const std::array<Cell, 2> h = halves(b, *isAlongU);
                return {h[0], h[1]};
            }
            std::vector<Cell> out;
            for (const Cell &h : halves(b, true))
                for (const Cell &q : halves(h, false))
                    out.push_back(q);
            return out;
        }

    }

    namespace {

        // a polynomial on a box of (s, t) in Bernstein form, (m + 1) x (n + 1) coefficients (s the slower index), each
        // known within its error (a vector's per coordinate)
        template <class T>
        struct Net {
            size_t m = 0, n = 0;
            std::vector<T> c;
            std::vector<double> error;

            static Net Zero(size_t m, size_t n) { return {m, n, std::vector<T>((m + 1) * (n + 1), T{}), std::vector<double>((m + 1) * (n + 1), 0.0)}; }
            T &At(size_t i, size_t j) { return c[i * (n + 1) + j]; }
            const T &At(size_t i, size_t j) const { return c[i * (n + 1) + j]; }
            double &ErrorAt(size_t i, size_t j) { return error[i * (n + 1) + j]; }
            double ErrorAt(size_t i, size_t j) const { return error[i * (n + 1) + j]; }
        };

        double SizeOf(const Vector3 &v) { return std::abs(v.x) + std::abs(v.y) + std::abs(v.z); }
        double SizeOf(double x) { return std::abs(x); }

        double Binomial(size_t n, size_t k) {
            double out = 1.0;
            for (size_t i = 1; i <= k; ++i)
                out = out * (double)(n - k + i) / (double)i;
            return out;
        }

        // the product's Bernstein coefficients, c_(a+c)(b+d) += C(m1,a) C(m2,c) / C(m1+m2,a+c) C(n1,b) C(n2,d) / C(n1+n2,b+d)
        // f_ab g_cd: each error the factors' errors through the other's sizes, and the sums' and binomials' rounding
        // (as many epsilons as the degrees and the product's own, of the terms' sizes)
        template <class A, class B, class Op>
        auto Product(const Net<A> &f, const Net<B> &g, const Op &op) {
            using R = decltype(op(f.c[0], g.c[0]));
            Net<R> out = Net<R>::Zero(f.m + g.m, f.n + g.n);
            std::vector<double> sizes(out.c.size(), 0.0);
            const double eps = std::numeric_limits<double>::epsilon(), rounds = (double)(out.m + out.n + 8);
            for (size_t a = 0; a <= f.m; ++a)
                for (size_t b = 0; b <= f.n; ++b)
                    for (size_t c = 0; c <= g.m; ++c)
                        for (size_t d = 0; d <= g.n; ++d) {
                            const double weight = Binomial(f.m, a) * Binomial(g.m, c) / Binomial(out.m, a + c) * Binomial(f.n, b) * Binomial(g.n, d) / Binomial(out.n, b + d);
                            const size_t k = (a + c) * (out.n + 1) + b + d;
                            const double sf = SizeOf(f.At(a, b)), sg = SizeOf(g.At(c, d)), ef = f.ErrorAt(a, b), eg = g.ErrorAt(c, d);
                            out.c[k] = out.c[k] + op(f.At(a, b), g.At(c, d)) * weight;
                            out.error[k] += weight * (sf * eg + ef * sg + ef * eg);
                            sizes[k] += weight * sf * sg;
                        }
            for (size_t k = 0; k < out.c.size(); ++k)
                out.error[k] += rounds * eps * sizes[k];
            return out;
        }

        // the lower of the two degrees along each direction raised to the other's
        template <class T>
        Net<T> Minus(const Net<T> &a, const Net<T> &b) {
            if (a.m != b.m || a.n != b.n) {
                const auto raised = [&](const Net<T> &f) {
                    Net<double> one = Net<double>::Zero(std::max(a.m, b.m) - f.m, std::max(a.n, b.n) - f.n);
                    std::fill(one.c.begin(), one.c.end(), 1.0);
                    return Product(f, one, [](const T &x, double y) { return x * y; });
                };
                return Minus(raised(a), raised(b));
            }
            Net<T> out = a;
            for (size_t k = 0; k < out.c.size(); ++k) {
                out.c[k] = a.c[k] - b.c[k];
                out.error[k] = a.error[k] + b.error[k] + std::numeric_limits<double>::epsilon() * SizeOf(out.c[k]);
            }
            return out;
        }

        // f over its distance x (from the low border of t, or of s where isAlongS; 1 - x from the high one), its line of coefficients
        // there 0 by knowing: x sum c_k B_k^(d-1) = sum c_k (k + 1) / d B_(k+1)^d
        template <class T>
        Net<T> Divided(const Net<T> &f, bool isAlongS, bool isLow) {
            const size_t d = isAlongS ? f.m : f.n;
            if (d == 0)
                return Net<T>::Zero(f.m, f.n);
            Net<T> out = Net<T>::Zero(isAlongS ? f.m - 1 : f.m, isAlongS ? f.n : f.n - 1);
            for (size_t i = 0; i <= out.m; ++i)
                for (size_t j = 0; j <= out.n; ++j) {
                    const size_t k = isAlongS ? i : j, step = isLow ? 1 : 0, a = isAlongS ? i + step : i, b = isAlongS ? j : j + step;
                    const double factor = (double)d / (double)(isLow ? k + 1 : d - k);
                    out.At(i, j) = f.At(a, b) * factor;
                    out.ErrorAt(i, j) = (f.ErrorAt(a, b) + 2.0 * std::numeric_limits<double>::epsilon() * SizeOf(f.At(a, b))) * factor;
                }
            return out;
        }

        // the derivative along s (isAlongS) or t: degree times the differences, one degree lower (0 of degree 0)
        template <class T>
        Net<T> Derived(const Net<T> &f, bool isAlongS) {
            const size_t d = isAlongS ? f.m : f.n;
            if (d == 0)
                return Net<T>::Zero(f.m, f.n);
            const size_t m = isAlongS ? f.m - 1 : f.m, n = isAlongS ? f.n : f.n - 1;
            Net<T> out = Net<T>::Zero(m, n);
            for (size_t i = 0; i <= m; ++i)
                for (size_t j = 0; j <= n; ++j) {
                    const size_t i1 = isAlongS ? i + 1 : i, j1 = isAlongS ? j : j + 1;
                    out.At(i, j) = (f.At(i1, j1) - f.At(i, j)) * (double)d;
                    out.ErrorAt(i, j) = (double)d * (f.ErrorAt(i1, j1) + f.ErrorAt(i, j) + std::numeric_limits<double>::epsilon() * SizeOf(out.At(i, j)));
                }
            return out;
        }

        // de Casteljau at the middle of s (isAlongS) or t: the two halves, each on [0, 1] again; each step's average adds
        // its rounding
        template <class T>
        std::array<Net<T>, 2> Halves(const Net<T> &f, bool isAlongS) {
            const size_t d = isAlongS ? f.m : f.n, rows = isAlongS ? f.n + 1 : f.m + 1;
            std::array<Net<T>, 2> out{f, f};
            std::vector<T> x(d + 1);
            std::vector<double> e(d + 1);
            for (size_t r = 0; r < rows; ++r) {
                const auto at = [&](size_t k) -> size_t { return isAlongS ? k * (f.n + 1) + r : r * (f.n + 1) + k; };
                for (size_t k = 0; k <= d; ++k) {
                    x[k] = f.c[at(k)];
                    e[k] = f.error[at(k)];
                }
                for (size_t level = 0; level <= d; ++level) {
                    out[0].c[at(level)] = x[0];
                    out[0].error[at(level)] = e[0];
                    out[1].c[at(d - level)] = x[d - level];
                    out[1].error[at(d - level)] = e[d - level];
                    for (size_t k = 0; k + level < d; ++k) {
                        x[k] = (x[k] + x[k + 1]) * 0.5;
                        e[k] = 0.5 * (e[k] + e[k + 1]) + std::numeric_limits<double>::epsilon() * SizeOf(x[k]);
                    }
                }
            }
            return out;
        }

        // N~ = w P_s x P_t - w_s P x P_t - w_t P_s x P on the span's own (s, t) in [0, 1]^2 from its homogeneous net (w the
        // weights; P_s x P_t without them): the patch's normal N~ = (U1 - U0)(V1 - V0) w^3 S_U x S_V
        Net<Vector3> NormalNet(const BSplineMap &base, const Net<Vector3> &p, const BSplineMap::BezierNet &bezier) {
            const Net<Vector3> ps = Derived(p, true), pt = Derived(p, false);
            const auto cross = [](const Vector3 &a, const Vector3 &b) { return Cross(a, b); };
            if (base.weights.empty())
                return Product(ps, pt, cross);
            const Net<double> w{base.uDegree, base.vDegree, bezier.w, std::vector<double>(bezier.w.size(), bezier.weightError)};
            const auto times = [](double a, const Vector3 &b) { return b * a; };
            const Net<Vector3> first = Product(w, Product(ps, pt, cross), times), second = Product(Derived(w, true), Product(p, pt, cross), times),
                               third = Product(Derived(w, false), Product(ps, p, cross), times);
            return Minus(Minus(first, second), third);
        }

        // the span's homogeneous poles; beside a pole row about its point, that row's 0 by knowing
        Net<Vector3> PolesOf(const BSplineMap &base, const BSplineMap::BezierNet &bezier, const std::vector<BSplineMap::PatchRow> &rows) {
            Net<Vector3> p{base.uDegree, base.vDegree, bezier.p, std::vector<double>(bezier.p.size(), bezier.error)};
            if (rows.empty())
                return p;
            const Vector3 &about = rows[0].row.point;
            const size_t line = rows[0].side > 0.0 ? 0 : rows[0].row.isAlongU ? p.n : p.m;
            for (size_t i = 0; i <= p.m; ++i)
                for (size_t j = 0; j <= p.n; ++j) {
                    const double w = base.weights.empty() ? 1.0 : bezier.w[i * (p.n + 1) + j];
                    const bool isOnRow = (rows[0].row.isAlongU ? j : i) == line;
                    p.ErrorAt(i, j) = isOnRow ? 0.0 : p.ErrorAt(i, j) + SizeOf(about) * (bezier.weightError + 2.0 * std::numeric_limits<double>::epsilon() * w);
                    p.At(i, j) = isOnRow ? Vector3{} : p.At(i, j) - about * w;
                }
            return p;
        }

        // f over the distances from the rows, times as often: along a row along U, the others across
        template <class T>
        Net<T> Divided(Net<T> f, const std::vector<BSplineMap::PatchRow> &rows, size_t along, size_t across) {
            for (const BSplineMap::PatchRow &r : rows)
                for (size_t k = 0; k < (r.row.isAlongU ? along : across); ++k)
                    f = Divided(f, !r.row.isAlongU, r.side > 0.0);
            return f;
        }

        // `CuspFormsOf`'s three as nets on the patch, over the powers of the distance from its pole rows they carry: with x the distance,
        // w^2 S_U and N~ have it once, w S_UU.N~ three times, w S_UV.N~ twice and w S_VV.N~ once (S_VV.N on a row along U, S_UU.N on
        // one along V), so Q twice, alpha three times and beta four times, and A = alpha / Q^(3/2), B = beta / Q^2 not at all.
        // w S_UU.N~ = P_UU.N~ - w_UU D with D = S.N~ = P.(P_U x P_V)
        std::array<Net<double>, 3> PoleForms(const BSplineMap &base, const BSplineMap::BezierNet &bezier, const std::vector<BSplineMap::PatchRow> &rows, double d) {
            const auto dot = [](const Vector3 &a, const Vector3 &b) { return Dot(a, b); };
            const auto times = [](double a, double b) { return a * b; };
            const auto by = [](double a, const Vector3 &b) { return b * a; };
            const bool isRational = !base.weights.empty();
            const Net<Vector3> p = PolesOf(base, bezier, rows), ps = Derived(p, true), pt = Derived(p, false), normal = NormalNet(base, p, bezier);
            const Net<double> w = isRational ? Net<double>{base.uDegree, base.vDegree, bezier.w, std::vector<double>(bezier.w.size(), bezier.weightError)}
                                             : Net<double>{0, 0, {1.0}, {0.0}};
            const Net<double> D = Product(p, Product(ps, pt, [](const Vector3 &a, const Vector3 &b) { return Cross(a, b); }), dot);
            const auto tangent = [&](const Net<Vector3> &pa, bool isAlongS) {
                return isRational ? Minus(Product(w, pa, by), Product(Derived(w, isAlongS), p, by)) : pa;
            };
            const auto second = [&](const Net<Vector3> &pa, bool isAlongS, bool isThenAlongS) {
                const Net<double> own = Product(Derived(pa, isThenAlongS), normal, dot);
                return isRational ? Minus(own, Product(Derived(Derived(w, isAlongS), isThenAlongS), D, times)) : own;
            };
            const auto scaled = [](Net<double> f, double by) {
                for (double &c : f.c)
                    c *= by;
                for (double &e : f.error)
                    e *= std::abs(by) * (1.0 + 4.0 * std::numeric_limits<double>::epsilon());
                return f;
            };
            const Net<Vector3> a = Divided(tangent(ps, true), rows, 1, 0), b = Divided(tangent(pt, false), rows, 0, 1), n = Divided(normal, rows, 1, 1);
            const Net<double> l = Divided(second(ps, true, true), rows, 3, 1), m = Divided(second(ps, true, false), rows, 2, 2), v = Divided(second(pt, false, false), rows, 1, 3);
            const Net<double> w2 = Product(w, w, times);
            const Net<double> alpha = Minus(Minus(Product(Product(a, b, dot), m, times), scaled(Product(Product(b, b, dot), l, times), 0.5)),
                                            scaled(Product(Product(a, a, dot), v, times), 0.5));
            return {Product(n, n, dot), scaled(Product(w, alpha, times), -2.0 * d), scaled(Product(Product(w2, w2, times), Minus(Product(l, v, times), Product(m, m, times)), times), d * d)};
        }

        // Bernstein's polynomials of degree d at x in [0, 1]
        std::vector<double> BernsteinAt(size_t d, double x) {
            std::vector<double> out(d + 1, 0.0);
            out[0] = 1.0;
            for (size_t k = 1; k <= d; ++k)
                for (size_t i = k + 1; i-- > 0;)
                    out[i] = (i < k ? out[i] * (1.0 - x) : 0.0) + (i > 0 ? out[i - 1] * x : 0.0);
            return out;
        }

        // the forms on a box from their nets: each one's values and errors at the Chebyshev points of its own degrees
        std::array<ssi::Bounded, 3> FormsOn(const std::array<Net<double>, 3> &nets, const Cell &b) {
            std::vector<ssi::Bounded> forms;
            const BSplineMap::Patch &patch = *b.patch;
            for (const Net<double> &f : nets) {
                const size_t du = std::max<size_t>(f.m, 1), dv = std::max<size_t>(f.n, 1);
                const double rounding = 4.0 * (double)(f.m + f.n + 2) * std::numeric_limits<double>::epsilon();
                std::vector<std::vector<double>> atU, atV;
                for (size_t i = 0; i <= du; ++i)
                    atU.push_back(BernsteinAt(f.m, std::clamp((ssi::Node(b.U0, b.U1, i, du) - patch.U0) / (patch.U1 - patch.U0), 0.0, 1.0)));
                for (size_t j = 0; j <= dv; ++j)
                    atV.push_back(BernsteinAt(f.n, std::clamp((ssi::Node(b.V0, b.V1, j, dv) - patch.V0) / (patch.V1 - patch.V0), 0.0, 1.0)));
                ssi::Chebyshev2 values(du + 1, dv + 1), roundings(du + 1, dv + 1);
                for (size_t i = 0; i <= du; ++i) {
                    std::vector<double> line(f.n + 1, 0.0), error(f.n + 1, 0.0);
                    for (size_t k = 0; k <= f.m; ++k)
                        for (size_t l = 0; l <= f.n; ++l) {
                            line[l] += atU[i][k] * f.At(k, l);
                            error[l] += atU[i][k] * (f.ErrorAt(k, l) + rounding * std::abs(f.At(k, l)));
                        }
                    for (size_t j = 0; j <= dv; ++j)
                        for (size_t l = 0; l <= f.n; ++l) {
                            values.At(i, j) += atV[j][l] * line[l];
                            roundings.At(i, j) += atV[j][l] * error[l];
                        }
                }
                forms.push_back(ssi::Bounded::FromValues(values, roundings, ssi::ChebyshevWeights(du), ssi::ChebyshevWeights(dv)));
            }
            return {forms[0], forms[1], forms[2]};
        }

        CuspForms CuspFormsOn(const std::array<Net<double>, 3> &nets, const Cell &b) {
            const std::array<ssi::Bounded, 3> f = FormsOn(nets, b);
            return {f[0], f[1], f[2]};
        }

        // normals: per pole row the reduced normal's coefficients on it, normal the net of one of its patches
        void AddAtPole(std::map<std::pair<bool, double>, std::vector<Vector3>> &normals, const BSplineMap::PatchRow &r, const Net<Vector3> &normal) {
            const size_t last = r.side > 0.0 ? 0 : r.row.isAlongU ? normal.n : normal.m;
            for (size_t i = 0; i <= (r.row.isAlongU ? normal.m : normal.n); ++i)
                normals[{r.row.isAlongU, r.row.at}].push_back(r.row.isAlongU ? normal.At(i, last) : normal.At(last, i));
        }

        // the net's least value along a, every coefficient less its error (each coordinate's) and the dot's rounding: a
        // lower bound of |N~| over the box where above 0 (the convex hull of the coefficients)
        double LeastAlong(const Net<Vector3> &f, const Vector3 &a) {
            double least = std::numeric_limits<double>::infinity();
            for (size_t k = 0; k < f.c.size(); ++k)
                least = std::min(least, Dot(f.c[k], a) - f.error[k] * SizeOf(a) - 4.0 * std::numeric_limits<double>::epsilon() * SizeOf(f.c[k]) * SizeOf(a));
            return least;
        }

        // the net's largest size with its error: an upper bound of |f| over the box
        double MostOf(const Net<Vector3> &f) {
            double most = 0.0;
            for (size_t k = 0; k < f.c.size(); ++k)
                most = std::max(most, Norm(f.c[k]) + std::sqrt(3.0) * f.error[k]);
            return most;
        }

        // normals: per pole row the directions the normal takes along it (the reduced normal's coefficients there). They are one, and the
        // moved row one point again, where the ring of poles beside the row lies in a plane through its point, within the
        // tube of stored data; refused where it does not (the surface comes to a point, its offset opens there)
        void SmoothPoles(const BSplineMap &base, const std::map<std::pair<bool, double>, std::vector<Vector3>> &normals, const std::string &name) {
            const size_t n = base.UCount(), m = base.VCount();
            for (const BSplineMap::PoleRow &r : base.PoleRows()) {
                Vector3 sum;
                for (const Vector3 &v : normals.at({r.isAlongU, r.at}))
                    sum = sum + v;
                bool isSmooth = Norm(sum) > 0.0;
                const bool isLow = r.at == (r.isAlongU ? base.vScale * base.vKnots[base.vDegree] : base.uScale * base.uKnots[base.uDegree]);
                for (size_t k = 0; isSmooth && k < (r.isAlongU ? n : m); ++k) {
                    const Vector3 &ring = r.isAlongU ? base.poles[k * m + (isLow ? 1 : m - 2)] : base.poles[(isLow ? 1 : n - 2) * m + k];
                    isSmooth = std::abs(Dot(ring - r.point, Normalized(sum))) <= curveConfusion;
                }
                if (!isSmooth)
                    throw std::invalid_argument(name + " comes to a point at (" + NumberText(r.point.x) + ", " +
                                                NumberText(r.point.y) + ", " + NumberText(r.point.z) + "): its offset opens there, not built yet");
            }
        }

    }

    // with d = 1 the forms give k1 + k2 = alpha / Q^(3/2) and k1 k2 = beta / Q^2, |k| <= |k1 + k2| / 2 + sqrt((k1 + k2)^2 / 4 - k1 k2):
    // on eighths of each patch along the row and between a half and the next across it. A ratio x / y is within |x - c y| / y of any c,
    // here their first terms': alpha / Q and (alpha^2 - 4 beta Q) / Q^2 vary as |N|, which 1 / sqrt(Q) takes back
    std::vector<double> PoleCurvatures(const BSplineMap &base, const BSplineMap::PoleRow &row, size_t depth) {
        const std::vector<BSplineMap::Patch> patches = base.Patches();
        const std::vector<BSplineMap::BezierNet> nets = base.BezierNets();
        std::map<std::pair<bool, double>, std::vector<Vector3>> normals;
        std::vector<double> out(depth, 0.0);
        for (size_t k = 0; k < patches.size(); ++k) {
            const BSplineMap::Patch &p = patches[k];
            const std::vector<BSplineMap::PatchRow> rows = base.RowsOf(p);
            for (const BSplineMap::PatchRow &r : rows)
                AddAtPole(normals, r, Divided(NormalNet(base, PolesOf(base, nets[k], rows), nets[k]), rows, 1, 1));
            const std::vector<BSplineMap::PatchRow>::const_iterator own =
                std::find_if(rows.begin(), rows.end(), [&](const BSplineMap::PatchRow &r) { return r.row.isAlongU == row.isAlongU && r.row.at == row.at; });
            if (own == rows.end())
                continue;
            const std::array<Net<double>, 3> forms = PoleForms(base, nets[k], rows, 1.0);
            const double from = row.isAlongU ? p.U0 : p.V0, size = (row.isAlongU ? p.U1 - p.U0 : p.V1 - p.V0) / 8.0;
            double across = row.isAlongU ? p.V1 - p.V0 : p.U1 - p.U0;
            for (size_t m = 0; m < depth; ++m, across *= 0.5)
                for (size_t i = 0; i < 8; ++i) {
                    const double a = from + size * (double)i, b = a + size, x = own->at + own->side * across, y = m + 1 < depth ? own->at + own->side * 0.5 * across : own->at;
                    const double c = std::min(x, y), d = std::max(x, y);
                    const std::array<ssi::Bounded, 3> f = FormsOn(forms, row.isAlongU ? Cell{&p, a, b, c, d} : Cell{&p, c, d, a, b});
                    const double q = f[0].Values().lo;
                    if (!(q > 0.0)) {
                        out[m] = std::numeric_limits<double>::infinity();
                        continue;
                    }
                    const auto largestRatio = [](const ssi::Bounded &x, const ssi::Bounded &y, double least) {
                        const double c = x.f.c[0] / y.f.c[0];
                        const ssi::Range off = x.Plus(y, -c, 4.0 * std::numeric_limits<double>::epsilon() * std::abs(c)).Values();
                        return std::abs(c) + std::max(std::abs(off.lo), std::abs(off.hi)) / least;
                    };
                    const double sum = largestRatio(f[1], f[0], q), spread = largestRatio(f[1].Product(f[1]).Plus(f[2].Product(f[0]), -4.0), f[0].Product(f[0]), q * q);
                    out[m] = std::max(out[m], 0.5 * (sum + std::sqrt(spread)) / std::sqrt(q) * (1.0 + 1e-9));
                }
        }
        SmoothPoles(base, normals, "a B-spline face");
        for (size_t m = depth - 1; m-- > 0;)
            out[m] = std::max(out[m], out[m + 1]);
        return out;
    }

    // X = S + d n, so |X_U| <= |S_U| + |d| |n_U| and |n_U| <= |N~_U| / |N~| for N~ any positive multiple of the normal
    //: per Bezier span the net of N~ = w^3 S_U x S_V (times the
    // span's size) from its homogeneous poles' net, its least value along the direction of its coefficients' sum (the
    // normal cone; above 0: |N~| bounded away from 0 on the box), the nets of its derivatives' largest size; a box not proven
    // halved by de Casteljau along the direction its coefficients vary most, the boxes in the order made, refused once the
    // budget is spent (its normal vanishing on it). The scales the base's plus sqrt(2) |d| times the largest bound of
    // |n_U| and |n_V|, so the map never stretches as the base's does. Beside a pole row the net over its distance from the row
    OffsetMap::OffsetMap(BSplineMap base, double distance) : base(std::move(base)), distance(distance) {
        static const Timer timer("planex brep offset stretch"), cells("planex brep offset stretch cells", false);
        Region timed(timer);
        constexpr size_t budget = 4096;
        struct Box {
            Net<Vector3> normal;
            double du = 0.0, dv = 0.0;
        };
        std::vector<Box> open;
        const std::vector<BSplineMap::Patch> patches = this->base.Patches();
        const std::vector<BSplineMap::BezierNet> nets = this->base.BezierNets();
        std::map<std::pair<bool, double>, std::vector<Vector3>> atPole;
        for (size_t k = 0; k < patches.size(); ++k) {
            const std::vector<BSplineMap::PatchRow> rows = this->base.RowsOf(patches[k]);
            const Net<Vector3> p = PolesOf(this->base, nets[k], rows), normal = Divided(NormalNet(this->base, p, nets[k]), rows, 1, 1);
            for (const BSplineMap::PatchRow &r : rows)
                AddAtPole(atPole, r, normal);
            open.push_back({normal, patches[k].U1 - patches[k].U0, patches[k].V1 - patches[k].V0});
        }
        SmoothPoles(this->base, atPole, "a B-spline face moved by " + NumberText(distance));
        double alongU = 0.0, alongV = 0.0;
        for (size_t boxes = 0; boxes < open.size(); ++boxes) {
            if (boxes == budget)
                throw std::invalid_argument("a B-spline face moved by " + NumberText(distance) +
                                            ": its normal is not proven nonzero within the search's budget (it may vanish on it)");
            Profiler::Get().Record(cells, Clock::now(), Clock::now());
            const Box b = open[boxes];
            Vector3 sum;
            for (const Vector3 &c : b.normal.c)
                sum = sum + c;
            const double least = Norm(sum) > 0.0 ? LeastAlong(b.normal, Normalized(sum)) : 0.0;
            if (least > 0.0) {
                alongU = std::max(alongU, MostOf(Derived(b.normal, true)) / (b.du * least));
                alongV = std::max(alongV, MostOf(Derived(b.normal, false)) / (b.dv * least));
                continue;
            }
            double varyS = 0.0, varyT = 0.0;
            for (size_t i = 0; i <= b.normal.m; ++i)
                for (size_t j = 0; j <= b.normal.n; ++j) {
                    if (i < b.normal.m)
                        varyS += SizeOf(b.normal.At(i + 1, j) - b.normal.At(i, j));
                    if (j < b.normal.n)
                        varyT += SizeOf(b.normal.At(i, j + 1) - b.normal.At(i, j));
                }
            const bool isAlongS = varyS >= varyT;
            for (const Net<Vector3> &half : Halves(b.normal, isAlongS))
                open.push_back({half, isAlongS ? 0.5 * b.du : b.du, isAlongS ? b.dv : 0.5 * b.dv});
        }
        uScale = this->base.uScale + std::sqrt(2.0) * std::abs(distance) * alongU;
        vScale = this->base.vScale + std::sqrt(2.0) * std::abs(distance) * alongV;
    }

    namespace {

        // the homogeneous normal (w P_U - w_U P) x (w P_V - w_V P) of a lifted point, and its degree along a direction of
        // degree p
        size_t NormalDegree(size_t p, bool isRational) { return isRational ? 4 * p - 1 : 2 * p - 1; }

        // a's line moved by da against b's patch moved by db, unknowns x = (t, U, V, mu_b, mu_a): the gap mu_a mu_b (w_b P_a -
        // w_a P_b) + da w_a w_b mu_b N_a - db w_a w_b mu_a N_b, mu_b^2 = N_b.N_b, mu_a^2 = N_a.N_a
        struct MovedLineSystem {
            const BSplineMap::PatchLine &line;
            const BSplineMap &b;
            const BSplineMap::Patch &patch;
            double da, db;

            size_t Unknowns() const { return 5; }
            size_t Degree(size_t e, size_t j) const {
                const bool ra = !line.map.weights.empty(), rb = !b.weights.empty();
                const size_t p = line.isAlongV ? line.map.vDegree : line.map.uDegree, na = NormalDegree(p, ra), wa = ra ? p : 0;
                const size_t q = j == 1 ? b.uDegree : b.vDegree, nb = NormalDegree(q, rb), wb = rb ? q : 0;
                if (e == 3)
                    return j == 1 || j == 2 ? 2 * nb : j == 3 ? 2 : 0;
                if (e == 4)
                    return j == 0 ? 2 * na : j == 4 ? 2 : 0;
                return j == 0 ? std::max(p, wa + na) : j <= 2 ? std::max(q, wb + nb) : 1;
            }
            std::array<double, 5> ValuesOf(const BSplineMap::Lifted &a, const BSplineMap::Lifted &l, double mub, double mua) const {
                const Vector3 na = a.Normal(), nb = l.Normal();
                const Vector3 r = (a.p[0] * l.w[0] - l.p[0] * a.w[0]) * (mua * mub) + na * (da * a.w[0] * l.w[0] * mub) - nb * (db * a.w[0] * l.w[0] * mua);
                return {r.x, r.y, r.z, mub * mub - Dot(nb, nb), mua * mua - Dot(na, na)};
            }
            BSplineMap::Lifted LineAt(double t) const {
                return line.map.LiftedAt(line.patch, line.isAlongV ? line.fixed : t, line.isAlongV ? t : line.fixed, 1);
            }
            double Value(size_t e, const std::vector<double> &x) const { return ValuesOf(LineAt(x[0]), b.LiftedAt(patch, x[1], x[2], 1), x[3], x[4])[e]; }
            // every equation on the grid of nodes (t fastest, then U, V, mu_b, mu_a): the line once per t, b once per (U, V)
            std::vector<std::vector<double>> Grid(const std::vector<std::vector<double>> &nodes) const {
                const size_t nt = nodes[0].size(), nu = nodes[1].size(), nv = nodes[2].size(), nb = nodes[3].size(), na = nodes[4].size();
                std::vector<Vertex> along, uv;
                for (const double t : nodes[0])
                    along.push_back(line.isAlongV ? Vertex{line.fixed, t} : Vertex{t, line.fixed});
                for (const double v : nodes[2])
                    for (const double u : nodes[1])
                        uv.push_back({u, v});
                const std::vector<BSplineMap::Lifted> a = line.map.LiftedAt(line.patch, along, 1), l = b.LiftedAt(patch, uv, 1);
                std::vector<std::vector<double>> out(5, std::vector<double>(nt * nu * nv * nb * na));
                size_t k = 0;
                for (size_t ma = 0; ma < na; ++ma)
                    for (size_t mb = 0; mb < nb; ++mb)
                        for (size_t c = 0; c < nu * nv; ++c)
                            for (size_t i = 0; i < nt; ++i, ++k) {
                                const std::array<double, 5> v = ValuesOf(a[i], l[c], nodes[3][mb], nodes[4][ma]);
                                for (size_t e = 0; e < 5; ++e)
                                    out[e][k] = v[e];
                            }
                return out;
            }
        };

    }

    // mu_b's box from 0 to this base patch's normal bound, mu_a's to the line's patch's; the line's reach grown by its move
    BSplineMap::Crossings OffsetMap::CrossingsOf(const OffsetMap &moved, const BSplineMap::PatchLine &line, double t0, double t1, const BBox3 &reach) const {
        constexpr size_t budget = 4096;
        BSplineMap::Crossings out;
        std::vector<BSplineMap::Crossing> found;
        std::vector<size_t> patchOf;
        const std::vector<BSplineMap::Patch> patches = base.Patches();
        const double grow = std::abs(distance) + std::abs(moved.distance), lineBound = moved.NormalBound(line.patch);
        BBox3 near = reach;
        near.lo = near.lo - Vector3{grow, grow, grow};
        near.hi = near.hi + Vector3{grow, grow, grow};
        for (size_t k = 0; k < patches.size(); ++k) {
            const BSplineMap::Patch &patch = patches[k];
            if (!patch.hull.Overlaps(near, 0.0))
                continue;
            const MovedLineSystem system{line, base, patch, moved.distance, distance};
            const auto f = ssi::BoxSearch<MovedLineSystem>(system, {t0, patch.U0, patch.V0, 0.0, 0.0}, {t1, patch.U1, patch.V1, NormalBound(patch), lineBound}).Solutions(budget);
            out.isSettled = out.isSettled && f.isComplete && f.unsettled.empty();
            for (size_t i = 0; i < f.solutions.size(); ++i) {
                const std::vector<double> &x = f.solutions[i], &lo = f.bounds[i][0], &hi = f.bounds[i][1];
                const BSplineMap::Crossing c{x[0], x[1], x[2], {lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}};
                bool isKnown = false;
                for (size_t m = 0; m < found.size() && !isKnown; ++m)
                    isKnown = patchOf[m] != k && base.IsOneCrossing(found[m], c);
                if (!isKnown) {
                    found.push_back(c);
                    patchOf.push_back(k);
                }
            }
        }
        std::sort(found.begin(), found.end(), [](const BSplineMap::Crossing &a, const BSplineMap::Crossing &b) { return a.t < b.t; });
        out.at = std::move(found);
        return out;
    }

    double OffsetMap::NormalBound(const BSplineMap::Patch &patch) const { return NormalBoundOf(base, patch); }

    double NormalBoundOf(const BSplineMap &base, const BSplineMap::Patch &patch) {
        const bool isRational = !base.weights.empty();
        const size_t du = isRational ? 4 * base.uDegree - 1 : 2 * base.uDegree - 1, dv = isRational ? 4 * base.vDegree - 1 : 2 * base.vDegree - 1;
        double bound = 0.0;
        for (size_t c = 0; c < 3; ++c) {
            ssi::Chebyshev2 values(du + 1, dv + 1), roundings(du + 1, dv + 1);
            for (size_t i = 0; i <= du; ++i)
                for (size_t j = 0; j <= dv; ++j) {
                    const BSplineMap::Lifted l = base.LiftedAt(patch, ssi::Node(patch.U0, patch.U1, i, du), ssi::Node(patch.V0, patch.V1, j, dv), 1);
                    const Vector3 n = l.Normal();
                    values.At(i, j) = c == 0 ? n.x : c == 1 ? n.y : n.z;
                    roundings.At(i, j) = 1e-12 * Norm(n);
                }
            const ssi::Range r = ssi::Bounded::FromValues(values, roundings, ssi::ChebyshevWeights(du), ssi::ChebyshevWeights(dv)).Values();
            const double m = std::max(std::abs(r.lo), std::abs(r.hi));
            bound += m * m;
        }
        return std::sqrt(bound) * (1.0 + 1e-9);
    }

    std::pair<Vector3, SurfacePartials> NormalPartials(const BSplineMap::Derivatives &d) {
        const Jet<Vector3> x = MovedJet(d, JetOf(d, 1, 0), JetOf(d, 0, 1), 1.0), s = JetOf(d, 0, 0);
        const auto at = [&](size_t k, size_t l) { return (x.c[k][l] - s.c[k][l]) * (factorial[k] * factorial[l]); };
        return {at(0, 0), {at(1, 0), at(0, 1), at(2, 0), at(1, 1), at(0, 2), at(3, 0), at(2, 1), at(1, 2), at(0, 3)}};
    }

    Vector3 OffsetMap::ToXYZ(const Vertex &uv) const {
        const BSplineMap::Derivatives d = base.DerivativesAt(uv.x / uScale, uv.y / vScale, 1);
        return d[0][0] + (base.HasPoleRow() ? Normal(uv) : Normalized(Cross(d[1][0], d[0][1]))) * distance;
    }

    // within the curvature radius the base's nearest point of p is the moved surface's
    Vertex OffsetMap::ToUV(const Vector3 &p) const {
        const Vertex at = base.ToUV(p);
        return {at.x / base.uScale * uScale, at.y / base.vScale * vScale};
    }

    // the base's: free of a cusp, the move keeps the normal's side. On a pole row one direction (`SmoothPoles`), read at its start
    Vector3 OffsetMap::Normal(const Vertex &uv) const {
        if (base.HasPoleRow()) {
            Vertex at{uv.x / uScale, uv.y / vScale};
            for (const BSplineMap::PoleRow &r : base.PoleRows()) {
                const double knot = r.at / (r.isAlongU ? base.vScale : base.uScale), x = r.isAlongU ? at.y : at.x;
                if (std::abs(x - knot) <= 4.0 * std::numeric_limits<double>::epsilon() * std::max(std::abs(x), std::abs(knot)))
                    at = r.isAlongU ? Vertex{base.uKnots[base.uDegree], knot} : Vertex{knot, base.vKnots[base.vDegree]};
            }
            const auto [patch, inside] = base.PatchAt(at.x, at.y);
            return Normalized(base.NormalOn(patch, inside.x, inside.y, 0)[0]);
        }
        const BSplineMap::Derivatives d = base.DerivativesAt(uv.x / uScale, uv.y / vScale, 1);
        return Normalized(Cross(d[1][0], d[0][1]));
    }

    SurfacePartials OffsetMap::Partials(const Vertex &uv) const {
        const BSplineMap::Derivatives d = base.DerivativesAt(uv.x / uScale, uv.y / vScale, 4);
        Jet<Vector3> u = JetOf(d, 1, 0), v = JetOf(d, 0, 1);
        if (base.HasPoleRow()) {
            const auto [patch, inside] = base.PatchAt(uv.x / uScale, uv.y / vScale);
            const auto [du, dv] = base.TangentsOn(patch, inside.x, inside.y, 3);
            u = JetOf(du, 0, 0);
            v = JetOf(dv, 0, 0);
        }
        const Jet<Vector3> x = MovedJet(d, u, v, distance);
        const auto at = [&](size_t k, size_t l) { return x.c[k][l] * (factorial[k] * factorial[l] / (std::pow(uScale, (double)k) * std::pow(vScale, (double)l))); };
        return {at(1, 0), at(0, 1), at(2, 0), at(1, 1), at(0, 2), at(3, 0), at(2, 1), at(1, 2), at(0, 3)};
    }

    double OffsetMap::AreaElement(const Vertex &uv) const {
        const SurfacePartials p = Partials(uv);
        return Norm(Cross(p.u, p.v));
    }

    std::vector<Affine2> OffsetMap::Seams() const {
        std::vector<Affine2> out;
        for (const Affine2 &g : base.Seams())
            out.push_back(Affine2::Translation({g.t.x / base.uScale * uScale, g.t.y / base.vScale * vScale}));
        return out;
    }

    std::vector<BSplineMap::PoleRow> OffsetMap::PoleRows() const {
        std::vector<BSplineMap::PoleRow> rows = base.HasPoleRow() ? base.PoleRows() : std::vector<BSplineMap::PoleRow>{};
        for (BSplineMap::PoleRow &r : rows) {
            r.at = r.at / (r.isAlongU ? base.vScale : base.uScale) * (r.isAlongU ? vScale : uScale);
            r.point = ToXYZ(r.isAlongU ? Vertex{uScale * base.uKnots[base.uDegree], r.at} : Vertex{r.at, vScale * base.vKnots[base.vDegree]});
        }
        return rows;
    }

    // the base's poles' hull grown by the distance (the normal is a unit vector)
    BBox3 OffsetMap::Box() const {
        BBox3 box = base.Box();
        const double r = std::abs(distance);
        box.lo = box.lo - Vector3{r, r, r};
        box.hi = box.hi + Vector3{r, r, r};
        return box;
    }

    OffsetMap &OffsetMap::Translate(const Vector3 &v) {
        base.Translate(v);
        return *this;
    }

    OffsetMap &OffsetMap::Rotate(const Axis &axis, double degrees) {
        base.Rotate(axis, degrees);
        return *this;
    }

    // the base's normal is mirrored with it (its U turns), so the distance keeps its sign
    std::array<Vertex, 2> OffsetMap::Mirror(const AxisSystem &plane) {
        const std::array<Vertex, 2> line = base.Mirror(plane);
        return {Vertex{line[0].x / base.uScale * uScale, line[0].y / base.vScale * vScale}, line[1]};
    }

    OffsetMap &OffsetMap::Scale(const Vector3 &p, double s) {
        base.Scale(p, s);
        distance *= s;
        uScale *= s;
        vScale *= s;
        return *this;
    }

    // per patch under the domain's box (a closed direction's copies one period either side too) a box is proven free of a
    // cusp by `CuspForms::UnprovenFree`, dropped where it misses the domain (its middle outside, farther from the domain's edges
    // than half its diagonal), a cusp where its middle lies inside the domain with x + y <= 0 or x y <= 0 there, else split
    // (`Parts`). Boxes left when the budget is spent: not settled, raised
    std::optional<Vector3> OffsetMap::CuspIn(const Wire &domain, const Vertex &scale) const {
        constexpr size_t budget = 16384;
        const BBox around = domain.Box();
        const double U0 = around.x0 / scale.x, U1 = around.x1 / scale.x, V0 = around.y0 / scale.y, V1 = around.y1 / scale.y;
        const double uPeriod = base.uKnots[base.UCount()] - base.uKnots[base.uDegree], vPeriod = base.vKnots[base.VCount()] - base.vKnots[base.vDegree];
        const std::vector<BSplineMap::Patch> patches = base.Patches();
        std::vector<std::optional<std::array<Net<double>, 3>>> atPole(patches.size());
        if (base.HasPoleRow()) {
            const std::vector<BSplineMap::BezierNet> nets = base.BezierNets();
            for (size_t k = 0; k < patches.size(); ++k)
                if (const std::vector<BSplineMap::PatchRow> rows = base.RowsOf(patches[k]); !rows.empty())
                    atPole[k] = PoleForms(base, nets[k], rows, distance);
        }
        std::vector<Cell> open;
        for (const BSplineMap::Patch &patch : patches)
            for (int i = base.isUClosed ? -1 : 0; i <= (base.isUClosed ? 1 : 0); ++i)
                for (int j = base.isVClosed ? -1 : 0; j <= (base.isVClosed ? 1 : 0); ++j) {
                    const double du = i * uPeriod, dv = j * vPeriod;
                    const double a = std::max(patch.U0, U0 - du), b = std::min(patch.U1, U1 - du), c = std::max(patch.V0, V0 - dv), e = std::min(patch.V1, V1 - dv);
                    if (a < b && c < e)
                        open.push_back({&patch, a, b, c, e, du, dv});
                }
        for (size_t boxes = 0; !open.empty(); ++boxes) {
            if (boxes == budget)
                throw std::invalid_argument("a B-spline face moved by " + NumberText(distance) + ": whether it reaches a curvature radius is not settled");
            const Cell b = open.back();
            open.pop_back();
            const std::optional<std::array<Net<double>, 3>> &nets = atPole[(size_t)(b.patch - patches.data())];
            const CuspForms f = nets ? CuspFormsOn(*nets, b) : CuspFormsOn(base, b, distance);
            const std::optional<bool> along = f.lambda ? f.UnprovenFree() : std::nullopt;
            if (f.lambda && !along)
                continue;
            const double U = 0.5 * (b.U0 + b.U1), V = 0.5 * (b.V0 + b.V1);
            const Vertex middle{scale.x * (U + b.uShift), scale.y * (V + b.vShift)};
            const bool isIn = domain.Contains(middle);
            if (!isIn && NearestTo(domain, middle).d > 0.5 * Norm(Vertex{scale.x * (b.U1 - b.U0), scale.y * (b.V1 - b.V0)}))
                continue;
            if (isIn) {
                const auto [A, B] = FactorsAt(base, *b.patch, U, V, distance);
                if (!(2.0 - A > 0.0 && 1.0 - A + B > 0.0)) {
                    const BSplineMap::Derivatives d = base.DerivativesOn(*b.patch, U, V, 1).first;
                    return d[0][0] + Normalized(Cross(d[1][0], d[0][1])) * distance;
                }
            }
            for (const Cell &q : Parts(b, along))
                open.push_back(q);
        }
        return std::nullopt;
    }

}
