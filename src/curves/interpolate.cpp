// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/curves/interpolate.hpp"

#include "planex/core/vector3.hpp"

#ifdef PLANEX_CONSTRAINTS
#include "planex/constraint_sketch/dual.hpp"
#endif

namespace planex2d {

    namespace {

        template <class P>
        constexpr bool IsSpatial = requires(const P &p) { p.z; };

        template <class P>
        void CheckFinite(const char *what, const P &p) {
            if constexpr (IsSpatial<P>)
                IsFinite(what, {p.x, p.y, p.z});
            else
                IsFinite(what, {p.x, p.y});
        }

        template <class P>
        std::string CoordinatesText(const P &p) {
            if constexpr (IsSpatial<P>)
                return "(" + std::to_string(p.x) + ", " + std::to_string(p.y) + ", " + std::to_string(p.z) + ")";
            else
                return "(" + std::to_string(p.x) + ", " + std::to_string(p.y) + ")";
        }

    }

    template <class P>
    void CheckSpline(const std::vector<P> &pts, const std::map<size_t, P> &tangents, bool periodic, double tol,
                     const std::map<size_t, TangentSetting<double>> &settings) {
        for (const P &p : pts)
            CheckFinite("Spline", p);
        for (const auto &[i, t] : tangents)
            CheckFinite("Spline tangent", t);
        if (pts.size() < (periodic ? 3u : 2u))
            throw std::invalid_argument("Spline: " + std::to_string(pts.size()) + " points; a" + (periodic ? " periodic" : "") +
                                        " spline needs at least " + (periodic ? "3" : "2"));
        for (size_t i = 0; i + 1 < pts.size(); ++i)
            if (Norm(pts[i + 1] - pts[i]) <= tol)
                throw std::invalid_argument("Spline: points " + std::to_string(i) + " and " + std::to_string(i + 1) + " coincide at " +
                                            CoordinatesText(pts[i]));
        if (periodic && Norm(pts.back() - pts.front()) <= tol)
            throw std::invalid_argument("Spline: the last point is the first; a periodic spline lists its start once");
        for (const auto &[i, t] : tangents) {
            if (i >= pts.size())
                throw std::invalid_argument("Spline: a tangent at point " + std::to_string(i) + ", but the points are 0 to " +
                                            std::to_string(pts.size() - 1));
            if (!(Norm(t) > 0.0))
                throw std::invalid_argument("Spline: the tangent at point " + std::to_string(i) + " is zero");
        }
        for (const auto &[i, s] : settings) {
            if (!tangents.count(i))
                throw std::invalid_argument("Spline: a " + std::string(s.curvature ? "curvature radius" : "tension") + " at point " +
                                            std::to_string(i) + ", which has no tangent; give its tangent too");
            if (!(s.tension > 0.0) || !std::isfinite(s.tension))
                throw std::invalid_argument("Spline: the tension at point " + std::to_string(i) + " is " + std::to_string(s.tension) +
                                            "; it is positive and finite");
        }
    }

    // a zero value is not skipped, as a dual number it may still carry derivatives; an entry zero with all of them is
    // (ExactlyZero), which leaves the band of an interpolation's matrix to the work and changes no result
    template <class S, class P>
    bool SolveDense(std::vector<std::vector<S>> a, std::vector<P> &b) {
        const size_t n = a.size();
        const auto endOfRow = [&](size_t r) {
            size_t k = n;
            while (k > r + 1 && ExactlyZero(a[r][k - 1]))
                --k;
            return k;
        };
        for (size_t c = 0; c < n; ++c) {
            size_t pivot = c;
            for (size_t r = c + 1; r < n; ++r)
                if (std::abs(ValueOf(a[r][c])) > std::abs(ValueOf(a[pivot][c])))
                    pivot = r;
            if (ValueOf(a[pivot][c]) == 0.0)
                return false;
            std::swap(a[c], a[pivot]);
            std::swap(b[c], b[pivot]);
            const size_t end = endOfRow(c);
            for (size_t r = c + 1; r < n; ++r) {
                if (ExactlyZero(a[r][c]))
                    continue;
                const S f = a[r][c] / a[c][c];
                for (size_t k = c; k < end; ++k)
                    a[r][k] = a[r][k] - f * a[c][k];
                b[r] = b[r] - b[c] * f;
            }
        }
        for (size_t c = n; c-- > 0;) {
            P s = b[c];
            for (size_t r = c + 1, end = endOfRow(c); r < end; ++r)
                s = s - b[r] * a[c][r];
            b[c] = s * (S(1.0) / a[c][c]);
        }
        return true;
    }

    template void CheckSpline<Vertex>(const std::vector<Vertex> &pts, const std::map<size_t, Vertex> &tangents, bool periodic, double tol,
                                      const std::map<size_t, TangentSetting<double>> &settings);
    template void CheckSpline<Vector3>(const std::vector<Vector3> &pts, const std::map<size_t, Vector3> &tangents, bool periodic, double tol,
                                       const std::map<size_t, TangentSetting<double>> &settings);

    template <class P>
    static auto L1(const P &p) {
        if constexpr (IsSpatial<P>)
            return AbsOf(p.x) + AbsOf(p.y) + AbsOf(p.z);
        else
            return AbsOf(p.x) + AbsOf(p.y);
    }

    // OCC's PLib::EvalLagrange, its order of operations kept: the value and first derivative at u of the polynomial of
    // degree through points[0..degree] at params[0..degree]
    template <class S, class P>
    static std::pair<P, P> Lagrange(const S &u, size_t degree, const P *points, const S *params) {
        std::vector<P> dd(points, points + degree + 1);
        for (size_t i = degree + 1; i-- > 0;)
            for (size_t j = degree; j > degree - i; --j)
                dd[j] = (dd[j] - dd[j - 1]) * (S(1.0) / (params[j] - params[j + i - degree - 1]));
        P value = dd[degree], derivative = points[0] * S(0.0);
        for (size_t i = degree; i >= 1; --i) {
            const S d = u - params[i - 1];
            derivative = derivative * d + value;
            value = value * d + dd[i - 1];
        }
        return {value, derivative};
    }

    template <class S, class P>
    static std::vector<S> PointParams(const std::vector<P> &points, bool closed) {
        const size_t n = points.size();
        std::vector<S> params{S(0.0)};
        for (size_t k = 1; k <= (closed ? n : n - 1); ++k) {
            const S d = Norm(points[k % n] - points[k - 1]);
            if (!(ValueOf(d) > 0.0))
                throw std::invalid_argument("Spline: two following points at one place");
            params.push_back(params.back() + d);
        }
        return params;
    }

    // OCC's Geom2dAPI_Interpolate (the style "clamped") as netgen calls it, its quirks kept: a point without a tangent
    // gets the first given one, the given tangents are scaled to the L1 norm of a Lagrange derivative (ScaleTangents),
    // an end without one gets the derivative of the cubic through its four points, a given tangent makes a double knot;
    // a periodic curve is C1 at its start only and comes here in a clamped form
    template <class S, class P>
    static Curve<S, P> InterpolateOcc(const std::vector<P> &points, const std::vector<size_t> &tangentAt, const std::vector<P> &tangents,
                                      bool closed, const std::vector<TangentSetting<S>> &settings) {
        const size_t n = points.size();
        Curve<S, P> f;
        f.closed = closed;
        f.tangentAt = tangentAt;
        f.params = PointParams<S>(points, closed);
        const P zero = points[0] * S(0.0);
        const bool request = !tangentAt.empty();
        std::vector<P> t(n, zero);
        std::vector<char> given(n, 0);
        std::vector<S> tension(n, S(1.0));
        if (request) {
            size_t first = 0;
            for (size_t i = 0; i < tangentAt.size(); ++i)
                if (tangentAt[i] < tangentAt[first])
                    first = i;
            std::fill(t.begin(), t.end(), tangents[first]);
            for (size_t i = 0; i < tangentAt.size(); ++i) {
                t[tangentAt[i]] = tangents[i];
                given[tangentAt[i]] = 1;
                if (i < settings.size())
                    tension[tangentAt[i]] = settings[i].tension;
            }
            const size_t degree = n == 2 ? 1 : 2;
            size_t from = 0;
            for (size_t i = 0; i < n; ++i) {
                if (!given[i])
                    continue;
                const P d = Lagrange(f.params[i], degree, &points[from], &f.params[from]).second;
                t[i] = t[i] * (L1(d) / L1(t[i]) * tension[i]);
                if (i != 0)
                    ++from;
                from = std::min(from, n - 1 - degree);
            }
        }
        struct Row {
            S u;
            size_t k;
            P data;
        };
        std::vector<Row> rows;
        if (!closed && n == 2 && !request) {
            f.degree = 1;
            f.knots = {f.params[0], f.params[0], f.params[1], f.params[1]};
            f.poles = points;
            return f;
        }
        if (!closed && n == 3 && !request) {
            f.degree = 2;
            f.knots = {f.params[0], f.params[0], f.params[0], f.params[2], f.params[2], f.params[2]};
            for (size_t i = 0; i < 3; ++i)
                rows.push_back({f.params[i], 0, points[i]});
        } else {
            f.degree = 3;
            const S period = closed ? f.params[n] - f.params[0] : S(0.0);
            const size_t degree = n == 3 ? 2 : 3;
            const auto build = [&](size_t i, size_t from) { t[i] = Lagrange(f.params[i], degree, &points[from], &f.params[from]).second; };
            if (n >= 3 && !given[0])
                build(0, 0);
            if (!closed && n >= 3 && !given[n - 1])
                build(n - 1, n - 1 - degree);
            rows.push_back({f.params[0], 0, points[0]});
            rows.push_back({f.params[0], 1, t[0]});
            f.knots.assign(closed ? 2 : 4, closed ? f.params[n - 1] - period : f.params[0]);
            if (closed)
                f.knots.insert(f.knots.end(), 2, f.params[0]);
            for (size_t i = 1; i < (closed ? n : n - 1); ++i) {
                rows.push_back({f.params[i], 0, points[i]});
                f.knots.push_back(f.params[i]);
                if (given[i]) {
                    rows.push_back({f.params[i], 1, t[i]});
                    f.knots.push_back(f.params[i]);
                }
            }
            const S end = f.params.back();
            rows.push_back({end, 1, closed ? t[0] : t[n - 1]});
            rows.push_back({end, 0, closed ? points[0] : points[n - 1]});
            f.knots.insert(f.knots.end(), closed ? 2 : 4, end);
            if (closed)
                f.knots.insert(f.knots.end(), 2, f.params[1] + period);
        }
        const size_t m = rows.size();
        std::vector<std::vector<S>> a(m, std::vector<S>(m, S(0.0)));
        f.poles.assign(m, zero);
        for (size_t r = 0; r < m; ++r) {
            const size_t span = FindSpan(f.knots, f.degree, m, rows[r].u);
            const std::vector<std::vector<S>> d = BasisDerivatives(f.knots, f.degree, span, rows[r].u, rows[r].k);
            for (size_t j = 0; j <= f.degree; ++j)
                a[r][span - f.degree + j] = d[rows[r].k][j];
            f.poles[r] = rows[r].data;
        }
        if (!SolveDense(std::move(a), f.poles))
            throw std::invalid_argument("Spline: these points and tangents give no spline");
        if (closed) {
            // OCC's periodic curve takes all but the last two poles round again; clamped at both ends by one more
            // knot there, the knot and pole beyond each end dropped
            f.poles[m - 2] = f.poles[0];
            f.poles[m - 1] = f.poles[1];
            InsertKnot(f.knots, f.poles, 3, f.params[n]);
            InsertKnot(f.knots, f.poles, 3, f.params[0]);
            f.knots.erase(f.knots.begin());
            f.knots.front() = f.params[0];
            f.poles.erase(f.poles.begin());
            f.knots.pop_back();
            f.knots.back() = f.params[n];
            f.poles.pop_back();
        }
        return f;
    }

    // dim unknowns per pole, its coordinates in order
    template <class S, class P>
    struct QuinticSystem {
        static constexpr size_t dim = IsSpatial<P> ? 3 : 2;
        std::vector<S> params, knots;
        std::vector<size_t> multiplicity;
        size_t poleCount = 0;
        std::vector<std::vector<S>> a;
        std::vector<S> b;

        size_t Span(size_t i, bool left) const {
            const size_t span = FindSpan(knots, 5, poleCount, params[i]);
            return left && i > 0 && i + 1 < params.size() ? span - multiplicity[i] : span;
        }
        void Put(size_t i, bool left, size_t k, const P &w, double sign) {
            const size_t span = Span(i, left);
            const std::vector<std::vector<S>> d = BasisDerivatives(knots, 5, span, params[i], k);
            std::vector<S> &row = a.back();
            for (size_t j = 0; j <= 5; ++j) {
                const size_t c = dim * (span - 5 + j);
                row[c] = row[c] + d[k][j] * w.x * S(sign);
                row[c + 1] = row[c + 1] + d[k][j] * w.y * S(sign);
                if constexpr (dim == 3)
                    row[c + 2] = row[c + 2] + d[k][j] * w.z * S(sign);
            }
        }
        static P Unit(size_t c) {
            if constexpr (dim == 3)
                return P{S(c == 0 ? 1.0 : 0.0), S(c == 1 ? 1.0 : 0.0), S(c == 2 ? 1.0 : 0.0)};
            else
                return P{S(c == 0 ? 1.0 : 0.0), S(c == 1 ? 1.0 : 0.0)};
        }
        void Along(size_t i, bool left, size_t k, const P &w, const S &value) {
            a.emplace_back(dim * poleCount, S(0.0));
            b.push_back(value);
            Put(i, left, k, w, 1.0);
        }
        void Is(size_t i, bool left, size_t k, const P &v) {
            Along(i, left, k, Unit(0), v.x);
            Along(i, left, k, Unit(1), v.y);
            if constexpr (dim == 3)
                Along(i, left, k, Unit(2), v.z);
        }
        void Same(size_t i, bool left, size_t j, bool otherLeft, size_t k, const P &w) {
            a.emplace_back(dim * poleCount, S(0.0));
            b.push_back(S(0.0));
            Put(i, left, k, w, 1.0);
            Put(j, otherLeft, k, w, -1.0);
        }
        void Same(size_t i, bool left, size_t j, bool otherLeft, size_t k) {
            for (size_t c = 0; c < dim; ++c)
                Same(i, left, j, otherLeft, k, Unit(c));
        }
        std::vector<P> Solved() {
            if (!SolveDense(a, b))
                throw std::invalid_argument("Spline: these points and tangents give no spline");
            std::vector<P> poles;
            for (size_t j = 0; j < poleCount; ++j)
                if constexpr (dim == 3)
                    poles.push_back(P{b[3 * j], b[3 * j + 1], b[3 * j + 2]});
                else
                    poles.push_back(P{b[2 * j], b[2 * j + 1]});
            a.clear();
            b.clear();
            return poles;
        }
    };

    template <class S, class P>
    static std::vector<P> QuinticPoles(QuinticSystem<S, P> &q, const std::vector<P> &points, const std::vector<char> &given,
                                       const std::vector<P> &direction, const std::vector<P> &bends, const std::vector<S> &speed,
                                       const std::vector<TangentSetting<S>> &setting, bool closed) {
        const size_t n = points.size(), last = q.params.size() - 1;
        const P zero = points[0] * S(0.0);
        for (size_t i = 0; i <= last; ++i)
            q.Is(i, i == last, 0, points[i % n]);
        for (size_t i = 0; i < n; ++i) {
            const P d = direction[i], normal = bends[i], derivative = d * speed[i];
            const std::optional<S> curvature = setting[i].curvature;
            if (!closed && (i == 0 || i == n - 1)) {
                const size_t at = i == 0 ? 0 : last;
                const bool left = at == last;
                if (!given[i]) {
                    q.Is(at, left, 3, zero);
                    q.Is(at, left, 4, zero);
                    continue;
                }
                q.Is(at, left, 1, derivative);
                if (curvature) {
                    q.Along(at, left, 2, normal, *curvature * speed[i] * speed[i]);
                    q.Along(at, left, 2, d, S(0.0));
                    if constexpr (IsSpatial<P>)
                        q.Along(at, left, 2, Cross(d, normal), S(0.0));
                } else
                    q.Is(at, left, 3, zero);
                continue;
            }
            const bool seam = closed && i == 0;
            const size_t other = seam ? last : i;
            if (!given[i]) {
                if (seam)
                    for (size_t k = 1; k <= 4; ++k)
                        q.Same(i, false, other, true, k);
                continue;
            }
            q.Is(i, false, 1, derivative);
            if (seam)
                q.Is(other, true, 1, derivative);
            if (curvature) {
                const S across = *curvature * speed[i] * speed[i];
                q.Along(i, false, 2, normal, across);
                if (seam) {
                    q.Along(other, true, 2, normal, across);
                    q.Same(i, false, other, true, 2, d);
                    if constexpr (IsSpatial<P>)
                        q.Same(i, false, other, true, 2, Cross(d, normal));
                }
                q.Along(i, false, 2, d, S(0.0));
                if constexpr (IsSpatial<P>)
                    q.Along(i, false, 2, Cross(d, normal), S(0.0));
            } else if (seam) {
                q.Same(i, false, other, true, 2);
                q.Same(i, false, other, true, 3);
            }
        }
        return q.Solved();
    }

    template <class S, class P>
    static Curve<S, P> InterpolateQuintic(const std::vector<P> &points, const std::vector<size_t> &tangentAt, const std::vector<P> &tangents,
                                          const std::vector<TangentSetting<S>> &settings, bool closed, const std::vector<S> &params);

    // the unit normal a curvature radius bends along: in the plane left of the tangent; in space toward where the spline
    // without the radius bends there, which a straight point does not have
    template <class S, class P>
    static std::vector<P> Bends(const std::vector<P> &points, const std::vector<size_t> &tangentAt, const std::vector<P> &tangents,
                                const std::vector<TangentSetting<S>> &settings, bool closed, const std::vector<S> &params,
                                const std::vector<P> &direction, const std::vector<TangentSetting<S>> &setting) {
        const size_t n = points.size(), last = params.size() - 1;
        std::vector<P> out(n, points[0] * S(0.0));
        if constexpr (IsSpatial<P>) {
            if (std::none_of(setting.begin(), setting.end(), [](const TangentSetting<S> &s) { return s.curvature.has_value(); }))
                return out;
            std::vector<TangentSetting<S>> plain = settings;
            for (TangentSetting<S> &s : plain)
                s.curvature.reset();
            const Curve<S, P> without = InterpolateQuintic<S>(points, tangentAt, tangents, plain, closed, params);
            for (size_t i = 0; i < n; ++i) {
                if (!setting[i].curvature)
                    continue;
                const S u = params[!closed && i == n - 1 ? last : i];
                const P speed = without.At(u, 1), bend = without.At(u, 2);
                const P across = bend - direction[i] * Dot(bend, direction[i]);
                if (!(Norm(across) / Dot(speed, speed) * (params[last] - params[0]) > 1e-9))
                    throw std::invalid_argument("Spline: at point " + std::to_string(i) + " the spline runs straight without its curvature "
                                                "radius, so the radius has no plane to bend in");
                out[i] = across * (S(1.0) / Norm(across));
            }
        } else {
            for (size_t i = 0; i < n; ++i)
                out[i] = P{S(0.0) - direction[i].y, direction[i].x};
        }
        return out;
    }

    template <class S, class P>
    static Curve<S, P> InterpolateQuintic(const std::vector<P> &points, const std::vector<size_t> &tangentAt, const std::vector<P> &tangents,
                                          const std::vector<TangentSetting<S>> &settings, bool closed, const std::vector<S> &params) {
        const size_t n = points.size();
        QuinticSystem<S, P> q;
        q.params = params;
        const size_t last = q.params.size() - 1;
        std::vector<char> given(n, 0);
        std::vector<P> direction(n, points[0] * S(0.0));
        std::vector<TangentSetting<S>> setting(n);
        for (size_t t = 0; t < tangentAt.size(); ++t) {
            given[tangentAt[t]] = 1;
            direction[tangentAt[t]] = tangents[t] * (S(1.0) / Norm(tangents[t]));
            if (t < settings.size())
                setting[tangentAt[t]] = settings[t];
        }
        std::vector<S> speed(n, S(0.0));
        if (!tangentAt.empty()) {
            const Curve<S, P> natural =
                InterpolateQuintic<S>(points, std::vector<size_t>{}, std::vector<P>{}, std::vector<TangentSetting<S>>{}, closed, q.params);
            for (size_t i = 0; i < n; ++i)
                if (given[i])
                    speed[i] = setting[i].tension * Norm(natural.At(q.params[!closed && i == n - 1 ? last : i], 1));
        }
        q.multiplicity.assign(q.params.size(), 6);
        q.knots.assign(6, q.params.front());
        for (size_t i = 1; i < last; ++i) {
            q.multiplicity[i] = !given[i] ? 1 : setting[i].curvature ? 3 : 2;
            q.knots.insert(q.knots.end(), q.multiplicity[i], q.params[i]);
        }
        q.knots.insert(q.knots.end(), 6, q.params.back());
        q.poleCount = q.knots.size() - 6;
        Curve<S, P> f;
        f.degree = 5;
        f.closed = closed;
        f.tangentAt = tangentAt;
        f.params = q.params;
        f.knots = q.knots;
        if (n == 2 && tangentAt.empty()) {
            for (size_t j = 0; j <= 5; ++j)
                f.poles.push_back(points[0] + (points[1] - points[0]) * S((double)j / 5.0));
            return f;
        }
        f.poles = QuinticPoles(q, points, given, direction, Bends<S>(points, tangentAt, tangents, settings, closed, q.params, direction, setting),
                               speed, setting, closed);
        // exact by construction: 5 (q1 - q0) / (u6 - u1) = 5 (q[m-1] - q[m-2]) / (u[m+4] - u[m-1])
        if (closed) {
            const size_t m = f.poles.size();
            f.poles.front() = f.poles.back() = points[0];
            f.poles[m - 2] = f.poles[m - 1] - (f.poles[1] - f.poles[0]) * ((f.knots[m + 4] - f.knots[m - 1]) / (f.knots[6] - f.knots[1]));
        }
        return f;
    }

    // parameters are chord lengths, so a unit tangent is a derivative of length 1; the knots average the parameters of
    // all conditions, a parameter with a derivative condition counted twice, which keeps the system regular. A closed
    // curve without tangents takes its parameters as knots: the C2 periodic cubic, whichever point comes first
    template <class S, class P>
    Curve<S, P> Interpolate(const std::vector<P> &points, const std::vector<size_t> &tangentAt, const std::vector<P> &tangents, bool closed,
                            SplineStyle style, const std::vector<TangentSetting<S>> &settings) {
        const size_t m = points.size();
        if (m < (closed ? 3 : 2))
            throw std::invalid_argument(closed ? "Spline: a closed spline needs three points" : "Spline: two points at least");
        for (size_t t : tangentAt)
            if (t >= m)
                throw std::invalid_argument("Spline: a tangent at a point it does not have");
        if (style == SplineStyle::Quintic)
            return InterpolateQuintic<S>(points, tangentAt, tangents, settings, closed, PointParams<S>(points, closed));
        for (const TangentSetting<S> &s : settings)
            if (s.curvature)
                throw std::invalid_argument("Spline: a curvature radius needs style 'quintic'");
        if (style == SplineStyle::Clamped)
            return InterpolateOcc<S>(points, tangentAt, tangents, closed, settings);
        Curve<S, P> f;
        f.closed = closed;
        f.tangentAt = tangentAt;
        f.params = PointParams<S>(points, closed);
        std::vector<P> scaled = tangents;
        for (size_t t = 0; t < settings.size(); ++t)
            scaled[t] = scaled[t] * settings[t].tension;
        struct Row {
            S u;
            size_t k;
            const P *data;
        };
        std::vector<Row> rows;
        for (size_t k = 0; k < f.params.size(); ++k)
            rows.push_back({f.params[k], 0, &points[k % m]});
        for (size_t t = 0; t < tangentAt.size(); ++t)
            rows.push_back({f.params[tangentAt[t]], 1, &scaled[t]});
        const S end = f.params.back();
        if (closed)
            for (size_t k : {1, 2})
                rows.push_back({S(0.0), k, nullptr});
        const size_t n = rows.size();
        f.degree = std::min<size_t>(3, n - 1);
        const size_t p = f.degree;
        std::vector<S> sites;
        for (const Row &r : rows)
            sites.push_back(!r.data && r.k == 2 ? end : r.u);
        std::sort(sites.begin(), sites.end(), [](const S &a, const S &b) { return ValueOf(a) < ValueOf(b); });
        f.knots.assign(p + 1, S(0.0));
        if (closed && tangentAt.empty())
            f.knots.insert(f.knots.end(), f.params.begin() + 1, f.params.end() - 1);
        else
            for (size_t j = 1; j + p < n; ++j) {
                S s(0.0);
                for (size_t i = j; i < j + p; ++i)
                    s = s + sites[i];
                f.knots.push_back(s / S((double)p));
            }
        f.knots.insert(f.knots.end(), p + 1, end);
        const P zero = points[0] * S(0.0);
        std::vector<std::vector<S>> a(n, std::vector<S>(n, S(0.0)));
        f.poles.assign(n, zero);
        for (size_t r = 0; r < n; ++r) {
            const Row &row = rows[r];
            const auto put = [&](const S &u, double sign) {
                const size_t span = FindSpan(f.knots, p, n, u);
                const std::vector<std::vector<S>> d = BasisDerivatives(f.knots, p, span, u, row.k);
                for (size_t j = 0; j <= p; ++j)
                    a[r][span - p + j] = a[r][span - p + j] + d[row.k][j] * S(sign);
            };
            put(row.u, 1.0);
            if (row.data)
                f.poles[r] = *row.data;
            else
                put(end, -1.0);
        }
        if (!SolveDense(std::move(a), f.poles))
            throw std::invalid_argument("Spline: these points and tangents give no spline");
        return f;
    }

    template <class P>
    Curve<double, P> InterpolatedCurve(const std::vector<P> &pts, const std::map<size_t, P> &tangents, bool periodic, double tol,
                                       SplineStyle style, const std::map<size_t, TangentSetting<double>> &settings) {
        CheckSpline(pts, tangents, periodic, tol, settings);
        std::vector<size_t> at;
        std::vector<P> given;
        std::vector<TangentSetting<double>> set;
        for (const auto &[i, v] : tangents) {
            at.push_back(i);
            given.push_back(style == SplineStyle::Clamped ? v : Normalized(v));
            const auto s = settings.find(i);
            set.push_back(s == settings.end() ? TangentSetting<double>{} : s->second);
        }
        return Interpolate<double, P>(pts, at, given, periodic, style, set);
    }

    // each piece in Bezier form (knots of multiplicity 7): its inner poles from its ends' derivatives over its length h
    template <class P>
    Curve<double, P> SepticHermiteOf(const std::vector<P> &points, const std::vector<double> &params, const std::vector<P> &d1, const std::vector<P> &d2,
                                     const std::vector<P> &d3) {
        Curve<double, P> f;
        f.degree = 7;
        f.params = params;
        f.knots.assign(8, params.front());
        f.poles.push_back(points.front());
        for (size_t i = 0; i + 1 < points.size(); ++i) {
            const double h = params[i + 1] - params[i], h2 = h * h, h3 = h2 * h;
            const P &a = points[i], &b = points[i + 1];
            f.poles.push_back(a + d1[i] * (h / 7.0));
            f.poles.push_back(a + d1[i] * (2.0 * h / 7.0) + d2[i] * (h2 / 42.0));
            f.poles.push_back(a + d1[i] * (3.0 * h / 7.0) + d2[i] * (h2 / 14.0) + d3[i] * (h3 / 210.0));
            f.poles.push_back(b - d1[i + 1] * (3.0 * h / 7.0) + d2[i + 1] * (h2 / 14.0) - d3[i + 1] * (h3 / 210.0));
            f.poles.push_back(b - d1[i + 1] * (2.0 * h / 7.0) + d2[i + 1] * (h2 / 42.0));
            f.poles.push_back(b - d1[i + 1] * (h / 7.0));
            f.poles.push_back(b);
            f.knots.insert(f.knots.end(), i + 2 < points.size() ? 7 : 8, params[i + 1]);
        }
        return f;
    }

    Curve<double, Vertex> SepticHermite(const std::vector<Vertex> &points, const std::vector<double> &params, const std::vector<Vertex> &d1,
                                        const std::vector<Vertex> &d2, const std::vector<Vertex> &d3) {
        return SepticHermiteOf(points, params, d1, d2, d3);
    }

    Curve<double, Vector3> SepticHermite(const std::vector<Vector3> &points, const std::vector<double> &params, const std::vector<Vector3> &d1,
                                         const std::vector<Vector3> &d2, const std::vector<Vector3> &d3) {
        return SepticHermiteOf(points, params, d1, d2, d3);
    }

    template Curve<double, Vertex> InterpolatedCurve<Vertex>(const std::vector<Vertex> &pts, const std::map<size_t, Vertex> &tangents,
                                                             bool periodic, double tol, SplineStyle style,
                                                             const std::map<size_t, TangentSetting<double>> &settings);
    template Curve<double, Vector3> InterpolatedCurve<Vector3>(const std::vector<Vector3> &pts, const std::map<size_t, Vector3> &tangents,
                                                               bool periodic, double tol, SplineStyle style,
                                                               const std::map<size_t, TangentSetting<double>> &settings);
    template bool SolveDense<double, Vertex>(std::vector<std::vector<double>> a, std::vector<Vertex> &b);
    template bool SolveDense<double, Vector3>(std::vector<std::vector<double>> a, std::vector<Vector3> &b);
    template Curve<double, Vector3> Interpolate<double, Vector3>(const std::vector<Vector3> &points, const std::vector<size_t> &tangentAt,
                                                                 const std::vector<Vector3> &tangents, bool closed, SplineStyle style,
                                                                 const std::vector<TangentSetting<double>> &settings);
    template Curve<double, Vertex> Interpolate<double, Vertex>(const std::vector<Vertex> &points, const std::vector<size_t> &tangentAt,
                                                               const std::vector<Vertex> &tangents, bool closed, SplineStyle style,
                                                               const std::vector<TangentSetting<double>> &settings);

#ifdef PLANEX_CONSTRAINTS
    template Curve<cs::Dual, cs::DualVector> Interpolate<cs::Dual, cs::DualVector>(const std::vector<cs::DualVector> &points,
                                                                                   const std::vector<size_t> &tangentAt,
                                                                                   const std::vector<cs::DualVector> &tangents, bool closed,
                                                                                   SplineStyle style,
                                                                                   const std::vector<TangentSetting<cs::Dual>> &settings);
#endif

}
