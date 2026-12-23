// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/blendedpatch.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace planex2d {

    namespace {

        using Point = HomogeneousCurve::Point;
        // [power of U][power of V]
        using Net = std::vector<std::vector<Point>>;

        // value and derivative at 0, value and derivative at 1, by powers
        constexpr std::array<std::array<double, 4>, 4> hermite{{{1.0, 0.0, -3.0, 2.0}, {0.0, 1.0, -2.0, 1.0}, {0.0, 0.0, 3.0, -2.0}, {0.0, 0.0, -1.0, 1.0}}};

        void Add(Point &to, const Point &p, double factor) {
            for (size_t x = 0; x < 4; ++x)
                to[x] += p[x] * factor;
        }

        std::vector<Point> Bernstein(const std::vector<Point> &powers) {
            const size_t n = powers.size() - 1;
            std::vector<Point> out(n + 1, Point{});
            for (size_t i = 0; i <= n; ++i) {
                double share = 1.0;
                for (size_t k = 0; k <= i; ++k) {
                    Add(out[i], powers[k], share);
                    share *= (double)(i - k) / (double)(n - k == 0 ? 1 : n - k);
                }
            }
            return out;
        }

        // highest powers that are the sums' rounding are none
        size_t DegreeOf(const std::vector<double> &sizes) {
            const double rounding = 1e3 * std::numeric_limits<double>::epsilon() * *std::max_element(sizes.begin(), sizes.end());
            size_t n = sizes.size() - 1;
            while (n > 1 && sizes[n] <= rounding)
                --n;
            return n;
        }

        double SizeOf(const Point &p) { return std::max({std::abs(p[0]), std::abs(p[1]), std::abs(p[2]), std::abs(p[3])}); }

        std::vector<double> KnotsOf(size_t degree) {
            std::vector<double> knots(degree + 1, 0.0);
            knots.insert(knots.end(), degree + 1, 1.0);
            return knots;
        }

    }

    HomogeneousCurve HomogeneousCurve::UnitArc(const Vector3 &from, const Vector3 &to) {
        const Vector3 middle = (from + to) * (1.0 / (1.0 + Dot(from, to)));
        const double w = std::sqrt(0.5 * (1.0 + Dot(from, to)));
        const Point a{from.x, from.y, from.z, 1.0}, b{middle.x * w, middle.y * w, middle.z * w, w}, c{to.x, to.y, to.z, 1.0};
        std::vector<Point> powers(3, Point{});
        for (const auto &[power, p, factor] : {std::tuple{0, a, 1.0}, {1, a, -2.0}, {1, b, 2.0}, {2, a, 1.0}, {2, b, -2.0}, {2, c, 1.0}})
            Add(powers[(size_t)power], p, factor);
        return HomogeneousCurve(std::move(powers));
    }

    HomogeneousCurve HomogeneousCurve::Hermite(const Point &a, const Point &da, const Point &b, const Point &db) {
        std::vector<Point> powers(4, Point{});
        for (size_t k = 0; k < 4; ++k)
            for (const auto &[i, p] : {std::pair{0, a}, {1, da}, {2, b}, {3, db}})
                Add(powers[k], p, hermite[(size_t)i][k]);
        return HomogeneousCurve(std::move(powers));
    }

    HomogeneousCurve HomogeneousCurve::Hermite(double a, double da, double b, double db, const Vector3 &along) {
        const auto at = [&](double x) { return Point{along.x * x, along.y * x, along.z * x, 0.0}; };
        return Hermite(at(a), at(da), at(b), at(db));
    }

    HomogeneousCurve::Point HomogeneousCurve::At(double t) const {
        Point out{};
        for (size_t k = powers.size(); k-- > 0;)
            for (size_t x = 0; x < 4; ++x)
                out[x] = out[x] * t + powers[k][x];
        return out;
    }

    HomogeneousCurve HomogeneousCurve::Slope() const {
        std::vector<Point> out(std::max<size_t>(powers.size() - 1, 1), Point{});
        for (size_t k = 1; k < powers.size(); ++k)
            Add(out[k - 1], powers[k], (double)k);
        return HomogeneousCurve(std::move(out));
    }

    HomogeneousCurve HomogeneousCurve::operator+(const HomogeneousCurve &o) const {
        std::vector<Point> out(std::max(powers.size(), o.powers.size()), Point{});
        for (const HomogeneousCurve *c : {this, &o})
            for (size_t k = 0; k < c->powers.size(); ++k)
                Add(out[k], c->powers[k], 1.0);
        return HomogeneousCurve(std::move(out));
    }

    HomogeneousCurve HomogeneousCurve::operator*(const std::vector<double> &factor) const {
        std::vector<Point> out(powers.size() + factor.size() - 1, Point{});
        for (size_t k = 0; k < powers.size(); ++k)
            for (size_t i = 0; i < factor.size(); ++i)
                Add(out[k + i], powers[k], factor[i]);
        return HomogeneousCurve(std::move(out));
    }

    HomogeneousCurve HomogeneousCurve::Weighted(const Vector3 &p) const {
        std::vector<Point> out;
        for (const Point &q : powers)
            out.push_back({p.x * q[3], p.y * q[3], p.z * q[3], q[3]});
        return HomogeneousCurve(std::move(out));
    }

    HomogeneousCurve HomogeneousCurve::WeightedAlong(const Vector3 &direction) const {
        std::vector<Point> out;
        for (const Point &q : powers)
            out.push_back({direction.x * q[3], direction.y * q[3], direction.z * q[3], 0.0});
        return HomogeneousCurve(std::move(out));
    }

    Curve<double, Vector3> HomogeneousCurve::ToCurve(const Vector3 &origin) const {
        std::vector<double> sizes;
        for (const Point &p : powers)
            sizes.push_back(SizeOf(p));
        std::vector<Point> kept(powers.begin(), powers.begin() + (std::ptrdiff_t)DegreeOf(sizes) + 1);
        Curve<double, Vector3> c;
        c.degree = kept.size() - 1;
        c.knots = KnotsOf(c.degree);
        for (const Point &p : Bernstein(kept)) {
            c.poles.push_back(origin + Vector3{p[0], p[1], p[2]} * (1.0 / p[3]));
            c.weights.push_back(p[3]);
        }
        return c;
    }

    BSplineMap BlendedPatch(const PatchBorder &top, const PatchBorder &bottom, const PatchBorder &left, const PatchBorder &right, const Vector3 &origin) {
        const std::array<const HomogeneousCurve *, 4> alongU{&top.curve, &top.across, &bottom.curve, &bottom.across}, alongV{&left.curve, &left.across, &right.curve, &right.across};
        size_t n = 4, m = 4;
        for (const HomogeneousCurve *c : alongU)
            n = std::max(n, c->Powers().size());
        for (const HomogeneousCurve *c : alongV)
            m = std::max(m, c->Powers().size());
        Net net(n, std::vector<Point>(m, Point{}));
        for (size_t k = 0; k < 4; ++k)
            for (size_t j = 0; j < 4; ++j) {
                for (size_t i = 0; i < alongU[k]->Powers().size(); ++i)
                    Add(net[i][j], alongU[k]->Powers()[i], hermite[k][j]);
                for (size_t i = 0; i < alongV[k]->Powers().size(); ++i)
                    Add(net[j][i], alongV[k]->Powers()[i], hermite[k][j]);
            }
        // what both sums hold: the corners' values, derivatives and twists
        for (size_t k = 0; k < 4; ++k) {
            const HomogeneousCurve slope = alongU[k]->Slope();
            const std::array<Point, 4> corner{alongU[k]->At(0.0), slope.At(0.0), alongU[k]->At(1.0), slope.At(1.0)};
            for (size_t l = 0; l < 4; ++l)
                for (size_t i = 0; i < 4; ++i)
                    for (size_t j = 0; j < 4; ++j)
                        Add(net[i][j], corner[l], -hermite[l][i] * hermite[k][j]);
        }
        std::vector<double> sizesU(n, 0.0), sizesV(m, 0.0);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < m; ++j) {
                sizesU[i] = std::max(sizesU[i], SizeOf(net[i][j]));
                sizesV[j] = std::max(sizesV[j], SizeOf(net[i][j]));
            }
        const size_t p = DegreeOf(sizesU), q = DegreeOf(sizesV);
        // a pole row's poles are one point, to the last digit: from the border's own
        const std::vector<Point> &first = top.curve.Powers();
        const bool isPole = std::ranges::all_of(first, [&](const Point &x) { return x[0] == first[0][0] * x[3] && x[1] == first[0][1] * x[3] && x[2] == first[0][2] * x[3]; });
        const Vector3 pole = origin + Vector3{first[0][0], first[0][1], first[0][2]};
        Net rows(p + 1);
        for (size_t j = 0; j <= q; ++j) {
            std::vector<Point> column;
            for (size_t i = 0; i <= p; ++i)
                column.push_back(net[i][j]);
            column = Bernstein(column);
            for (size_t i = 0; i <= p; ++i)
                rows[i].push_back(column[i]);
        }
        std::vector<Vector3> poles;
        std::vector<double> weights;
        for (const std::vector<Point> &row : rows) {
            const std::vector<Point> b = Bernstein(row);
            for (size_t j = 0; j <= q; ++j) {
                poles.push_back(j == 0 && isPole ? pole : origin + Vector3{b[j][0], b[j][1], b[j][2]} * (1.0 / b[j][3]));
                weights.push_back(b[j][3]);
            }
        }
        return BSplineMap(p, q, KnotsOf(p), KnotsOf(q), std::move(poles), std::move(weights), false, false);
    }

}
