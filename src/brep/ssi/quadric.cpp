// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/ssi/quadric.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <variant>

namespace planex2d::ssi {

    namespace {

        using Matrix4 = std::array<std::array<double, 4>, 4>;

        // vectors[i][j]: component i of the eigenvector of values[j]
        struct Eigen4 {
            std::array<double, 4> values;
            Matrix4 vectors;
        };

        // the cyclic Jacobi method: each off-diagonal entry rotated to 0 in turn, sweeps until they are rounding of the
        // matrix's size
        Eigen4 EigenOf(Matrix4 a) {
            Matrix4 v{};
            double size = 0.0;
            for (int i = 0; i < 4; ++i) {
                v[i][i] = 1.0;
                for (int j = 0; j < 4; ++j)
                    size += a[i][j] * a[i][j];
            }
            for (int sweep = 0; sweep < 64; ++sweep) {
                double off = 0.0;
                for (int p = 0; p < 4; ++p)
                    for (int q = p + 1; q < 4; ++q)
                        off += a[p][q] * a[p][q];
                if (off <= std::numeric_limits<double>::epsilon() * std::numeric_limits<double>::epsilon() * size)
                    break;
                for (int p = 0; p < 4; ++p)
                    for (int q = p + 1; q < 4; ++q) {
                        if (a[p][q] == 0.0)
                            continue;
                        const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                        const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                        const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                        for (int k = 0; k < 4; ++k) {
                            const double kp = a[k][p], kq = a[k][q];
                            a[k][p] = c * kp - s * kq;
                            a[k][q] = s * kp + c * kq;
                        }
                        for (int k = 0; k < 4; ++k) {
                            const double pk = a[p][k], qk = a[q][k];
                            a[p][k] = c * pk - s * qk;
                            a[q][k] = s * pk + c * qk;
                        }
                        for (int k = 0; k < 4; ++k) {
                            const double kp = v[k][p], kq = v[k][q];
                            v[k][p] = c * kp - s * kq;
                            v[k][q] = s * kp + c * kq;
                        }
                    }
            }
            return {{a[0][0], a[1][1], a[2][2], a[3][3]}, v};
        }

        // |x - d|^2 - (1 + t^2) ((x - d).a)^2 - 2 r t (x - d).a - r^2: a cylinder of radius r for t = 0, else a cone of half-angle
        // atan(t) whose radius at d is r
        Quadric AboutAxis(const Vector3 &d, const Vector3 &a, double r, double t) {
            const Matrix3 m = Matrix3::Identity().Minus(Matrix3::Outer(a).Scaled(1.0 + t * t));
            const Vector3 md = m.Times(d);
            return {m, -(md + a * (r * t)), Dot(d, md) + 2.0 * r * t * Dot(a, d), r};
        }

        Quadric Sized(Quadric s) {
            for (const std::array<double, 3> &row : s.q.m)
                for (double x : row)
                    s.qSize = std::max(s.qSize, std::abs(x));
            s.bSize = Norm(s.b);
            s.kSize = std::abs(s.k) + s.r * s.r;
            return s;
        }

    }

    // each coefficient's error bounded from its terms; the discriminant's error from theirs, to first order. A term is a
    // product of three numbers summed in two stages (six rounded operations), nine of them at up to three times the largest,
    // each with an entry of the quadric that is a difference of two surfaces' rounded entries: 36 half units of the last
    // place and as many again for the entries, 32 units as the bound
    Quadratic Quadric::Along(const Vector3 &p, const Vector3 &d) const {
        const Vector3 dq = q.Times(d), y = p - c;
        Quadratic out{Dot(d, dq), 2.0 * (Dot(y, dq) + Dot(b, d)), Value(p)};
        const double eps = 32.0 * std::numeric_limits<double>::epsilon(), lp = Norm(y), ld = Norm(d);
        out.errA = eps * qSize * ld * ld;
        out.errB = 2.0 * eps * (qSize * lp * ld + bSize * ld);
        out.errC = eps * (qSize * lp * lp + 2.0 * bSize * lp + kSize);
        out.rounding = 2.0 * std::abs(out.b) * out.errB + 4.0 * (std::abs(out.a) * out.errC + std::abs(out.c) * out.errA) +
                       eps * (out.b * out.b + 4.0 * std::abs(out.a * out.c));
        out.discriminant = out.b * out.b - 4.0 * out.a * out.c;
        if (std::abs(out.a) <= out.errA)
            return out;
        // again from the base point where the slope is 0, the same bounds there: kept where its rounding is the lesser
        const Vector3 y0 = y - d * (0.5 * out.b / out.a);
        const double b0 = 2.0 * (Dot(y0, dq) + Dot(b, d)), c0 = Dot(y0, q.Times(y0)) + 2.0 * Dot(b, y0) + k - r * r, l0 = Norm(y0);
        const double errB0 = 2.0 * eps * (qSize * l0 * ld + bSize * ld), errC0 = eps * (qSize * l0 * l0 + 2.0 * bSize * l0 + kSize);
        const double rounding0 = 2.0 * std::abs(b0) * errB0 + 4.0 * (std::abs(out.a) * errC0 + std::abs(c0) * out.errA) + eps * (b0 * b0 + 4.0 * std::abs(out.a * c0));
        if (rounding0 < out.rounding) {
            out.rounding = rounding0;
            out.discriminant = b0 * b0 - 4.0 * out.a * c0;
        }
        // a cone's about its tip: with m = y x d 4 (slope^2 |axis x m|^2 - (axis . m)^2); b * b and 4 a c share the more digits the nearer the
        // cone is to flat or to a line
        if (slope != 0.0) {
            const Vector3 m = Cross(y, d), w = Cross(axis, m);
            // the bound above: of the points' own rounding too, by which a place beside a fold is known
            const double err = eps * (Norm(p) + Norm(c)) * ld, s = slope * slope, along = Dot(axis, m);
            const double tipRounding = 4.0 * (s * (2.0 * Norm(w) * err + eps * Dot(w, w)) + 2.0 * std::abs(along) * err + eps * along * along);
            if (tipRounding < out.rounding) {
                out.rounding = tipRounding;
                out.discriminant = 4.0 * (s * Dot(w, w) - along * along);
            }
        }
        return out;
    }

    // x - c = (x - to) + (to - c); its sizes grown by the shift's terms
    Quadric Quadric::About(const Vector3 &to) const {
        const Vector3 shift = to - c;
        if (Dot(shift, shift) == 0.0)
            return *this;
        const Vector3 qs = q.Times(shift);
        const double l = Norm(shift);
        return {q, b + qs, k + Dot(shift, qs) + 2.0 * Dot(b, shift), r, qSize, bSize + 3.0 * qSize * l, kSize + 3.0 * qSize * l * l + 2.0 * bSize * l, to};
    }

    Quadric PlaneQuadric(const Vector3 &n, double w) { return Sized(Quadric{Matrix3{}, n * 0.5, w, 0.0}); }

    // the form in (x / scale, 1), its entries of one order; rank 2 within its rounding (32 units per entry, four entries: 128);
    // the planes (n, w), n.x + w = 0, are sqrt(mu+) e+ -+ sqrt(-mu-) e-. Their normals' cross product is known to twice the
    // rounding: within it the planes are parallel, or one is the plane at infinity (a moved copy's difference is one plane)
    std::optional<std::array<Quadric, 2>> Quadric::CrossingPlanes() const {
        const double scale = FormScale();
        const std::array<double, 3> bb{b.x, b.y, b.z};
        Matrix4 m{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j)
                m[i][j] = q.m[i][j];
            m[i][3] = m[3][i] = bb[(size_t)i] / scale;
        }
        m[3][3] = (k - r * r) / (scale * scale);
        const Eigen4 eigen = EigenOf(m);
        std::array<int, 4> order{0, 1, 2, 3};
        std::sort(order.begin(), order.end(), [&](int x, int y) { return std::abs(eigen.values[(size_t)x]) < std::abs(eigen.values[(size_t)y]); });
        const double rounding = FormRounding();
        const double lo = eigen.values[(size_t)order[2]], hi = eigen.values[(size_t)order[3]];
        if (std::abs(eigen.values[(size_t)order[1]]) > rounding || std::abs(lo) <= rounding || (lo > 0.0) == (hi > 0.0))
            return std::nullopt;
        const int plus = lo > 0.0 ? order[2] : order[3], minus = lo > 0.0 ? order[3] : order[2];
        const double sp = std::sqrt(eigen.values[(size_t)plus]), sm = std::sqrt(-eigen.values[(size_t)minus]);
        std::array<Vector3, 2> normal;
        std::array<double, 2> w;
        for (int s = 0; s < 2; ++s) {
            const double side = s == 0 ? -sm : sm;
            const auto at = [&](int i) { return sp * eigen.vectors[(size_t)i][(size_t)plus] + side * eigen.vectors[(size_t)i][(size_t)minus]; };
            normal[(size_t)s] = {at(0), at(1), at(2)};
            w[(size_t)s] = at(3);
        }
        if (Norm(Cross(normal[0], normal[1])) <= 2.0 * rounding)
            return std::nullopt;
        // about c; written about the origin
        const Vector3 n0 = normal[0] * (1.0 / scale), n1 = normal[1] * (1.0 / scale);
        return std::array<Quadric, 2>{PlaneQuadric(n0, w[0] - Dot(n0, c)), PlaneQuadric(n1, w[1] - Dot(n1, c))};
    }

    // about its apex: no other terms, its rounding falls with the distance to the apex. Against another kind only: two nearly
    // equal cones keep their radii apart about the origin (`Minus`)
    Quadric ConeAboutApex(const ConeMap &c, const Vector3 &origin) {
        Quadric out = Sized(AboutAxis(Vector3{0.0, 0.0, 0.0}, c.frame.Normal(), 0.0, std::tan(c.halfAngle)));
        out.c = c.frame.Origin() - origin;
        out.axis = c.frame.Normal();
        out.slope = std::tan(c.halfAngle);
        return out;
    }

    // a cone's frame lies at its tip, its radius 0 there. A sphere about its centre and a cylinder about the point of its
    // axis nearest the origin: written about the origin their terms grow with the distance to it and cancel on the surface
    std::optional<Quadric> QuadricOf(const SurfaceMap &map, const Vector3 &origin) {
        if (const PlaneMap *p = std::get_if<PlaneMap>(&map)) {
            const Vector3 n = p->frame.Normal(), d = p->frame.Origin() - origin;
            Quadric out = Sized(Quadric{Matrix3{}, n * 0.5, -Dot(n, d), 0.0});
            // the constant's rounding is that of its terms, which cancel where the plane passes close to the origin
            out.kSize = Norm(d);
            return out;
        }
        if (const SphereMap *s = std::get_if<SphereMap>(&map)) {
            Quadric out = Sized(Quadric{Matrix3::Identity(), Vector3{}, 0.0, s->radius});
            out.c = s->frame.Origin() - origin;
            return out;
        }
        if (const CylinderMap *c = std::get_if<CylinderMap>(&map)) {
            const Vector3 d = c->frame.Origin() - origin, a = c->frame.Normal();
            Quadric out = Sized(AboutAxis(Vector3{}, a, c->radius, 0.0));
            out.c = d - a * Dot(d, a);
            return out;
        }
        if (const ConeMap *c = std::get_if<ConeMap>(&map))
            return Sized(AboutAxis(c->frame.Origin() - origin, c->frame.Normal(), 0.0, std::tan(c->halfAngle)));
        return std::nullopt;
    }

}
