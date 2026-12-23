// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/surfacebends.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>
#include <utility>

namespace planex2d {

    namespace {

        // the largest of each difference of a Bezier net, times the degrees and over the patch's sides: bounds of the partials (a derivative's
        // poles are the net's differences)
        template <class P>
        SurfaceBends::Bend NetBend(const std::vector<P> &net, size_t p, size_t q, double du, double dv) {
            SurfaceBends::Bend out;
            const auto size = [](const P &x) {
                if constexpr (std::is_same_v<P, double>)
                    return std::abs(x);
                else
                    return Norm(x);
            };
            const auto at = [&](size_t i, size_t j) -> const P & { return net[i * (q + 1) + j]; };
            const double a = (double)p / du, b = (double)q / dv, aa = p > 1 ? a * (double)(p - 1) / du : 0.0, bb = q > 1 ? b * (double)(q - 1) / dv : 0.0;
            for (size_t i = 0; i <= p; ++i)
                for (size_t j = 0; j <= q; ++j) {
                    if (i < p)
                        out.u = std::max(out.u, a * size(at(i + 1, j) - at(i, j)));
                    if (j < q)
                        out.v = std::max(out.v, b * size(at(i, j + 1) - at(i, j)));
                    if (i + 1 < p)
                        out.uu = std::max(out.uu, aa * size(at(i + 2, j) - at(i + 1, j) * 2.0 + at(i, j)));
                    if (j + 1 < q)
                        out.vv = std::max(out.vv, bb * size(at(i, j + 2) - at(i, j + 1) * 2.0 + at(i, j)));
                    if (i < p && j < q)
                        out.uv = std::max(out.uv, a * b * size(at(i + 1, j + 1) - at(i + 1, j) - at(i, j + 1) + at(i, j)));
                }
            return out;
        }

        // a patch's homogeneous Bezier net over du by dv of the (u, v)
        struct Net {
            std::vector<Vector3> p;
            std::vector<double> w;
            double du = 0.0, dv = 0.0;
        };

        // de Casteljau at the middle, each line of the net along one direction
        template <class P>
        std::array<std::vector<P>, 2> Halved(const std::vector<P> &net, size_t p, size_t q, bool isAlongU) {
            std::array<std::vector<P>, 2> out{net, net};
            const size_t degree = isAlongU ? p : q, lines = isAlongU ? q : p;
            for (size_t line = 0; line <= lines; ++line) {
                const auto at = [&](size_t k) { return isAlongU ? k * (q + 1) + line : line * (q + 1) + k; };
                std::vector<P> row;
                for (size_t k = 0; k <= degree; ++k)
                    row.push_back(net[at(k)]);
                for (size_t r = 0; r <= degree; ++r) {
                    out[0][at(r)] = row.front();
                    out[1][at(degree - r)] = row[degree - r];
                    for (size_t k = 0; k + r < degree; ++k)
                        row[k] = (row[k] + row[k + 1]) * 0.5;
                }
            }
            return out;
        }

        // S = (A - w c) / w + c about a point c of the patch: the quotient rule on the bounds of A - w c and w
        SurfaceBends::Bend BendOf(const Net &net, size_t p, size_t q) {
            const Vector3 c = (net.p.front() * (1.0 / net.w.front()) + net.p.back() * (1.0 / net.w.back())) * 0.5;
            std::vector<Vector3> about;
            double reach = 0.0;
            for (size_t i = 0; i < net.p.size(); ++i) {
                about.push_back(net.p[i] - c * net.w[i]);
                reach = std::max(reach, Norm(about.back()) / net.w[i]);
            }
            const SurfaceBends::Bend a = NetBend(about, p, q, net.du, net.dv), w = NetBend(net.w, p, q, net.du, net.dv);
            const double least = *std::min_element(net.w.begin(), net.w.end());
            SurfaceBends::Bend b;
            b.u = (a.u + w.u * reach) / least;
            b.v = (a.v + w.v * reach) / least;
            b.uu = (a.uu + 2.0 * w.u * b.u + w.uu * reach) / least;
            b.uv = (a.uv + w.u * b.v + w.v * b.u + w.uv * reach) / least;
            b.vv = (a.vv + 2.0 * w.v * b.v + w.vv * reach) / least;
            return b;
        }

    }

    SurfaceBends::Bend SurfaceBends::Bend::With(const Bend &b) const {
        return {std::max(u, b.u), std::max(v, b.v), std::max(uu, b.uu), std::max(uv, b.uv), std::max(vv, b.vv)};
    }

    // each net halved twice in both directions: the quotient rule's bound falls towards the true one with the net's size (on a rational
    // quarter arc from 3.3 times it to 1.9)
    SurfaceBends::Part SurfaceBends::PartOf(const BSplineMap &m, const BSplineMap::Patch &patch, const BSplineMap::BezierNet &net) {
        Part out;
        out.over.Grow(Vertex{patch.U0 * m.uScale, patch.V0 * m.vScale});
        out.over.Grow(Vertex{patch.U1 * m.uScale, patch.V1 * m.vScale});
        std::vector<Net> nets{{net.p, net.w, (patch.U1 - patch.U0) * m.uScale, (patch.V1 - patch.V0) * m.vScale}};
        for (const bool isAlongU : {true, false, true, false}) {
            std::vector<Net> halves;
            for (const Net &x : nets) {
                const std::array<std::vector<Vector3>, 2> p = Halved(x.p, m.uDegree, m.vDegree, isAlongU);
                const std::array<std::vector<double>, 2> w = Halved(x.w, m.uDegree, m.vDegree, isAlongU);
                for (size_t k = 0; k < 2; ++k)
                    halves.push_back({p[k], w[k], isAlongU ? 0.5 * x.du : x.du, isAlongU ? x.dv : 0.5 * x.dv});
            }
            nets = std::move(halves);
        }
        for (const Net &x : nets)
            out.bend = out.bend.With(BendOf(x, m.uDegree, m.vDegree));
        return out;
    }

    SurfaceBends::SurfaceBends(const SurfaceMap &map, const BBox &over) {
        if (std::holds_alternative<PlaneMap>(map))
            whole = {1.0, 1.0, 0.0, 0.0, 0.0};
        else if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
            whole = {1.0, 1.0, 1.0 / m->radius, 0.0, 0.0};
        else if (const ConeMap *m = std::get_if<ConeMap>(&map)) {
            // unrolled without stretch: every direction bends at most as the circle about the axis nearest the tip
            const double x = std::max({over.x0, -over.x1, 0.0}), y = std::max({over.y0, -over.y1, 0.0});
            const double bend = std::cos(m->halfAngle) / (std::sin(m->halfAngle) * Norm(Vertex{x, y}));
            whole = {1.0, 1.0, bend, 0.0, bend};
        } else if (const SphereMap *m = std::get_if<SphereMap>(&map))
            whole = {1.0, 1.0, 1.0 / m->radius, 1.0 / m->radius, 1.0 / m->radius};
        else if (const TorusMap *m = std::get_if<TorusMap>(&map)) {
            const double outer = m->majorRadius + m->minorRadius;
            whole = {1.0, 1.0, 1.0 / outer, 1.0 / outer, 1.0 / m->minorRadius};
        } else if (const BSplineMap *m = std::get_if<BSplineMap>(&map)) {
            const std::vector<BSplineMap::Patch> patches = m->Patches();
            const std::vector<BSplineMap::BezierNet> nets = m->BezierNets();
            for (size_t k = 0; k < patches.size(); ++k)
                if (Part part = PartOf(*m, patches[k], nets[k]); part.over.Overlaps(over, 0.0))
                    parts.push_back(part);
        } else {
            isProven = false;
            constexpr int n = 8;
            const double du = (over.x1 - over.x0) / n, dv = (over.y1 - over.y0) / n;
            const auto at = [&](int i, int j) { return ToXYZ(map, {over.x0 + du * i, over.y0 + dv * j}); };
            for (int i = 1; i < n; ++i)
                for (int j = 1; j < n; ++j) {
                    const Vector3 m = at(i, j);
                    whole.uu = std::max(whole.uu, Norm(at(i + 1, j) - m * 2.0 + at(i - 1, j)) / (du * du));
                    whole.vv = std::max(whole.vv, Norm(at(i, j + 1) - m * 2.0 + at(i, j - 1)) / (dv * dv));
                }
        }
    }

    SurfaceBends::Bend SurfaceBends::Over(const BBox &box) const {
        if (parts.empty())
            return whole;
        Bend out;
        for (const Part &p : parts)
            if (p.over.Overlaps(box, 0.0))
                out = out.With(p.bend);
        return out;
    }

}
