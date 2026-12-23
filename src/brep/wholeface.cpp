// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/wholeface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/shape3dbuilder.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/config.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    namespace {

        // the rectangle of a surface's (u, v) a sheet covers; closed: its two sides one seam; pole: that v's side one point
        struct Window {
            double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
            bool isUClosed = false, isVClosed = false;
            std::array<bool, 2> isPole{false, false};
        };

        std::array<Vector3, 8> CornersOf(const BBox3 &b) {
            std::array<Vector3, 8> out;
            for (size_t k = 0; k < 8; ++k)
                out[k] = {k & 1 ? b.hi.x : b.lo.x, k & 2 ? b.hi.y : b.lo.y, k & 4 ? b.hi.z : b.lo.z};
            return out;
        }

        std::pair<double, double> TurnAround(double from, double to, double turn) {
            const double start = to - from >= turn - Tol(turn) ? from : 0.5 * (from + to - turn);
            return {start, start + turn};
        }

        std::pair<double, double> HeightsPast(const AxisSystem &frame, const BBox3 &box) {
            double lo = BBox3::inf, hi = -BBox3::inf;
            for (const Vector3 &p : CornersOf(box)) {
                lo = std::min(lo, frame.Height(p));
                hi = std::max(hi, frame.Height(p));
            }
            const Vector3 n = frame.Normal();
            const double past = std::abs(n.x) == 1.0 || std::abs(n.y) == 1.0 || std::abs(n.z) == 1.0 ? 0.0 : 0.125 * (hi - lo);
            return {lo - past, hi + past};
        }

        std::vector<Vertex> PolygonIn(const PlaneMap &map, const BBox3 &box) {
            BBox flat;
            for (const Vector3 &p : CornersOf(box))
                flat.Grow(map.ToUV(p));
            std::vector<Vertex> out{{flat.x0, flat.y0}, {flat.x1, flat.y0}, {flat.x1, flat.y1}, {flat.x0, flat.y1}};
            const Vector3 o = map.frame.Origin(), x = map.frame.XDirection(), y = map.frame.YDirection();
            // inside: across.x u + across.y v <= most
            const auto cut = [&](const Vertex &across, double most) {
                std::vector<Vertex> kept;
                for (size_t k = 0; k < out.size(); ++k) {
                    const Vertex &p = out[k], &q = out[(k + 1) % out.size()];
                    const double a = Dot(across, p) - most, b = Dot(across, q) - most;
                    if (a <= 0.0)
                        kept.push_back(p);
                    if ((a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0))
                        kept.push_back(p + (q - p) * (a / (a - b)));
                }
                out = std::move(kept);
            };
            cut({x.x, y.x}, box.hi.x - o.x);
            cut({-x.x, -y.x}, o.x - box.lo.x);
            cut({x.y, y.y}, box.hi.y - o.y);
            cut({-x.y, -y.y}, o.y - box.lo.y);
            cut({x.z, y.z}, box.hi.z - o.z);
            cut({-x.z, -y.z}, o.z - box.lo.z);
            // a plane through the box's edge or corner: the corners made there twice, rounding apart
            const double rounding = Tol(Norm(box.hi) + Norm(box.lo));
            std::vector<Vertex> apart;
            for (const Vertex &p : out)
                if (apart.empty() || (Norm(p - apart.back()) > rounding && Norm(p - apart.front()) > rounding))
                    apart.push_back(p);
            return apart;
        }

        Shape3d SheetOf(const SurfaceMap &map, std::vector<Shape3dBuilder::Picture> pictures, Shape3dBuilder &builder, bool isReversed) {
            builder.AddFace(map, std::move(pictures));
            builder.AddShell({{{0, isReversed}}});
            return builder.Build();
        }

        Shape3d Rectangle(const SurfaceMap &map, const Window &w, bool isReversed) {
            const Vertex a{w.u0, w.v0}, b{w.u1, w.v0}, c{w.u1, w.v1}, d{w.u0, w.v1};
            Shape3dBuilder builder("WholeFace");
            const uint32_t va = builder.AddVertex(ToXYZ(map, a));
            const uint32_t vb = w.isUClosed ? va : builder.AddVertex(ToXYZ(map, b)), vd = w.isVClosed ? va : builder.AddVertex(ToXYZ(map, d));
            const uint32_t vc = w.isUClosed ? vd : w.isVClosed ? vb : builder.AddVertex(ToXYZ(map, c));
            const auto across = [&](bool isUpper) { return w.isPole[isUpper] ? std::nullopt : std::optional(isUpper ? builder.AddEdge(vd, vc, 0) : builder.AddEdge(va, vb, 0)); };
            const std::optional<uint32_t> low = across(false), high = w.isVClosed ? low : across(true);
            const uint32_t left = builder.AddEdge(va, vd, 0), right = w.isUClosed ? left : builder.AddEdge(vb, vc, 0);
            return SheetOf(map, {{Line(a, b), low, va, vb, {}}, {Line(b, c), right, vb, vc, {}}, {Line(d, c), high, vd, vc, {}}, {Line(a, d), left, va, vd, {}}}, builder, isReversed);
        }

        Shape3d Polygon(const PlaneMap &map, const std::vector<Vertex> &corners, bool isReversed) {
            const uint32_t n = (uint32_t)corners.size();
            Shape3dBuilder builder("WholeFace");
            for (const Vertex &p : corners)
                builder.AddVertex(map.ToXYZ(p));
            std::vector<Shape3dBuilder::Picture> pictures;
            for (uint32_t k = 0; k < n; ++k)
                pictures.push_back({Line(corners[k], corners[(k + 1) % n]), builder.AddEdge(k, (k + 1) % n, 0), k, (k + 1) % n, {}});
            return SheetOf(map, std::move(pictures), builder, isReversed);
        }

        Shape3d Sector(const ConeMap &map, double slant, bool isReversed) {
            const auto at = [&](double angle) {
                const double phi = angle * std::sin(map.halfAngle);
                return Vertex{slant * std::cos(phi), -slant * std::sin(phi)};
            };
            const Vertex from = at(map.windowMiddle - std::numbers::pi), to = at(map.windowMiddle + std::numbers::pi);
            Shape3dBuilder builder("WholeFace");
            const uint32_t tip = builder.AddVertex(map.frame.Origin()), end = builder.AddVertex(map.frame.Origin() + (map.OnSeam() - map.frame.Origin()) * slant);
            const uint32_t rim = builder.AddEdge(end, end, 0), seam = builder.AddEdge(tip, end, 0);
            return SheetOf(map, {{Line(Vertex{}, from), seam, tip, end, {}}, {Arc(from, to, Vertex{}, false), rim, end, end, {}}, {Line(Vertex{}, to), seam, tip, end, {}}}, builder, isReversed);
        }

    }

    std::optional<Shape3d> WholeFace(const Face3d &face, bool isReversed, const BBox3 &box) {
        const BBox own = face.Domain().Box();
        const double turn = 2.0 * std::numbers::pi;
        Window w;
        if (const PlaneMap *m = std::get_if<PlaneMap>(&face.Map()))
            return Polygon(*m, PolygonIn(*m, box), isReversed);
        if (const CylinderMap *m = std::get_if<CylinderMap>(&face.Map())) {
            std::tie(w.u0, w.u1) = TurnAround(own.x0, own.x1, turn * m->radius);
            std::tie(w.v0, w.v1) = HeightsPast(m->frame, box);
            w.isUClosed = true;
        } else if (const SphereMap *m = std::get_if<SphereMap>(&face.Map())) {
            std::tie(w.u0, w.u1) = TurnAround(own.x0, own.x1, turn * m->radius);
            w.v0 = -0.25 * turn * m->radius;
            w.v1 = -w.v0;
            w.isUClosed = true;
            w.isPole = {true, true};
        } else if (const TorusMap *m = std::get_if<TorusMap>(&face.Map())) {
            std::tie(w.u0, w.u1) = TurnAround(own.x0, own.x1, turn * (m->majorRadius + m->minorRadius));
            w.isUClosed = true;
            if (m->IsSpindle()) {
                w.v0 = -m->TubeEnd();
                w.v1 = m->TubeEnd();
                w.isPole = {true, true};
            } else {
                std::tie(w.v0, w.v1) = TurnAround(own.y0, own.y1, turn * m->minorRadius);
                w.isVClosed = true;
            }
        } else if (const BSplineMap *m = std::get_if<BSplineMap>(&face.Map()))
            w = {m->uScale * m->uKnots[m->uDegree], m->uScale * m->uKnots[m->UCount()], m->vScale * m->vKnots[m->vDegree], m->vScale * m->vKnots[m->VCount()], m->isUClosed, m->isVClosed};
        else if (const ConeMap *m = std::get_if<ConeMap>(&face.Map())) {
            double slant = 0.0;
            for (const Vector3 &p : CornersOf(box))
                slant = std::max(slant, Norm(p - m->frame.Origin()));
            return Sector(*m, 1.125 * slant, isReversed);
        } else
            return std::nullopt;
        return Rectangle(face.Map(), w, isReversed);
    }

}
