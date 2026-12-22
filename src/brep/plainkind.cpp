// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/plainkind.hpp"

#include <cmath>
#include <optional>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "planex/brep/ssi/lines.hpp"
#include "planex/brep/ssi/rollingball.hpp"

namespace planex2d {

    namespace {

        struct Sample {
            Vector3 x, normal;
        };

        // the surface lies in its poles' hull
        std::optional<AxisSystem> PlaneOfPoles(const BSplineMap &m) {
            const Vector3 &first = m.poles.front();
            Vector3 far, across;
            for (const Vector3 &p : m.poles)
                if (Norm(p - first) > Norm(far))
                    far = p - first;
            for (const Vector3 &p : m.poles)
                if (const Vector3 c = Cross(far, p - first); Norm(c) > Norm(across))
                    across = c;
            if (!(Norm(across) > 0.0))
                return std::nullopt;
            const AxisSystem plane(first, across, far);
            for (const Vector3 &p : m.poles)
                if (!(std::abs(plane.Height(p)) <= ssi::PointRounding(Norm(p))))
                    return std::nullopt;
            return plane;
        }

        std::vector<Sample> SamplesOf(const BSplineMap &m) {
            std::vector<Vertex> at;
            for (const BSplineMap::Patch &p : m.Patches())
                for (const double a : {0.0, 0.5, 1.0})
                    for (const double b : {0.0, 0.5, 1.0})
                        at.push_back({(p.U0 + (p.U1 - p.U0) * a) * m.uScale, (p.V0 + (p.V1 - p.V0) * b) * m.vScale});
            std::vector<Sample> out;
            for (const auto &[x, normal, area] : m.PointNormalArea(at))
                if (area > 0.0 && Norm(normal) > 0.0)
                    out.push_back({x, Normalized(normal)});
            return out;
        }

        // a side face's points and normals at its two borders, count + 1 places along each of its base's spans
        std::vector<Sample> SamplesOf(const NormalSweepMap &m, size_t count) {
            std::vector<Sample> out;
            for (const BSplineMap::Patch &p : m.LinePatches()) {
                const double from = m.isAlongV ? p.V0 : p.U0, to = m.isAlongV ? p.V1 : p.U1;
                for (size_t i = 0; i <= count; ++i)
                    for (const double w : {m.w0, 0.5 * (m.w0 + m.w1), m.w1}) {
                        const Vertex uv{(from + (to - from) * ((double)i / (double)count)) * m.sScale, w};
                        out.push_back({m.ToXYZ(uv), m.Normal(uv)});
                    }
            }
            return out;
        }

        // the sample where size is largest
        const Sample &Largest(const std::vector<Sample> &samples, const auto &size) {
            size_t best = 0;
            for (size_t k = 1; k < samples.size(); ++k)
                if (size(samples[k]) > size(samples[best]))
                    best = k;
            return samples[best];
        }

        // the quadric's equation on a patch is a polynomial of twice the patch's degrees: 0 at one node more than that each
        // way it is 0 on the whole patch
        bool Holds(const BSplineMap &m, const SurfaceMap &kind) {
            for (const BSplineMap::Patch &p : m.Patches())
                for (size_t i = 0; i <= 2 * m.uDegree; ++i)
                    for (size_t j = 0; j <= 2 * m.vDegree; ++j) {
                        const Vector3 x = m.ToXYZ({(p.U0 + (p.U1 - p.U0) * ((double)i / (double)(2 * m.uDegree))) * m.uScale,
                                                   (p.V0 + (p.V1 - p.V0) * ((double)j / (double)(2 * m.vDegree))) * m.vScale});
                        if (!(Norm(x - ToXYZ(kind, ToUV(kind, x))) <= ssi::PointRounding(Norm(x))))
                            return false;
                    }
            return true;
        }

        // a side face's ruling through three of the kind's points lies on it; that the rulings and the line do is, for each of the kinds, a
        // polynomial along the line of at most twice its degree, or its degree and the base normal's (4 p - 1): 0 at one node more
        bool Holds(const NormalSweepMap &m, const SurfaceMap &kind) {
            const size_t p = m.isAlongV ? m.base.vDegree : m.base.uDegree;
            for (const Sample &s : SamplesOf(m, 5 * p))
                if (!(Norm(s.x - ToXYZ(kind, ToUV(kind, s.x))) <= ssi::PointRounding(Norm(s.x))))
                    return false;
            return true;
        }

        // the axis across two normals, the centre where their lines meet seen along it; the seam away from the surface
        std::optional<SurfaceMap> CylinderThrough(const Sample &a, const Sample &b) {
            const Vector3 across = Cross(a.normal, b.normal);
            const double s = Dot(Cross(b.x - a.x, b.normal), across) / Dot(across, across);
            if (!(std::abs(s) > 0.0) || !std::isfinite(s))
                return std::nullopt;
            return CylinderMap{AxisSystem(a.x + a.normal * s, across, a.normal * s), std::abs(s)};
        }

        // the tip where three tangent planes meet, the axis equally inclined to their normals
        std::optional<SurfaceMap> ConeThrough(const Sample &a, const Sample &b, const Sample &c) {
            const Vector3 bc = Cross(b.normal, c.normal), ca = Cross(c.normal, a.normal), ab = Cross(a.normal, b.normal);
            const Vector3 equal = Cross(b.normal - a.normal, c.normal - a.normal);
            const double det = Dot(a.normal, bc);
            if (!(det != 0.0) || !(Norm(equal) > 0.0))
                return std::nullopt;
            const Vector3 tip = (bc * Dot(a.normal, a.x) + ca * Dot(b.normal, b.x) + ab * Dot(c.normal, c.x)) * (1.0 / det);
            const Sample &far = Norm(a.x - tip) >= Norm(b.x - tip) ? a : b;
            const Vector3 axis = Normalized(equal) * (Dot(far.x - tip, equal) < 0.0 ? -1.0 : 1.0), radial = far.x - tip - axis * Dot(far.x - tip, axis);
            if (!(Norm(radial) > 0.0))
                return std::nullopt;
            return ConeMap{AxisSystem(tip, axis, radial * -1.0), std::atan2(std::abs(Dot(a.normal, axis)), Norm(Cross(a.normal, axis)))};
        }

        std::optional<AxisSystem> PlaneOn(const BSplineMap &m, const std::vector<Sample> &) { return PlaneOfPoles(m); }
        std::optional<AxisSystem> PlaneOn(const NormalSweepMap &m, const std::vector<Sample> &samples) {
            const AxisSystem plane = AxesAlong(samples.front().x, samples.front().normal);
            return Holds(m, PlaneMap{plane}) ? std::optional<AxisSystem>(plane) : std::nullopt;
        }

        template <class Map>
        std::optional<PlainKind> PlainKindOn(const Map &m) {
            std::vector<Sample> samples;
            if constexpr (std::is_same_v<Map, BSplineMap>)
                samples = SamplesOf(m);
            else
                samples = SamplesOf(m, 2);
            if (samples.empty())
                return std::nullopt;
            const auto known = [&](SurfaceMap kind) {
                const Sample &s = samples.front();
                const bool isTurned = Dot(Normal(kind, ToUV(kind, s.x)), s.normal) < 0.0;
                return PlainKind{std::move(kind), isTurned};
            };
            if (const std::optional<AxisSystem> plane = PlaneOn(m, samples))
                return known(PlaneMap{*plane});
            const Sample &b = Largest(samples, [&](const Sample &s) { return Norm(Cross(samples.front().normal, s.normal)); });
            const Sample &a = Largest(samples, [&](const Sample &s) { return Norm(Cross(b.normal, s.normal)); });
            if (!(Norm(Cross(a.normal, b.normal)) > 0.0))
                return std::nullopt;
            if (const std::optional<SurfaceMap> cylinder = CylinderThrough(a, b); cylinder && Holds(m, *cylinder))
                return known(*cylinder);
            const Sample &c = Largest(samples, [&](const Sample &s) { return Norm(Cross(b.normal - a.normal, s.normal - a.normal)); });
            if (const std::optional<SurfaceMap> cone = ConeThrough(a, b, c); cone && Holds(m, *cone))
                return known(*cone);
            return std::nullopt;
        }

    }

    std::optional<PlainKind> PlainKindOf(const SurfaceMap &map) {
        if (const OffsetMap *moved = std::get_if<OffsetMap>(&map)) {
            std::optional<PlainKind> base = PlainKindOf(moved->base);
            if (base)
                base->map = ssi::MovedBy(base->map, base->isTurned ? -moved->distance : moved->distance);
            return base;
        }
        return std::visit([](const auto &m) -> std::optional<PlainKind> {
            using M = std::decay_t<decltype(m)>;
            if constexpr (std::is_same_v<M, BSplineMap> || std::is_same_v<M, NormalSweepMap>)
                return PlainKindOn(m);
            else
                return std::nullopt;
        }, map);
    }

}
