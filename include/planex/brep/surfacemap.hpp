// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <tuple>
#include <type_traits>
#include <variant>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/conemap.hpp"
#include "planex/brep/cylindermap.hpp"
#include "planex/brep/normalsweepmap.hpp"
#include "planex/brep/offsetmap.hpp"
#include "planex/brep/planemap.hpp"
#include "planex/brep/rollingballmap.hpp"
#include "planex/brep/surfacepartials.hpp"
#include "planex/brep/spheremap.hpp"
#include "planex/brep/torusmap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d {

    using SurfaceMap = std::variant<PlaneMap, CylinderMap, ConeMap, SphereMap, TorusMap, RollingBallMap, BSplineMap, OffsetMap, NormalSweepMap>;

    // ranked: plane, cylinder, sphere, torus, cone, rolling ball, B-spline, offset, normal sweep
    inline int CreatorRank(const SurfaceMap &map) {
        static constexpr int ranks[] = {0, 1, 4, 2, 3, 5, 6, 7, 8};
        return ranks[map.index()];
    }

    inline Vector3 ToXYZ(const SurfaceMap &map, const Vertex &uv) {
        return std::visit([&](const auto &m) { return m.ToXYZ(uv); }, map);
    }
    inline Vertex ToUV(const SurfaceMap &map, const Vector3 &p) {
        return std::visit([&](const auto &m) { return m.ToUV(p); }, map);
    }
    inline Vector3 Normal(const SurfaceMap &map, const Vertex &uv) {
        return std::visit([&](const auto &m) { return m.Normal(uv); }, map);
    }
    inline SurfacePartials Partials(const SurfaceMap &map, const Vertex &uv) {
        return std::visit([&](const auto &m) { return m.Partials(uv); }, map);
    }
    inline double AreaElement(const SurfaceMap &map, const Vertex &uv) {
        return std::visit([&](const auto &m) { return m.AreaElement(uv); }, map);
    }
    // ToXYZ, Normal and AreaElement; a B-spline map's from one evaluation of its derivatives
    inline std::tuple<Vector3, Vector3, double> PointNormalArea(const SurfaceMap &map, const Vertex &uv) {
        return std::visit([&](const auto &m) -> std::tuple<Vector3, Vector3, double> {
            if constexpr (std::is_same_v<std::decay_t<decltype(m)>, BSplineMap>)
                return m.PointNormalArea(uv);
            else
                return {m.ToXYZ(uv), m.Normal(uv), m.AreaElement(uv)};
        }, map);
    }
    // at each point of uv; a B-spline map's eight at a time
    inline std::vector<std::tuple<Vector3, Vector3, double>> PointNormalArea(const SurfaceMap &map, const std::vector<Vertex> &uv) {
        if (const BSplineMap *m = std::get_if<BSplineMap>(&map))
            return m->PointNormalArea(uv);
        std::vector<std::tuple<Vector3, Vector3, double>> out;
        for (const Vertex &p : uv)
            out.push_back(PointNormalArea(map, p));
        return out;
    }
    inline void Translate(SurfaceMap &map, const Vector3 &v) {
        std::visit([&](auto &m) {
            if constexpr (std::is_same_v<std::decay_t<decltype(m)>, RollingBallMap> || std::is_same_v<std::decay_t<decltype(m)>, BSplineMap> ||
                          std::is_same_v<std::decay_t<decltype(m)>, OffsetMap> || std::is_same_v<std::decay_t<decltype(m)>, NormalSweepMap>)
                m.Translate(v);
            else
                m.frame.Translate(v);
        }, map);
    }
    inline void Move(SurfaceMap &map, const RigidMotion &g) {
        std::visit([&](auto &m) {
            if constexpr (std::is_same_v<std::decay_t<decltype(m)>, RollingBallMap> || std::is_same_v<std::decay_t<decltype(m)>, BSplineMap> ||
                          std::is_same_v<std::decay_t<decltype(m)>, OffsetMap> || std::is_same_v<std::decay_t<decltype(m)>, NormalSweepMap>)
                m.Move(g);
            else
                m.frame.Move(g);
        }, map);
    }
    // in the plane (its origin and normal), the frame kept right-handed: one parameter turns, and the (u, v) pictures
    // mirror in the returned line (a point and a direction)
    std::array<Vertex, 2> Mirror(SurfaceMap &map, const AxisSystem &plane);
    // about p by s > 0; the (u, v) pictures, lengths, scale by s about (0, 0)
    void Scale(SurfaceMap &map, const Vector3 &p, double s);
    inline std::vector<Affine2> Seams(const SurfaceMap &map) {
        return std::visit([](const auto &m) { return m.Seams(); }, map);
    }

    Vector3 Snapped(const std::vector<const SurfaceMap *> &maps, Vector3 p);
    std::optional<Vector3> TouchingPoint(const std::vector<const SurfaceMap *> &maps, const Vector3 &p, const Vector3 &toward);
    std::optional<Vector3> TouchingLinePoint(const std::vector<const SurfaceMap *> &maps, Vector3 p);

    Vertex NearestCopy(const SurfaceMap &map, const Vector3 &p, const Vertex &near);
    Vertex NearestCopy(const SurfaceMap &map, const Vertex &uv, const Vertex &near);

}
