// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/develop3d.hpp"

#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <variant>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/edge3d.hpp"
#include "planex/brep/solids3d.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/properties.hpp"
#include "planex/shape/identification.hpp"

namespace planex2d {

    // px3.Develop onto a cylinder or a cone on the own kernel (OCC's exact development, develop.cpp): their maps are the
    // surface unrolled, so the object's (h, v) go to the face's (u, v) by one rigid motion: the plane's origin to its nearest
    // point, h and v along the plane's axes as they lie on the surface there, read the right way round from the side the
    // plane's normal points to. Each edge is its own curve moved, on the face's map
    Shape3d Developed(const std::vector<Wire> &wires, const Face3d &face, const std::optional<Vector3> &origin, const std::string &call) {
        const SurfaceMap &map = face.Map();
        if (!std::holds_alternative<CylinderMap>(map) && !std::holds_alternative<ConeMap>(map))
            throw std::invalid_argument(call + ": the face is no surface of revolution (a cylinder, cone, sphere, torus or revolved profile); "
                                               "Projection puts an object onto any face");
        const AxisSystem &plane = wires.front().Axes();
        const Vector3 o = origin.value_or(plane.Origin());
        const AxisSystem &axis = std::holds_alternative<CylinderMap>(map) ? std::get<CylinderMap>(map).frame : std::get<ConeMap>(map).frame;
        // OCC's Precision::Confusion, as px3 on OCC
        if (Norm(axis.ToHV(o)) <= 1e-7)
            throw std::invalid_argument(call + ": the origin lies on the surface's axis, where a whole circle is as near; give origin=");
        const Vertex at = ToUV(map, o);
        const SurfacePartials s = Partials(map, at);
        const Vector3 ec = Normalized(s.u), em = Normalized(s.v), n = Normal(map, at);
        const Vector3 along = plane.XDirection() - n * Dot(plane.XDirection(), n);
        if (Norm(along) <= 1e-7)
            throw std::invalid_argument(call + ": the plane's h axis is normal to the surface at the origin; turn the object's plane");
        const Vector3 hd = Normalized(along), vd = Cross(n, hd) * (Dot(plane.Normal(), n) < 0.0 ? -1.0 : 1.0);
        const Affine2 g{{Dot(hd, ec), Dot(vd, ec), Dot(hd, em), Dot(vd, em)}, at};
        Shape3d out;
        std::vector<Vector3> made;
        const auto vertexAt = [&](const Vector3 &p) {
            for (uint32_t k = 0; k < (uint32_t)made.size(); ++k)
                if (made[k] == p)
                    return k;
            made.push_back(p);
            return out.AddVertex(p);
        };
        for (const Wire &w : wires)
            for (Edge e : w.Edges()) {
                const Properties props = Carried(PropsOf(e));
                std::visit([&](auto &x) {
                    if (g.Det() < 0.0)
                        x.Mirror(Vertex{0.0, 0.0}, Vertex{1.0, 0.0});
                    x.Rotate(Vertex{0.0, 0.0}, g.m[0], g.m[2]);
                    x.Translate(g.t);
                }, e);
                const uint32_t from = vertexAt(ToXYZ(map, StartOf(e))), to = vertexAt(ToXYZ(map, EndOf(e)));
                const Curve3d curve = std::visit([&](const auto &x) -> Curve3d { return Mapped<std::decay_t<decltype(x)>>{map, x}; }, e);
                out.Add(Edge3d{curve, from, to, {}, props});
            }
        return out;
    }

}
