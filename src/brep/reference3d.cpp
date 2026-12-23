// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/brep/reference3d.hpp"

#include <optional>
#include <stdexcept>
#include <string>
#include <variant>

#include "planex/core/vector3.hpp"

namespace planex2d {

    namespace {

        using assembly::Primitive, assembly::Reference;

        constexpr const char *taken = "an assembly takes a plane, cylinder, cone or sphere face, a line or circle edge, or a vertex";

        // on a convex face the outward normal points away from the axis (a sphere's: from its centre, axis zero), anywhere on it but
        // at a cone's tip
        bool IsConvex(const Part3d &part, uint32_t face, const Vector3 &onAxis, const Vector3 &axis) {
            const Face3d &f = part.Shape().Faces()[face];
            const Vector3 p = f.PointAt(PointAtFraction(f.Domain().Edges().Edges().front(), 0.5)), r = p - onAxis;
            return Dot(part.OutwardNormal(face, p), r - axis * Dot(r, axis)) > 0.0;
        }

        Reference EdgeReference(const Part3d &part, uint32_t i) {
            const Edge3d &e = part.Shape().Edges()[i];
            const Vector3 &a = part.Shape().Vertices()[e.start].point, &b = part.Shape().Vertices()[e.end].point;
            if (e.IsLine())
                return {Primitive::Line, a, Normalized(b - a)};
            if (const std::optional<Round3d> c = e.Round())
                return {Primitive::Circle, c->center, c->axis, c->radius};
            throw std::invalid_argument(std::string(taken) + "; this edge is a " + part.KindAt(Kind3d::Edge, i));
        }

        Reference FaceReference(const Part3d &part, uint32_t i) {
            if (const std::optional<Axis> plane = part.PlaneAt(i))
                return {Primitive::Plane, plane->origin, plane->direction};
            const SurfaceMap &map = part.Shape().Faces()[i].Map();
            Reference r;
            if (const CylinderMap *m = std::get_if<CylinderMap>(&map))
                r = {Primitive::Cylinder, m->frame.Origin(), m->frame.Normal(), m->radius};
            else if (const ConeMap *m = std::get_if<ConeMap>(&map))
                r = {Primitive::Cone, m->frame.Origin(), m->frame.Normal(), 0.0, m->halfAngle};
            else if (const SphereMap *m = std::get_if<SphereMap>(&map))
                r = {Primitive::Sphere, m->frame.Origin(), Vector3{}, m->radius};
            else
                throw std::invalid_argument(std::string(taken) + "; this face is a " + part.KindAt(Kind3d::Face, i));
            r.convex = IsConvex(part, i, r.point, r.direction);
            return r;
        }

    }

    assembly::Reference ReferenceOf(const Part3d &part, Kind3d kind, uint32_t i) {
        if (kind == Kind3d::Vertex)
            return {assembly::Primitive::Point, part.Shape().Vertices()[i].point};
        if (kind == Kind3d::Edge)
            return EdgeReference(part, i);
        if (kind == Kind3d::Face)
            return FaceReference(part, i);
        throw std::invalid_argument(std::string(taken) + "; a solid is none of them");
    }

}
