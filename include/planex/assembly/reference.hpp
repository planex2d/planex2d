// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include "planex/core/vector3.hpp"

namespace planex2d::assembly {

    enum class Primitive { Point, Line, Circle, Plane, Cylinder, Cone, Sphere };
    enum class Locus { Point, Line, Plane };

    // in the part's own coordinates; a plane's direction points out of the material; a cone's point is its apex, its
    // direction runs to where it widens; convex: the material lies on the axis's side of the surface (a shaft, a ball),
    // not around it (a hole); angles in radians
    struct Reference {
        Primitive primitive = Primitive::Point;
        Vector3 point;
        Vector3 direction;
        double radius = 0.0;
        double halfAngle = 0.0;
        bool convex = true;

        bool IsAxial() const {
            return primitive == Primitive::Line || primitive == Primitive::Circle || primitive == Primitive::Cylinder || primitive == Primitive::Cone;
        }
        bool IsDirected() const { return IsAxial() || primitive == Primitive::Plane; }
        // what it stands for in Distance and Coincident: a circle and a sphere their centre, a cylinder and a cone their axis
        Locus LocusOf() const {
            if (primitive == Primitive::Plane)
                return Locus::Plane;
            return primitive == Primitive::Line || primitive == Primitive::Cylinder || primitive == Primitive::Cone ? Locus::Line : Locus::Point;
        }
    };

    // the distance between the centres or axes of two round surfaces that touch: the sum outside each other, the
    // difference one inside the other
    inline double ContactRadius(const Reference &a, const Reference &b) {
        return a.convex && b.convex ? a.radius + b.radius : a.radius > b.radius ? a.radius - b.radius : b.radius - a.radius;
    }

}
