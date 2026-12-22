// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>

#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"

namespace planex2d::ssi {

    // tangent, curvature and third derivative along the cut's 3D arc length; crossing: the sine of the angle between the
    // two surfaces' normals (small where they nearly touch)
    // uv: where known, the point's (u, v) on a and on b (a B-spline surface's: the (u, v) its point was computed at)
    struct CutPoint {
        Vector3 x, tangent, curvature, third;
        double crossing = 0.0;
        std::array<std::optional<Vertex>, 2> uv{};
    };

    // d1, d2 along the picture's own arc length in the face's (u, v); noise: how far the point may lie off the cut, the
    // rounding of its size over the sine of the surfaces' angle there (where they nearly touch a solved point spreads
    // across the cut)
    struct PicturePoint {
        Vertex uv, d1, d2, d3;
        double noise = 0.0;
    };

    // the point of both surfaces in the plane through guess across the cut, its tangent along direction; none where the
    // surfaces' normals are parallel there. start: where known, guess's (u, v) on a and on b (a B-spline surface's Newton
    // starts there instead of at guess's foot)
    std::optional<CutPoint> CutPointNear(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &guess, const Vector3 &direction,
                                         const std::array<std::optional<Vertex>, 2> &start = {});
    // the point of both surfaces in the plane through origin across normal, where at least one has no equation (its
    // Newton in its own (u, v)); none for two surfaces with equations or where the Newton does not settle
    // start: the faces' (u, v)s to start from where known (else their feet)
    std::optional<CutPoint> CutPointInPlane(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &origin, const Vector3 &normal, const Vector3 &direction,
                                            const std::array<std::optional<Vertex>, 2> &start = {});
    // a surface known by its points and partials only: B-spline, offset, a thickened surface's side face
    bool IsParametric(const SurfaceMap &map);
    // the derivatives at x, a point known to lie on both surfaces (a shared point: Newton from it would step by the
    // equations' rounding, and on a thin torus that turns the normal by the step over the tube's radius). at: where known,
    // x's (u, v) on a and on b (else a B-spline surface's foot of x); inside: where given, the 3D direction into the stretch
    // of the cut the derivatives are for (on a B-spline surface's knot line its partials on that side)
    std::optional<CutPoint> CutPointAt(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &x, const Vector3 &direction,
                                       const std::array<std::optional<Vertex>, 2> &at = {}, const std::optional<Vector3> &inside = std::nullopt);
    // at a fork x (the surfaces touch there) the tangent and curvature of the branch the cut leaves along toward toward's
    // side; none where the surfaces do not cross there (no two branches) or one is a B-spline face (no equation)
    std::optional<CutPoint> ForkBranch(const SurfaceMap &a, const SurfaceMap &b, const Vector3 &x, const Vector3 &toward);
    std::optional<Vector3> MeetingPointNear(const SurfaceMap &a, const SurfaceMap &b, const SurfaceMap &c, const Vector3 &guess);
    // isNearSide: the point ends a piece of the cut, near inside it: a B-spline's partials those of the patch near lies
    // in (an end on a knot line lies on two, the map there only as smooth as the knot leaves it)
    PicturePoint PictureOf(const SurfaceMap &map, const CutPoint &p, const Vertex &near, bool isNearSide);
    // as PictureOf at the (u, v) known to be p's
    PicturePoint PictureAt(const SurfaceMap &map, const CutPoint &p, Vertex uv, const Vertex &near, bool isNearSide);
    // a curve's first three derivatives along its arc length from those along any parameter (with a nonzero first)
    std::array<Vertex, 3> AlongArcLength(const Vertex &c1, const Vertex &c2, const Vertex &c3);

}
