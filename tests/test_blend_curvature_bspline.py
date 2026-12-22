# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

M = px._planex
OWN = M._px3own
Z, X = (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)


def circle(z, r):
    return px.Wire([px.Circle((0.0, 0.0), r, plane=px.Plane(px.XY, (0, 0, z)))])


def lofted_face():
    return OWN._Loft([circle(0, 1.0), circle(1, 2.0), circle(2, 1.2)], "auto", False, [None, None], [])


def wall_face():
    wall = M._BoxSolid((-10.0, -10.0, -2.0), Z, X, 20.0, 20.0, 1.0)
    part = OWN._Part(wall, "W")
    return wall, max(range(len(part._faces)), key=lambda k: M._FaceNormalsAt(wall, k, [(0.5, 0.5)])[0][0][2])


def curvature_blend(loft, miss):
    wall, index = wall_face()
    return OWN._Blend((circle(1, 2.0), (loft._shape, 0), px.Curvature), (circle(-1, 2.5), (wall, index), px.Curvature), 1, False, False, "auto", None, None, None, None, miss)


def sub(a, b):
    return [p - q for p, q in zip(a, b)]


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def normal_curvature(shape, u, v, du, dv, h):
    (p0, n0), (p1, n1) = M._FaceNormalsAt(shape, 0, [(u, v)])[0], M._FaceNormalsAt(shape, 0, [(u + h * du, v + h * dv)])[0]
    dp = sub(p1, p0)
    return -dot(sub(n1, n0), dp) / dot(dp, dp), dp


def foot_on(shape, p):
    best = (0.0, 0.0, 1e9)
    for i in range(0, 401, 2):
        for j in range(0, 51):
            q = M._FaceNormalsAt(shape, 0, [(i / 400.0, j / 50.0)])[0][0]
            best = min(best, (i / 400.0, j / 50.0, math.dist(p, q)), key=lambda c: c[2])
    u, v, d = best
    width = [0.005, 0.02]
    for _ in range(40):
        for i in range(11):
            for j in range(11):
                a, b = min(1.0, max(0.0, u + width[0] * (i - 5) / 5)), v + width[1] * (j - 5) / 5
                q = M._FaceNormalsAt(shape, 0, [(a, b)])[0][0]
                if math.dist(p, q) < d:
                    best = (a, b, math.dist(p, q))
        u, v, d = best
        width = [w / 4.0 for w in width]
    return u, v


def test_g2_blend_from_a_circle_inside_a_lofted_face_meets_its_normal_curvature_within_the_proven_bound():
    loft = lofted_face()
    part = curvature_blend(loft, None)
    assert M._SolidOut(part._shape)["problems"] == []
    for k in range(0, 41, 8):
        u = k / 40.0
        blend_kappa, direction = normal_curvature(part._shape, u, 0.0, 0.0, 1.0, 1e-5)
        p = M._FaceNormalsAt(part._shape, 0, [(u, 0.0)])[0][0]
        fu, fv = foot_on(loft._shape, p)
        e = 1e-4
        q0 = M._FaceNormalsAt(loft._shape, 0, [(fu, fv)])[0][0]
        qu = [(a - b) / e for a, b in zip(M._FaceNormalsAt(loft._shape, 0, [(min(1.0, fu + e), fv)])[0][0], q0)]
        qv = [(a - b) / e for a, b in zip(M._FaceNormalsAt(loft._shape, 0, [(fu, fv + e)])[0][0], q0)]
        unit = [a / math.sqrt(dot(direction, direction)) for a in direction]
        g11, g12, g22, r1, r2 = dot(qu, qu), dot(qu, qv), dot(qv, qv), dot(unit, qu), dot(unit, qv)
        det = g11 * g22 - g12 * g12
        a, b = (r1 * g22 - r2 * g12) / det, (g11 * r2 - g12 * r1) / det
        loft_kappa, _ = normal_curvature(loft._shape, fu, fv, a, b, 1e-3)
        assert abs(abs(blend_kappa) - abs(loft_kappa)) <= 1e-4 * max(abs(blend_kappa), abs(loft_kappa))


def test_g2_blend_to_a_lofted_face_refuses_naming_the_face_where_the_budget_is_too_small():
    with pytest.raises(ValueError, match=r"normal curvature of face 0 is met within .* of its largest"):
        curvature_blend(lofted_face(), 1e-6)
