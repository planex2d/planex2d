# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's surface maps: (u, v) to 3D and back, normals and seams, against their closed formulas and OCC's own
surfaces. OCC can be wrong: where only OCC disagrees with the closed formula, that is checked and recorded, not taken
as ours."""
import math
import random

import pytest

import planex as px

M = px._planex
TAU = 2.0 * math.pi
O = (3.0, -2.0, 5.0)
N = (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)
X = (2.0 / math.sqrt(5.0), -1.0 / math.sqrt(5.0), 0.0)
TOL = 1e-12 * 100.0
CYLINDER_R = 7.0
SPHERE_R = 6.0
TORUS_R, TORUS_r = 9.0, 2.5
CONE_ANGLES = (0.05, 0.6, 1.3)
EDGE = 1e-6


def add(a, b):
    return tuple(p + q for p, q in zip(a, b))


def sub(a, b):
    return tuple(p - q for p, q in zip(a, b))


def mul(a, s):
    return tuple(p * s for p in a)


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    return mul(a, 1.0 / norm(a))


Y = cross(N, X)


def radial(theta):
    return add(mul(X, math.cos(theta)), mul(Y, math.sin(theta)))


def height(p):
    return dot(sub(p, O), N)


def in_plane(p):
    d = sub(p, O)
    return sub(d, mul(N, dot(d, N)))


def sector(theta, s, alpha):
    phi = theta * math.sin(alpha)
    return (s * math.cos(phi), -s * math.sin(phi))


def cone_point(theta, s, alpha):
    return add(O, add(mul(radial(theta), s * math.sin(alpha)), mul(N, s * math.cos(alpha))))


def moved(motion, uv):
    (m0, m1, m2, m3), (tx, ty) = motion
    return (m0 * uv[0] + m1 * uv[1] + tx, m2 * uv[0] + m3 * uv[1] + ty)


class Kind:
    """a map, a sampler of (u, v) with the closed formula's point, and the residual off the surface"""

    def __init__(self, name, made, sample, off, outward):
        self.name, self.made, self.sample, self.off, self.outward = name, made, sample, off, outward


def plane_sample(rng):
    u, v = rng.uniform(-50, 50), rng.uniform(-50, 50)
    return (u, v), add(O, add(mul(X, u), mul(Y, v)))


def cylinder_sample(rng):
    theta, h = rng.uniform(EDGE, TAU - EDGE), rng.uniform(-20, 20)
    return (CYLINDER_R * theta, h), add(O, add(mul(radial(theta), CYLINDER_R), mul(N, h)))


def sphere_sample(rng):
    theta, lat = rng.uniform(EDGE, TAU - EDGE), rng.uniform(-math.pi / 2 + 0.01, math.pi / 2 - 0.01)
    p = add(O, add(mul(radial(theta), SPHERE_R * math.cos(lat)), mul(N, SPHERE_R * math.sin(lat))))
    return (SPHERE_R * theta, SPHERE_R * lat), p


def torus_sample(rng):
    theta, tube = rng.uniform(EDGE, TAU - EDGE), rng.uniform(EDGE, TAU - EDGE)
    p = add(O, add(mul(radial(theta), TORUS_R + TORUS_r * math.cos(tube)), mul(N, TORUS_r * math.sin(tube))))
    return ((TORUS_R + TORUS_r) * theta, TORUS_r * tube), p


def cone_sampler(alpha):
    def sample(rng):
        theta, s = rng.uniform(EDGE, TAU - EDGE), rng.uniform(0.5, 30)
        return sector(theta, s, alpha), cone_point(theta, s, alpha)
    return sample


def torus_off(p):
    rho, h = norm(in_plane(p)), height(p)
    return math.sqrt((rho - TORUS_R) ** 2 + h * h) - TORUS_r


def cone_off(alpha):
    return lambda p: norm(in_plane(p)) * math.cos(alpha) - height(p) * math.sin(alpha)


KINDS = [
    Kind("plane", lambda: M._PlaneMap(O, N, X), plane_sample, height, None),
    Kind("cylinder", lambda: M._CylinderMap(O, N, X, CYLINDER_R), cylinder_sample,
         lambda p: norm(in_plane(p)) - CYLINDER_R, in_plane),
    Kind("sphere", lambda: M._SphereMap(O, N, X, SPHERE_R), sphere_sample, lambda p: norm(sub(p, O)) - SPHERE_R,
         lambda p: sub(p, O)),
    Kind("torus", lambda: M._TorusMap(O, N, X, TORUS_R, TORUS_r), torus_sample, torus_off,
         lambda p: sub(sub(p, O), mul(unit(in_plane(p)), TORUS_R))),
] + [Kind(f"cone{a}", (lambda a=a: M._ConeMap(O, N, X, a)), cone_sampler(a), cone_off(a), in_plane)
     for a in CONE_ANGLES]
IDS = [k.name for k in KINDS]


def close(a, b, tol=TOL):
    return max(abs(p - q) for p, q in zip(a, b)) <= tol


@pytest.mark.parametrize("kind", KINDS, ids=IDS)
def test_round_trip_and_closed_formula(kind):
    m, rng = kind.made(), random.Random(1)
    for _ in range(200):
        uv, p = kind.sample(rng)
        q = m.ToXYZ(uv)
        assert close(q, p), (uv, q, p)
        assert close(m.ToUV(q), uv), (uv, m.ToUV(q))


@pytest.mark.parametrize("kind", KINDS, ids=IDS)
def test_points_lie_on_the_surface(kind):
    m, rng = kind.made(), random.Random(2)
    for _ in range(200):
        uv, _ = kind.sample(rng)
        assert abs(kind.off(m.ToXYZ(uv))) <= TOL, uv


def chords(m, a, b, n):
    total, prev = 0.0, m.ToXYZ(a)
    for i in range(1, n + 1):
        t = i / n
        q = m.ToXYZ((a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t))
        total += norm(sub(q, prev))
        prev = q
    return total


def length_3d(m, a, b):
    """the chord sums of n and 2n pieces extrapolated (Richardson): the error falls from h^2 to h^4"""
    return (4.0 * chords(m, a, b, 2000) - chords(m, a, b, 1000)) / 3.0


def length_2d(a, b):
    return math.hypot(b[0] - a[0], b[1] - a[1])


@pytest.mark.parametrize("kind", [k for k in KINDS if k.name in ("plane", "cylinder")], ids=["plane", "cylinder"])
def test_lengths_kept_on_plane_and_cylinder(kind):
    m, rng = kind.made(), random.Random(3)
    for _ in range(20):
        a, b = kind.sample(rng)[0], kind.sample(rng)[0]
        assert abs(length_3d(m, a, b) - length_2d(a, b)) <= 1e-9 * length_2d(a, b)


@pytest.mark.parametrize("alpha", CONE_ANGLES)
def test_lengths_kept_on_the_cone(alpha):
    m, rng = M._ConeMap(O, N, X, alpha), random.Random(4)
    reach = min(TAU, 0.9 * math.pi / math.sin(alpha))
    for _ in range(20):
        ta = rng.uniform(0.0, TAU)
        tb = min(TAU, max(0.0, ta + rng.uniform(-reach, reach)))
        a, b = sector(ta, rng.uniform(5, 30), alpha), sector(tb, rng.uniform(5, 30), alpha)
        assert abs(length_3d(m, a, b) - length_2d(a, b)) <= 1e-9 * length_2d(a, b), (ta, tb)


@pytest.mark.parametrize("kind", [k for k in KINDS if k.name in ("sphere", "torus")], ids=["sphere", "torus"])
def test_never_stretched_on_sphere_and_torus(kind):
    m, rng = kind.made(), random.Random(5)
    for _ in range(20):
        a, b = kind.sample(rng)[0], kind.sample(rng)[0]
        assert length_3d(m, a, b) <= length_2d(a, b) * (1.0 + 1e-9)
        along_v = (a[0], b[1])
        assert abs(length_3d(m, a, along_v) - length_2d(a, along_v)) <= 1e-9 * length_2d(a, along_v)
        equator_a, equator_b = (a[0], 0.0), (b[0], 0.0)
        assert abs(length_3d(m, equator_a, equator_b) - length_2d(equator_a, equator_b)) <= 1e-9 * length_2d(equator_a, equator_b)


@pytest.mark.parametrize("kind", KINDS, ids=IDS)
def test_normals(kind):
    m, rng, h = kind.made(), random.Random(6), 1e-5
    for _ in range(200):
        uv, _ = kind.sample(rng)
        n, p = m.Normal(uv), m.ToXYZ(uv)
        assert abs(norm(n) - 1.0) <= 1e-12
        du = mul(sub(m.ToXYZ((uv[0] + h, uv[1])), m.ToXYZ((uv[0] - h, uv[1]))), 0.5 / h)
        dv = mul(sub(m.ToXYZ((uv[0], uv[1] + h)), m.ToXYZ((uv[0], uv[1] - h))), 0.5 / h)
        assert abs(dot(n, du)) <= 1e-7 * norm(du) and abs(dot(n, dv)) <= 1e-7 * norm(dv), uv
        assert dot(n, cross(du, dv)) > 0.0, uv
        if kind.outward:
            assert dot(n, kind.outward(p)) > 0.0, uv


def test_normals_at_the_poles():
    m = M._SphereMap(O, N, X, SPHERE_R)
    for u in (0.0, 1.0, 20.0):
        assert close(m.Normal((u, SPHERE_R * math.pi / 2)), N, 1e-12)
        assert close(m.Normal((u, -SPHERE_R * math.pi / 2)), mul(N, -1.0), 1e-12)


SEAMS = {"plane": 0, "cylinder": 1, "sphere": 1, "torus": 2}


@pytest.mark.parametrize("kind", KINDS, ids=IDS)
def test_seams(kind):
    m, rng = kind.made(), random.Random(7)
    motions = m.Seams()
    assert len(motions) == SEAMS.get(kind.name, 1)
    for i, motion in enumerate(motions):
        for _ in range(50):
            uv, _ = kind.sample(rng)
            if kind.name.startswith("cone"):
                side = (norm(uv), 0.0)
            elif i == 0:
                side = (0.0, uv[1])
            else:
                side = (uv[0], 0.0)
            assert close(m.ToXYZ(moved(motion, side)), m.ToXYZ(side)), (side, motion)


@pytest.mark.parametrize("alpha", CONE_ANGLES)
@pytest.mark.parametrize("middle", (math.pi, 5.0, -2.0, 10.0))
def test_cone_window(alpha, middle):
    m, rng = M._ConeMap(O, N, X, alpha, middle), random.Random(8)
    reach = 0.95 * math.pi / math.sin(alpha)
    for _ in range(200):
        theta, s = middle + rng.uniform(-reach, reach), rng.uniform(0.5, 30)
        assert close(m.ToXYZ(sector(theta, s, alpha)), cone_point(theta, s, alpha)), theta
        assert close(m.ToXYZ(m.ToUV(cone_point(theta, s, alpha))), cone_point(theta, s, alpha)), theta


@pytest.mark.parametrize("kind", KINDS, ids=IDS)
def test_feet(kind):
    m, rng = kind.made(), random.Random(9)
    for _ in range(200):
        uv, _ = kind.sample(rng)
        off = add(m.ToXYZ(uv), mul(m.Normal(uv), 0.01))
        assert close(m.ToUV(off), uv, 1e-10 * 100.0), uv


def test_feet_behind_the_tip_and_on_axes():
    frame = ((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0))
    assert M._ConeMap(*frame, 0.6).ToUV((0.0, 0.0, -3.0)) == (0.0, 0.0)
    assert M._ConeMap(*frame, 0.6).ToUV((1.0, 0.0, -3.0)) == (0.0, 0.0)
    assert M._CylinderMap(*frame, CYLINDER_R).ToUV((0.0, 0.0, 4.0)) == (0.0, 4.0)
    assert M._SphereMap(*frame, SPHERE_R).ToUV((0.0, 0.0, 2.0)) == (0.0, SPHERE_R * math.pi / 2)


def occ_xyz(p):
    return (p.x, p.y, p.z)


def occ_curved_face(solid):
    for f in solid.faces:
        a, b = f.surf.Normal(0.0, 0.1), f.surf.Normal(1.0, 0.1)
        if abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(a[2] - b[2]) > 1e-6:
            return f.surf
    raise AssertionError("no curved face")


def circle_of(surf, v):
    """centre and radius of OCC's circle at v, from its points at u = 0 and pi"""
    a, b = occ_xyz(surf.Value(0.0, v)), occ_xyz(surf.Value(math.pi, v))
    centre = mul(add(a, b), 0.5)
    return centre, norm(sub(a, centre)), unit(sub(a, centre))


def agree_with_occ(surf, ours, to_uv, us, vs):
    """OCC's point and normal against ours at OCC's (u, v); where they differ, the closed formula says who is off"""
    for u in us:
        for v in vs:
            p, n = occ_xyz(surf.Value(u, v)), tuple(surf.Normal(u, v)[i] for i in range(3))
            uv = to_uv(u, v)
            assert close(ours.ToXYZ(uv), p), (u, v, ours.ToXYZ(uv), p)
            assert close(ours.Normal(uv), n, 1e-12), (u, v, ours.Normal(uv), n)


def test_cylinder_agrees_with_occ():
    occ = pytest.importorskip("netgen.occ")
    surf = occ_curved_face(occ.Cylinder(occ.Pnt(1, 2, 3), occ.Dir(1, 2, 2), 4.0, 10.0))
    centre, r, x = circle_of(surf, 0.0)
    axis = unit(sub(circle_of(surf, 1.0)[0], centre))
    ours = M._CylinderMap(centre, axis, x, r)
    agree_with_occ(surf, ours, lambda u, v: (r * u, v), [0.1 * i for i in range(63)], [0.0, 2.5, 9.0])


def test_sphere_agrees_with_occ():
    occ = pytest.importorskip("netgen.occ")
    surf = occ_curved_face(occ.Sphere(occ.Pnt(1, -2, 0.5), 5.0))
    centre, r, x = circle_of(surf, 0.0)
    axis = unit(sub(occ_xyz(surf.Value(0.0, math.pi / 2)), centre))
    ours = M._SphereMap(centre, axis, x, r)
    agree_with_occ(surf, ours, lambda u, v: (r * u, r * v), [0.1 * i for i in range(63)], [-1.4, -0.5, 0.0, 0.7, 1.5])


@pytest.mark.parametrize("r1, r2, h", [(2.0, 6.0, 8.0), (1.0, 15.0, 4.0)])
def test_cone_agrees_with_occ(r1, r2, h):
    occ = pytest.importorskip("netgen.occ")
    surf = occ_curved_face(occ.Cone(occ.gp_Ax2(occ.Pnt(1, 2, 3), occ.Dir(1, -2, 2)), r1, r2, h, TAU))
    c0, rho0, _ = circle_of(surf, 0.0)
    c1, rho1, x = circle_of(surf, 1.0)
    axis = unit(sub(c1, c0))
    alpha = math.atan2(rho1 - rho0, norm(sub(c1, c0)))
    tip = sub(c0, mul(axis, rho0 / math.tan(alpha)))
    ours = M._ConeMap(tip, axis, x, alpha)
    agree_with_occ(surf, ours, lambda u, v: sector(u, v + rho0 / math.sin(alpha), alpha), [0.1 * i for i in range(63)],
                   [0.0, 0.5 * h, h])
