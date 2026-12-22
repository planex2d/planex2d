import math

import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px

M = px._planex


def norm(v):
    return math.sqrt(sum(x * x for x in v))


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def rows(a, b):
    told = M._SsiCutPoints(a, b, 8)
    assert told
    for edge in told:
        for row in edge:
            assert all(p is not None for p in row)
            yield row


def check_exact(a, b):
    count = 0
    for before, p, after in rows(a, b):
        assert max(p["off"]) < 1e-13
        assert abs(norm(p["tangent"]) - 1.0) < 1e-14
        assert abs(sum(t * k for t, k in zip(p["tangent"], p["curvature"]))) < 1e-10
        for face in range(2):
            (u0, d1, d2, d3), (um, _, dm, _), (up, _, dp, _) = p["pictures"][face], before["pictures"][face], after["pictures"][face]
            lo, hi = norm(sub(u0, um)), norm(sub(up, u0))
            fd1 = [(x - y) / (lo + hi) for x, y in zip(up, um)]
            fd2 = [2.0 * ((x - y) / hi - (y - z) / lo) / (lo + hi) for x, y, z in zip(up, u0, um)]
            fd3 = [(x - y) / (lo + hi) for x, y in zip(dp, dm)]
            assert norm(sub(d1, fd1)) < 1e-6
            assert norm(sub(d2, fd2)) < 1e-4 * max(1.0, norm(d2))
            assert norm(sub(d3, fd3)) < 1e-4 * max(1.0, norm(d3))
        count += 1
    return count


def test_sphere_through_a_slab_cuts_circles_of_known_curvature():
    sphere = occ.Sphere(occ.Pnt(0.1, -0.2, 0.0), 1.3)
    slab = occ.Box(occ.Pnt(-2, -2, 0.5), occ.Pnt(2, 2, 3))
    assert check_exact(sphere, slab) > 0
    rho = math.sqrt(1.3 ** 2 - 0.5 ** 2)
    for _, p, _ in rows(sphere, slab):
        assert abs(norm(p["curvature"]) - 1.0 / rho) < 1e-12
        assert norm([x + t / rho ** 2 for x, t in zip(p["third"], p["tangent"])]) < 1e-10
        centre = (0.1, -0.2, 0.5)
        inward = sub(centre, p["x"])
        assert norm(sub([k * rho for k in p["curvature"]], [c / rho for c in inward])) < 1e-10


def test_crossing_cylinders_exact_points_and_pictures():
    a = occ.Cylinder(occ.Pnt(-2, 0, 0), occ.X, r=0.6, h=4.0)
    b = occ.Cylinder(occ.Pnt(0.1, 0, -2), occ.Z, r=0.5, h=4.0)
    assert check_exact(a, b) > 0


def test_cone_and_torus_against_planes():
    cone = occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0.1, -0.2, 1.0)), 1.0, 0.2, 2.0, 2 * math.pi)
    torus = occ.Face(occ.Wire([occ.Circle(occ.Pnt(1.2, 0, 0), occ.Y, 0.4)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)
    tilted = occ.Box(occ.Pnt(-3, -3, 0.7), occ.Pnt(3, 3, 3)).Rotate(occ.Axis((0, 0, 0.7), occ.X), 20)
    assert check_exact(cone, tilted) > 0
    assert check_exact(torus, occ.Box(occ.Pnt(-3, -3, 0.15), occ.Pnt(3, 3, 3))) > 0
