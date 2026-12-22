# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's small members, stage one step 12: a face's PointAt, NormalAt, UVOf (the copy across the seams on its
domain) and Locate; an edge's Center where it is a circle in 3D; a shape moved rigidly, measured against OCC's own move
of it by the round trip's bar."""
import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
from test_brep_roundtrip import FRACTIONS, SHAPES, round_trip_misses  # noqa: E402

M = px._planex
CLOSE = 1e-12
TAU = 2.0 * math.pi


def face_of(shape, kind):
    _, told = M._Shape3dOf(shape, [])
    return told["face_maps"].index(kind)


def distance(a, b):
    return math.dist(a, b)


def around_z(r, degrees, z):
    a = math.radians(degrees)
    return (r * math.cos(a), r * math.sin(a), z)


def test_a_point_on_a_cylinder_finds_its_uv_normal_and_place():
    shape = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=5)
    points = [around_z(2.0, 90.0, 2.5), around_z(2.0, 90.0, 0.0), around_z(2.0, 90.0, 7.0)]
    told = M._FaceQueries(shape, face_of(shape, "cylinder"), [], points)
    assert told["where"] == ["inside", "boundary", "outside"]
    back = M._FaceQueries(shape, face_of(shape, "cylinder"), told["uvs"], [])
    for p, q, n in zip(points, back["points"], back["normals"]):
        assert distance(p, q) <= CLOSE * 10
        assert distance(n, (p[0] / 2.0, p[1] / 2.0, 0.0)) <= CLOSE


def test_a_point_on_the_seam_lands_on_each_half_s_own_side_of_it():
    shape = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=5) - occ.Box(occ.Pnt(-5, -5, -1), occ.Pnt(0, 5, 6))
    _, told = M._Shape3dOf(shape, [])
    halves = [k for k, kind in enumerate(told["face_maps"]) if kind == "cylinder"]
    assert len(halves) == 2
    points = [around_z(2.0, a, 2.5) for a in (-60.0, -1.0, 0.0, 1.0, 60.0)]
    found = [M._FaceQueries(shape, k, [], points) for k in halves]
    for q in found:
        u0, _, u1, _ = q["box"]
        assert all(u0 <= u <= u1 for (u, _), where in zip(q["uvs"], q["where"]) if where != "outside")
        assert min(abs(q["uvs"][2][0] - u0), abs(q["uvs"][2][0] - u1)) <= CLOSE * 10
    assert sorted(q["where"] for q in found) == [["inside", "inside", "boundary", "outside", "outside"],
                                                 ["outside", "outside", "boundary", "inside", "inside"]]


def test_a_point_on_a_sphere_comes_back_with_its_normal():
    shape = occ.Sphere(occ.Pnt(1, -2, 0.5), 5.0)
    told = M._FaceQueries(shape, 0, [], [(1.0, -2.0 + 3.0, 0.5 + 4.0)])
    assert told["where"] == ["inside"]
    back = M._FaceQueries(shape, 0, told["uvs"], [])
    assert distance(back["points"][0], (1.0, 1.0, 4.5)) <= CLOSE * 10
    assert distance(back["normals"][0], (0.0, 0.6, 0.8)) <= CLOSE


def centres(shape):
    found = M._EdgeCenters(shape)
    for centre, start, middle in found:
        if centre is not None:
            assert distance(start, centre) == pytest.approx(distance(middle, centre), rel=1e-12)
    return [c for c, *_ in found if c is not None]


def same(found, expected):
    assert all(min(distance(c, f) for c in expected) <= CLOSE * 10 for f in found), found
    assert all(min(distance(c, f) for f in found) <= CLOSE * 10 for c in expected), found


def test_a_cylinder_s_circles_have_their_centres_and_its_seam_none():
    same(centres(occ.Cylinder(occ.Pnt(1, 2, 3), occ.Z, r=2, h=5)), [(1, 2, 3), (1, 2, 8)])


def test_a_circle_a_cylinder_makes_with_a_cone_has_its_centre():
    same(centres(SHAPES["cylinder and cone"]()), [(0, 0, 0), (0, 0, 5), (0, 0, 8)])


def test_a_circle_two_cones_share_has_its_centre():
    down = occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0, 0, -1)), 2.0, 0.0, 3.0, TAU)
    up = occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Z), 2.0, 0.0, 3.0, TAU)
    same(centres(up + down), [(0, 0, 0)])


def test_a_circle_a_sphere_makes_with_a_cone_has_its_centre():
    rim = math.sqrt(9.0 - 1.5 * 1.5)
    shape = occ.Sphere(occ.Pnt(0, 0, 0), 3.0) + occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 1.5), occ.Z), rim, 0.0, 8.5, TAU)
    found = centres(shape)
    assert min(distance((0, 0, 1.5), f) for f in found) <= CLOSE * 10
    assert all(distance((0, 0, 1.5), f) <= CLOSE * 10 or distance((0, 0, 0), f) <= CLOSE * 10 for f in found)


def test_a_torus_s_seams_have_their_centres():
    found = centres(SHAPES["torus"]())
    assert len(found) == 2
    assert sorted(round(math.hypot(x, y), 9) for x, y, _ in found) == [0.0, 6.0]


@pytest.mark.parametrize("name", ["box", "cylinder", "frustum", "cone", "sphere", "torus", "box with a void", "oblique cut",
                                  "open box", "lone face"])
def test_a_moved_shape_matches_occ_s_move(name):
    moved = SHAPES[name]().Rotate(occ.Axis((1, -2, 3), occ.Dir(1, 2, 2)), 37.0).Move((5, -4, 2))
    told = M._MovedRoundTrip(SHAPES[name](), moved, (1, -2, 3), (1, 2, 2), 37.0, (5, -4, 2), FRACTIONS)
    assert round_trip_misses(told) == []
