# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The SSI's flat cut on px3's own B-rep, the cut's sub-step B: a pair of faces, one flattened, the other's equation along
the flat face's lines; cuts closed inside both faces come out as closed pieces without seeds, every point on both
surfaces."""
import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")

M = px._planex
ON = 1e-9


def face_at(shape, point):
    _, told = M._Shape3dOf(shape, [])
    for k in range(len(told["face_maps"])):
        found = M._FaceQueries(shape, k, [], [point])
        back = M._FaceQueries(shape, k, found["uvs"], [])["points"][0]
        if found["where"] == ["inside"] and math.dist(back, point) <= 1e-9:
            return k
    raise AssertionError(point)


def off(r):
    """a point of a sphere of radius r about the origin off its seam and poles"""
    return (r * math.cos(0.7) * math.cos(1.1), r * math.cos(0.7) * math.sin(1.1), r * math.sin(0.7))


def slab(z):
    return occ.Box(occ.Pnt(-10, -10, z), occ.Pnt(10, 10, z + 1))


def torus():
    return occ.Face(occ.Wire([occ.Circle(occ.Pnt(6, 0, 0), occ.Y, 1.5)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)


def cut(a, pa, b, pb):
    return M._SsiCutPieces(a, face_at(a, pa), b, face_at(b, pb))


def loops(pieces):
    """the pieces joined where their ends meet (a loop with folds comes as pieces from fold to fold): the loops, each closed"""
    group = list(range(len(pieces)))

    def root(k):
        while group[k] != k:
            k = group[k]
        return k

    ends = [(points[0], points[-1]) for points, _ in pieces]
    for i in range(len(pieces)):
        for j in range(i + 1, len(pieces)):
            if any(math.dist(a, b) <= ON for a in ends[i] for b in ends[j]):
                group[root(i)] = root(j)
    out = {}
    for k in range(len(pieces)):
        out.setdefault(root(k), []).extend(ends[k])
    for points in out.values():
        assert all(sum(math.dist(p, q) <= ON for q in points) % 2 == 0 for p in points), points
    return len(out)


def check(told, count, *surfaces):
    assert told.get("special") is True, told
    assert told.get("pieces") is not None, told
    assert loops(told["pieces"]) == count, told
    for points, closed in told["pieces"]:
        assert closed
        for p in points:
            assert max(abs(f(p)) for f in surfaces) <= ON, p


def test_a_plane_through_a_sphere_cuts_one_circle():
    told = cut(occ.Sphere(occ.Pnt(0, 0, 0), 3.0), off(3.0), slab(1.0), (0, 0, 1))
    check(told, 1, lambda p: math.hypot(*p) - 3.0, lambda p: p[2] - 1.0)


def test_a_plane_across_a_cylinder_cuts_one_circle():
    told = cut(occ.Cylinder(occ.Pnt(0, 0, -5), occ.Z, r=1, h=10), (math.cos(1), math.sin(1), 0), slab(0.5), (0, 0, 0.5))
    check(told, 1, lambda p: math.hypot(p[0], p[1]) - 1.0, lambda p: p[2] - 0.5)


def test_two_crossing_cylinders_cut_two_loops():
    told = cut(occ.Cylinder(occ.Pnt(0, 0, -5), occ.Z, r=1, h=10), (math.cos(1), math.sin(1), 0), occ.Cylinder(occ.Pnt(-5, 0, 0), occ.X, r=0.6, h=10),
               (0, 0.6 * math.cos(1), 0.6 * math.sin(1)))
    check(told, 2, lambda p: math.hypot(p[0], p[1]) - 1.0, lambda p: math.hypot(p[1], p[2]) - 0.6)


def test_two_spheres_cut_one_circle():
    told = cut(occ.Sphere(occ.Pnt(0, 0, 0), 2.0), off(2.0), occ.Sphere(occ.Pnt(1.5, 0, 0), 2.0), tuple(c + d for c, d in zip(off(2.0), (1.5, 0, 0))))
    check(told, 1, lambda p: math.hypot(*p) - 2.0, lambda p: math.hypot(p[0] - 1.5, p[1], p[2]) - 2.0)


def test_a_plane_across_a_torus_cuts_two_circles():
    ring = 6.0 + 1.5 * math.cos(1)
    told = cut(torus(), (ring * math.cos(1), ring * math.sin(1), 1.5 * math.sin(1)), slab(0.5), (0, 0, 0.5))
    check(told, 2, lambda p: math.hypot(math.hypot(p[0], p[1]) - 6.0, p[2]) - 1.5, lambda p: p[2] - 0.5)


def test_a_cylinder_on_a_box_s_corner_cuts_four_pieces_between_four_junctions():
    box = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 1))
    told = M._SsiCuts(box, occ.Cylinder(occ.Pnt(0, 0, -1), occ.Z, r=0.5, h=3))
    assert told["refused"] is None, told["refused"]
    expected = [(0, 0.5, 0), (0, 0.5, 1), (0.5, 0, 0), (0.5, 0, 1)]
    assert len(told["junctions"]) == 4
    assert all(min(math.dist(j, e) for e in expected) <= 1e-12 for j in told["junctions"])
    pieces = [piece for _, _, _, ps in told["pairs"] for piece in ps]
    assert len(pieces) == 4
    ends = [k for _, start, end in pieces for k in (start, end)]
    assert sorted(ends) == [0, 0, 1, 1, 2, 2, 3, 3]
    for points, start, end in pieces:
        assert math.dist(points[0], told["junctions"][start]) <= 1e-12 and math.dist(points[-1], told["junctions"][end]) <= 1e-12
        for p in points:
            assert abs(math.hypot(p[0], p[1]) - 0.5) <= ON
            assert min(abs(p[0]), abs(p[1]), abs(p[2]), abs(p[2] - 1)) <= ON
            assert p[0] >= -ON and p[1] >= -ON


def edges_on(told, kinds, *surfaces, within=ON):
    assert told["refused"] is None, told["refused"]
    for kind, _, _, _, start, end, along in told["edges"]:
        assert kind in kinds, kind
        assert math.dist(along[0], told["points"][start]) <= 1e-12 and math.dist(along[-1], told["points"][end]) <= 1e-12
        for p in along:
            assert all(abs(f(p)) <= within for f in surfaces), p


def test_a_cylinder_on_a_box_s_corner_cuts_lines_and_arcs():
    told = M._SsiIntersection(occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 1)), occ.Cylinder(occ.Pnt(0, 0, -1), occ.Z, r=0.5, h=3))
    assert len(told["edges"]) == 4
    edges_on(told, ("Line3d", "Arc3d"), lambda p: math.hypot(p[0], p[1]) - 0.5, lambda p: min(abs(p[0]), abs(p[1]), abs(p[2]), abs(p[2] - 1)))


def test_a_sphere_through_a_slab_cuts_arcs_on_both_its_planes():
    told = M._SsiIntersection(occ.Sphere(occ.Pnt(0, 0, 0), 3.0), slab(1.0))
    assert len(told["edges"]) >= 2
    edges_on(told, ("Arc3d", "Circle3d"), lambda p: math.hypot(*p) - 3.0, lambda p: min(abs(p[2] - 1.0), abs(p[2] - 2.0)))
    heights = sorted({round(along[0][2], 9) for *_, along in told["edges"]})
    assert heights == [1.0, 2.0]


def test_two_crossing_cylinders_cut_splines_on_both():
    told = M._SsiIntersection(occ.Cylinder(occ.Pnt(0, 0, -5), occ.Z, r=1, h=10), occ.Cylinder(occ.Pnt(-5, 0, 0), occ.X, r=0.6, h=10))
    assert told["edges"]
    edges_on(told, ("Spline3d", "Line3d", "Arc3d"), lambda p: math.hypot(p[0], p[1]) - 1.0, lambda p: math.hypot(p[1], p[2]) - 0.6, within=1e-8)


def test_a_cylinder_on_a_box_s_corner_imprints_both_shapes():
    cylinder = occ.Cylinder(occ.Pnt(0, 0, -1), occ.Z, r=0.5, h=3).Rotate(occ.Axis((0, 0, 0), occ.Z), 180)
    told = M._SsiImprinted(occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 1)), cylinder)
    assert told["refused"] is None, told["refused"]
    a, b = told["a"], told["b"]
    assert a["problems"] == [] and b["problems"] == []
    assert (a["counts"][2], b["counts"][2]) == (10, 4)
    assert a["volumes"] == pytest.approx([2.0], rel=1e-12)
    assert b["volumes"] == pytest.approx([0.75 * math.pi], rel=1e-12)
    assert a["occ"]["valid"] and b["occ"]["valid"]
