# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own kernel: a cut along a cone's own circle, a ring closed along its profile, an edge that grazes a rounding, a bore that touches a side of its block along a line; volumes by hand."""
import math
import random

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
assert px3.Shape


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def unit(v):
    return tuple(c / math.hypot(*v) for c in v)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


@pytest.mark.parametrize("r, h", [(2, 1), (1.1, 1), (20, 1), (1, 2), (0.9, 1)])
def test_two_equal_cones_one_turned_over(r, h):
    a, b = OWN.Cone((0, 0, 0), r, 0, h), OWN.Cone((0, 0, 0), 0, r, h)
    v = math.pi * r * r * h / 3
    for made, want in ((OWN._Unify([a, b], True, None), 1.75), (OWN._Intersect([a, b], True, None), 0.25), (OWN._Subtract([a, b], True, None), 0.75)):
        assert made.mass == pytest.approx(want * v, rel=1e-12)
        assert not problems(made)


@pytest.mark.parametrize("tilt", [0.1, 10, 40])
def test_two_equal_cones_one_turned_over_and_tilted(tilt):
    a, b = OWN.Cone((0, 0, 0), 2, 0, 1), OWN.Cone((0, 0, 0), 0, 2, 1).Rotated((0, 0, 0.5), (1, 0, 0), tilt)
    both, one, rest = OWN._Unify([a, b], True, None).mass, OWN._Intersect([a, b], True, None).mass, OWN._Subtract([a, b], True, None).mass
    v = math.pi * 4 / 3
    assert one > 0.1 * v
    assert both + one == pytest.approx(2 * v, rel=1e-9)
    assert rest + one == pytest.approx(v, rel=1e-9)


def ring():
    points = [(r * math.cos(2 * math.pi * k / 5), r * math.sin(2 * math.pi * k / 5)) for k, r in enumerate((1, 1.1, 1, 0.9, 1))]
    profile = px.Spline(points, periodic=True).Face()
    return profile, OWN._Part(M._RevolvedSolid(profile, (0, 0, 0), (0, 0, 1), (1, 0, 0), (-1.7, 0), (0, 1), 360.0), "")


def test_a_ring_of_a_closed_spline_halved_through_its_axis():
    profile, whole = ring()
    plate = OWN._Part(M._ExtrudedSolid(profile, (0, 0, 0), (0, 0, 1), (1, 0, 0), 1.0), "")
    assert whole.mass == pytest.approx(2 * math.pi * (plate.center[0] + 1.7) * plate.mass, rel=1e-9)
    halves = OWN._Split(whole, px.Plane((-1.7, 0, 0), (1, 0, 1)), None)
    assert len(halves) == 2
    for half in halves:
        assert half.mass == pytest.approx(whole.mass / 2, rel=1e-9)
        assert not problems(half)


@pytest.mark.parametrize("at, normal", [((-1.7, 0.1, 0), (1, 1, 0)), ((-1.7, 0, 0), (0, 1, 0)), ((-1.2, 0.2, 0.3), (0.3, 1, -0.4))])
def test_a_ring_of_a_closed_spline_cut_through_its_closing_circle(at, normal):
    _, whole = ring()
    parts = OWN._Split(whole, px.Plane(at, normal), None)
    assert len(parts) == 2
    assert sum(p.mass for p in parts) == pytest.approx(whole.mass, rel=1e-9)
    assert not any(problems(p) for p in parts)


def rounded_block(made):
    block = made.Box((-6, -10, 0), 12, 20, 20)
    return block.Filleted([e for e in block.edges if abs(e.center[2]) < 1e-9 and abs(e.center[1] + 10) < 1e-9], 5)


@pytest.mark.parametrize("degrees", [1, 14.999, 25, 45, 90])
def test_an_edge_that_grazes_a_rounding_read_from_a_file(degrees):
    given = rounded_block(px3)
    own = rounded_block(OWN)
    a, b = M._SolidOf(given), M._SolidOf(given.Rotated((0, 0, 0), (0, 0, 1), degrees))
    p, q = own, own.Rotated((0, 0, 0), (0, 0, 1), degrees)
    for sign, call in (("+", OWN._Unify), ("*", OWN._Intersect), ("-", OWN._Subtract)):
        made = OWN._Part(M._OwnBoolean(a, b, sign), "")
        assert made.mass == pytest.approx(call([p, q], True, None).mass, rel=1e-9)
        assert not problems(made)


@pytest.mark.parametrize("width, depth, solids", [(40, 21, 1), (30, 21, 2), (30, 20, 3), (40, 20, 2)])
def test_a_bore_that_touches_sides_of_its_block_read_from_a_file(width, depth, solids):
    given = px3.Box((-20, -10, 0), width, depth, 40) - px3.Cylinder((0, 0, -1), (0, 0, 41), 10)
    read = OWN._Part(M._SolidOf(given), "")
    assert read.mass == pytest.approx(width * depth * 40 - math.pi * 100 * 40, rel=1e-12)
    assert len(read.solids) == solids
    assert not problems(read)


def test_a_bore_that_touches_two_sides_read_from_a_file_and_cut():
    given = px3.Box((-20, -10, 0), 30, 20, 40) - px3.Cylinder((0, -11, 20), (0, 11, 20), 10)
    read = OWN._Part(M._SolidOf(given), "")
    v = 30 * 20 * 40 - math.pi * 100 * 20
    assert read.mass == pytest.approx(v, rel=1e-12)
    parts = OWN._Split(read, px.Plane((0, 0, 0), (0, 1, 0)), None)
    assert [p.mass for p in parts] == pytest.approx([v / 2, v / 2], rel=1e-9)


def oval(digits):
    """circles of radius 32 and 13, 52 apart, joined by their tangent lines, the tangent points given to so many digits"""
    s = (32 - 13) / 52
    c = math.sqrt(1 - s * s)
    a, b = ((round(x, digits), round(y, digits)) for x, y in ((32 * s, 32 * c), (52 + 13 * s, 13 * c)))
    edges = []
    for p, q, middle in ((b, a, None), (a, (-a[0], a[1]), (0, 0)), ((-a[0], a[1]), (-b[0], b[1]), None), ((-b[0], b[1]), (-b[0], -b[1]), (-52, 0)),
                         ((-b[0], -b[1]), (-a[0], -a[1]), None), ((-a[0], -a[1]), (a[0], -a[1]), (0, 0)), ((a[0], -a[1]), (b[0], -b[1]), None), ((b[0], -b[1]), b, (52, 0))):
        edges.append(px.Line(p, q) if middle is None else px.Arc(p, q, middle))
    return px.Wire(edges).Face()


@pytest.mark.parametrize("digits", [15, 11, 9, 8])
@pytest.mark.parametrize("degrees", [1, 15, 40, 90])
def test_a_plate_of_smooth_corners_united_with_its_turned_copy(digits, degrees):
    flat = oval(digits)
    plate = OWN.Pad(flat, 10)
    made = OWN._Unify([plate, plate.Rotated((0, 0, 0), (0, 0, 1), degrees)], True, None)
    assert made.mass == pytest.approx(OWN.Pad(flat + flat.Rotated((0, 0), degrees), 10).mass, rel=1e-7)
    assert not problems(made)


@pytest.mark.parametrize("x", [0.003, 0.01, 0.1])
def test_a_cone_split_beside_its_tip(x):
    cone = OWN.Cone((0, 0, 0), 1, 0, 1)
    parts = OWN._Split(cone, px.Plane((x, 0, 0), (1, 0, 0)), None)
    # each level's circle of radius r cut at x, summed over the cone's height
    n = 200000
    segment = sum(r * r * math.acos(x / r) - x * math.sqrt(r * r - x * x) for r in (x + (1 - x) * (k + 0.5) / n for k in range(n))) * (1 - x) / n
    assert sorted(p.mass for p in parts) == pytest.approx([segment, math.pi / 3 - segment], rel=1e-7)
    assert not any(problems(p) for p in parts)


def test_a_block_with_a_small_rounding_split_by_a_slanted_plane():
    block = OWN.Box((0, 0, 0), 1, 1, 2)
    block = block.Filleted([e for e in block.edges if math.dist(tuple(e.center), (0, 0, 1)) < 1e-9], 0.05)
    parts = OWN._Split(block, px.Plane((0.5, 0, 1.5), (0, math.cos(0.05), math.sin(0.05))), None)
    assert len(parts) == 2
    assert sum(p.mass for p in parts) == pytest.approx(2 - (1 - math.pi / 4) * 0.05 ** 2 * 2, rel=1e-9)
    assert not any(problems(p) for p in parts)


@pytest.mark.parametrize("seed", [171, 174, 258, 461, 685])
def test_a_small_cube_beside_a_turned_block(seed):
    """0.008 beside a face of the block, its faces parallel to the block's to the last digits only"""
    u = random.Random(seed).uniform
    n = unit((u(-1, 1), u(-1, 1), u(-1, 1)))
    h = unit(cross(n, (0, 0, 1) if abs(n[2]) < 0.9 else (1, 0, 0)))
    turn = u(0, 6)
    x = unit(tuple(math.cos(turn) * p + math.sin(turn) * q for p, q in zip(h, cross(n, h))))
    corner = (u(-3, 3), u(-3, 3), u(-7, 7))
    away = (2.008, u(0, 2.9), u(0, 2.9))
    beside = tuple(c + away[0] * p + away[1] * q + away[2] * r for c, p, q, r in zip(corner, x, cross(n, x), n))
    block = M._BoxSolid(corner, n, x, 2, 3, 3)
    for degrees in range(0, 90, 5):
        cube = M._SolidTurned(M._SolidTurned(M._BoxSolid(beside, n, x, 0.004, 0.004, 0.004), beside, n, float(degrees)), beside, n, -float(degrees))
        made = M._OwnBoolean(block, cube, "+")
        assert not isinstance(made, str), made
        assert OWN._Part(made, "").mass == pytest.approx(18 + 0.004 ** 3, rel=1e-12)


@pytest.mark.parametrize("seam", [0, 30, 90, 180])
@pytest.mark.parametrize("height", [75, 75 + 1e-13, 75 - 1e-13, 75 + 3.4, 75 - 3.4])
def test_a_hole_level_with_a_cylinder_s_top(height, seam):
    hole = OWN.Cylinder((-20, 70, height), (-20, 95, height), 3.4).Rotated((-20, 0, height), (0, 1, 0), seam)
    big = OWN.Cylinder((-95, 0, 0), (-5, 0, 0), 75)
    for pair in ([hole, big], [big, hole]):
        made = OWN._Unify(pair, True, None)
        assert made.mass == pytest.approx(math.pi * (3.4 ** 2 * 25 + 75 ** 2 * 90), rel=1e-12)
        assert len(made.solids) == 2


@pytest.mark.parametrize("seam", [0, 30, 90, 180])
def test_a_bar_level_with_a_cylinder_s_top_through_it(seam):
    """its rulings at height 5 touch the big cylinder's top; the common part against the same bar seamed elsewhere"""
    big = OWN.Cylinder((-10, 0, 0), (10, 0, 0), 5)
    bar = OWN.Cylinder((0, -9, 5), (0, 9, 5), 1)
    want = OWN._Intersect([bar.Rotated((0, 0, 5), (0, 1, 0), 47), big], True, None).mass
    made = OWN._Intersect([bar.Rotated((0, 0, 5), (0, 1, 0), seam), big], True, None)
    assert made.mass == pytest.approx(want, rel=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("seam", [0, 30, 180])
@pytest.mark.parametrize("other", [0, 45])
def test_an_eccentric_bore_that_touches_the_outer_wall(seam, other):
    """with both seams at 0 they lie on the line the two walls touch along"""
    outer = OWN.Cylinder((0, 0, 0), (0, 0, 40), 20).Rotated((0, 0, 0), (0, 0, 1), seam)
    bore = OWN.Cylinder((10, 0, -1), (10, 0, 41), 10).Rotated((10, 0, 0), (0, 0, 1), other)
    made = OWN._Subtract([outer, bore], True, None)
    assert made.mass == pytest.approx(math.pi * (400 - 100) * 40, rel=1e-12)
    assert len(made.solids) == 1
    assert not problems(made)


@pytest.mark.parametrize("width", [5, 10, -5])
def test_a_block_whose_side_ends_on_the_line_a_bore_touches_a_wall_along(width):
    body = OWN._Subtract([OWN.Box((-20, -10, 0), 30, 21, 40), OWN.Cylinder((0, 0, -1), (0, 0, 41), 10)], True, None)
    tool = OWN.Box((min(0, width), -30, 5), abs(width), 60, 10)
    w = abs(width)
    under = 0.5 * (w * math.sqrt(100 - w * w) + 100 * math.asin(w / 10))
    common = (w * 21 - 2 * under) * 10
    v = 30 * 21 * 40 - math.pi * 100 * 40
    for made, want in ((OWN._Intersect([body, tool], True, None), common), (OWN._Subtract([body, tool], True, None), v - common), (OWN._Unify([body, tool], True, None), v + w * 600 - common)):
        assert made.mass == pytest.approx(want, rel=1e-9)
        assert not problems(made)


@pytest.mark.parametrize("width, depth, solids, faces", [(40, 21, 1, 8), (30, 21, 2, 12), (30, 20, 3, 16), (40, 20, 2, 12)])
def test_a_bore_that_touches_sides_of_its_block_from_inside(width, depth, solids, faces):
    block, bore = OWN.Box((-20, -10, 0), width, depth, 40), OWN.Cylinder((0, 0, -1), (0, 0, 41), 10)
    v = width * depth * 40 - math.pi * 100 * 40
    made = OWN._Subtract([block, bore], True, None)
    assert made.mass == pytest.approx(v, rel=1e-12)
    assert (len(made.solids), len(made.faces)) == (solids, faces)
    assert not problems(made)
    # what comes after it: a cut across the lines
    lower = OWN._Subtract([made, OWN.Box((-50, -50, 10), 100, 100, 100)], True, None)
    assert lower.mass == pytest.approx(v / 4, rel=1e-12)
    assert len(lower.solids) == solids


def test_a_bored_block_and_a_box_flush_with_the_bore():
    body = OWN._Subtract([OWN.Box((-30, -30, 0), 60, 60, 20), OWN.Cylinder((0, 0, -1), (0, 0, 21), 10)], True, None)
    made = OWN._Intersect([body, OWN.Box((-10, -40, -1), 20, 80, 30)], True, None)
    assert made.mass == pytest.approx((20 * 60 - math.pi * 100) * 20, rel=1e-12)
    assert len(made.solids) == 2
    assert not problems(made)


@pytest.mark.parametrize("bottom, top, volume", [(20, 41, 40 * 21 * 40 - math.pi * 100 * 20), (10, 30, 40 * 21 * 40 - math.pi * 100 * 20)])
def test_a_bore_that_touches_a_side_along_part_of_its_height_only(bottom, top, volume):
    made = OWN._Subtract([OWN.Box((-20, -10, 0), 40, 21, 40), OWN.Cylinder((0, 0, bottom), (0, 0, top), 10)], True, None)
    assert made.mass == pytest.approx(volume, rel=1e-12)
    assert len(made.solids) == 1
    assert not problems(made)
    cut = OWN._Split(made, px.Plane((0, 0, 5), (0, 0, 1)), None)
    assert sorted(p.mass for p in cut) == pytest.approx([40 * 21 * 5, volume - 40 * 21 * 5], rel=1e-12)


def test_a_groove_that_touches_the_top_along_a_circle():
    made = OWN._Subtract([OWN.Box((-30, -30, 0), 60, 60, 20), OWN.Torus((0, 0, 15), 15, 5)], True, None)
    assert made.mass == pytest.approx(60 * 60 * 20 - 2 * math.pi ** 2 * 15 * 25, rel=1e-9)
    assert len(made.solids) == 1
    assert not problems(made)


@pytest.mark.parametrize("call, solids, volume", [("_Unify", 2, 8000 + math.pi * 16 * 40), ("_Subtract", 1, 8000)])
def test_a_rod_lying_on_a_plate_divides_nothing(call, solids, volume):
    made = getattr(OWN, call)([OWN.Box((-20, -20, 0), 40, 40, 5), OWN.Cylinder((-20, 0, 9), (20, 0, 9), 4)], True, None)
    assert made.mass == pytest.approx(volume, rel=1e-12)
    assert len(made.solids) == solids
    assert not problems(made)


@pytest.mark.parametrize("top", [2, 4.8, 5.3])
def test_the_rim_of_a_hole_in_a_tapered_post(top):
    post = OWN.Cone((0, 0, -2), 5.4, top, 6)
    made = OWN._Subtract([post, OWN.Cylinder((3, 0, 0), (8, 0, 0), 0.3)], True, None)
    rim = [e for e in made.edges if e.kind not in ("line", "circle") and e.center[0] > 3.5]
    # the hole's points on the cone: x from the cone's radius at that height
    r = lambda z: 5.4 + (top - 5.4) * (z + 2) / 6
    at = lambda a: (math.sqrt(r(0.3 * math.sin(a)) ** 2 - (0.3 * math.cos(a)) ** 2), 0.3 * math.cos(a), 0.3 * math.sin(a))
    n = 20000
    assert sum(e.mass for e in rim) == pytest.approx(sum(math.dist(at(2 * math.pi * k / n), at(2 * math.pi * (k + 1) / n)) for k in range(n)), rel=1e-7)


@pytest.mark.parametrize("beside", [0, 1e-4, 1e-2, 0.1])
def test_a_seam_that_crosses_a_cut_beside_its_turning_point(beside):
    """a plane that takes a cap off a cylinder's side: along the rulings the cut turns back where the plane leaves the side, there the seam"""
    depth, r = 0.2, 0.5
    turn = math.degrees(math.acos((r - depth) / r))
    post = OWN.Cylinder((0, 0, 0), (0, 0, 2), r).Rotated((0, 0, 0), (0, 0, 1), turn + beside)
    block = OWN.Box((r - depth, -1, 0.5), 2, 2, 1)
    common = (r * r * math.acos((r - depth) / r) - (r - depth) * math.sqrt(r * r - (r - depth) ** 2)) * 1
    for made, want in ((OWN._Intersect([post, block], True, None), common), (OWN._Subtract([post, block], True, None), math.pi * r * r * 2 - common), (OWN._Unify([post, block], True, None), math.pi * r * r * 2 + 4 - common)):
        assert made.mass == pytest.approx(want, rel=1e-9)
        assert not problems(made)


@pytest.mark.parametrize("beside", [1e-6, 1e-7, 1e-8, -1e-6, -1e-7, -1e-8])
def test_a_cut_beside_a_seam_is_not_taken_for_it(beside):
    """the rod's seam 3.5e-10 to 3.5e-8 beside the line where a box's side leaves it: a body that ends on the line, not at the seam"""
    rod = OWN.Cylinder((0, 0, 0), 2, 10).Rotated((0, 0, 0), (0, 0, 1), 60 + beside)
    box = OWN.Box((1, -5, -1), 5, 10, 6)
    angle = 2 * math.pi / 3
    common = 5 * 2 * (angle - math.sin(angle))
    for call, want in ((OWN._Subtract, 40 * math.pi - common), (OWN._Intersect, common), (OWN._Unify, 40 * math.pi + 300 - common)):
        made = call([rod, box], True, None)
        assert made.mass == pytest.approx(want, abs=1e-9)
        assert not problems(made)


@pytest.mark.parametrize("beside", [0, 1e-3, -1e-3, 1e-5, -1e-5])
def test_a_cut_beside_a_seam_far_enough_from_it(beside):
    rod = OWN.Cylinder((0, 0, 0), 2, 10).Rotated((0, 0, 0), (0, 0, 1), 60 + beside)
    made = OWN._Subtract([rod, OWN.Box((1, -5, -1), 5, 10, 6)], True, None)
    angle = 2 * math.pi / 3
    assert made.mass == pytest.approx(40 * math.pi - 5 * 2 * (angle - math.sin(angle)), rel=1e-12)
    assert not problems(made)


@pytest.mark.parametrize("small", [((3, 2, 1), 1), ((1, 2, 1), 1), ((-1, 2, 1), 6)])
def test_two_boxes_that_touch_along_part_of_an_edge_cut_flush_with_both(small):
    corner, width = small
    body = OWN._Unify([OWN.Box((0, 3, 2), 4, 1, 2), OWN.Box(corner, width, 1, 1), OWN.Box((10, 10, 10), 1, 1, 1)], True, None)
    tool = OWN.Box((0, 3, 1), 4, 1, 3)
    for made, want in ((OWN._Intersect([body, tool], True, None), 8), (OWN._Subtract([body, tool], True, None), width + 1), (OWN._Unify([body, tool], True, None), 12 + width + 1)):
        assert made.mass == pytest.approx(want, rel=1e-12)
        assert not problems(made)


@pytest.mark.parametrize("seam", [0, 77])
@pytest.mark.parametrize("radius, common", [(4, 734.274691), (3, 663.822556)])
def test_a_bore_that_touches_a_wall_where_it_runs_into_a_rounded_corner(radius, common, seam):
    """on the flat side of the joint the bore touches from inside, on the round side it cuts"""
    block = OWN.Box((-10, -10, 0), 20, 20, 10)
    block = block.Filleted([e for e in block.edges if abs(e.center[0] - 10) < 1e-9 and abs(e.center[1] - 10) < 1e-9], radius)
    bore = OWN.Cylinder((5, 10 - radius, -1), (5, 10 - radius, 11), 5).Rotated((5, 10 - radius, 0), (0, 0, 1), seam)
    for call, want in ((OWN._Subtract, block.mass - common), (OWN._Intersect, common)):
        made = call([block, bore], True, None)
        assert made.mass == pytest.approx(want, rel=1e-6)
        assert not problems(made)


@pytest.mark.parametrize("inside", [7.7e-9, 1e-8, 1e-7, 1e-6])
def test_a_wall_a_little_inside_a_bore_goes_out_valid(inside):
    """wall and bore cross in two lines at about 6e-5 rad: lines, not arcs of a radius of 4e12"""
    r = 5
    block = OWN.Box((-10, -10, 0), 10 - inside, 20, 10)
    bore = OWN.Cylinder((-r, 0, -1), (-r, 0, 11), r)
    for call in (OWN._Subtract, OWN._Intersect):
        made = call([block, bore], True, None)
        assert all(e.kind != "circle" and e.kind != "arc" or abs(e.center[0]) < 100 for e in made.edges)
        assert M.CheckShape(M._SolidOcc(made._shape))["valid"]


def bored_under_a_rounded_edge(r, bore):
    """by hand: a block 6 x 8 x 4 with its upper front edge rounded by r, less a bore along y that touches the top from inside; the part of the bore's circle under the rounding's height at each y"""
    x, w = np.polynomial.legendre.leggauss(200)
    y, w = r * (1 - np.cos(np.pi * (x + 1) / 4)), w * np.pi / 4 * r * np.sin(np.pi * (x + 1) / 4)
    drop = r - np.sqrt(r * r - (r - y) ** 2)
    angle = 2 * np.arccos(np.clip(1 - drop / bore, -1, 1))
    above = bore**2 / 2 * (angle - np.sin(angle))
    return 6 * 8 * 4 - 6 * r * r * (1 - math.pi / 4) - (8 * math.pi * bore**2 - (above * w).sum())


@pytest.mark.parametrize("r, bore", [(1, 1.5), (0.5, 1.5), (1.5, 1)])
def test_a_bore_that_touches_a_wall_which_runs_on_into_a_fillet(r, bore):
    """the line of touch leaves the wall over the fillet's border: there also the bore's cut with the fillet crosses itself"""
    block = OWN.Box((0, 0, 0), 6, 8, 4)
    block = block.Filleted([e for e in block.edges if abs(e.center[1]) + abs(e.center[2] - 4) < 1e-9], r)
    made = OWN._Subtract([block, OWN.Cylinder((3, -1, 4 - bore), (3, 9, 4 - bore), bore)], True, None)
    assert made.mass == pytest.approx(bored_under_a_rounded_edge(r, bore), rel=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("lean", [20, 30])
def test_a_bore_that_touches_a_wall_whose_border_is_a_fitted_cut(lean):
    """the wall's front border the cut of a leaning cylinder: the line of touch leaves the wall over it"""
    block = OWN._Subtract([OWN.Box((0, 0, 0), 6, 8, 4), OWN.Cylinder((3, -1, 2), 3, 12).Rotated((3, -1, 2), (1, 0, 0), -lean)], True, None)
    whole = OWN._Subtract([OWN.Box((0, 0, 0), 6, 8, 4), OWN.Cylinder((3, -1, 3), (3, 9, 3), 1)], True, None)
    made = OWN._Subtract([block, OWN.Cylinder((3, -1, 3), (3, 9, 3), 1)], True, None)
    other = OWN._Subtract([whole, OWN.Cylinder((3, -1, 2), 3, 12).Rotated((3, -1, 2), (1, 0, 0), -lean)], True, None)
    assert made.mass == pytest.approx(other.mass, rel=1e-8)
    assert not problems(made)


@pytest.mark.parametrize("lean, turn, beside", [(30, 0, 0), (35, 83, 0), (60, 302, 0), (79, 247, 0), (30, 0, 1e-6), (35, 83, 1e-6), (60, 302, 1e-6), (30, 0, 1e-3), (60, 302, 1e-3), (79, 247, 1e-3)])
def test_a_ball_cut_by_a_plane_through_its_pole(lean, turn, beside):
    ball = OWN.Sphere((0, 0, 0), 1)
    box = OWN.Box((-5, -5, 1 + beside), 10, 10, 9).Rotated((0, 0, 1 + beside), (1, 0, 0), lean).Rotated((0, 0, 0), (0, 0, 1), turn)
    h = 1 - (1 + beside) * math.cos(math.radians(lean))
    cap = math.pi * h * h * (3 - h) / 3
    for call, want in ((OWN._Intersect, cap), (OWN._Subtract, 4 * math.pi / 3 - cap)):
        made = call([ball, box], True, None)
        assert made.mass == pytest.approx(want, abs=2e-8)
        assert not problems(made)


@pytest.mark.parametrize("beside", [1e-12, 1e-9])
def test_a_cut_a_little_beside_a_ball_s_pole(beside):
    box = OWN.Box((-5, -5, 1 + beside), 10, 10, 9).Rotated((0, 0, 1 + beside), (1, 0, 0), 35).Rotated((0, 0, 0), (0, 0, 1), 83)
    h = 1 - (1 + beside) * math.cos(math.radians(35))
    made = OWN._Intersect([OWN.Sphere((0, 0, 0), 1), box], True, None)
    assert made.mass == pytest.approx(math.pi * h * h * (3 - h) / 3, abs=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("at", [(0, 0, 0), (0, 0, 500), (0, 0, 2000), (874.3, 0, 0)])
def test_a_small_block_with_a_slanted_hole_far_from_the_origin(at):
    """as at the origin: the crossings of its edges with the hole are not lost to the distance"""
    block = OWN.Box((-0.02, -0.02, -0.02), 0.04, 0.04, 0.04)
    hole = OWN.Cylinder((0, 0, -0.05), (0, 0, 0.05), 0.005).Rotated((0, 0, 0), (0, 0, 1), 180).Rotated((0, 0, 0), (1, 0, 0), 50)
    near = OWN._Intersect([block, hole], True, None).mass
    made = OWN._Intersect([block.Translated(at), hole.Translated(at)], True, None)
    assert made.mass == pytest.approx(near, rel=1e-6)
    assert not problems(made)


@pytest.mark.parametrize("lean, want", [(15, 149.564803810), (30, 139.945256667), (35, 135.757720541), (40, 130.832470449)])
def test_a_hole_leans_through_a_block_before_a_bore_that_touches_its_top(lean, want):
    """the bore's contact with the top ends on the hole's rim, at a knot of that fitted edge: four edges leave the point in two directions"""
    block = OWN.Box((0, 0, 0), 6, 8, 4)
    hole = OWN.Cylinder((3, -1, 2), 3, 12).Rotated((3, -1, 2), (1, 0, 0), -lean)
    bore = OWN.Cylinder((3, -1, 3), (3, 9, 3), 1)
    for first, second in ((hole, bore), (bore, hole)):
        made = OWN._Subtract([OWN._Subtract([block, first], True, None), second], True, None)
        assert made.mass == pytest.approx(want, abs=1e-7)
        assert not problems(made)


@pytest.mark.parametrize("turn", [0, 10, 180])
def test_a_cone_s_tip_on_another_cone_s_surface_beside_its_face(turn):
    """where the other cone's rulings are followed, both branches of the cut cross on the one through the tip"""
    a = OWN.Cone((0, 0, 0), 1, 0.8, 0.2)
    b = OWN.Cone((0.5, 0, -0.2), 0.7 * math.sqrt(3), 0, 0.7).Rotated((0, 0, 0), (0, 0, 1), turn)
    common, whole, other = 0.23821725796510, math.pi * 0.2 * 2.44 / 3, math.pi * 0.7 ** 3
    for call, want in ((OWN._Intersect, common), (OWN._Subtract, whole - common), (OWN._Unify, whole + other - common)):
        made = call([a, b], True, None)
        assert made.mass == pytest.approx(want, abs=2e-8)
        assert not problems(made)


def halved(kind, beside):
    """a round body whose seam lies so far beside the plane y = 0, and its volume"""
    turned = lambda s, r: s.Rotated((0, 0, 0), (0, 0, 1), math.degrees(beside / r))
    if kind == "rod":
        return turned(OWN.Cylinder((0, 0, 0), 2, 3), 2), 12 * math.pi
    if kind == "tube":
        return turned(OWN._Subtract([OWN.Cylinder((0, 0, 0), 3, 2), OWN.Cylinder((0, 0, -1), 1, 4)], True, None), 3), 16 * math.pi
    if kind == "frustum":
        return turned(OWN.Cone((0, 0, 0), 2, 1, 3), 2), 7 * math.pi
    if kind == "cone":
        return turned(OWN.Cone((0, 0, 0), 2, 0, 3), 2), 4 * math.pi
    return turned(OWN.Torus((0, 0, 0), 3, 1), 4), 6 * math.pi ** 2


@pytest.mark.parametrize("kind", ["rod", "tube", "frustum", "cone", "ring"])
@pytest.mark.parametrize("beside", [1.5e-7, 3e-8, -1e-9])
def test_a_seam_a_little_beside_the_cut_is_laid_elsewhere(kind, beside):
    """a seam is no geometry: the halves are those of a body whose seam lies far from the cut, with as many faces and edges"""
    body, whole = halved(kind, beside)
    far, _ = halved(kind, 0.7)
    box = OWN.Box((-5, 0, -5), 10, 10, 20)
    counts = lambda parts: sorted((len(p.faces), len(p.edges)) for p in parts)
    halves = [call([body, box], True, None) for call in (OWN._Subtract, OWN._Intersect)]
    for half in halves:
        assert half.mass == pytest.approx(whole / 2, abs=1e-7)
        assert not problems(half)
        assert min(e.mass for e in half.edges) > 0.5
    assert counts(halves) == counts([call([far, box], True, None) for call in (OWN._Subtract, OWN._Intersect)])


@pytest.mark.parametrize("size", [1, 1e-2])
@pytest.mark.parametrize("beside", [1e-3, 1e-4])
@pytest.mark.parametrize("shift", [0, 3])
def test_the_short_end_of_an_arc_does_not_make_the_whole_one(size, beside, shift):
    """the rod's seam a little beside the line where the box leaves it, both turned askew: a long arc and a short one, joined"""
    away = lambda s: s.Rotated((0.1, 0.2, 0.3), (0.3, -0.7, 0.2), 77).Scaled((0, 0, 0), size).Translated((0, shift, 0))
    rod = away(OWN.Cylinder((0, 0, 0), 2, 10).Rotated((0, 0, 0), (0, 0, 1), 60 - math.degrees(beside / 2)))
    made = OWN._Intersect([rod, away(OWN.Box((1, -5, -1), 5, 10, 6))], True, None)
    angle = 2 * math.pi / 3
    assert made.mass == pytest.approx(5 * 2 * (angle - math.sin(angle)) * size**3, rel=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("reach", [5, 400])
def test_a_spun_spline_halved_by_a_plane_whose_corner_is_far(reach):
    profile = px.Wire([px.BSpline([(0, -3), (3, -3), (4, 0), (3, 2), (0, 3)]), px.Line((0, 3), (0, -3))]).Face()
    body = OWN._Part(px._planex._RevolvedSolid(profile, (0, 0, 0), (0, 0, 1), (1, 0, 0), (0, 0), (0, 1), 360), "")
    box = OWN.Box((-reach, -9, 0), 2 * reach, 18, 9).Rotated((0, 0, 0), (0, 1, 0), 315.3)
    for call in (OWN._Intersect, OWN._Subtract):
        made = call([body, box], True, None)
        assert made.mass == pytest.approx(body.mass / 2, abs=1e-7)
        assert not problems(made)
