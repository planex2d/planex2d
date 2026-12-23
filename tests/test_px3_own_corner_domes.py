# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""Fillets and chamfers no smaller than the rounded upright corners they run over: the walls' fillets run up to one point on the common face, a smooth patch closes the corner between them."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401

M = px._planex
OWN = M._px3own
BOX = [(0, 0), (20, 0), (20, 12), (0, 12)]
SKEW = [(0, 0), (20, 0), (26, 9), (12, 16), (-3, 8)]


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def turns(points):
    sides = [np.subtract(q, p) for p, q in zip(points, points[1:] + points[:1])]
    return [math.atan2(a[0] * b[1] - a[1] * b[0], a @ b) for a, b in zip(sides[-1:] + sides[:-1], sides)]


def prism(points, roundings, height, z=0.0):
    """over a convex polygon, each upright edge rounded by its own radius (0: sharp)"""
    lines = [px.Line(p, q) for p, q in zip(points, points[1:] + points[:1])]
    part = OWN._Part(M._ExtrudedSolid(px.Face(lines), (0, 0, z), (0, 0, 1), (1, 0, 0), height), "")
    for r in sorted(set(roundings) - {0}):
        corners = [p for p, a in zip(points, roundings) if a == r]
        part = part.Filleted([e for e in part.edges if e.kind == "line" and any(math.dist(e.start[:2], p) + math.dist(e.end[:2], p) < 1e-9 for p in corners)], r)
    return part


def rim(part, z):
    return [e for e in part.edges if abs(e.start[2] - z) + abs(e.end[2] - z) < 1e-9]


def taken(points, roundings, inset, rounding_left, thickness):
    """what an edge treatment round the whole rim takes off, slice by slice: each slice the polygon moved in by inset, its corners rounded by rounding_left; thickness: the slices' heights as weights"""
    around = sum(math.dist(p, q) for p, q in zip(points, points[1:] + points[:1]))
    out = around * inset - sum(math.tan(t / 2) for t in turns(points)) * inset**2
    for t, a in zip(turns(points), roundings):
        out = out + (math.tan(t / 2) - t / 2) * (rounding_left(a) ** 2 - a * a)
    return float((thickness * out).sum())


def filleted_off(points, roundings, r):
    g, w = np.polynomial.legendre.leggauss(40)
    f = (g + 1) * math.pi / 4
    inset = r * (1 - np.cos(f))
    # below the ball's size the rounding shrinks to the point where the walls' fillets meet, above it by the inset alone
    return taken(points, roundings, inset, lambda a: a - inset if a > r else a * np.cos(f), w * math.pi / 4 * r * np.cos(f))


def chamfered_off(points, roundings, on_top, on_walls):
    g, w = np.polynomial.legendre.leggauss(6)
    s = (g + 1) / 2
    return taken(points, roundings, on_top * s, lambda a: a - on_top * s if a > on_top else a * (1 - s), w / 2 * on_walls)


def largest_kink(part):
    """the largest angle, in degrees, between the two faces along any border of a spline face"""
    worst = 0.0
    for e in part.edges:
        faces = e.faces
        if len(faces) == 2 and "bspline" in (faces[0].kind, faces[1].kind):
            for x in (0.03, 0.3, 0.6, 0.97):
                p = OWN._PointAlong(e, x)
                p = tuple(p[0]) if hasattr(p[0], "__len__") else tuple(p)
                a, b = (np.array(OWN._NormalNear(f, p), float) for f in faces)
                worst = max(worst, math.degrees(math.atan2(np.linalg.norm(np.cross(a, b)), abs(a @ b))))
    return worst


@pytest.mark.parametrize("picked", ["the long edge", "the arc"])
def test_a_fillet_of_2_over_a_corner_rounded_by_1(picked):
    block = prism([(0, 0), (70, 0), (70, 50), (0, 50)], [1, 0, 0, 0], 50)
    top = [e for e in rim(block, 50) if (e.kind != "line" if picked == "the arc" else e.kind == "line" and abs(e.center[0]) < 1e-9)]
    made = block.Filleted(top, 2)
    k = 1 - math.pi / 4
    # the two bands, less the square they share, and the corner's own shrinking arc
    assert block.mass - made.mass == pytest.approx(120 * 4 * k - 8 * (5 / 3 - math.pi / 2) - 2 * k / 3, abs=2e-8)
    assert block.mass - made.mass == pytest.approx(102.09885095918, abs=2e-8)
    assert len(made.faces) == 10
    assert problems(made) == []
    assert largest_kink(made) < 1e-4


@pytest.mark.parametrize("points, roundings, r", [
    (BOX, [1] * 4, 2), (BOX, [1] * 4, 1), (BOX, [1, 2, 3, 1], 2), (BOX, [1, 0, 1, 1], 2), (SKEW, [0.5, 1, 1.5, 2, 0.3], 2.5)],
    ids=["plate", "as large as the roundings", "among larger ones", "beside a sharp corner", "angles of 40 to 150 degrees"])
def test_a_whole_rim_and_a_pocket_s_floor(points, roundings, r):
    plate = prism(points, roundings, 6)
    made = plate.Filleted(rim(plate, 6), r)
    off = filleted_off(points, roundings, r)
    assert plate.mass - made.mass == pytest.approx(off, abs=2e-8)
    assert problems(made) == []
    assert largest_kink(made) < 1e-4
    # the same corners turned over
    block = OWN._Subtract([OWN.Box((-10, -10, 0), 60, 60, 10), prism(points, roundings, 6, 4.0)], True, None)
    made = block.Filleted(rim(block, 4), r)
    assert made.mass - block.mass == pytest.approx(off, abs=2e-8)
    assert problems(made) == []


@pytest.mark.parametrize("points, roundings, on_top, on_walls", [(BOX, [1] * 4, 2, 2), (BOX, [1] * 4, 1, 1), (SKEW, [0.5, 1, 1.5, 2, 0.3], 2.5, 2.5)])
def test_a_chamfer_s_corner_is_a_cone(points, roundings, on_top, on_walls):
    plate = prism(points, roundings, 6)
    made = plate.Chamfered(rim(plate, 6), on_top, on_walls)
    assert plate.mass - made.mass == pytest.approx(chamfered_off(points, roundings, on_top, on_walls), abs=1e-9)
    assert problems(made) == []


# a block's top leaning by (slope along x, slope along y); its upright edge at (1, 1) rounded by a, the walls beside it 26 and 23 long; taken off: the height summed over the ground plan under
# the exact surfaces before and after (Gauss, 40 points each way)
LEANING = {
    "a step, 0.8 long": ((0.2, 0.0), 1, 5, 203.631122222243, 2),
    "a step, on the other wall": ((0.0, 0.2), 1, 5, 210.062242566120, 2),
    "a step, the lean against the corner": ((0.2, -0.2), 1, 3, 99.593321326327, 2),
    "a step that starts slower, so that it stays beside the rounding": ((-0.6, -0.9), 1, 3, 376.652859281043, 2),
    "a short step: one patch": ((0.1, 0.0), 1, 5, 223.719974671621, 1),
    "both ways alike: no step": ((0.2, 0.2), 1, 5, 161.529254135552, 1),
    "as large as the rounding": ((0.2, 0.1), 2, 2, 28.941452245730, 1),
}


def leaning(slopes, a):
    lines = [(a, a), (a, a - 26), (a - 23, a - 26), (a - 23, a)]
    part = prism(lines[::-1], [0, 0, 0, a], 60, -40.0)
    n = np.array((*slopes, 1.0)) / math.hypot(*slopes, 1.0)
    x = np.cross((0, 1, 0), n) / np.linalg.norm(np.cross((0, 1, 0), n))
    big = px.Face([px.Line(p, q) for p, q in (((-90, -90), (90, -90)), ((90, -90), (90, 90)), ((90, 90), (-90, 90)), ((-90, 90), (-90, -90)))])
    return OWN._Subtract([part, OWN._Part(M._ExtrudedSolid(big, (0, 0, 0), tuple(map(float, n)), tuple(map(float, x)), 90), "")], True, None), n


@pytest.mark.parametrize("name", LEANING)
def test_a_common_face_that_leans(name):
    slopes, a, r, off, patches = LEANING[name]
    part, n = leaning(slopes, a)
    edge = [e for e in part.edges if e.kind == "line" and abs(n @ e.start) + abs(n @ e.end) < 1e-9 and abs(e.center[0] - a) < 1e-9]
    made = part.Filleted(edge, r)
    assert part.mass - made.mass == pytest.approx(off, abs=5e-8)
    assert [f.kind for f in made.faces].count("bspline") == patches
    assert problems(made) == []
    assert largest_kink(made) < 1e-4


@pytest.mark.parametrize("slopes, a, length, off", [
    ((0.2, 0.0), 1, 5, 569.896746424213), ((0.3, 0.1), 1, 4, 370.093392970647), ((-0.2, 0.0), 1, 5, 569.896746424225),
    ((0.0, 0.2), 1, 5, 571.367617437758), ((0.2, -0.2), 1, 3, 211.387268813043), ((0.1, 0.0), 1, 5, 570.040543579279),
])
def test_a_chamfer_on_a_common_face_that_leans_takes_no_step(slopes, a, length, off):
    # by hand: the ground plan's heights under the two planes and under the cone from their crossing over the lower border on the rounding
    part, n = leaning(slopes, a)
    edge = [e for e in part.edges if e.kind == "line" and abs(n @ e.start) + abs(n @ e.end) < 1e-9 and abs(e.center[0] - a) < 1e-9]
    made = part.Chamfered(edge, length)
    assert part.mass - made.mass == pytest.approx(off, abs=1e-8)
    assert [f.kind for f in made.faces].count("bspline") == 1
    assert problems(made) == []


def test_cuts_through_such_a_corner():
    plate = prism(BOX, [1] * 4, 6)
    made = plate.Filleted(rim(plate, 6), 2)
    corner = OWN._Intersect([made, OWN.Box((-1, -1, 4), 5, 5, 9)], True)
    # slice by slice: a square of 4 less the inset, its rounding shrunk
    g, w = np.polynomial.legendre.leggauss(40)
    f = (g + 1) * math.pi / 4
    area = (4 - 2 * (1 - np.cos(f))) ** 2 - (1 - math.pi / 4) * np.cos(f) ** 2
    assert corner.mass == pytest.approx(float((w * math.pi / 4 * 2 * np.cos(f) * area).sum()), abs=2e-8)
    drill = OWN.Cylinder((0.9, 0.7, -1), (1.1, 1.2, 9), 0.4)
    left, core = OWN._Subtract([made, drill], True, None), OWN._Intersect([made, drill], True)
    assert left.mass + core.mass == pytest.approx(made.mass, abs=2e-8)
    assert problems(left) == [] and problems(core) == []


def test_a_wall_just_long_enough_between_two_corners():
    for more, isMade in ((1e-3, True), (1e-9, False), (-0.1, False)):
        points = [(0, 0), (20, 0), (20, 4 + more), (0, 4 + more)]
        plate = prism(points, [1] * 4, 6)
        if isMade:
            assert plate.mass - plate.Filleted(rim(plate, 6), 2).mass == pytest.approx(filleted_off(points, [1] * 4, 2), abs=2e-8)
        else:
            with pytest.raises(ValueError, match="too short for it: the corners over the smaller roundings at its ends meet"):
                plate.Filleted(rim(plate, 6), 2)


def test_what_is_refused_names_the_rounding():
    plate = prism(BOX, [1] * 4, 9)
    with pytest.raises(ValueError, match="too short for it: the corners over the smaller roundings at its ends meet"):
        plate.Filleted(rim(plate, 9), 6.5)
    curved = OWN._Intersect([OWN.Cylinder((0, 0, 0), 10, 6), OWN.Box((-20, 0, 0), 40, 20, 6)], True)
    curved = curved.Filleted([e for e in curved.edges if e.kind == "line" and e.start[0] > 9 and abs(e.start[0] - e.end[0]) < 1e-9], 1)
    with pytest.raises(ValueError, match="is not below the radius 1 of the rounding.*a wall beside it is not plane"):
        curved.Filleted(rim(curved, 6), 2)
