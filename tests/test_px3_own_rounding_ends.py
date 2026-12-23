# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own kernel: where a rounding ends on the outline beside it, runs over a face's seam, or ends on a cone of part of a turn; volumes against the long rounding trimmed by hand, or the same body made in another way."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
assert px3.Shape
R = 0.2


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def polygon(points):
    return px.Face([px.Line(a, b) for a, b in zip(points, points[1:] + points[:1])])


def along_the_front(length):
    """what a rounding of R along y = 0, z = 1 takes off a block: a square less a quarter disc, from x = 0 on"""
    corner = px.QuickSketch(px.XY).Move((0, 1)).Line((0, 1 - R)).Arc((R, 1), through=(R - R * math.sqrt(0.5), 1 - R + R * math.sqrt(0.5))).Close().Face()
    return OWN._Part(M._ExtrudedSolid(corner, (0, 0, 0), (1, 0, 0), (0, 1, 0), length), "")


OUTLINES = {
    "square": [(10, 0), (10, 5)],
    "almost straight on": [(10, 0), (11, 0.1), (11, 5)],
    "almost straight on for long": [(10, 0), (15, 0.5), (15, 5)],
    "through a corner": [(10, 0), (11, R), (11, 5)],
    "a corner just below": [(10, 0), (11, R - 1e-9), (11, 5)],
    "along the line": [(10, 0), (11, R), (13, R), (13, 5)],
    "up, down and up": [(10, 0), (11, 0.15), (12, 0.05), (13, 0.15), (13, 5)],
}


@pytest.mark.parametrize("name", OUTLINES)
def test_a_rounding_ends_on_the_first_wall_it_meets(name):
    plate = OWN._Part(M._ExtrudedSolid(polygon([(0, 0), *OUTLINES[name], (0, 5)]), (0, 0, 0), (0, 0, 1), (1, 0, 0), 1.0), "")
    edge = next(e for e in plate.edges if math.dist(tuple(e.center), (5, 0, 1)) < 1e-9)
    made = plate.Filleted([edge], R)
    assert plate.mass - made.mass == pytest.approx(OWN._Intersect([along_the_front(20), plate], True, None).mass, rel=1e-9)
    assert not problems(made)


def test_a_rounding_beside_an_outline_that_turns_outwards():
    turn = 0.1
    plate = OWN._Part(M._ExtrudedSolid(polygon([(0, 0), (10, 0), (15, -5 * turn), (15, 5), (0, 5)]), (0, 0, 0), (0, 0, 1), (1, 0, 0), 1.0), "")
    edge = next(e for e in plate.edges if math.dist(tuple(e.center), (5, 0, 1)) < 1e-9)
    made = plate.Filleted([edge], R)
    # the end lies on the slanted wall run on into the plate: each strip at y ends at x = 10 - y / turn
    section = (1 - math.pi / 4) * R * R
    centroid = (R / 2 * R * R - (math.pi * R * R / 4) * (R - 4 * R / (3 * math.pi))) / section
    assert plate.mass - made.mass == pytest.approx(section * (10 - centroid / turn), rel=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
@pytest.mark.parametrize("seam", [-8, -5, -4, -3, -2, 14, 90, 180])
def test_a_rim_close_to_the_seam_of_the_face_it_stands_on(call, seam):
    def made(angle):
        body = OWN._Unify([OWN.Cylinder((0, 0, -6), 5, 12).Rotated((0, 0, 0), (0, 0, 1), angle), OWN.Cylinder((0, 0.9, 0.4), (11, 0.9, 0.4), 1.0)], True, None)
        rim = [e for e in body.edges if e.kind != "line" and abs(e.center[0]) > 4 and abs(e.center[0]) < 5.1 and math.hypot(e.center[1] - 0.9, e.center[2] - 0.4) < 1.01]
        return body, getattr(body, call)(rim, 0.3)
    body, rounded = made(seam)
    before, elsewhere = made(100)
    assert rounded.mass - body.mass == pytest.approx(elsewhere.mass - before.mass, rel=1e-6)
    assert len(rounded.solids) == 1
    assert not problems(rounded)


@pytest.mark.parametrize("size", [0.05, 0.2])
def test_a_fillet_along_the_flat_side_of_a_cone_turned_by_half_a_turn(size):
    # the corner outside the ball, as long as the cone is wide there: r (1 - sin t) deep, up to r (1 - cos t) high
    half = OWN._Part(M._RevolvedSolid(polygon([(0, 0), (2, 0), (1, 2), (0, 2)]), (0, 0, 0), (0, -1, 0), (1, 0, 0), (0, 0), (0, 1), 180.0), "")
    flat = [e for e in half.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) < 1e-9 and abs(e.start[2]) + abs(e.end[2]) < 1e-9]
    rounded = half.Filleted(flat, size)
    x, w = np.polynomial.legendre.leggauss(40)
    t, dt = (x + 1) * math.pi / 4, w * math.pi / 4
    want = 0.0
    for angle, weight in zip(t, dt):
        y, top = size * (1 - math.sin(angle)), size * (1 - math.cos(angle))
        z = (x + 1) * top / 2
        want += weight * size * math.cos(angle) * np.sum(w * top / 2 * 2 * np.sqrt((2 - z / 2) ** 2 - y * y))
    assert half.mass - rounded.mass == pytest.approx(want, rel=1e-7)
    assert not problems(rounded)


@pytest.mark.parametrize("size", [0.05, 0.2])
def test_a_rounding_that_ends_on_a_cone_of_half_a_turn(size):
    profile = polygon([(0, 0), (2, 0), (1, 2), (0, 2)])
    turned = OWN._Part(M._RevolvedSolid(profile, (0, 0, 0), (0, -1, 0), (1, 0, 0), (0, 0), (0, 1), 180.0), "")
    whole = OWN._Part(M._RevolvedSolid(profile, (0, 0, 0), (0, -1, 0), (1, 0, 0), (0, 0), (0, 1), 360.0), "")
    halves = OWN._Split(whole, px.Plane((0, 0, 0), (0, 1, 0)), None)
    volumes = []
    for half in (turned, *halves):
        flat = [e for e in half.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) < 1e-9 and abs(e.start[2]) + abs(e.end[2]) < 1e-9]
        rounded = half.Filleted(flat, size)
        assert not problems(rounded)
        volumes.append(half.mass - rounded.mass)
    assert volumes == pytest.approx([volumes[0]] * 3, rel=1e-7)
    assert volumes[0] > 0


def test_every_top_edge_of_an_l_plate_rounded_in_one_call():
    r = 2.5
    plate = OWN._Subtract([OWN.Box((0, 0, 0), 40, 40, 5), OWN.Box((20, 20, -1), 21, 21, 7)], True, None)
    made = plate.Filleted([e for e in plate.edges if e.start[2] == e.end[2] == 5], r)
    # the strips along the outline; at its five outer corners two overlap in a square at each height, at the inner one that square is added
    square = r ** 3 * (5 / 3 - math.pi / 2)
    assert made.mass == pytest.approx(6000 - 160 * (1 - math.pi / 4) * r * r + (5 - 1) * square, rel=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("edge, r", [((10, 0, 10), 4), ((10, 40, 10), 3), ((0, 20, 10), 2)])
def test_a_rounding_beside_a_hole_that_ends_at_a_rising_wall(edge, r):
    step = OWN._Unify([OWN.Box((0, 0, 0), 40, 40, 10), OWN.Box((20, 0, 0), 20, 40, 30)], True, None)
    hole = OWN.Cylinder((edge[0], abs(edge[1] - 6) if edge[1] != 20 else 20, -1) if edge[0] == 10 else (4, 20, -1), 3, 12)
    def rounded(part):
        return part.Filleted([min(part.edges, key=lambda e: math.dist(tuple(e.center), edge))], r)
    made, before = rounded(OWN._Subtract([step, hole], True, None)), OWN._Subtract([rounded(step), hole], True, None)
    assert made.mass == pytest.approx(before.mass, rel=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("at", [[(15, 1)], [(8, 1), (22, 1)], [(5, 1), (15, 1), (25, 1)], [(8, 1), (10, 1.5)]])
@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
def test_pins_that_stand_in_the_band_keep_the_material_under_them(at, call):
    block = OWN.Box((0, 0, 0), 30, 20, 10)
    pins = [OWN.Cylinder((x, y, 0), (x, y, 14), 0.7) for x, y in at]
    body = OWN._Unify([block, *pins], True, None)
    edge = lambda part: [e for e in part.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) < 1e-9 and e.start[2] == e.end[2] == 10]
    made = getattr(body, call)(edge(body), 2)
    want = OWN._Unify([getattr(block, call)(edge(block), 2), *pins], True, None)
    assert made.mass == pytest.approx(want.mass, rel=1e-9)
    assert not problems(made)


def test_a_fillet_beside_an_outline_that_dips_away_and_rises_again():
    # the arc leaves the edge's end 0.03 rad downwards, 0.002 deep, and is back above the edge's line after 0.3: the contact line ends on the arc's circle run on, before the vertex
    turn, big = 0.03, 5.0
    centre = (10 + big * math.sin(turn), big * math.cos(turn))
    on = lambda degrees: (centre[0] + big * math.cos(math.radians(degrees)), centre[1] + big * math.sin(math.radians(degrees)))
    far = on(140)
    outline = px.QuickSketch(px.XY).Move((0, 0)).Line((10, 0)).Arc(far, through=on(25)).Line((0, far[1])).Close().Face()
    plate = OWN._Part(M._ExtrudedSolid(outline, (0, 0, 0), (0, 0, 1), (1, 0, 0), 1.0), "")
    edge = next(e for e in plate.edges if math.dist(tuple(e.center), (5, 0, 1)) < 1e-9)
    made = plate.Filleted([edge], R)
    whole = OWN._Intersect([along_the_front(10.1), plate], True, None)
    kept = OWN._Subtract([whole, OWN.Cylinder((*centre, -1), (*centre, 2), big)], True, None)
    assert plate.mass - made.mass == pytest.approx(kept.mass, rel=1e-8)
    assert not problems(made)


def turned(points, degrees):
    face = px.Face([px.Line(a, b) for a, b in zip(points, points[1:] + points[:1])])
    return OWN._Part(M._RevolvedSolid(face, (0, 0, 0), (0, -1, 0), (1, 0, 0), (0, 0), (0, 1), float(degrees)), "")


def cut_off(angle, r):
    """a fillet's section at a corner of the inner angle: its area and its centroid's distance from the corner"""
    t, d, half = r / math.tan(angle / 2), r / math.sin(angle / 2), (math.pi - angle) / 2
    kite, sector = r * t, r * r * half
    along = (kite * (d + t * math.cos(angle / 2)) / 3 - sector * (d - 2 * r * math.sin(half) / (3 * half))) / (kite - sector)
    return kite - sector, along


def test_the_rim_of_a_disc_with_an_almost_flat_conical_top():
    # the ball's centre on the cone's own half: Pappus with the section between the two lines and the ball
    up = 3 / math.tan(math.radians(88))
    disc = turned([(0, 0), (2, 0), (3, 1), (0, 1 + up)], 360)
    rim = max((e for e in disc.edges if e.kind == "circle"), key=lambda e: e.mass)
    a, b = (-math.sqrt(0.5), -math.sqrt(0.5)), (-3 / math.hypot(3, up), up / math.hypot(3, up))
    area, along = cut_off(math.acos(a[0] * b[0] + a[1] * b[1]), 0.3)
    centroid = 3 + along * (a[0] + b[0]) / math.hypot(a[0] + b[0], a[1] + b[1])
    assert disc.mass - disc.Filleted([rim], 0.3).mass == pytest.approx(2 * math.pi * centroid * area, rel=1e-10)


def test_a_rim_whose_two_faces_have_their_seams_apart():
    # a steep cone and a stud about one axis, the cone turned: a torus between plane section and cone, by Pappus the same whatever the turn
    def made(angle):
        body = OWN._Unify([OWN.Cone((0, 0, -2), 9, 1, 4).Rotated((0, 0, 0), (0, 0, 1), angle), OWN.Cylinder((0, 0, -2), 3, 8)], True, None)
        return body, [e for e in body.edges if e.kind != "line" and abs(e.center[2] - 1) < 1e-6 or e.kind != "line" and abs(math.hypot(*tuple(e.start)[:2]) - 3) < 1e-9 and abs(e.start[2] - 1) < 1e-9]
    r, half = 0.3, math.atan(2.0)
    # the section through the axis: a corner of the angle between the stud's side and the cone's, filled by a ball of r
    corner = math.pi - half
    area = r * r * (1 / math.tan(corner / 2) - (math.pi - corner) / 2)
    for angle in (90, 180, 20):
        body, rim = made(angle)
        added = body.Filleted(rim, r)
        assert not problems(added)
        assert added.mass - body.mass == pytest.approx(0.11062883869647067, rel=1e-9)
        # not far from the section moved round the corner itself
        assert added.mass - body.mass == pytest.approx(area * 2 * math.pi * 3, rel=0.06)


@pytest.mark.parametrize("y, z, r, volume", [(1.15, 1.15, 0.3, 0.08347517016), (1.03, 1.03, 0.5, 0.21104417072), (1.03, 1.2, 0.5, 0.22533197894)])
def test_a_rim_on_a_ring_across_its_seams(y, z, r, volume):
    # by hand: the sections square to the ball's centre line, between the ball and the two surfaces, moved along it
    body = OWN._Unify([OWN.Torus((0, 0, 0), 6, 2.5), OWN.Cylinder((6, y, z), (11, y, z), 1.0)], True, None)
    rim = [e for e in body.edges if e.mass < 9 and 7 < e.center[0] < 8.7]
    made = body.Filleted(rim, r)
    assert made.mass - body.mass == pytest.approx(volume, abs=2e-9)
    assert not problems(made)


@pytest.mark.parametrize("call, taken", [("Filleted", (1 - math.pi / 4) * 0.25), ("Chamfered", 0.125)])
@pytest.mark.parametrize("over", [0.0, 0.7, 4.0])
def test_a_line_slantwise_across_the_face_beside_a_filleted_edge(call, taken, over):
    block = OWN._Part(M._BoxSolid((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 14.0, 10.0, 5.0), "")
    halves = block.Imprinted(OWN._PolylineCurve([(6.0, 0.0, 5.0), (6.0 + over, 10.0, 5.0)], False, {}, "L"))
    edge = next(e for e in halves.edges if abs(e.center[1]) + abs(e.center[2] - 5) < 1e-9)
    made = getattr(halves, call)([edge], 0.5)
    assert halves.mass - made.mass == pytest.approx(14 * taken, rel=1e-12)
    assert not problems(made)


def test_a_fillet_goes_on_where_the_wall_turns_from_a_plane_into_a_cylinder_under_a_slanted_top():
    # the wall: along y = 0 up to x = 0, then 60 degrees of a cylinder of 2; the top rises by 1 in 2, so the line between plane and cylinder meets its edge at 63 degrees
    end = (2 * math.sin(math.pi / 3), 1.0)
    back = (end[0] - 1.2 * math.sin(math.pi / 3), end[1] + 1.2 * math.cos(math.pi / 3))
    outline = px.QuickSketch(px.XY).Move((-6, 0)).Line((0, 0)).Arc(end, through=(1.0, 2 - math.sqrt(3))).Line(back).Line((back[0], 9)).Line((-6, 9)).Close().Face()
    column = OWN._Part(M._ExtrudedSolid(outline, (0, 0, 0), (0, 0, 1), (1, 0, 0), 30.0), "")
    above = OWN.Box((-200, -200, 0), 400, 400, 200).Rotated((0, 0, 0), (0, 1, 0), -math.degrees(math.atan(0.5))).Translated((0, 0, 15))
    body = OWN._Subtract([column, above], True, None)
    edge = max((e for e in body.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) < 1e-9 and abs(e.start[0] - e.end[0]) > 1), key=lambda e: e.center[2])
    made = body.Filleted([edge], 0.3)
    # by hand: sections square to the ball's centre line, 12000 along it
    assert body.mass - made.mass == pytest.approx(0.200848, abs=1e-5)
    assert not problems(made)


@pytest.mark.parametrize("leg", [0.05, 0.25])
@pytest.mark.parametrize("call, taken", [("Filleted", (1 - math.pi / 4) * 0.25), ("Chamfered", 0.125)])
def test_a_small_face_at_the_edge_s_end_goes_with_the_material_taken_off(call, taken, leg):
    # a corner cut off by a plane with equal legs: whole inside what the fillet takes off, so the plain block's fillet is left
    z, x, y = np.array((1, -1, 1)) / math.sqrt(3), np.array((1, 1, 0)) / math.sqrt(2), np.array((-1, 1, 2)) / math.sqrt(6)
    beyond = OWN._Part(M._BoxSolid(tuple(np.array((10 - leg, 0, 3)) - x - y), tuple(z), tuple(x), 2.0, 2.0, 2.0), "")
    body = OWN._Subtract([OWN.Box((0, 0, 0), 10, 5, 3), beyond], True, None)
    assert body.mass == pytest.approx(150 - leg**3 / 6, abs=1e-12)
    edge = next(e for e in body.edges if abs(e.center[1]) + abs(e.center[2] - 3) < 1e-9)
    made = getattr(body, call)([edge], 0.5)
    assert made.mass == pytest.approx(150 - 10 * taken, abs=1e-12)
    assert len(made.faces) == 7
    assert not problems(made)


def test_a_small_face_at_the_edge_s_end_that_reaches_past_the_fillet_stays():
    # the same cut with legs of 0.6 and a fillet of 0.5: what is left is the plain block's fillet less the plane's corner beyond it
    z, x, y = np.array((1, -1, 1)) / math.sqrt(3), np.array((1, 1, 0)) / math.sqrt(2), np.array((-1, 1, 2)) / math.sqrt(6)
    beyond = OWN._Part(M._BoxSolid(tuple(np.array((9.4, 0, 3)) - x - y), tuple(z), tuple(x), 2.0, 2.0, 2.0), "")
    block = OWN.Box((0, 0, 0), 10, 5, 3)
    front = lambda s: next(e for e in s.edges if abs(e.center[1]) + abs(e.center[2] - 3) < 1e-9)
    body = OWN._Subtract([block, beyond], True, None)
    made = body.Filleted([front(body)], 0.5)
    rest = OWN._Subtract([block.Filleted([front(block)], 0.5), beyond], True, None)
    assert made.mass == pytest.approx(rest.mass, abs=1e-9)
    assert not problems(made)


@pytest.mark.parametrize("turn", [0, 60, 62, 63])
@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
def test_a_strip_closed_across_the_seam_of_a_cylinder_that_goes_on_beyond_the_edge(call, turn):
    # a rod of 2 with a flat at x = 1 in its lower half: the flat's upright edge ends at the notch's ceiling, the rod's face goes on above it. Its seam (at `turn` degrees) between
    # the edge (60 degrees) and the contact line (63.6)
    rod = OWN.Cylinder((0, 0, 0), 2, 10).Rotated((0, 0, 0), (0, 0, 1), turn)
    body = OWN._Subtract([rod, OWN.Box((1, -5, -1), 5, 10, 6)], True, None)
    edge = next(e for e in body.edges if e.kind == "line" and np.linalg.norm(np.array(e.center) - (1, math.sqrt(3), 2.5)) < 1e-9)
    made = getattr(body, call)([edge], R)
    # by hand: the triangle of the edge and the two contact points, the rod's circle outside its chord, the fillet's inside its own
    segment = lambda radius, angle: radius**2 * (angle - math.sin(angle)) / 2
    if call == "Filleted":
        ball = np.array((1 - R, math.sqrt((2 - R) ** 2 - (1 - R) ** 2)))
        end = math.atan2(ball[1], ball[0])
        flat, less = (1, ball[1]), segment(R, end)
    else:
        end = math.pi / 3 + 2 * math.asin(R / 4)
        flat, less = (1, math.sqrt(3) - R), 0
    a, b, c = np.array((1, math.sqrt(3))), np.array(flat), 2 * np.array((math.cos(end), math.sin(end)))
    area = abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / 2 + segment(2, end - math.pi / 3) - less
    assert body.mass - made.mass == pytest.approx(5 * area, abs=1e-11)
    assert not problems(made)


@pytest.mark.parametrize("size", [0.1, 0.3])
@pytest.mark.parametrize("angle", [40, 90, 150])
def test_a_chamfered_rim_that_meets_itself_at_a_corner(angle, size):
    # a prism over a drop: two lines from a corner, tangent to an arc of 2; its top rim is one tangent chain with both ends at the corner
    half = math.radians(angle / 2)
    line, far = 2 / math.tan(half), 2 / math.sin(half)
    touch = (line * math.cos(half), line * math.sin(half))
    drop = px.QuickSketch(px.XY).Move((0, 0)).Line((touch[0], -touch[1])).Arc(touch, through=(far + 2, 0)).Line((0, 0)).Close().Face()
    body = OWN._Part(M._ExtrudedSolid(drop, (0, 0, 0), (0, 0, 1), (1, 0, 0), 3.0), "")
    made = body.Chamfered([next(e for e in body.edges if e.kind == "arc" and abs(e.center[2] - 3) < 1e-9)], size)
    # by hand, the outline moved inwards by t: its area less P t, and t^2 times half the arc's angle and the tangent of half the corner's turn more
    arc = math.pi + 2 * half
    around, square = 2 * line + 2 * arc, arc / 2 + 1 / math.tan(half)
    assert body.mass - made.mass == pytest.approx(around * size**2 / 2 - square * size**3 / 3, abs=1e-11)
    assert len(made.faces) == 8
    assert not problems(made)


@pytest.mark.parametrize("turn", [1e-7, -1e-7, 1e-6, -1e-6])
@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
def test_a_contact_line_a_little_beside_a_seam_is_refused_not_joined_to_it(call, turn):
    # the same rod, its seam `turn` degrees beside the contact line: 3.5e-9 and 3.5e-8 apart, a gap that is real
    end = math.atan2(math.sqrt((2 - R) ** 2 - (1 - R) ** 2), 1 - R) if call == "Filleted" else math.pi / 3 + 2 * math.asin(R / 4)
    rod = OWN.Cylinder((0, 0, 0), 2, 10).Rotated((0, 0, 0), (0, 0, 1), math.degrees(end) + turn)
    body = OWN._Subtract([rod, OWN.Box((1, -5, -1), 5, 10, 6)], True, None)
    edge = next(e for e in body.edges if e.kind == "line" and np.linalg.norm(np.array(e.center) - (1, math.sqrt(3), 2.5)) < 1e-9)
    with pytest.raises(ValueError, match="beside an edge of its face"):
        getattr(body, call)([edge], R)


def test_a_fillet_whose_end_is_a_long_slanted_plane():
    # a corner cut off by a plane with legs of 4.9 along the edge, 0.6 and 0.1: the same as the fillet first and the corner after
    n = np.array((1 / 4.9, -1 / 0.6, 1 / 0.1))
    z = n / np.linalg.norm(n)
    x = np.cross(z, (0, 0, 1))
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    beyond = OWN._Part(M._BoxSolid(tuple(np.array((10 - 4.9, 0, 3)) - 20 * x - 20 * y), tuple(z), tuple(x), 40.0, 40.0, 20.0), "")
    block = OWN.Box((0, 0, 0), 10, 5, 3)
    front = lambda s: next(e for e in s.edges if abs(e.center[1]) + abs(e.center[2] - 3) < 1e-9)
    made = (lambda s: s.Filleted([front(s)], 0.5))(OWN._Subtract([block, beyond], True, None))
    rest = OWN._Subtract([block.Filleted([front(block)], 0.5), beyond], True, None)
    assert made.mass == pytest.approx(rest.mass, abs=1e-8)
    assert not problems(made)


def the_long_edge(body):
    return [e for e in body.edges if e.kind == "line" and all(abs(p[1] - 10) + abs(p[2] - 10) < 1e-9 for p in (e.start, e.end))]


POCKETS = {
    # the seam of a ball and of a rod inside the band, a cone in two pieces that meet inside it
    "a ball": lambda: OWN.Sphere((19, 8.6, 8.6), 3),
    "an upright hole": lambda: OWN.Cylinder((19, 9, -30), (19, 9, 30), 3),
    "an upright hole, turned": lambda: OWN.Cylinder((0, 0, -30), 3, 60).Rotated((0, 0, 0), (0, 0, 1), 180).Translated((19, 9, 0)),
    "a cone": lambda: OWN.Cone((19, 9, -30), 0.5, 6, 60),
    "a cone, turned": lambda: OWN.Cone((0, 0, -30), 0.5, 6, 60).Rotated((0, 0, 0), (0, 0, 1), 180).Translated((19, 9, 0)),
}


@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
@pytest.mark.parametrize("name", list(POCKETS))
def test_an_edge_cut_by_a_pocket_whose_seam_lies_in_the_band(name, call):
    box = OWN.Box((-20, -10, -10), 65, 20, 20)
    cut = OWN._Subtract([box, POCKETS[name]()], True, None)
    made = getattr(cut, call)(the_long_edge(cut), 2)
    first = OWN._Subtract([getattr(box, call)(the_long_edge(box), 2), POCKETS[name]()], True, None)
    assert made.mass == pytest.approx(first.mass, abs=2e-7)
    assert not problems(made)


def test_a_fillet_that_touches_the_one_it_ends_on():
    # a rod of 2 with a flat at x = 1, the flat's upright edge chamfered 0.35; the edge between flat and chamfer and the flat's top edge, filleted in one call: the second fillet touches the first where it begins
    r, length = 0.05, 0.35
    rod = OWN._Subtract([OWN.Cylinder((0, 0, 0), 2, 10), OWN.Box((1, -5, -1), 5, 10, 12)], True, None)
    line_at = lambda s, p: min((e for e in s.edges if e.kind == "line"), key=lambda e: np.linalg.norm(np.array(e.center) - p))
    rod = rod.Chamfered([line_at(rod, (1, math.sqrt(3), 5))], length)
    # by hand: the flat ends at y = corner, the slanted plane n . p = n . (1, corner)
    corner = math.sqrt(3) - length
    end = math.pi / 3 + 2 * math.asin(length / 4)
    along = np.array((2 * math.cos(end) - 1, 2 * math.sin(end) - corner))
    along /= np.linalg.norm(along)
    n = np.array((along[1], -along[0]))
    slant = lambda x: (n @ (1, corner) - n[0] * x) / n[1]
    middle = (n @ (1, corner) - r - n[0] * (1 - r)) / n[1]
    reach = -r * math.tan(math.acos(n[0]) / 2) * along[0]
    # at the depth u under the flat: what the top edge's fillet takes off down from the top, and the upright one's from the slanted plane
    down = lambda u: r - np.sqrt(r * r - (r - u) ** 2)
    beside = lambda u: slant(1 - u) - middle - np.sqrt(r * r - (r - u) ** 2)
    g, w = np.polynomial.legendre.leggauss(80)
    s, w = (g + 1) / 2, (g + 1) / 2 * w
    over = lambda f, to: to * np.sum(w * f(to * s * s))
    wide = lambda u: slant(1 - u) + np.sqrt(4 - (1 - u) ** 2)
    taken = over(lambda u: down(u) * wide(u), r) + 10 * over(beside, reach) - over(lambda u: down(u) * beside(u), reach)
    made = rod.Filleted([line_at(rod, (1, (corner - math.sqrt(3)) / 2, 10)), line_at(rod, (1, corner, 5))], r)
    assert rod.mass - made.mass == pytest.approx(taken, abs=1e-10)
    assert not problems(made)


def turned_corner(e, a, b, middle, radius, sign):
    """by hand, the ring-shaped piece between a rim's point e (distance from the axis, height), a on its flat face and b on a circle about middle: the triangle and, with its sign, the circle's piece beyond the chord from e to b"""
    e, a, b, middle = (np.array(q, float) for q in (e, a, b, middle))
    triangle = abs((a - e)[0] * (b - e)[1] - (a - e)[1] * (b - e)[0]) / 2
    angle = 2 * math.asin(np.linalg.norm(b - e) / 2 / radius)
    piece = radius**2 * (angle - math.sin(angle)) / 2
    out = (e + b) / 2 - middle
    centre = middle + out / np.linalg.norm(out) * 4 * radius * math.sin(angle / 2) ** 3 / (3 * (angle - math.sin(angle)))
    return 2 * math.pi * (triangle * (e + a + b)[0] / 3 + sign * piece * centre[0])


def on_circle(e, middle, radius, length, way):
    angle = math.atan2(e[1] - middle[1], e[0] - middle[0]) + way * 2 * math.asin(length / 2 / radius)
    return middle[0] + radius * math.cos(angle), middle[1] + radius * math.sin(angle)


# the rim, the way into the flat face, the round face's middle and radius, the way round it, +1 where the round face bulges beyond the chord into what is cut, +1 where material is added
ROUND_RIMS = {
    "a cut ball": ((math.sqrt(3), 1), -1, (0, 0), 2, -1, 1, -1),
    "a ball on a plate": ((math.sqrt(0.75), 0), 1, (0, 0.5), 1, 1, -1, 1),
    "a groove's outer edge": ((6, 3), 1, (5, 3), 1, -1, -1, -1),
    "a groove's inner edge": ((4, 3), -1, (5, 3), 1, 1, -1, -1),
}


def body_with_a_round_rim(name):
    if name == "a cut ball":
        return OWN._Subtract([OWN.Sphere((0, 0, 0), 2), OWN.Box((-5, -5, 1), 10, 10, 9)], True, None)
    if name == "a ball on a plate":
        return OWN._Unify([OWN.Box((-3, -3, -2), 6, 6, 2), OWN.Sphere((0, 0, 0.5), 1)], True, None)
    return OWN._Subtract([OWN.Cylinder((0, 0, 0), 8, 3), OWN.Torus((0, 0, 3), 5, 1)], True, None)


def rim_of(body, distance, height):
    return [k for k, x in enumerate(body.edges) if x.kind in ("circle", "arc") and abs(math.hypot(x.start[0], x.start[1]) - distance) + abs(x.start[2] - height) + abs(x.center[2] - height) < 1e-9]


@pytest.mark.parametrize("lengths", [(0.2, 0.2), (0.2, 0.05), (0.05, 0.2)])
@pytest.mark.parametrize("name", list(ROUND_RIMS))
def test_a_chamfer_on_the_rim_of_a_ball_or_a_ring(name, lengths):
    body = body_with_a_round_rim(name)
    e, into, middle, radius, way, bulge, sign = ROUND_RIMS[name]
    rim = rim_of(body, *e)
    assert len(rim) == 1
    made = OWN._Part(M._SolidChamfer(body._shape, rim, *lengths), "")
    # which face takes the first length is the order of the shape's faces: one of the two
    volumes = [turned_corner(e, (e[0] + into * a, e[1]), on_circle(e, middle, radius, b, way), middle, radius, bulge) for a, b in (lengths, lengths[::-1])]
    assert min(abs(sign * (made.mass - body.mass) - v) for v in volumes) < 1e-9
    assert not problems(made)


def test_a_chamfer_longer_than_the_rod_s_radius_goes_down_its_side_but_not_over_its_axis():
    rod = OWN.Cylinder((0, 0, 0), 0.1, 2)
    rim = rim_of(rod, 0.1, 2)
    taken = []
    for lengths in ((0.05, 0.5), (0.5, 0.05)):
        try:
            taken.append(rod.mass - OWN._Part(M._SolidChamfer(rod._shape, rim, *lengths), "").mass)
        except ValueError as x:
            assert "past the edge's centre of curvature" in str(x)
    # by hand: a triangle of 0.05 on the top and 0.5 down the side, its middle 0.05 / 3 inside the rim
    assert taken == pytest.approx([math.pi * 0.05 * 0.5 * (0.1 - 0.05 / 3)], abs=1e-13)


@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
@pytest.mark.parametrize("side", [0.55, 0.7, 0.85])
def test_a_beam_against_a_post_whose_rounded_edge_begins_inside_the_band(call, side):
    # the post's flat side and its rounded edge of 0.5 join smoothly along the line y = 0.5; the beam's side stands at y = side, its top edge gets 0.3
    post = OWN.Box((-3, -3, 0), 4, 4, 4)
    post = post.Filleted([e for e in post.edges if abs(e.center[0] - 1) + abs(e.center[1] - 1) < 1e-9], 0.5)
    beam = OWN.Box((0, -2, 1), 5, 2 + side, 1)
    top = lambda s: next(e for e in s.edges if e.kind == "line" and all(abs(v[1] - side) + abs(v[2] - 2) < 1e-9 for v in (e.start, e.end)))
    body = OWN._Unify([beam, post], True, None)
    made = getattr(body, call)([top(body)], 0.3)
    first = OWN._Unify([getattr(beam, call)([top(beam)], 0.3), post], True, None)
    assert made.mass == pytest.approx(first.mass, abs=1e-8)
    assert not problems(made)


@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
@pytest.mark.parametrize("seam", [22, 26, 29.9, 206])
def test_a_beam_against_a_rod_whose_seam_stands_in_the_band(call, seam):
    # the beam's side at y = 1 meets the rod of 2 at 30 degrees, its top edge gets 0.3: the rod's seam begins on the strip's border and goes on up
    rod = OWN.Cylinder((0, 0, 0), 2, 6).Rotated((0, 0, 0), (0, 0, 1), seam)
    beam = OWN.Box((0, -1, 1), 5, 2, 2)
    top = lambda s: next(e for e in s.edges if e.kind == "line" and all(abs(v[1] - 1) + abs(v[2] - 3) < 1e-9 for v in (e.start, e.end)))
    body = OWN._Unify([beam, rod], True, None)
    made = getattr(body, call)([top(body)], 0.3)
    first = OWN._Unify([getattr(beam, call)([top(beam)], 0.3), rod], True, None)
    assert made.mass == pytest.approx(first.mass, abs=1e-8)
    assert not problems(made)


@pytest.mark.parametrize("r", [0.02, 0.05, 0.3])
@pytest.mark.parametrize("order", [1, -1])
def test_two_edges_at_a_corner_of_a_d_shaft_in_one_call(order, r):
    # a rod of 2 with a flat at x = 1: the flat's upright edge and its top edge. By hand: at the depth u under the flat what each fillet takes, and once what both take
    rod = OWN._Subtract([OWN.Cylinder((0, 0, 0), 2, 10), OWN.Box((1, -5, -1), 5, 10, 12)], True, None)
    line_at = lambda p: min((e for e in rod.edges if e.kind == "line"), key=lambda e: np.linalg.norm(np.array(e.center) - p))
    middle = math.sqrt((2 - r) ** 2 - (1 - r) ** 2)
    round_side = lambda u: np.sqrt(4 - (1 - u) ** 2)
    down = lambda u: r - np.sqrt(r * r - (r - u) ** 2)
    beside = lambda u: round_side(u) - middle - np.sqrt(r * r - (r - u) ** 2)
    g, w = np.polynomial.legendre.leggauss(80)
    s, w = (g + 1) / 2, (g + 1) / 2 * w
    over = lambda f, to: to * np.sum(w * f(to * s * s))
    reach = 1 - 2 * (1 - r) / (2 - r)
    taken = over(lambda u: down(u) * 2 * round_side(u), r) + 10 * over(beside, reach) - over(lambda u: down(u) * beside(u), reach)
    made = rod.Filleted([line_at((1, math.sqrt(3), 5)), line_at((1, 0, 10))][::order], r)
    assert rod.mass - made.mass == pytest.approx(taken, abs=2e-9)
    assert not problems(made)


def test_a_fillet_almost_as_large_as_the_rounding_under_a_leaning_top():
    # an upright edge rounded by 1, the top leaning 1 in 5: moved in by 0.9 the rounding is a rod of 0.1. Beside what another kernel takes off, to its fit
    block = OWN.Box((-30, -20, -30), 70, 50, 80)
    block = block.Filleted([e for e in block.edges if e.kind == "line" and abs(e.center[0] - 40) + abs(e.center[1] - 30) < 1e-9], 1)
    above = OWN.Box((-200, -200, 0), 400, 400, 200).Rotated((0, 0, 0), (0, 1, 0), math.degrees(math.atan(0.2))).Translated((50, 0, 20))
    body = OWN._Subtract([block, above], True, None)
    rim = [e for e in body.edges if e.kind not in ("line", "arc", "circle")]
    taken = []
    for r in (0.8, 0.9):
        made = body.Filleted(rim, r)
        assert not problems(made)
        taken.append(body.mass - made.mass)
    assert taken == pytest.approx([13.979107, 17.6882368], rel=1e-4)


def test_a_chamfer_of_a_lens_is_a_cylinder():
    # the common part of two balls of 2, their middles 3 apart: with equal lengths both circles of the chamfer have one radius. By hand: the triangle and the two circles' pieces, turned
    lens = OWN._Intersect([OWN.Sphere((0, 0, 0), 2), OWN.Sphere((0, 0, 3), 2)], True, None)
    rim = rim_of(lens, math.sqrt(1.75), 1.5)
    e, d = (math.sqrt(1.75), 1.5), 0.2
    a, b = on_circle(e, (0, 0), 2, d, 1), on_circle(e, (0, 3), 2, d, -1)
    one, two = turned_corner(e, a, b, (0, 3), 2, 1), turned_corner(e, b, a, (0, 0), 2, 1)
    triangle = turned_corner(e, a, b, (0, 3), 2, 0)
    made = OWN._Part(M._SolidChamfer(lens._shape, rim, d, d), "")
    assert lens.mass - made.mass == pytest.approx(one + two - triangle, abs=1e-9)
    assert "cylinder" in [f.kind for f in made.faces]
    assert not problems(made)


@pytest.mark.parametrize("call, taken", [("Filleted", (1 - math.pi / 4) * 0.25), ("Chamfered", 0.125)])
@pytest.mark.parametrize("planes", [3, 5])
def test_a_fan_of_small_planes_at_the_edge_s_end_goes_with_the_material_taken_off(call, taken, planes):
    # the corner cut off by several planes, all inside what the fillet takes: the plain block's fillet is left
    body = OWN.Box((0, 0, 0), 10, 5, 3)
    for k in range(planes):
        legs = np.array((0.1 * (1 + 0.35 * k), 0.1 * (1 + 0.1 * k * k), 0.1 * (1.9 - 0.3 * k)))
        n = np.array((1, -1, 1)) / legs
        z = n / np.linalg.norm(n)
        x = np.cross(z, (0, 0, 1))
        x /= np.linalg.norm(x)
        corner = np.array((10 - legs[0], 0, 3)) - 5 * x - 5 * np.cross(z, x)
        body = OWN._Subtract([body, OWN._Part(M._BoxSolid(tuple(corner), tuple(z), tuple(x), 10.0, 10.0, 5.0), "")], True, None)
    assert len(body.faces) == 6 + planes
    edge = next(e for e in body.edges if abs(e.center[1]) + abs(e.center[2] - 3) < 1e-9)
    made = getattr(body, call)([edge], 0.5)
    assert made.mass == pytest.approx(150 - 10 * taken, abs=1e-11)
    assert len(made.faces) == 7
    assert not problems(made)


@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
def test_a_seam_and_a_smooth_joint_among_the_picked_edges_are_left_out_and_named(call):
    # a rod of 2 with a rounded lower rim: its seams and the two joints of the rounding have no corner, the top rim has. By hand, Pappus on the corner of the section
    rod = OWN.Cylinder((0, 0, 0), 2, 3)
    rod = rod.Filleted([e for e in rod.edges if e.kind != "line" and e.start[2] == 0], 0.5)
    with pytest.warns(px.PlanexWarning) as caught:
        made = getattr(rod, call)(list(rod.edges), R)
    assert len(caught) == 1
    text = str(caught[0].message)
    assert text.startswith(call[:-2] + ": left out ")
    assert text.count("(a seam)") == 2 and text.count("(a smooth joint)") == 2 and text.endswith(": no corner there")
    square = 2 * math.pi * (R**2 * (2 - R / 2) - math.pi * R**2 / 4 * (2 - R + 4 * R / (3 * math.pi)))
    triangle = 2 * math.pi * R**2 / 2 * (2 - R / 3)
    assert rod.mass - made.mass == pytest.approx(square if call == "Filleted" else triangle, abs=1e-9)
    flat = [e for e in rod.edges if e.kind == "line" or abs(e.start[2] - 0.5) < 1e-9]
    with pytest.raises(ValueError, match="no corner there"):
        getattr(rod, call)(flat, R)


def test_the_floor_of_a_tube_s_bore_in_a_fillet_s_band_stays_flat():
    # a tube of 0.9 and 0.4 stands 1.2 beside the edge that gets a fillet of 2: the material under its whole outline stays, the bore's floor too
    block = OWN.Box((0, 0, 0), 30, 20, 10)
    tube = OWN._Subtract([OWN.Cylinder((15, 1.2, 5), (15, 1.2, 15), 0.9), OWN.Cylinder((15, 1.2, 10), (15, 1.2, 16), 0.4)], True, None)
    body = OWN._Unify([block, tube], True, None)
    front = [e for e in body.edges if e.kind == "line" and all(abs(p[1]) + abs(p[2] - 10) < 1e-9 for p in (e.start, e.end))]
    made = body.Filleted(front, 2)
    # by hand: the block's fillet, the tube 5 high, and the column between fillet and top face under the tube's outline: at y the fillet lies 2 - sqrt(4 - (2 - y)^2) down
    g, w = np.polynomial.legendre.leggauss(60)
    angle = (g + 1) * math.acos(-0.8 / 0.9) / 2
    y = 1.2 - 0.9 * np.cos(angle)
    column = math.acos(-0.8 / 0.9) / 2 * np.sum(w * (2 - np.sqrt(4 - (2 - y) ** 2)) * 2 * 0.81 * np.sin(angle) ** 2)
    assert made.mass == pytest.approx(6000 - 30 * (4 - math.pi) + 5 * math.pi * (0.81 - 0.16) + column, abs=1e-7)
    assert made.mass == pytest.approx(5985.062271, abs=1e-6)
    assert not problems(made)


def slab_with_a_rod(degrees, through=(20.0, 5.0)):
    """a slab 40 x 30 x 9 whose top z = 0 is flat up to the line through a point at that angle, beyond it a rod of 20 that touches the top along the line"""
    t = math.radians(degrees)
    u, n = np.array((math.cos(t), math.sin(t), 0.0)), np.array((-math.sin(t), math.cos(t), 0.0))
    c, slab = np.array((*through, -20.0)), OWN.Box((0, 0, -9), 40, 30, 9)
    rod = OWN.Cylinder(tuple(map(float, c - 80 * u)), tuple(map(float, c + 80 * u)), 20)
    plan = [px.Line(tuple(map(float, p[:2])), tuple(map(float, q[:2]))) for p, q in ((c - 80 * u - 60 * n, c + 80 * u - 60 * n), (c + 80 * u - 60 * n, c + 80 * u), (c + 80 * u, c - 80 * u), (c - 80 * u, c - 80 * u - 60 * n))]
    flat = OWN._Part(M._ExtrudedSolid(px.Face(plan), (0, 0, -10), (0, 0, 1), (1, 0, 0), 30), "")
    return OWN._Unify([OWN._Intersect([slab, flat], True), OWN._Intersect([slab, rod], True)], True, None)


@pytest.mark.parametrize("call", ["Filleted", "Chamfered"])
@pytest.mark.parametrize("degrees", [3, 10])
def test_a_contact_line_that_runs_over_a_smooth_joint_beside_its_edge(degrees, call):
    slab = slab_with_a_rod(degrees)
    front = [e for e in slab.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) + abs(e.start[2]) + abs(e.end[2]) < 1e-9]
    # the joint passes 1.47 (3.95) beside the edge's end: a small size stays on the flat
    size = 0.5
    made = getattr(slab, call)(front, size)
    assert slab.mass - made.mass == pytest.approx(40 * size**2 * (1 - math.pi / 4 if call == "Filleted" else 0.5), abs=1e-8)
    assert problems(made) == []
    # a larger one rolls on to the rod inside the edge
    with pytest.raises(ValueError, match="the faces along the contact line of edge .* change at .* over the smooth joint .* not built yet"):
        getattr(slab, call)(front, 2 if degrees == 10 else 4.5)


def test_a_smooth_joint_that_begins_in_the_edge_s_vertex():
    slab = slab_with_a_rod(45, (0.0, 0.0))
    front = [e for e in slab.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) + abs(e.start[2]) + abs(e.end[2]) < 1e-9]
    with pytest.raises(ValueError, match="over the smooth joint .* not built yet"):
        slab.Filleted(front, 2)


def test_a_joint_beside_the_edge_of_an_inner_corner():
    # a wall stands on the front edge: the fillet fills the corner, its contact line on the top runs over the same joint
    slab = slab_with_a_rod(10)
    wall = OWN.Box((0, -5, -9), 40, 5, 29)
    corner = OWN._Unify([slab, wall], True, None)
    foot = [e for e in corner.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) + abs(e.start[2]) + abs(e.end[2]) < 1e-9]
    made = corner.Filleted(foot, 0.5)
    assert made.mass - corner.mass == pytest.approx(40 * 0.25 * (1 - math.pi / 4), abs=1e-8)
    with pytest.raises(ValueError, match="over the smooth joint .* not built yet"):
        corner.Filleted(foot, 2)


def test_a_contact_line_that_ends_where_the_outline_does_and_no_joint_is():
    # half a disc of 10: the fillet along its flat side ends on the round one, its surface run on; by strips along the edge
    disc = OWN._Intersect([OWN.Cylinder((0, 0, 0), (0, 0, 4), 10), OWN.Box((-20, 0, -1), 40, 20, 9)], True)
    front = [e for e in disc.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) + abs(e.start[2] - 4) + abs(e.end[2] - 4) < 1e-9]
    made = disc.Filleted(front, 1)
    g, w = np.polynomial.legendre.leggauss(40)
    f = (g + 1) * math.pi / 4
    y = 1 - np.sin(f)
    assert disc.mass - made.mass == pytest.approx(float((w * math.pi / 4 * np.cos(f) * (1 - np.cos(f)) * 2 * np.sqrt(100 - y**2)).sum()), abs=1e-8)
    assert problems(made) == []


@pytest.mark.parametrize("left, front", [(0.6, 0.0), (0.66, 0.0127), (0.7, 0.1), (0.74, 0.2), (0.7511, 0.0127), (0.76, 0.1), (0.78, 0.0127)])
def test_a_fillet_whose_end_cut_turns_across_it(left, front):
    # the cap of a ball, a corner cut out of it: the wall x = -left cuts the rim's fillet beside its outermost place, so that the cut goes up the fillet and down again. Filleted before the corner is cut or after: one body
    cap = OWN._Intersect([OWN.Sphere((0, 0, 0), 1.2), OWN.Box((-3, -3, 0), 6, 6, 0.965)], True)
    corner = OWN.Box((-left, -3, 0), 4, 3 + front, 2)

    def rim(part):
        return [e for e in part.edges if e.kind != "line" and abs(e.start[2] - 0.965) + abs(e.end[2] - 0.965) < 1e-9 and {f.kind for f in e.faces} == {"plane", "sphere"}]

    before = OWN._Intersect([cap.Filleted(rim(cap), 0.2), corner], True)
    cut = OWN._Intersect([cap, corner], True)
    after = cut.Filleted(rim(cut), 0.2)
    assert after.mass == pytest.approx(before.mass, abs=1e-10)
    assert cut.mass - after.mass > 9e-4
    assert problems(after) == []


def plate_with_pockets(*beside):
    """a plate 40 x 40 x 9, round pockets of 4 in it whose rims are rounded by 3: their joints with the top are circles of 7, each so far beside the front edge at its nearest"""
    plate = OWN.Box((0, 0, -9), 40, 40, 9)
    for x, far in zip((10, 30), beside):
        plate = OWN._Subtract([plate, OWN.Cylinder((x, far + 7, -6), (x, far + 7, 1), 4)], True, None)
        plate = plate.Filleted([e for e in plate.edges if e.kind == "circle" and abs(e.center[2]) < 1e-9 and abs(e.center[0] - x) < 1e-9], 3)
    return plate


@pytest.mark.parametrize("beside, isMade", [((2,), True), ((2, 2), True), ((2.001, 2), True), ((1.9,), False), ((2, 1.9), False), ((1.9, 2), False)])
def test_a_contact_line_that_touches_a_smooth_joint_does_not_leave_its_face(beside, isMade):
    plate = plate_with_pockets(*beside)
    front = [e for e in plate.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) + abs(e.start[2]) + abs(e.end[2]) < 1e-9]
    if not isMade:
        for call in (plate.Filleted, plate.Chamfered):
            with pytest.raises(ValueError):
                call(front, 2)
        return
    made = plate.Filleted(front, 2)
    assert plate.mass - made.mass == pytest.approx(40 * (4 - math.pi), abs=1e-7)
    assert problems(made) == []
    made = plate.Chamfered(front, 2)
    assert plate.mass - made.mass == pytest.approx(80, abs=1e-7)
    assert problems(made) == []


@pytest.mark.parametrize("beside, isMade", [(0.0, True), (1e-9, True), (-1e-9, True), (1e-3, True), (-1e-3, False)])
def test_a_contact_line_that_ends_on_a_smooth_joint(beside, isMade):
    # neither a touch nor a crossing: the pocket's middle lies outside the plate, its joint, a circle of 7, meets the side wall x = 0 where the contact line ends (beside: that much farther along)
    y = 2 + beside + math.sqrt(45)
    plate = OWN._Subtract([OWN.Box((-20, 0, -9), 60, 40, 9), OWN.Cylinder((-2, y, -6), (-2, y, 1), 4)], True, None)
    plate = plate.Filleted([e for e in plate.edges if e.kind == "circle" and abs(e.center[2]) < 1e-9], 3)
    plate = OWN._Intersect([plate, OWN.Box((0, -1, -20), 50, 60, 40)], True)
    front = [e for e in plate.edges if e.kind == "line" and abs(e.start[1]) + abs(e.end[1]) + abs(e.start[2]) + abs(e.end[2]) < 1e-9]
    for call, taken in ((plate.Filleted, 40 * (4 - math.pi)), (plate.Chamfered, 80)):
        if not isMade:
            with pytest.raises(ValueError, match="over the smooth joint .* not built yet"):
                call(front, 2)
            continue
        made = call(front, 2)
        assert plate.mass - made.mass == pytest.approx(taken, abs=1e-7)
        assert problems(made) == []
