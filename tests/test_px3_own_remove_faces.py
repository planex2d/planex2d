# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.RemoveFaces on px3's own kernel: faces taken away, the gap closed by the faces around it."""
import math
import re

import numpy as np
import pytest

pytest.importorskip("netgen.occ")

import planex as px
from planex import px3
from planex._partbody import _OwnCalls, _OwnPart

OWN = px._planex._px3own
UP = (0, 0, 1)


def pad(points, h, origin=(0, 0, 0), normal=UP):
    sketch = px.QuickSketch(px.Plane(origin, normal)).Move(points[0])
    for p in points[1:]:
        sketch = sketch.Line(p)
    return OWN.Pad(sketch.Close(), h)


def block(x0, y0, z0, x1, y1, z1):
    return pad([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z1 - z0, (0, 0, z0))


def rod(x, y, r, z0, z1):
    return OWN.Pad(px.QuickSketch(px.Plane((0, 0, z0), UP)).Move((x, y)).Circle(r), z1 - z0)


def unite(*parts):
    return OWN._Unify(list(parts), True, None)


def cut(*parts):
    return OWN._Subtract(list(parts), True, None)


def remove(part, faces, keep=None):
    return px3.RemoveFaces(part, list(faces), None if keep is None else list(keep))


def local(view):
    """the id within its part, whose own id is automatic: Pad.1.Face.6 of Shape.3.Pad.1.Face.6"""
    return re.sub(r"^Shape\.\d+\.", "", view.id)


def curved(part):
    return [f for f in part.faces if f.kind != "plane"]


def facing(part, axis, at):
    return [f for f in part.faces if f.kind == "plane" and abs(f.center[axis] - at) < 1e-9 and abs(abs(px.normal.of(f)[axis]) - 1) < 1e-9]


def near(part, *points):
    return [f for f in part.faces if any(np.allclose(tuple(f.center), p, atol=1e-6) for p in points)]


def lines(part, axis, *at):
    """the straight edges along the axis whose middle has the other two coordinates"""
    rest = [k for k in range(3) if k != axis]
    return [e for e in part.edges if e.kind == "line" and any(all(abs(e.center[k] - p) < 1e-6 for k, p in zip(rest, q)) for q in at)]


def rounded_box():
    b = block(0, 0, 0, 10, 10, 10)
    return b.Filleted(list(b.edges), 2)


def test_a_fillet_goes_back_to_its_edge():
    b = block(0, 0, 0, 10, 10, 10)
    f = b.Filleted(lines(b, 1, (10, 10)), 2)
    out = remove(f, curved(f))
    assert out.mass == pytest.approx(1000, rel=1e-14) and (len(out.faces), len(out.edges), len(out.vertices)) == (6, 12, 8)


@pytest.mark.parametrize("order", [1, -1])
def test_a_box_rounded_all_over(order):
    part = rounded_box()
    out = remove(part, curved(part)[::order])
    assert len(curved(part)) == 20
    assert out.mass == pytest.approx(1000, rel=1e-14) and (len(out.faces), len(out.edges), len(out.vertices)) == (6, 12, 8)


PLATE = (0, 0, 0, 20, 20, 5)
HOLES = {
    "through": lambda: cut(block(*PLATE), rod(8, 9, 3, 0, 5)),
    "blind": lambda: cut(block(*PLATE), rod(8, 9, 3, 2, 5)),
    "counterbore": lambda: cut(block(*PLATE), rod(8, 9, 2, 0, 5), rod(8, 9, 4, 3, 5)),
}


@pytest.mark.parametrize("name", HOLES)
def test_a_hole_goes(name):
    part = HOLES[name]()
    inside = curved(part) + [f for f in part.faces if f.kind == "plane" and 0.5 < f.center[2] < 4.5 and abs(px.normal.of(f)[2]) > 0.9]
    out = remove(part, inside)
    assert out.mass == pytest.approx(2000, rel=1e-14) and len(out.faces) == 6 and len(out.edges) == 12


def test_a_boss_with_its_base_fillet_goes_up_to_the_face_kept():
    part = unite(block(*PLATE), rod(10, 10, 3, 5, 12))
    part = part.Filleted([e for e in part.edges if e.kind == "circle" and abs(e.center[2] - 5) < 1e-6], 1)
    out = remove(part, facing(part, 2, 12), keep=facing(part, 2, 5))
    assert out.mass == pytest.approx(2000, rel=1e-14) and len(out.faces) == 6


def test_a_groove_across_a_plate_leaves_one_top():
    part = cut(block(*PLATE), block(8, 0, 3, 12, 20, 5))
    assert len(facing(part, 2, 5)) == 2
    out = remove(part, near(part, (8, 10, 4), (12, 10, 4), (10, 10, 3)))
    assert out.mass == pytest.approx(2000, rel=1e-14) and len(out.faces) == 6 and len(facing(out, 2, 5)) == 1


def test_a_notch_over_an_edge():
    part = cut(block(0, 0, 0, 10, 10, 10), block(4, 0, 7, 6, 3, 10))
    out = remove(part, near(part, (4, 1.5, 8.5), (6, 1.5, 8.5), (5, 3, 8.5), (5, 1.5, 7)))
    assert out.mass == pytest.approx(1000, rel=1e-14) and len(out.faces) == 6


def test_a_notch_over_a_corner():
    part = cut(block(0, 0, 0, 10, 10, 10), block(7, 7, 7, 10, 10, 10))
    out = remove(part, near(part, (7, 8.5, 8.5), (8.5, 7, 8.5), (8.5, 8.5, 7)))
    assert out.mass == pytest.approx(1000, rel=1e-14) and len(out.faces) == 6


def test_an_edge_two_notches_cut_is_one_again():
    part = cut(block(0, 0, 0, 10, 10, 10), block(2, 0, 7, 4, 3, 10), block(6, 0, 7, 8, 3, 10))
    out = remove(part, [f for f in part.faces if f.kind == "plane" and 0.01 < f.center[1] < 3.01 and 6.99 < f.center[2] < 9.99])
    assert out.mass == pytest.approx(1000, rel=1e-14) and (len(out.faces), len(out.edges), len(out.vertices)) == (6, 12, 8)


def test_an_edge_another_loop_touches_stays_in_two():
    ball = OWN._Part(px._planex._SphereSolid((5, 2, 10), UP, (1, 0, 0), 2), "Ball.1")
    part = cut(block(0, 0, 0, 10, 10, 10), ball, rod(7, 7, 1, 0, 10))
    top = [e for e in part.edges if e.kind == "line" and abs(e.center[1]) < 1e-9 and abs(e.center[2] - 10) < 1e-9]
    out = remove(part, [f for f in curved(part) if f.kind == "cylinder"])
    kept = [e for e in out.edges if e.kind == "line" and abs(e.center[1]) < 1e-9 and abs(e.center[2] - 10) < 1e-9]
    assert len(top) == 2 and len(kept) == 2


def test_an_inner_fillet_takes_its_sliver_from_the_end_faces():
    b = pad([(0, 0), (10, 0), (10, 2), (2, 2), (2, 10), (0, 10)], 5)
    f = b.Filleted(lines(b, 2, (2, 2)), 1)
    assert f.mass == pytest.approx(180 + 5 * (1 - math.pi / 4), rel=1e-13)
    out = remove(f, curved(f))
    assert out.mass == pytest.approx(180, rel=1e-14) and len(out.faces) == 8


def test_a_ribs_foot_fillets_running_out_at_a_side_face():
    b = unite(block(*PLATE), block(8, 0, 5, 12, 20, 12))
    f = b.Filleted(lines(b, 1, (8, 5), (12, 5)), 1)
    assert len(curved(f)) == 2
    out = remove(f, curved(f))
    assert out.mass == pytest.approx(b.mass, rel=1e-13) and len(out.faces) == len(b.faces)


def test_a_boss_flush_with_the_plates_side():
    part = unite(block(*PLATE), block(6, 0, 5, 14, 8, 9))
    out = remove(part, near(part, (6, 4, 7), (14, 4, 7), (10, 8, 7), (10, 4, 9)))
    assert out.mass == pytest.approx(2000, rel=1e-14) and len(out.faces) == 6


def test_the_top_of_a_frustum_leaves_the_pyramid():
    def square(z, a):
        return px.QuickSketch(px.Plane((0, 0, z), UP)).Move((-a, -a)).Line((a, -a)).Line((a, a)).Line((-a, a)).Close()

    part = _OwnCalls.MultiSections([square(0, 2), square(1, 1)], solid=True, ruled=True)
    out = remove(part, facing(part, 2, 1))
    assert out.mass == pytest.approx(32 / 3, rel=1e-13) and len(out.faces) == 5


def test_a_cylinders_chamfer():
    c = rod(0, 0, 5, 0, 10)
    f = c.Chamfered([e for e in c.edges if e.kind == "circle" and abs(e.center[2] - 10) < 1e-6], 1)
    out = remove(f, [g for g in f.faces if g.kind == "cone"])
    assert out.mass == pytest.approx(250 * math.pi, rel=1e-13) and (len(out.faces), len(out.edges), len(out.vertices)) == (3, 3, 2)


def test_a_box_without_its_top_names_the_four_sides():
    b = block(0, 0, 0, 10, 10, 10)
    top = facing(b, 2, 10)
    sides = [local(f) for f in b.faces if abs(px.normal.of(f)[2]) < 0.5]
    with pytest.raises(ValueError, match=r"^RemoveFaces: .* cannot go: .* do not meet when extended$") as e:
        remove(b, top)
    assert local(top[0]) in str(e.value) and all(s in str(e.value) for s in sides)


def test_a_hole_with_a_post_standing_in_it_names_both():
    part = cut(block(0, 0, 0, 30, 30, 5), rod(10, 10, 6, 0, 5))
    arch = unite(rod(10, 10, 2, -6, 9), block(8, 8, -8, 25, 12, -6), block(21, 8, -6, 25, 12, 0))
    part = unite(part, arch)
    wall = [f for f in curved(part) if abs(px.radius.of(f) - 6) < 1e-9]
    with pytest.raises(ValueError, match=r"^RemoveFaces: .* cannot go: .*, extended, runs into ") as e:
        remove(part, wall)
    post = [local(f) for f in curved(part) if abs(px.radius.of(f) - 2) < 1e-9]
    assert any(p in str(e.value) for p in post)


def inside(part, *spans):
    """the faces whose centre lies in one of the x ranges and off the outer box 0 to 4, 0 to 4 in y and z"""
    return [f for f in part.faces if any(lo - 1e-9 < f.center[0] < hi + 1e-9 for lo, hi in spans) and all(0.5 < f.center[k] < 3.5 for k in (1, 2))]


def test_a_cavity_is_filled():
    part = cut(block(0, 0, 0, 4, 4, 4), block(1, 1, 1, 3, 3, 3))
    assert part.mass == pytest.approx(56, rel=1e-13) and len(part.faces) == 12
    out = remove(part, inside(part, (1, 3)))
    assert out.mass == pytest.approx(64, rel=1e-14) and (len(out.faces), len(out.solids), out.kind) == (6, 1, "solid")


def test_one_of_two_cavities_is_filled():
    part = cut(block(0, 0, 0, 8, 4, 4), block(1, 1, 1, 3, 3, 3), block(5, 1, 1, 6, 3, 3))
    assert part.mass == pytest.approx(128 - 8 - 4, rel=1e-13)
    out = remove(part, inside(part, (1, 3)))
    assert out.mass == pytest.approx(124, rel=1e-13) and (len(out.faces), len(out.solids)) == (12, 1)


def test_an_outer_shell_stays():
    part = cut(block(0, 0, 0, 4, 4, 4), block(1, 1, 1, 3, 3, 3))
    hollow = {f.id for f in inside(part, (1, 3))}
    with pytest.raises(ValueError, match=r"^RemoveFaces: .* and the 5 joined to it cannot go: together they are a solid's whole outer shell"):
        remove(part, [f for f in part.faces if f.id not in hollow])


def test_two_feet_on_one_plane_facing_opposite_ways():
    whole = unite(block(0, -5, -5, 8, 5, 0), block(8, -5, -5, 12, 5, 5), block(12, -5, 0, 20, 5, 5))
    drill = OWN.Pad(px.QuickSketch(px.Plane(origin=(-1, 0, 0), normal=(1, 0, 0), axis=(0, 1, 0))).Circle(1), 22)
    part = cut(whole, drill)
    assert len({round(px.normal.of(f)[2]) for f in facing(part, 2, 0)}) == 2
    out = remove(part, curved(part))
    assert out.mass == pytest.approx(whole.mass, rel=1e-13) and (len(out.faces), len(out.edges)) == (len(whole.faces), len(whole.edges))


def test_two_feet_that_meet_along_a_line():
    whole = unite(block(0, -5, -5, 10, 5, 0), block(10, -5, 0, 20, 5, 5), block(8, -5, -5, 12, -2, 5), block(8, 2, -5, 12, 5, 5))
    drill = OWN.Pad(px.QuickSketch(px.Plane(origin=(-1, 0, 0), normal=(1, 0, 0), axis=(0, 1, 0))).Circle(1), 22)
    part = cut(whole, drill)
    out = remove(part, curved(part))
    assert out.mass == pytest.approx(whole.mass, rel=1e-13) and len(out.faces) == len(whole.faces)
    # the line is two copies of an edge that share their vertices, so four edges end where the groove did: not joined there
    assert len(out.edges) == len(whole.edges) + 4


def test_what_cannot_be_asked_for():
    b, other = block(0, 0, 0, 10, 10, 10), block(0, 0, 0, 1, 1, 1)
    with pytest.raises(ValueError, match="^RemoveFaces: no faces to remove$"):
        px3.RemoveFaces(b, [])
    with pytest.raises(ValueError, match=r"^RemoveFaces: .* is a face of another part$"):
        px3.RemoveFaces(b, [other.faces[0]])
    with pytest.raises(ValueError, match=r"is both to remove and to keep$"):
        px3.RemoveFaces(b, [b.faces[0]], keep=[b.faces[0]])
    with pytest.raises(ValueError, match=r"^RemoveFaces: the faces to remove reach every face not kept"):
        px3.RemoveFaces(b, [b.faces[0]], keep=[b.faces[1]])


def test_kept_faces_keep_their_ids_and_properties():
    b = block(0, 0, 0, 10, 10, 10)
    facing(b, 2, 10)[0].name = "top"
    f = b.Filleted(lines(b, 1, (10, 10)), 2)
    out = px3.RemoveFaces(f, curved(f), id="Plain")
    assert {local(g) for g in out.faces} == {local(g) for g in f.faces if g.kind == "plane"}
    assert facing(out, 2, 10)[0].name == "top"
    assert [local(e) for e in lines(out, 1, (10, 10))] == ["Plain.Edge.1"]


def test_a_part_removes_faces_as_a_step():
    part = _OwnPart()
    part.Pad(px.QuickSketch().Rectangle(10, 10), 10)
    part.Fillet(part.edges(kind="line").Max(px.z).Max(px.x), 2)
    part.RemoveFaces("Fillet.1.Face.1")
    assert part.shape.mass == pytest.approx(1000, rel=1e-13) and len(part.shape.faces) == 6


def test_the_parts_without_their_fillets_as_the_collapse_makes_them():
    b = pad([(0, 0), (40, 0), (40, 10), (10, 10), (10, 40), (0, 40)], 100)
    at = [(10, 10), (0, 0), (40, 0), (40, 10), (10, 40), (0, 40)]
    f = b.Filleted(lines(b, 2, *at), 1)
    once = remove(f, curved(f))
    each = f
    while curved(each):
        each = remove(each, curved(each)[:1])
    collapsed = OWN._Unrounded(f, curved(f), None)[0]
    for out in (once, each, collapsed):
        assert out.mass == pytest.approx(b.mass, rel=1e-13) and (len(out.faces), len(out.edges)) == (len(b.faces), len(b.edges))


ROUNDED = {
    "foot and rim": (lambda: unite(block(-30, -30, 0, 30, 30, 10), rod(0, 0, 12, 10, 30)), lambda p: [e for e in p.edges if e.kind == "circle"], 2),
    "both rims of a hole": (lambda: cut(block(-30, -30, 0, 30, 30, 20), rod(0, 0, 10, 0, 20)), lambda p: [e for e in p.edges if e.kind == "circle"], 2),
    "sharp and blunt": (lambda: pad([(0, 0), (40, 0), (25, 25)], 60), lambda p: lines(p, 2, (0, 0), (40, 0), (25, 25)), 3),
    "beside a cylinder": (lambda: unite(rod(0, 0, 20, 0, 60), block(18, -3, 0, 40, 3, 60)),
                          lambda p: [e for e in p.edges if e.kind == "line" and 18 < math.hypot(*list(e.center)[:2]) < 21 and e.mass > 50], 2),
}


@pytest.mark.parametrize("name", ROUNDED)
def test_rounded_parts_go_back(name):
    make, pick, count = ROUNDED[name]
    b = make()
    f = b.Filleted(pick(b), 1)
    rounds = [g for g in f.faces if not isinstance(OWN._RoundingOf(g), str)]
    assert len(rounds) == count
    out = remove(f, rounds)
    assert out.mass == pytest.approx(b.mass, rel=1e-13) and (len(out.faces), len(out.edges)) == (len(b.faces), len(b.edges))


def loft():
    def square(z, a):
        return px.QuickSketch(px.Plane((0, 0, z), UP)).Move((-a, -a)).Line((a, -a)).Line((a, a)).Line((-a, a)).Close()

    return _OwnCalls.MultiSections([square(0, 10), square(10, 7), square(20, 9)], solid=True)


@pytest.mark.parametrize("name", ["one wall", "both walls"])
def test_a_hole_in_a_lofts_wall(name):
    whole = loft()
    x = 0 if name == "one wall" else -20
    drill = OWN.Pad(px.QuickSketch(px.Plane(origin=(x, 0, 10), normal=(1, 0, 0), axis=(0, 1, 0))).Circle(2), 20 - x)
    part = cut(whole, drill)
    assert len(part.faces) == len(whole.faces) + (2 if name == "one wall" else 1)
    inside = [f for f in curved(part) if f.kind == "cylinder"] + near(part, (0, 0, 10))
    out = remove(part, inside)
    assert out.mass == pytest.approx(whole.mass, rel=1e-10) and len(out.faces) == len(whole.faces)


def test_a_notch_over_the_edge_of_a_lofts_wall():
    whole = loft()
    part = cut(whole, block(5, -2, -1, 12, 2, 3))
    out = remove(part, near(part, *[tuple(f.center) for f in part.faces if f.kind == "plane" and 0.01 < f.center[2] < 3.01]))
    assert out.mass == pytest.approx(whole.mass, rel=1e-10) and len(out.faces) == len(whole.faces)


def test_a_fillet_beside_one_that_stays():
    b = block(0, 0, 0, 10, 10, 10)
    f = b.Filleted(lines(b, 1, (10, 10)) + lines(b, 0, (10, 10)), 2)
    out = remove(f, [g for g in curved(f) if abs(px.axis.of(g)[0]) > 0.9])
    assert out.mass == pytest.approx(1000 - 10 * (4 - math.pi), rel=1e-13) and len(out.faces) == 7
    theirs = px3.FromOCC(f.ToOCCShape())
    theirs = px3.RemoveFaces(theirs, [g for g in theirs.faces if g.kind == "cylinder" and abs(px.axis.of(g)[0]) > 0.9])
    assert out.mass == pytest.approx(theirs.mass, rel=1e-9)


def housing():
    def rounded_block(x0, x1, y0, y1, z0, z1, r):
        b = block(x0, y0, z0, x1, y1, z1)
        return b.Filleted(lines(b, 2, (x0, y0), (x1, y0), (x1, y1), (x0, y1)), r)

    def boss(x, y, r, length):
        return OWN.Pad(px.QuickSketch(px.Plane(origin=(x, y, 80), normal=(0, 1, 0), axis=(1, 0, 0))).Circle(r), length)

    body = rounded_block(-110, 110, -65, 65, 0, 140, 12)
    body = px3.Shell(body, facing(body, 2, 140), 8)
    at = [tuple(f.center) for f in curved(body)]
    part = body + (rounded_block(-124, 124, -79, 79, 128, 140, 26) - rounded_block(-102, 102, -57, 57, 127, 141, 4))
    for x, r_boss, r_bore in ((-55, 40, 26), (60, 46, 31)):
        part = part + boss(x, -77, r_boss, 20) + boss(x, 57, r_boss, 20)
        part = part + block(x - 5, -77, 10, x + 5, -65, 90 - r_boss) + block(x - 5, 65, 10, x + 5, 77, 90 - r_boss)
        part = part - boss(x, -78, r_bore, 156)
    return part, [f for f in curved(part) if abs(px.axis.of(f)[2]) > 0.9 and px.radius.of(f) in (pytest.approx(12), pytest.approx(4))]


def test_the_housing_without_its_rounds():
    part, rounds = housing()
    assert remove(part, rounds).mass == pytest.approx(1141727.748610, rel=1e-9)
