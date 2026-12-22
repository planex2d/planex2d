# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's Booleans of 2.5D parts built slab by slab in planex: every face of every part a plane across one direction or a
wall along it (planes, cylinders). The result has the exact volume, is valid and has the faces OpenCASCADE's way gives;
its faces take the ids OpenCASCADE's way gives them; parts that are not 2.5D go OpenCASCADE's way. Behind a test switch
until the slab path is timed."""
import math
import re

import pytest

import planex as px
from planex import px3
from planex._planex import _px3

REL = 1e-12


def local_ids(shape):
    """the faces' ids within the result, whose own id is automatic: Box.1.Face.6 of Shape.3.Box.1.Face.6"""
    return sorted(re.sub(r"^Shape\.\d+\.", "", f.id) for f in shape.faces)


@pytest.fixture
def slabs():
    _px3._SlabBooleans(True)
    _px3._SlabCounts()
    yield
    _px3._SlabBooleans(False)


def pads(n=4):
    plate = px3.Box((0, 0, 0), (5.0 * n, 5.0 * n, 2.0))
    return [plate] + [px3.Box((5 * i + 1.5, 5 * j + 1.5, 2.0), (5 * i + 3.5, 5 * j + 3.5, 3.0)) for i in range(n) for j in range(n)]


def plate_with_pins(n=3):
    sk = px.QuickSketch().Move((0, 0)).Line(10 * n, 0).Line(0, 10 * n).Line(-10 * n, 0).Close()
    for i in range(n):
        for j in range(n):
            sk.Move(((i + 0.5) * 10, (j + 0.5) * 10)).Circle(2.0)
    return [px3.Pad(sk, 5)] + [px3.Cylinder(((i + 0.5) * 10, (j + 0.5) * 10, -2), 2.0, 9) for i in range(n) for j in range(n)]


def stepped_stack():
    return [px3.Box((0, 0, 0), (10, 10, 2)), px3.Box((3, 3, 2), (13, 13, 5)), px3.Box((0, 5, 5), (4, 9, 8))]


def plate_and_cutters():
    return [px3.Box((0, 0, 0), (20, 10, 4)), px3.Box((2, 2, 2), (8, 8, 5)), px3.Box((12, 2, -1), (18, 8, 5)), px3.Cylinder((10, 5, 1), 1.0, 4)]


def crossing_bars():
    return [px3.Box((0, 0, 0), (10, 2, 2)), px3.Box((4, -3, 0), (6, 5, 2))]


# the parts, the Boolean and the result's exact volume
CASES = {
    "pads united with their plate": (pads, px3.Unify, 400 * 2 + 16 * 4),
    "a stepped stack": (stepped_stack, px3.Unify, 200 + 300 + 48),
    "pins united with a plate's holes": (plate_with_pins, px3.Unify, 30 * 30 * 5 + 9 * math.pi * 4 * 4),
    "pockets and a hole cut from a plate": (plate_and_cutters, px3.Subtract, 800 - 72 - 144 - 3 * math.pi),
    "two crossing bars in common": (crossing_bars, px3.Intersect, 8),
}


@pytest.mark.parametrize("name", CASES)
def test_a_boolean_of_2_5d_parts_built_slab_by_slab_is_occs_result(name, slabs):
    make, op, volume = CASES[name]
    parts = make()
    out = op(parts)
    counts = _px3._SlabCounts()
    assert counts["built"] >= 1, counts
    assert out.mass == pytest.approx(volume, rel=REL)
    assert px.debug.CheckShape(out)["valid"]
    _px3._SlabBooleans(False)
    occ = op(parts)
    assert len(out.faces) == len(occ.faces) and out.mass == pytest.approx(occ.mass, rel=REL)
    assert local_ids(out) == local_ids(occ)


def test_parts_that_are_not_2_5d_go_occs_way(slabs):
    plate = px3.Box((0, 0, 0), (10, 10, 2))
    rod = px3.Cylinder((5, 5, -1), (6, 5, 3), 1.0)
    px3.Unify([plate, rod])
    counts = _px3._SlabCounts()
    assert counts["built"] == 0 and counts["why"] == "not 2.5D along one direction"


# the bore's wall is built slab by slab (the boss's and the plate's levels) and merged: its seam one edge again, so that OCC's
# chamfer of its rims keeps the part valid (the wishbone prop's arm)
def test_a_bore_through_a_boss_built_slab_by_slab_chamfers(slabs):
    plate = px3.Box((0, -30, -15), (100, 30, 15))
    boss = px3.Cylinder((100, 0, -22), 36, 44)
    part = px3.Unify([plate, boss]) - px3.Cylinder((100, 0, -23), 25, 46)
    assert _px3._SlabCounts()["built"] == 2
    _px3._SlabBooleans(False)
    bore = [f for f in part.faces(kind="cylinder") if abs(f.bounding_box[1][0] - f.bounding_box[0][0] - 50) < 1e-6]
    assert len(bore) == 1 and len(bore[0].edges) == 3
    rims = [e for e in part.edges if e.kind == "circle" and abs(e.radius - 25) < 1e-6]
    assert px.debug.CheckShape(part.Chamfered(rims, 1.5))["valid"]



# the merge after Booleans off: only OCC's way gives the faces as OCC makes them
def test_with_the_merge_after_booleans_off_booleans_go_occs_way(slabs, monkeypatch):
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    united = px3.Box((0, 0, 0), 10, 10, 10) + px3.Box((10, 0, 0), 10, 10, 10)
    counts = _px3._SlabCounts()
    assert counts["built"] == 0 and counts["why"] == "the merge after Booleans is off" and len(united.faces) == 10


def plate():
    return px3.Box((0, 0, 0), (20, 10, 4))


# tools whose footprint lies inside the first part's level faces, away from its walls: only those faces rebuilt, the
# rest kept as they are
LOCAL = {
    "a hole through a plate": (lambda: [plate(), px3.Cylinder((10, 5, -1), 2.0, 6)], px3.Subtract, 800 - 16 * math.pi),
    "a boss on a plate": (lambda: [plate(), px3.Cylinder((10, 5, 4), 2.0, 3)], px3.Unify, 800 + 12 * math.pi),
    "a blind pocket from the top": (lambda: [plate(), px3.Box((5, 3, 2), (15, 7, 5))], px3.Subtract, 720),
    "three holes at once": (lambda: [plate()] + [px3.Cylinder((4 + 6 * k, 5, -1), 1.0, 6) for k in range(3)], px3.Subtract, 800 - 12 * math.pi),
    "a counterbored hole": (lambda: [plate(), px3.Cylinder((10, 5, -1), 1.5, 6) + px3.Cylinder((10, 5, 3), 3.0, 2)], px3.Subtract,
                            800 - 3 * 2.25 * math.pi - 9 * math.pi),
}


@pytest.mark.parametrize("name", LOCAL)
def test_a_tool_inside_the_first_part_s_faces_is_built_locally_as_occs_result(name, slabs):
    make, op, volume = LOCAL[name]
    parts = make()
    _px3._SlabCounts()
    out = op(parts)
    counts = _px3._SlabCounts()
    assert counts["local"] == 1 and counts["built"] == 1, counts
    assert out.mass == pytest.approx(volume, rel=REL)
    assert px.debug.CheckShape(out)["valid"]
    _px3._SlabBooleans(False)
    occ = op(parts)
    assert len(out.faces) == len(occ.faces) and out.mass == pytest.approx(occ.mass, rel=REL)
    assert local_ids(out) == local_ids(occ)


def test_a_tool_crossing_the_first_part_s_wall_is_built_the_whole_way(slabs):
    out = px3.Subtract([plate(), px3.Box((15, 3, -1), (25, 7, 5))])
    counts = _px3._SlabCounts()
    assert counts["local"] == 0 and counts["built"] == 1 and counts["local_why"] == "a tool near a wall or an edge of the first part"
    assert out.mass == pytest.approx(800 - 5 * 4 * 4, rel=REL)


# the new faces copied into place, not located by the slabs' frame: OCC's STEP writer keeps their names
def test_the_names_of_slab_built_faces_come_back_from_step(slabs, tmp_path):
    along_x = dict(normal=(1, 0, 0), axis=(0, 1, 0))
    plate = px3.Cylinder((0, 0, 0), 20, 4, plane=px.Plane(origin=(0, 0, 0), **along_x))
    part = plate - px3.Cylinder((0, 0, 0), 3, 10, plane=px.Plane(origin=(-2, 8, 0), **along_x))
    assert _px3._SlabCounts()["built"] == 1
    min(part.faces(kind="cylinder"), key=lambda f: f.mass).name = "hole"
    path = tmp_path / "part.step"
    part.WriteStep(path)
    assert sorted(f.name for f in px3.FromStep(path).faces if f.name) == ["hole"]
