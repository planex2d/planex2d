# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
"""parts that meet only along an edge hold a copy of it each: a further operation that takes a face of each, or puts material between them"""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px

from planex import px3  # noqa: F401


M = px._planex
OWN = M._px3own
Z, X = (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)


def box(x, y, z=0.0, a=1.0, b=1.0, c=1.0):
    return M._BoxSolid((x, y, z), Z, X, a, b, c)


def cylinder(x, y, r, z=0.0, h=1.0):
    return M._CylinderSolid((x, y, z), Z, X, r, h)


def boolean(a, op, b):
    r = M._SolidBoolean(a, b, op)
    assert r["refused"] is None, r["refused"]
    return r["result"]


def volume(s):
    return OWN._Part(s, "").mass


def pair():
    return boolean(box(0, 0), "+", box(1, 1))


def plate():
    # 3 x 3, its middle a hole that touches the corner notch along an edge
    return boolean(boolean(box(0, 0, 0, 3, 3), "-", box(1, 1)), "-", box(2, 2))


@pytest.mark.parametrize("filler, expected, solids", [
    ((1, 0), 3, 1),
    ((0, 1), 3, 1),
    ((1, 0, -1, 1, 1, 3), 5, 1),
    ((1, 0, 0.25, 1, 1, 0.5), 2.5, 1),
    ((1, 0, 0.5, 1, 1, 2), 4, 1),
    ((0.5, 0.5), 2.5, 1),
], ids=["one corner", "the other corner", "taller", "lower", "beside the top", "about the edge"])
@pytest.mark.parametrize("is_pair_first", [True, False])
def test_two_boxes_along_an_edge_joined_by_a_third(filler, expected, solids, is_pair_first):
    a, b = pair(), box(*filler)
    s = boolean(a, "+", b) if is_pair_first else boolean(b, "+", a)
    assert volume(s) == pytest.approx(expected, abs=1e-12)
    assert len(OWN._Part(s, "").solids) == solids


def test_both_corners_filled_one_after_the_other():
    s = boolean(boolean(pair(), "+", box(1, 0)), "+", box(0, 1))
    assert volume(s) == pytest.approx(4, abs=1e-12)
    assert len(OWN._Part(s, "").faces) == 6


@pytest.mark.parametrize("op, tool, expected", [
    ("+", (2, 2), 8), ("+", (1, 1), 8), ("-", (2, 1), 6), ("*", (1.5, 0, 0, 1.5, 2), 2.5), ("*", (0, 0, 0, 3, 2), 5), ("*", (2, 0, 0, 1, 3), 2),
    ("*", (0, 0, 0.25, 3, 2, 0.5), 2.5), ("-", (0, 0, 0, 3, 2), 2),
], ids=["notch filled", "hole filled", "corner off", "lower right", "below", "right", "below, thinner", "all but the top"])
def test_a_plate_whose_hole_touches_its_notch(op, tool, expected):
    assert volume(boolean(plate(), op, box(*tool))) == pytest.approx(expected, abs=1e-12)


def test_the_pair_and_the_plate_untouched_elsewhere():
    # nothing happens at the shared edge: the copies stay
    s = boolean(pair(), "-", box(-1, -1, 0, 1.5, 1.5))
    assert volume(s) == pytest.approx(1.75, abs=1e-12)
    assert len(OWN._Part(s, "").solids) == 2


@pytest.mark.parametrize("angle", [0, 30])
def test_two_cylinders_touching_along_a_circle_joined_by_a_ring(angle):
    # a disc of radius 1 below z = 1 and a bored plate above it: they meet along the rim alone; the tool fills the corner outside the disc
    disc = cylinder(0, 0, 1)
    ring = boolean(cylinder(0, 0, 2, 1), "-", cylinder(0, 0, 1, 0.5, 2))
    both = M._SolidTurned(boolean(disc, "+", ring), (0.0, 0.0, 0.0), X, angle)
    filler = M._SolidTurned(boolean(cylinder(0, 0, 2), "-", cylinder(0, 0, 1, -0.5, 2)), (0.0, 0.0, 0.0), X, angle)
    assert volume(both) == pytest.approx(4 * math.pi, rel=1e-12)
    assert len(OWN._Part(both, "").solids) == 2
    s = boolean(both, "+", filler)
    assert volume(s) == pytest.approx(7 * math.pi, rel=1e-12)
    assert len(OWN._Part(s, "").solids) == 1


def test_a_plate_with_a_touching_hole_moved_along_its_side():
    # the generator's case: the same outline, whose hole touches it in a corner, twice, one moved along a side
    a = plate()
    b = M._SolidMoved(a, (0.0, 0.125, 0.0))
    # both hold [0, 3] x [0.125, 3] less the holes' union (1 x 1.125) and the notch (1 x 1)
    common = 3 * 2.875 - 1.125 - 1
    assert volume(boolean(a, "*", b)) == pytest.approx(common, abs=1e-12)
    assert volume(boolean(a, "-", b)) == pytest.approx(7 - common, abs=1e-12)
    assert volume(boolean(a, "+", b)) == pytest.approx(14 - common, abs=1e-12)


@pytest.mark.parametrize("is_pair_first", [True, False])
def test_a_box_glued_between_two_touching_boxes(is_pair_first):
    a, b = pair(), box(1, 0)
    s = OWN._Part(boolean(a, "g", b) if is_pair_first else boolean(b, "g", a), "")
    assert [x.mass for x in s.solids] == pytest.approx([1, 1, 1], abs=1e-12)
    # two of the 18 walls shared
    assert len(s.faces) == 16


# one solid would use the shared edge four times: not decided yet how a glue holds that
@pytest.mark.xfail(strict=True, raises=AssertionError, reason="the plate's own shell uses the edge four times, Check allows two")
@pytest.mark.parametrize("at", [(2, 2), (1, 1)], ids=["notch", "hole"])
def test_a_box_glued_into_a_hole_that_touches_a_notch(at):
    s = OWN._Part(boolean(plate(), "g", box(*at)), "")
    assert sorted(x.mass for x in s.solids) == pytest.approx([1, 7], abs=1e-12)
