# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""the own Booleans of two thickened sheets whose side faces cross each other: flat sheets stored as B-splines against the boxes they are, a quarter cylinder's skin, two
curved lofts"""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401

M = px._planex
OWN = M._px3own
O, X, Y, Z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)


def thick(first, second, below, above):
    from planex._partbody import _OwnPart
    p = _OwnPart(id="P")
    p.Spline(first, id="S0")
    p.Spline(second, id="S1")
    p.MultiSections(["S0", "S1"], solid=False)
    return OWN._ThickSurface(p.shape, above, below, px.Sharp, None)._shape


def plate(half):
    """10 x 10 about z = 0, its sheet a loft of two straight splines"""
    return thick([(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (10.0, 0.0, 0.0)], [(0.0, 10.0, 0.0), (5.0, 10.0, 0.0), (10.0, 10.0, 0.0)], half, half)


def box(half):
    return M._BoxSolid((0.0, 0.0, -half), Z, X, 10.0, 10.0, 2.0 * half)


def mass(s):
    return OWN._Part(s, "").mass


def both(a, b):
    out = []
    for op in "-*":
        r = M._SolidBoolean(a, b, op)
        assert r["refused"] is None, (op, r["refused"])
        assert M._SolidOut(r["result"])["problems"] == [], op
        out.append(mass(r["result"]))
    return out


def placed(s, turns, move):
    for axis, degrees in turns:
        s = M._SolidTurned(s, O, axis, degrees)
    return M._SolidMoved(s, move)


def side_cuts(a, b):
    """the cut edges a side face of one makes with a side face of the other"""
    ka, kb = ([f.kind for f in OWN._Part(s, "").faces] for s in (a, b))
    c = M._OwnCuts(a, b)
    assert c["refused"] is None
    return sum(ka[i] == kb[j] == "swept" for i, j, _ in c["edges"])


# each place: the turns (axis, degrees) about the origin and the move of the second plate, and whether two side faces cross there
PLACES = {"flat beside it": ([(Z, 30)], (6.0, 4.0, 0.0), True), "its edge through a side": ([(X, 60)], (5.0, 5.0, 0.0), True),
          "its edge through a side, turned": ([(X, 60), (Z, 20)], (5.0, 3.0, 0.2), True), "its corner through a side": ([(X, 40), (Y, 25), (Z, 35)], (9.0, 3.0, 0.1), True),
          "leaning across a corner": ([(X, 60), (Z, 20)], (7.0, 5.0, -4.0), False), "upright through a side": ([(X, 90), (Z, 25)], (5.0, 7.0, -4.0), False),
          "leaning both ways": ([(X, 50), (Y, 35), (Z, 15)], (6.0, 6.0, -1.0), False)}


@pytest.mark.parametrize("place", PLACES)
def test_two_flat_plates_cut_as_the_boxes_they_are(place):
    turns, move, is_side_cut = PLACES[place]
    second = placed(plate(0.5), turns, move)
    assert (side_cuts(plate(1.0), second) > 0) == is_side_cut
    ours, twins = both(plate(1.0), second), both(box(1.0), placed(box(0.5), turns, move))
    assert twins[1] > 0.1
    assert ours == pytest.approx(twins, rel=1e-9)


def test_a_quarter_cylinder_s_skin_against_a_flat_plate():
    c = math.sqrt(0.5)
    skin = thick([(8.0, 0.0, 0.0), (8.0 * c, 0.0, 8.0 * c), (0.0, 0.0, 8.0)], [(8.0, 10.0, 0.0), (8.0 * c, 10.0, 8.0 * c), (0.0, 10.0, 8.0)], 0.5, 0.5)
    flat = M._SolidMoved(M._SolidTurned(plate(0.4), O, Z, 20), (2.0, 5.0, 4.0))
    assert sum(both(skin, flat)) == pytest.approx(mass(skin), rel=1e-9)


# the common part's volume: OCC 8's, whose own cut is within its tolerance
CURVED = {"leaning across a corner": ([(X, 65), (Z, 25)], (6.0, 6.0, -4.0), False), "its edge through a side": ([(X, 65)], (5.0, 5.0, 0.5), True),
          "its edge through a side, turned": ([(X, 65), (Z, 15)], (5.0, 3.0, 0.4), True), "beside it, tilted": ([(X, 4), (Z, 30)], (6.0, 4.0, 0.4), True)}


@pytest.mark.parametrize("place", CURVED)
def test_two_curved_thick_lofts(place):
    turns, move, is_side_cut = CURVED[place]
    first = thick([(0.0, 0.0, 0.0), (5.0, 0.0, 1.5), (10.0, 0.0, 0.0)], [(0.0, 10.0, 1.0), (5.0, 10.0, 0.0), (10.0, 10.0, 1.0)], 0.5, 0.5)
    second = placed(thick([(0.0, 0.0, 0.0), (5.0, 0.0, 0.8), (10.0, 0.0, 0.0)], [(0.0, 10.0, 0.0), (5.0, 10.0, -0.7), (10.0, 10.0, 0.5)], 0.4, 0.4), turns, move)
    assert (side_cuts(first, second) > 0) == is_side_cut
    ours = both(first, second)
    assert sum(ours) == pytest.approx(mass(first), rel=1e-9)
    assert ours[1] == pytest.approx((M._SolidOcc(first) * M._SolidOcc(second)).mass, rel=1e-6)


# a spline loop that leaves the block through its upright corner edge: the edge lies on the pocket's wall, all along it or where the pocket is only
LOOPS = {"starts at the corner": [(0, 0), (3, 2), (6, 1), (9, 2), (6, 5)], "passes the corner": [(6, 1), (9, 2), (6, 5), (0, 0), (3, 2)]}


@pytest.mark.parametrize("loop", LOOPS)
@pytest.mark.parametrize("low, high", [(8.0, 12.0), (-1.0, 11.0), (2.0, 7.0), (-1.0, 4.0)], ids=["blind", "through", "inside the height", "from below"])
def test_a_spline_pocket_through_a_block_s_corner_edge(loop, low, high):
    import warnings
    face = px.Face([px.Spline(LOOPS[loop], periodic=True)])
    block, tool = M._BoxSolid(O, Z, X, 30.0, 10.0, 10.0), M._ExtrudedSolid(face, (0.0, 0.0, low), Z, X, high - low)
    quadrant = (face * px.Move((0, 0)).Rectangle(30, 10).Face()).mass
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        left, common = both(block, tool)
    depth = min(high, 10.0) - max(low, 0.0)
    assert left + common == pytest.approx(3000.0, rel=1e-11)
    assert common == pytest.approx(quadrant * depth, rel=1e-9)


def test_a_cylinder_through_a_block_s_corner_edge():
    # the same corner on a wall without an end
    block = M._BoxSolid(O, Z, X, 30.0, 10.0, 10.0)
    for seam in ((-0.8, -0.6, 0.0), X):
        left, common = both(block, M._CylinderSolid((4.0, 3.0, 8.0), Z, seam, 5.0, 4.0))
        assert left + common == pytest.approx(3000.0, rel=1e-12)
