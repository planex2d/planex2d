# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The own kernel's sweeps, lofts and blends, gap round 2 (knowledge_base/gap_own_kernel_2026-12-19.md section 3 items
9-11): hand values where the shape gives one, px3occ's where OCC builds the same shape."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3occ

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
XZ = px.Plane(px.XZ, (0, 0, 0))
L_SPINE = px.Wire([px.Line((0, 0), (0, 10), plane=XZ), px.Line((0, 10), (8, 10), plane=XZ)])
BENT = px.Wire([px.Line((0, 0), (0, 10), plane=XZ), px.Arc((0, 10), (4, 14), (0, 14), plane=XZ)])


def _sweep_to(profile, spine, **kwargs):
    given = dict(direction=None, surface=None, fixed=False, angle=None, move_to_path=False, guides=None, corners=px.Sharp)
    given.update(kwargs)
    return OWN._Sweep(profile, spine, given["direction"], given["surface"], given["fixed"], given["angle"], given["move_to_path"], given["guides"],
                      given["corners"], None)


def _clean(shape):
    out = M._SolidOut(shape._shape)
    assert out["problems"] == [], out["problems"]
    return out["volumes"]


def _ring(size=2.0):
    plane = px.Plane(px.XY, (0, 0, 0))
    h = 0.5 * size
    return px.Face([px.Move((-h, -h), plane=plane).Rectangle(size, size).Face().Wire(), px.Move((-0.5 * h, -0.5 * h), plane=plane).Rectangle(h, h).Face().Wire()])


# item 9 (1): a profile with holes swept with one guide: the guide touches the outline, the holes moved in the profile's plane
# as the outline is (one frame for every loop); hand value: a section square to a straight spine keeps its area, so the
# volume is the ring's area 3 times the height
def test_a_ring_swept_with_a_straight_guide_moves_its_hole_with_the_outline():
    guide = px.Wire([px.Line((1, 0), (2, 10), plane=px.Plane(px.XZ, (0, 1, 0)))])
    ours = _sweep_to(_ring(), px.Wire([px.Line((0, 0), (0, 10), plane=XZ)]), guides=guide)
    assert len(ours.solids) == 1 and len(ours.faces) == 10
    assert sum(_clean(ours)) == pytest.approx(30.0, rel=1e-12)
    top = [f for f in ours.faces if f.kind == "plane" and abs(f.center[2] - 10.0) < 1e-9]
    assert len(top) == 1 and top[0].mass == pytest.approx(3.0, rel=1e-12)
    assert np.array(top[0].bounding_box)[:, 0] == pytest.approx([0.0, 2.0], abs=1e-9)


def _ring_helix_part(height=10.0, n=40):
    from planex._partbody import _OwnPart
    r = math.sqrt(0.5)
    points = [(r * math.cos(2 * math.pi * k / n + math.pi / 4), r * math.sin(2 * math.pi * k / n + math.pi / 4), (height + 0.5) * k / n) for k in range(n + 1)]
    points[0] = (0.5, 0.5, 0.0)
    part = _OwnPart(id="W")
    part.Line((0, 0, 0), (0, 0, height), id="S")
    part.Spline(points, id="G")
    return part


def test_a_ring_swept_with_a_helix_guide_keeps_its_area_and_a_guide_on_the_hole_is_refused():
    part = _ring_helix_part()
    part.Sweep(_ring(1.0), "S", guides="G", id="Q")
    assert part.Measure()["volume"] == pytest.approx(0.75 * 10.0, rel=1e-10)
    inner = px.Wire([px.Line((0.5, 0), (0.5, 10), plane=px.Plane(px.XZ, (0, 0.5, 0)))])
    with pytest.raises(ValueError, match=r"^Sweep\(guides\): the guide's start \(0.5, 0.5, 0\) does not touch the profile's outline"):
        _sweep_to(_ring(), px.Wire([px.Line((0, 0), (0, 10), plane=XZ)]), guides=inner)


# item 9 (3): an angle law along a spine of lines with sharp corners: each corner's section the mitre of the profile turned by
# the law's angle there, each leg along its own frame with the law over its share of the spine's length, every point moved
# along the leg from one corner's plane to the next's (no Boolean). Hand value: for a profile centred on the spine the
# moves along the leg and the turn add no volume (their terms are linear in the profile's points, whose first moments are
# zero), so the volume is the profile's area times the spine's length 12 (a leg's frame is exact on a line: 48 to 4e-14)
def _floor():
    box = OWN._Part(M._BoxSolid(O, Z, X, 10, 20, 5), "Box.1")
    return [f for f in box.faces if f.kind == "plane" and abs(f.center[2]) < 1e-9][0]


def _floor_l():
    plane = px.Plane(px.XY, (0, 0, 0))
    return px.Wire([px.Line((0, 1), (0, 7), plane=plane), px.Line((0, 7), (6, 7), plane=plane)])


def _upright_square():
    return px.Move((-1, -1), plane=px.Plane(px.XZ, (0, 1, 0))).Rectangle(2, 2).Face()


@pytest.mark.parametrize("law", [[(0, 0), (1, 45)], [(0, 0), (0.4, 45), (0.6, 45), (1, 90)], [(0, 10), (0.3, -20), (1, 60)]])
def test_an_angle_law_along_a_spine_with_a_sharp_corner_keeps_the_area_times_the_length(law):
    ours = _sweep_to(_upright_square(), _floor_l(), surface=_floor(), angle=law)
    assert len(ours.solids) == 1 and sum(_clean(ours)) == pytest.approx(4.0 * 12.0, rel=1e-12)


def test_an_angle_law_along_a_spine_with_a_sharp_corner_turns_the_end_by_the_last_angle():
    ours = _sweep_to(_upright_square(), _floor_l(), surface=_floor(), angle=[(0, 0), (1, 45)])
    end = [f for f in ours.faces if f.kind == "plane" and abs(f.center[0] - 6.0) < 1e-9]
    s = math.sqrt(2.0)
    assert len(end) == 1 and end[0].mass == pytest.approx(4.0, rel=1e-12)
    assert np.array(end[0].bounding_box)[:, 1:].T.ravel() == pytest.approx([7.0 - s, 7.0 + s, -s, s], abs=1e-12)


def _upright_disc():
    return px.Circle((0, 0), 0.5, plane=px.Plane(px.XZ, (0, 1, 0))).Face()


def test_a_disc_swept_with_an_angle_law_round_a_sharp_corner_is_the_mitred_cylinder():
    ours = _sweep_to(_upright_disc(), _floor_l(), surface=_floor(), angle=[(0, 0), (1, 90)])
    assert sum(_clean(ours)) == pytest.approx(math.pi * 0.25 * 12.0, rel=1e-9)


# a strip as a surface: its ends at the corner turned by 22.5 degrees (the law at half the length) about the first leg and
# moved along it onto the bisector plane x + y = 7, at the end by 45 degrees about the second leg, right-handed as a sweep
# along one line turns it
def test_an_angle_law_turns_a_strip_round_a_sharp_corner_by_the_law_at_the_corner_and_the_end():
    strip = px.Wire([px.Line((-1, 0), (1, 0), plane=px.Plane(px.XZ, (0, 1, 0)))])
    ours = OWN._SweptSurface(strip, _floor_l(), None, _floor(), False, [(0, 0), (1, 45)], False, None, px.Sharp, None)
    c, s, h = math.cos(math.pi / 8), math.sin(math.pi / 8), math.sqrt(0.5)
    ends = sorted({tuple(round(x, 9) for x in OWN._PointAlong(e, t)[0]) for e in ours.edges for t in (0.0, 1.0)})
    assert len(ours.faces) == 2
    assert np.array(ends) == pytest.approx(np.array(sorted([(-1, 1, 0), (1, 1, 0), (c, 7 - c, -s), (-c, 7 + c, s), (6, 7 - h, -h), (6, 7 + h, h)])), abs=1e-9)


def test_an_angle_law_round_a_round_corner_and_next_to_an_arc_stays_refused():
    with pytest.raises(ValueError, match=r"^Sweep\(angle=\): an angle law along a spine with corners is not built yet"):
        _sweep_to(_upright_square(), _floor_l(), surface=_floor(), angle=[(0, 0), (1, 90)], corners=px.Round)
    with pytest.raises(ValueError, match=r"^Sweep\(angle=\): an angle law along a spine with sharp corners next to a curved piece is not built yet"):
        plane = px.Plane(px.XY, (0, 0, 0))
        bent = px.Wire([px.Line((0, 1), (0, 7), plane=plane), px.Arc((0, 7), (4, 11), (0, 11), plane=plane)])
        _sweep_to(_upright_disc(), bent, surface=_floor(), angle=[(0, 0), (1, 90)])


# item 9 (4): a curved profile round a sharp corner, mitred by the plane cut: each piece's end profile
# extended along its end tangent and cut by the bisector plane; a disc centred on the spine: the mitre is its area times
# the legs' length (hand), px3occ's volume as the reference along a line then an arc
def _disc(r=0.5):
    return px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, 0))).Face()


def test_a_disc_swept_round_a_sharp_corner_of_lines_is_the_mitred_cylinder():
    ours, theirs = _sweep_to(_disc(), L_SPINE), px3occ.Sweep(_disc(), L_SPINE)
    assert sum(_clean(ours)) == pytest.approx(math.pi * 0.25 * 18.0, rel=1e-9)
    assert theirs.mass == pytest.approx(ours.mass, rel=1e-9)
    assert len(ours.faces) == len(theirs.faces)


def test_a_disc_round_a_sharp_corner_as_a_surface():
    circle = px.Wire([px.Circle((0, 0), 0.5, plane=px.Plane(px.XY, (0, 0, 0)))])
    shell = OWN._SweptSurface(circle, L_SPINE, None, None, False, None, False, None, px.Sharp, None)
    assert sum(f.mass for f in shell.faces) == pytest.approx(math.pi * 18.0, rel=1e-9)


def _square_wire(z):
    return px.Move((-1, -1), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(2, 2).Face().Wire()


def test_guides_that_miss_the_last_point_section_are_refused():
    guides = [px.Wire([px.Line((x, 0), (x, 10), plane=px.Plane(px.XZ, (0, -1, 0)))]) for x in (-1, 1)]
    sections = [_square_wire(0), _square_wire(5), (0.0, 0.0, 10.0)]
    with pytest.raises(ValueError, match=r"^MultiSections\(guides\): guide 1 does not run from a vertex"):
        OWN._MultiSections(sections, [None] * 3, [], False, "auto", None, guides, None)
