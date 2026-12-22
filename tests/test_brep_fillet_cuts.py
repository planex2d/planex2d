# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""Cuts with fillet faces: a fillet face on two faces of the five kinds as the other face of a
cut, its points the radius from a centre on both moved faces, found by the box search in (t, c)."""
import math

import numpy as np
import pytest

import planex as px
from planex import px3  # noqa: F401

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
# the box 10 x 20 x 5 less the round of its top front edge (radius 2, length 10): r^2 (1 - pi / 4) along it
ROUNDED = 10 * 20 * 5 - 10 * 4 * (1 - math.pi / 4)


def rounded_box():
    shape = M._ExtrudedSolid(px.Move((0, 0)).Rectangle(10, 20).Face(), O, Z, X, 5)
    edges = [e._index for e in OWN._Part(shape, "").edges if e.kind == "line" and e.start[1] == e.end[1] == 0 and e.start[2] == e.end[2] == 5]
    return M._SolidFillet(shape, edges, 2.0)


@pytest.fixture
def b_spline_supports():
    # a flat B-spline face stays one in the ball: its round a fillet face, not a cylinder
    M._RecognisesPlainKinds(False)
    yield
    M._RecognisesPlainKinds(True)


def volume(told):
    assert not told["refused"], told["refused"]
    out = M._SolidOut(told["result"])
    assert out["problems"] == [], out["problems"]
    return sum(out["volumes"])


def lofted(id, a, b):
    from planex._partbody import _OwnPart
    p = _OwnPart(id=id)
    p.Spline(a, id="S0")
    p.Spline(b, id="S1")
    p.MultiSections(["S0", "S1"], solid=False)
    return p.shape


def test_a_box_face_cuts_the_round_in_half():
    # the box's face x = 5 across the round: the plane as its exact B-spline form, the fillet face the other
    rounded = rounded_box()
    cutter = M._BoxSolid((5.0, -1.0, -1.0), Z, X, 10.0, 22.0, 7.0)
    assert volume(M._SolidBoolean(rounded, cutter, "-")) == pytest.approx(ROUNDED / 2, rel=1e-9)
    assert volume(M._SolidBoolean(rounded, cutter, "*")) == pytest.approx(ROUNDED / 2, rel=1e-9)


def test_a_flat_lofted_sheet_splits_the_round_in_half():
    # a lofted sheet in the plane x = 5: its lines across the fillet face
    sheet = lofted("Cut", [(5.0, -1.0, -1.0), (5.0, 10.0, -1.0), (5.0, 21.0, -1.0)], [(5.0, -1.0, 7.0), (5.0, 10.0, 7.0), (5.0, 21.0, 7.0)])
    pieces = OWN._Split(OWN._Part(rounded_box(), "R"), sheet, None)
    assert sorted(p.mass for p in pieces) == pytest.approx([ROUNDED / 2] * 2, rel=1e-9)


def test_a_curved_lofted_sheet_splits_the_round():
    # the sheet bulges along y: its cut with the round a curve on both
    sheet = lofted("Cut", [(5.0, -1.0, -1.0), (6.0, 10.0, -1.0), (5.0, 21.0, -1.0)], [(4.0, -1.0, 7.0), (5.0, 10.0, 7.0), (4.0, 21.0, 7.0)])
    pieces = OWN._Split(OWN._Part(rounded_box(), "R"), sheet, None)
    volumes = sorted(p.mass for p in pieces)
    assert len(pieces) == 2 and sum(volumes) == pytest.approx(ROUNDED, rel=1e-9)
    assert 0.4 < volumes[0] / ROUNDED < 0.5


def test_a_hole_down_through_the_round_takes_its_column():
    # a vertical hole of radius 0.3 at (5, 0.5): the cylinder as its exact B-spline form against the fillet face; the column
    # under the round's height 3 + sqrt(4 - (2 - y)^2), integrated over the disc (y = 0.5 + 0.3 sin a, Gauss-Legendre)
    rounded = rounded_box()
    hole = M._CylinderSolid((5.0, 0.5, -1.0), Z, X, 0.3, 8.0)
    a, w = np.polynomial.legendre.leggauss(64)
    a = a * math.pi / 2
    y = 0.5 + 0.3 * np.sin(a)
    column = float(np.sum(w * math.pi / 2 * 2 * 0.09 * np.cos(a) ** 2 * (3 + np.sqrt(4 - (2 - y) ** 2))))
    assert volume(M._SolidBoolean(rounded, hole, "-")) == pytest.approx(ROUNDED - column, rel=1e-9)


def test_a_rounded_rim_cut_through_its_axis_halves():
    # the rim of a rod rounded (a fillet face on a cylinder and a plane); the box's face x = 0 through the axis
    rod = M._CylinderSolid(O, Z, X, 5.0, 10.0)
    rim = [e._index for e in OWN._Part(rod, "").edges if e.kind != "line" and e.start[2] == e.end[2] == 10.0]
    rounded = M._SolidFillet(rod, rim, 1.0)
    whole = sum(M._SolidOut(rounded)["volumes"])
    half = M._BoxSolid((0.0, -6.0, -1.0), Z, X, 6.0, 12.0, 12.0)
    assert volume(M._SolidBoolean(rounded, half, "*")) == pytest.approx(whole / 2, rel=1e-9)


def test_two_cylinder_rounds_crossing_to_a_common_tangent_point():
    # rounds on line edges between planes are cylinders: the round of radius 2 along x (axis y = 2, z = 3) and a second
    # box's of radius 1.5 along y (axis x = 6.5, z = 3.5), their cut ending where both touch the top plane (a fork): the
    # common part x 5..10, y 0..20, z 0..5 less both slivers, their overlap at the corner added back (per height z the
    # product of the slivers' widths 2 - sqrt(4 - (z - 3)^2) and 1.5 - sqrt(2.25 - (z - 3.5)^2); in z = 5 - s^2 both roots
    # smooth, s sqrt(4 - s^2) and s sqrt(3 - s^2), Gauss-Legendre)
    box = M._BoxSolid((5.0, -5.0, 0.0), Z, X, 20.0, 30.0, 5.0)
    edges = [e._index for e in OWN._Part(box, "").edges if e.kind == "line" and e.start[0] == e.end[0] == 5 and e.start[2] == e.end[2] == 5]
    other = M._SolidFillet(box, edges, 1.5)
    t, w = np.polynomial.legendre.leggauss(64)
    s = math.sqrt(1.5) * (1 + t) / 2
    overlap = float(math.sqrt(1.5) / 2 * np.sum(w * (2 - s * np.sqrt(4 - s * s)) * (1.5 - s * np.sqrt(3 - s * s)) * 2 * s))
    common = 5 * 20 * 5 - 5 * 4 * (1 - math.pi / 4) - 20 * 2.25 * (1 - math.pi / 4) + overlap
    assert volume(M._SolidBoolean(rounded_box(), other, "*")) == pytest.approx(common, rel=1e-9)


def test_two_fillet_faces_crossing_cut_by_a_march_between_their_ends(b_spline_supports):
    # each box's rounded face a straight B-spline face, so that its round is a fillet face (not a cylinder): the round of
    # radius 2 along x (axis y = 2, z = 3) and a second box's (6 high) of radius 1.5 along y (axis x = 6.5, z = 4.5). Their
    # cut, seeded with its two ends (on the second round's side contact at z = 4.5, on the first's top contact at z = 5),
    # one piece on both exact cylinders
    a = M._ExtrudedSolid(px.QuickSketch(px.XY).Spline([(5, 0), (10, 0)]).Line((10, 20)).Line((0, 20)).Close().Face(), O, Z, X, 5)
    a = M._SolidFillet(a, [e._index for e in OWN._Part(a, "").edges if e.start[1] == e.end[1] == 0 and e.start[2] == e.end[2] == 5], 2.0)
    b = M._ExtrudedSolid(px.QuickSketch(px.XY).Move((5, -5)).Line((25, -5)).Line((25, 25)).Line((5, 25)).Spline([(5, 10), (5, -5)]).Close().Face(), O, Z, X, 6)
    b = M._SolidFillet(b, [e._index for e in OWN._Part(b, "").edges if e.start[0] == e.end[0] == 5 and e.start[2] == e.end[2] == 6], 1.5)
    fa = [k for k, f in enumerate(OWN._Part(a, "").faces) if f.kind == "fillet"]
    fb = [k for k, f in enumerate(OWN._Part(b, "").faces) if f.kind == "fillet"]
    assert len(fa) == len(fb) == 1
    ends = [(5.0, 2.0 - math.sqrt(1.75), 4.5), (6.5 - math.sqrt(2.0), 2.0, 5.0)]
    pieces = M._OwnCutPieces(a, fa[0], b, fb[0], ends, True)["pieces"]
    assert [(start, end) for _, start, end in pieces] == [(0, 1)]
    for x, y, z in pieces[0][0]:
        assert math.hypot(y - 2, z - 3) == pytest.approx(2, abs=1e-9)
        assert math.hypot(x - 6.5, z - 4.5) == pytest.approx(1.5, abs=1e-9)


def split_by_an_offset_sheet(kind):
    # the box's top edge on its straight B-spline face rounded (a fillet face) and an offset copy of the sheet x = 7.5 by
    # 0.5 across it: the offset face flat, its base's lines moved against the fillet face; the piece beyond the cut x = xc
    # holds (10 - xc) times the section 20 x 5 less the round's corner
    from planex._partbody import _OwnPart
    import planex as px
    M = px._planex
    OWN = M._px3own
    O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
    a = M._ExtrudedSolid(px.QuickSketch(px.XY).Spline([(5, 0), (10, 0)]).Line((10, 20)).Line((0, 20)).Close().Face(), O, Z, X, 5)
    edges = [e._index for e in OWN._Part(a, "").edges if e.start[1] == e.end[1] == 0 and e.start[2] == e.end[2] == 5]
    part = OWN._Part(M._SolidFillet(a, edges, 2.0), "A")
    assert kind in [f.kind for f in part.faces]
    sheet = _OwnPart(id="Cut")
    sheet.Spline([(7.5, -5.0, -5.0), (7.5, 10.0, -5.0), (7.5, 25.0, -5.0)], id="S0")
    sheet.Spline([(7.5, -5.0, 10.0), (7.5, 10.0, 10.0), (7.5, 25.0, 10.0)], id="S1")
    sheet.MultiSections(["S0", "S1"], solid=False)
    surface = sheet.shape
    cutter = OWN._OffsetFaces(surface, surface._faces, 0.5, px.Sharp, None)
    xc = cutter._faces[0].center[0]
    assert abs(abs(xc - 7.5) - 0.5) < 1e-9
    pieces = OWN._Split(part, cutter, None)
    volumes = sorted(p.mass for p in pieces)
    beyond = (10 - xc) * (100 - 4 * (1 - math.pi / 4))
    assert len(pieces) == 2 and sum(volumes) == pytest.approx(part.mass, rel=1e-9)
    assert min(abs(v - beyond) for v in volumes) <= 1e-9 * beyond


@pytest.mark.xfail(strict=True, reason="the contact search on the plane's side does not settle; the cut on the fillet face is lost")
def test_an_offset_sheet_splits_a_fillet_face_on_a_b_spline_face(b_spline_supports):
    split_by_an_offset_sheet("fillet")


def test_an_offset_sheet_splits_a_round_on_a_flat_b_spline_face():
    # the same with the flat face taken as the plane it is: the round a cylinder
    split_by_an_offset_sheet("cylinder")
