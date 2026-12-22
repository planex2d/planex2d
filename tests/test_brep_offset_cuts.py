# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""Cuts with offset faces: a line against a B-spline face moved by d, found by the box
search in (t, U, V, mu)."""
import math

import pytest

import planex as px

M = px._planex
OWN = M._px3own


def bspline_face(name):
    shape = M._BSplineSolid(name)
    kinds = [f.kind for f in OWN._Part(shape, "B")._faces]
    return shape, kinds.index("bspline")


def test_a_line_crosses_a_moved_flat_face_at_its_distance():
    shape, face = bspline_face("flat")
    crossings, settled = M._OffsetLineCrossings(shape, face, 0.3, (0.5, 0.4, -2.0), (0.5, 0.4, 3.0))
    assert settled and len(crossings) == 1
    t, on_line, on_surface = crossings[0]
    assert math.dist(on_line, on_surface) < 1e-12
    assert abs(on_line[2] - 1.0) == pytest.approx(0.3, abs=1e-12)


def test_a_radial_line_crosses_a_moved_quarter_cylinder_at_its_radius():
    shape, face = bspline_face("quarter")
    c = math.cos(math.radians(40.0)), math.sin(math.radians(40.0))
    crossings, settled = M._OffsetLineCrossings(shape, face, 0.25, (0.0, 0.0, 0.5), (3.0 * c[0], 3.0 * c[1], 0.5))
    assert settled and len(crossings) == 1
    t, on_line, on_surface = crossings[0]
    assert math.dist(on_line, on_surface) < 1e-12
    assert abs(math.hypot(on_line[0], on_line[1]) - 1.0) == pytest.approx(0.25, abs=1e-12)


def moved_panel():
    from planex._partbody import _OwnPart
    panel = _OwnPart(id="Side")
    panel.Spline([(0.0, 900.0, 200.0), (0.0, 950.0, 500.0), (0.0, 900.0, 900.0)], id="S0")
    panel.Spline([(1000.0, 900.0, 200.0), (1000.0, 960.0, 500.0), (1000.0, 905.0, 900.0)], id="S1")
    panel.MultiSections(["S0", "S1"], solid=False)
    sheet = panel.shape
    return OWN._OffsetFaces(sheet, sheet._faces, 4.0, px.Sharp, None)


def test_an_offset_copy_of_a_lofted_face_splits_by_a_lofted_sheet():
    # the cutter a B-spline sheet across the moved panel: its lines against the offset face, the box search with mu
    from planex._partbody import _OwnPart
    moved = moved_panel()
    cutter = _OwnPart(id="Cut")
    cutter.Spline([(500.0, 800.0, 100.0), (530.0, 800.0, 500.0), (500.0, 800.0, 1000.0)], id="C0")
    cutter.Spline([(500.0, 1100.0, 100.0), (530.0, 1100.0, 500.0), (500.0, 1100.0, 1000.0)], id="C1")
    cutter.MultiSections(["C0", "C1"], solid=False)
    pieces = OWN._Split(moved, cutter.shape, None)
    areas = sorted(sum(f.mass for f in p._faces) for p in pieces)
    assert len(pieces) == 2 and sum(areas) == pytest.approx(moved._faces[0].mass, rel=1e-9)
    assert 0.4 < areas[0] / sum(areas) < 0.6


def test_an_offset_copy_of_a_lofted_face_splits_by_a_box():
    # the box's face x = 500 across the moved panel: the plane as its exact B-spline form, the offset face the other
    moved = moved_panel()
    box = M._BoxSolid((500.0, 800.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 1000.0, 300.0, 1100.0)
    pieces = OWN._Split(moved, OWN._Part(box, "Box"), None)
    areas = sorted(sum(f.mass for f in p._faces) for p in pieces)
    assert len(pieces) == 2 and sum(areas) == pytest.approx(moved._faces[0].mass, rel=1e-9)
    assert 0.45 < areas[0] / sum(areas) < 0.55


def test_an_offset_copy_of_a_lofted_face_splits_by_a_cylinder():
    # a hole's worth: the cylinder's face as rational quadratic arcs round, straight along, against the offset face
    moved = moved_panel()
    cylinder = M._CylinderSolid((300.0, 800.0, 550.0), (0.0, 1.0, 0.0), (1.0, 0.0, 0.0), 150.0, 300.0)
    pieces = OWN._Split(moved, OWN._Part(cylinder, "Cyl"), None)
    areas = sorted(sum(f.mass for f in p._faces) for p in pieces)
    assert len(pieces) == 2 and sum(areas) == pytest.approx(moved._faces[0].mass, rel=1e-9)
    assert math.pi * 150.0**2 < areas[0] < 1.1 * math.pi * 150.0**2


def lofted(id, a, b):
    from planex._partbody import _OwnPart
    p = _OwnPart(id=id)
    p.Spline(a, id="S0")
    p.Spline(b, id="S1")
    p.MultiSections(["S0", "S1"], solid=False)
    return p.shape


def test_two_offset_faces_cut_along_their_moved_line():
    # two flat lofted squares, each moved along its normal: the plane z = 0 by 2, the plane x = 5 by 1; their cut the line
    # x = 5 +- 1, z = +-2 from y = 0 to 10 (the first one's borders)
    a = lofted("A", [(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (10.0, 0.0, 0.0)], [(0.0, 10.0, 0.0), (5.0, 10.0, 0.0), (10.0, 10.0, 0.0)])
    b = lofted("B", [(5.0, -1.0, -5.0), (5.0, 5.0, -5.0), (5.0, 11.0, -5.0)], [(5.0, -1.0, 5.0), (5.0, 5.0, 5.0), (5.0, 11.0, 5.0)])
    ma = OWN._OffsetFaces(a, a._faces, 2.0, px.Sharp, None)
    mb = OWN._OffsetFaces(b, b._faces, 1.0, px.Sharp, None)
    cut = M._OwnCuts(ma._shape, mb._shape)
    assert cut["refused"] is None and len(cut["edges"]) >= 1
    points = [p for e in cut["edges"] for p in e[2]]
    x, z = points[0][0], points[0][2]
    assert abs(abs(x - 5.0) - 1.0) < 1e-9 and abs(abs(z) - 2.0) < 1e-9
    for p in points:
        assert abs(p[0] - x) < 1e-9 and abs(p[2] - z) < 1e-9 and -1e-9 <= p[1] <= 10.0 + 1e-9
    assert sorted(round(p[1], 9) for p in cut["points"]) == [0.0, 10.0]


def test_an_offset_copy_of_a_lofted_face_splits_by_an_offset_lofted_sheet():
    # both faces moved: the panel by 4, the cutter sheet by 3
    moved = moved_panel()
    c = lofted("Cut", [(500.0, 800.0, 100.0), (530.0, 800.0, 500.0), (500.0, 800.0, 1000.0)], [(500.0, 1100.0, 100.0), (530.0, 1100.0, 500.0), (500.0, 1100.0, 1000.0)])
    cutter = OWN._OffsetFaces(c, c._faces, 3.0, px.Sharp, None)
    pieces = OWN._Split(moved, cutter, None)
    areas = sorted(sum(f.mass for f in p._faces) for p in pieces)
    assert len(pieces) == 2 and sum(areas) == pytest.approx(moved._faces[0].mass, rel=1e-9)
    assert 0.4 < areas[0] / sum(areas) < 0.6


def thick_panel():
    from planex._partbody import _OwnPart
    p = _OwnPart(id="Side")
    p.Spline([(0.0, 900.0, 200.0), (0.0, 950.0, 500.0), (0.0, 900.0, 900.0)], id="S0")
    p.Spline([(1000.0, 900.0, 200.0), (1000.0, 960.0, 500.0), (1000.0, 905.0, 900.0)], id="S1")
    p.MultiSections(["S0", "S1"], solid=False)
    return OWN._ThickSurface(p.shape, 2.0, 2.0, px.Sharp, None)


def test_a_thick_panel_splits_by_a_box_through_its_side_faces():
    # the box's face x = 500 cuts both skins (offset faces) and the two side faces along the
    # panel's z borders (the side face the other face, (t, x, w, mu))
    thick = thick_panel()
    box = M._BoxSolid((500.0, 800.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 1000.0, 300.0, 1100.0)
    pieces = OWN._Split(thick, OWN._Part(box, "Box"), None)
    volumes = sorted(p.mass for p in pieces)
    assert len(pieces) == 2 and sum(volumes) == pytest.approx(thick.mass, rel=1e-9)
    assert 0.45 < volumes[0] / sum(volumes) < 0.55


def test_a_thick_panel_splits_by_a_lofted_sheet_through_its_side_faces():
    thick = thick_panel()
    c = lofted("Cut", [(500.0, 800.0, 100.0), (530.0, 800.0, 500.0), (500.0, 800.0, 1000.0)], [(500.0, 1100.0, 100.0), (530.0, 1100.0, 500.0), (500.0, 1100.0, 1000.0)])
    pieces = OWN._Split(thick, c, None)
    volumes = sorted(p.mass for p in pieces)
    assert len(pieces) == 2 and sum(volumes) == pytest.approx(thick.mass, rel=1e-9)
    assert 0.4 < volumes[0] / sum(volumes) < 0.6


def test_a_thick_plate_splits_by_an_offset_sheet_through_its_side_faces():
    # a flat square thickened by 2 to each side, an offset copy (by 1) of the sheet x = 5 across it: the moved sheet cuts
    # both skins (two offset faces) and the side faces along y = 0 and y = 10 (an offset face against a side face, the
    # offset face flat); the pieces 6 x 10 x 4 and 4 x 10 x 4
    a = lofted("P", [(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (10.0, 0.0, 0.0)], [(0.0, 10.0, 0.0), (5.0, 10.0, 0.0), (10.0, 10.0, 0.0)])
    thick = OWN._ThickSurface(a, 2.0, 2.0, px.Sharp, None)
    c = lofted("Cut", [(5.0, -1.0, -5.0), (5.0, 5.0, -5.0), (5.0, 11.0, -5.0)], [(5.0, -1.0, 5.0), (5.0, 5.0, 5.0), (5.0, 11.0, 5.0)])
    cutter = OWN._OffsetFaces(c, c._faces, 1.0, px.Sharp, None)
    pieces = OWN._Split(thick, cutter, None)
    volumes = sorted(p.mass for p in pieces)
    assert len(pieces) == 2
    assert volumes[0] == pytest.approx(160.0, rel=1e-9) and volumes[1] == pytest.approx(240.0, rel=1e-9)


def test_a_sheet_of_two_faces_meeting_tangentially_thickens():
    # two lofted faces joined along their common edge: flat, 200 to the last bits; curved (each linear along y), as the one
    # loft over both; their side faces bounded by their lines' hulls, so the far ones are not cut against each other
    flat = OWN._Join([lofted("A", [(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (10.0, 0.0, 0.0)], [(0.0, 10.0, 0.0), (5.0, 10.0, 0.0), (10.0, 10.0, 0.0)]),
                      lofted("B", [(0.0, 10.0, 0.0), (5.0, 10.0, 0.0), (10.0, 10.0, 0.0)], [(0.0, 20.0, 0.0), (5.0, 20.0, 0.0), (10.0, 20.0, 0.0)])], None, None)
    assert OWN._ThickSurface(flat, 1.0, 0.0, px.Sharp, None).mass == pytest.approx(200.0, rel=1e-12)
    curve = lambda y: [(0.0, y, 0.0), (5.0, y, 2.0), (10.0, y, 0.0)]
    two = OWN._Join([lofted("A", curve(0.0), curve(10.0)), lofted("B", curve(10.0), curve(20.0))], None, None)
    one = lofted("C", curve(0.0), curve(20.0))
    assert OWN._ThickSurface(two, 1.0, 0.0, px.Sharp, None).mass == pytest.approx(OWN._ThickSurface(one, 1.0, 0.0, px.Sharp, None).mass, rel=1e-9)


def test_a_rational_lofted_face_thickens_as_on_occ():
    # a loft of quarter circles (a rational face): the slab proof by its homogeneous nets (the quotient rule's bounds); the
    # volume px3 on OCC's ThickSurface of the same surface
    from planex import px3occ
    arc = lambda z, r: px.Wire([px.Arc((r, 0), (0, r), (0, 0), plane=px.Plane(px.XY, (0, 0, z)))])
    sheet = OWN._MultiSections([arc(0, 5), arc(10, 4), arc(20, 5)], [None] * 3, [], False, "auto", None, None, None)
    assert [f.kind for f in sheet._faces] == ["bspline"]
    ours = OWN._ThickSurface(sheet, 0.5, 0.0, px.Sharp, None)
    theirs = px3occ.ThickSurface(px3occ.FromOCC(M._SolidOcc(sheet._shape)), 0.5)
    assert ours.mass == pytest.approx(theirs.mass, rel=1e-6)


def test_a_closed_lofted_face_thickens_as_on_occ():
    # a loft of three periodic splines through hexagons' corners (a closed face, smooth across its seam): the slab proof's
    # cells wrap across the seam; the volume px3 on OCC's ThickSurface of the same surface. A seam with a crease (the
    # spline through the corners back to its start) stays refused
    import math
    from planex import px3occ

    def ring(z, r, periodic):
        points = [(r * math.cos(2 * math.pi * k / 6), r * math.sin(2 * math.pi * k / 6)) for k in range(6 if periodic else 7)]
        return px.Spline(points, periodic=periodic, plane=px.Plane(px.XY, (0, 0, z)))
    sheet = OWN._MultiSections([ring(0, 5, True), ring(10, 4, True), ring(20, 5, True)], [None] * 3, [], False, "auto", None, None, None)
    assert [f.kind for f in sheet._faces] == ["bspline"]
    ours = OWN._ThickSurface(sheet, 0.5, 0.0, px.Sharp, None)
    theirs = px3occ.ThickSurface(px3occ.FromOCC(M._SolidOcc(sheet._shape)), 0.5)
    assert ours.mass == pytest.approx(theirs.mass, rel=1e-6)
    creased = OWN._MultiSections([ring(0, 5, False), ring(10, 4, False), ring(20, 5, False)], [None] * 3, [], False, "auto", None, None, None)
    with pytest.raises(ValueError, match="that it does not run into itself is not proven"):
        OWN._ThickSurface(creased, 0.5, 0.0, px.Sharp, None)
