# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""Curves lying on a part's faces imprinted in planex's 2D (the face's plane or its (u, v)): Glue keeps the whole curve;
Imprinted, Split and Trim keep only what separates a face; a call that cuts nothing warns."""
import math
import warnings

import pytest

import planex as px
from planex import px3
from planex._planex import _px3

REL = 1e-12


def box():
    return px3.Box((0, 0, 0), 10, 10, 5)


def on_top(sketch_of):
    part = box()
    return part, px3.Projection(sketch_of(px.QuickSketch(px.Plane(origin=(0, 0, 5), normal=(0, 0, 1), axis=(1, 0, 0)))), part.faces.Max(px.z))


def glued_both_ways(part, curve, monkeypatch):
    _px3._PreSplitCounts()
    planex = px3.Glue([part, curve])
    counts = _px3._PreSplitCounts()
    monkeypatch.setattr(px.config, "occ_fuse_pre_split", False)
    occ = px3.Glue([part, curve])
    return planex, occ, counts


def test_a_closed_curve_on_a_flat_face_glued_splits_it_in_planex(monkeypatch):
    part, square = on_top(lambda sk: sk.Move((3, 3)).Line(4, 0).Line(0, 4).Line(-4, 0).Close())
    planex, occ, counts = glued_both_ways(part, square, monkeypatch)
    assert counts["planes"] >= 1, counts
    assert len(planex.faces) == len(occ.faces) == 7 and len(planex.solids) == 1
    assert sorted(round(f.mass, 9) for f in planex.faces if abs(f.center[2] - 5) < 1e-9) == [16.0, 84.0]
    assert planex.mass == pytest.approx(500.0, rel=REL) and px.debug.CheckShape(planex)["valid"]


def polyline(points):
    curves = px3.Part()
    curves.Polyline(points)
    return px3.Wires(curves("Polyline.1"))


def test_a_curve_running_off_a_flat_face_keeps_its_whole_length(monkeypatch):
    part, line = box(), polyline([(5, 3, 5), (5, 15, 5)])
    planex, occ, counts = glued_both_ways(part, line, monkeypatch)
    assert counts["planes"] >= 1, counts
    assert len(planex.faces) == len(occ.faces) == 6
    along = [e for e in planex.edges if all(abs(c - 5) < 1e-9 for c in (e.bounding_box[0][0], e.bounding_box[1][0], e.bounding_box[0][2]))]
    assert sum(e.mass for e in along) == pytest.approx(12.0, rel=REL)


def on_cylinder(sketch_of):
    part = px3.Cylinder((0, 0, 0), 10, 20)
    plane = px.Plane(origin=(0, -10, 10), normal=(0, -1, 0), axis=(1, 0, 0))
    return part, px3.Develop(sketch_of(px.QuickSketch(plane)), part.faces(kind="cylinder")[0])


def test_a_closed_curve_developed_on_a_cylinder_glued_splits_it_in_planex(monkeypatch):
    part, circle = on_cylinder(lambda sk: sk.Move((0, 0)).Circle(3))
    planex, occ, counts = glued_both_ways(part, circle, monkeypatch)
    assert counts["planes"] >= 1, counts
    assert len(planex.faces) == len(occ.faces) == 4 and len(planex.solids) == 1
    side = sorted(f.mass for f in planex.faces if f.kind == "cylinder")
    assert sum(side) == pytest.approx(2 * 3.141592653589793 * 10 * 20, rel=1e-9)
    assert side[0] == pytest.approx(sorted(f.mass for f in occ.faces if f.kind == "cylinder")[0], rel=1e-7)
    assert planex.mass == pytest.approx(occ.mass, rel=REL) and px.debug.CheckShape(planex)["valid"]


def square_on_top():
    return on_top(lambda sk: sk.Move((3, 3)).Line(4, 0).Line(0, 4).Line(-4, 0).Close())


def top_areas(shape):
    return sorted(round(f.mass, 9) for f in shape.faces if abs(f.center[2] - 5) < 1e-9)


def without_warnings(call):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return call()


def test_imprinted_splits_the_faces_and_keeps_one_solid():
    part, square = square_on_top()
    imprinted = without_warnings(lambda: part.Imprinted(square))
    assert len(imprinted.faces) == 7 and len(imprinted.solids) == 1 and top_areas(imprinted) == [16.0, 84.0]
    assert imprinted.mass == pytest.approx(500.0, rel=REL) and px.debug.CheckShape(imprinted)["valid"]
    function = px3.Imprint(part, square)
    assert len(function.faces) == 7 and top_areas(function) == [16.0, 84.0] and len(part.faces) == 6


def test_imprinted_keeps_only_the_stretch_that_separates_a_face():
    across = without_warnings(lambda: box().Imprinted(polyline([(5, -3, 5), (5, 13, 5)])))
    assert len(across.faces) == 7 and top_areas(across) == [50.0, 50.0]
    check = px.debug.CheckShape(across)
    assert check["valid"] and check["free_edges"] == 0
    with pytest.warns(px.PlanexWarning, match="Imprint: the curves split no face"):
        slit = box().Imprinted(polyline([(5, 3, 5), (5, 15, 5)]))
    assert len(slit.faces) == 6 and len(slit.edges) == 12


def test_imprinted_raises_for_curves_with_faces():
    with pytest.raises(ValueError, match="Imprint: the curves are edges or wires"):
        box().Imprinted(px3.Box((0, 0, 5), 1, 1, 1))


def test_split_by_curves_on_faces_gives_a_solid_with_its_faces_split_and_a_surface_s_pieces():
    part, square = square_on_top()
    solid = without_warnings(lambda: part.Split(square))
    assert len(solid) == 1 and len(solid[0].faces) == 7 and top_areas(solid[0]) == [16.0, 84.0]
    surface = px3.Faces(part.faces.Max(px.z))
    pieces = without_warnings(lambda: surface.Split(square))
    assert sorted(round(p.mass, 9) for p in pieces) == [16.0, 84.0]
    with pytest.warns(px.PlanexWarning, match="Split: the cutter separates nothing"):
        apart = part.Split(polyline([(20, 0, 0), (30, 0, 0)]))
    assert len(apart) == 1 and len(apart[0].faces) == 6


def test_trim_by_curves_on_faces_keeps_the_chosen_piece_of_a_surface():
    part, square = square_on_top()
    surface = px3.Faces(part.faces.Max(px.z))
    assert without_warnings(lambda: surface.Trim(square, keep_largest=True)).mass == pytest.approx(84.0, rel=REL)
    with pytest.warns(px.PlanexWarning, match="Trim: the cutter separates nothing"):
        assert len(part.Trim(square, keep_largest=True).faces) == 6
    with pytest.raises(ValueError, match="keep_left and keep_right need a cutter with faces"):
        surface.Trim(square, keep_left=True)


def test_a_circle_developed_on_a_cylinder_imprints_and_splits_its_side():
    part, circle = on_cylinder(lambda sk: sk.Move((0, 0)).Circle(3))
    imprinted = without_warnings(lambda: part.Imprinted(circle))
    side = sorted(f.mass for f in imprinted.faces if f.kind == "cylinder")
    assert len(imprinted.faces) == 4 and px.debug.CheckShape(imprinted)["valid"]
    assert side[0] == pytest.approx(9 * math.pi, rel=1e-9) and sum(side) == pytest.approx(400 * math.pi, rel=1e-9)
    assert imprinted.mass == pytest.approx(2000 * math.pi, rel=1e-9)
    pieces = without_warnings(lambda: px3.Faces(part.faces(kind="cylinder")).Split(circle))
    assert sorted(p.mass for p in pieces) == pytest.approx([9 * math.pi, 391 * math.pi], rel=1e-9)


def test_a_developed_outline_s_region_is_cut_out_of_its_face_in_planex():
    part, mark = on_cylinder(lambda sk: sk.Move((-3, -3)).Line(6, 0).Line(0, 6).Line(-6, 0).Close())
    side = part.faces(kind="cylinder")[0]
    _px3._PreSplitCounts()
    region = px3.Face(mark, surface=side)
    counts = _px3._PreSplitCounts()
    assert counts["pieces"] > 0 and counts["left_to_occ"] == 0, counts
    assert region.mass == pytest.approx(36.0, rel=1e-12)
    raised = px3.Pad(mark, 1, dir=px3.Normal, face=side)
    assert raised.mass == pytest.approx(36 * (1 + 1 / 20), rel=1e-9)


def test_a_closed_curve_across_a_cylinder_s_border_imprints_its_stretch_on_the_face_in_planex():
    part, circle = on_cylinder(lambda sk: sk.Move((0, 10)).Circle(3))
    _px3._PreSplitCounts()
    imprinted = without_warnings(lambda: part.Imprinted(circle))
    assert _px3._PreSplitCounts()["left_to_occ"] == 0
    side = sorted(f.mass for f in imprinted.faces if f.kind == "cylinder")
    assert len(imprinted.faces) == 4 and px.debug.CheckShape(imprinted)["valid"]
    assert side[0] == pytest.approx(4.5 * math.pi, rel=1e-9) and sum(side) == pytest.approx(400 * math.pi, rel=1e-9)
