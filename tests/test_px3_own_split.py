# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's Split, Trim and Imprint on the own kernel: solids with cavities, and curves lying on faces, against px3 on OCC and exact areas and volumes."""
import math
import warnings

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3, px3occ

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
REL = 1e-13


def box(corner, size, scope):
    return OWN._Part(M._BoxSolid(tuple(float(c) for c in corner), Z, X, *(float(s) for s in size)), scope)


def ball(centre, r, scope):
    return OWN._Part(M._SphereSolid(tuple(float(c) for c in centre), Z, X, float(r)), scope)


def cylinder(base, r, h, scope):
    return OWN._Part(M._CylinderSolid(tuple(float(c) for c in base), Z, X, float(r), float(h)), scope)


def cut_out(part, tool):
    return OWN._Subtract([part, tool], True, None)


def level(z):
    return px.Plane(px.XY, (0, 0, z))


def hollow():
    return cut_out(box((-2, -2, -2), (4, 4, 4), "b"), box((-1, -1, -1), (2, 2, 2), "c"))


def shells(part):
    return M._SolidOut(part._shape)["counts"][3]


def checked(pieces):
    for p in pieces:
        assert M._SolidOut(p._shape)["problems"] == []
        assert len(p.solids) == 1
    return pieces


def without_warnings(call):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return call()


def test_a_plane_through_a_cavity_opens_it():
    pieces = checked(without_warnings(lambda: hollow().Split(level(0), id="s")))
    assert [p.mass for p in pieces] == pytest.approx([28.0, 28.0], rel=REL)
    assert [shells(p) for p in pieces] == [1, 1]
    occ = px3occ.Subtract([px3occ.Box((-2, -2, -2), 4, 4, 4), px3occ.Box((-1, -1, -1), 2, 2, 2)]).Split(level(0))
    assert [(len(p.faces), len(p.edges), len(p.vertices)) for p in pieces] == [(len(p.faces), len(p.edges), len(p.vertices)) for p in occ]


def test_a_plane_past_a_cavity_leaves_it_in_the_piece_around_it():
    pieces = checked(without_warnings(lambda: hollow().Split(level(1.5))))
    assert [p.mass for p in pieces] == pytest.approx([48.0, 8.0], rel=REL)
    assert [shells(p) for p in pieces] == [2, 1]
    assert hollow().Trim(level(1.5), keep_left=True).mass == pytest.approx(8.0, rel=REL)
    kept = hollow().Trim(level(1.5), keep_right=True)
    assert kept.mass == pytest.approx(48.0, rel=REL) and shells(kept) == 2


def test_two_cavities_one_cut_and_one_not():
    part = cut_out(box((0, 0, 0), (4, 4, 10), "b"), box((1, 1, 1), (2, 2, 2), "low"))
    part = cut_out(part, box((1, 1, 5), (2, 2, 3), "high"))
    pieces = checked(without_warnings(lambda: part.Split(level(6))))
    assert [p.mass for p in pieces] == pytest.approx([16.0 * 6 - 8 - 4, 16.0 * 4 - 8], rel=REL)
    assert [shells(p) for p in pieces] == [2, 1]


def test_a_cavity_whose_wall_lies_on_the_cutting_plane():
    pieces = checked(without_warnings(lambda: hollow().Split(level(1))))
    assert [p.mass for p in pieces] == pytest.approx([64.0 - 16 - 8, 16.0], rel=REL)
    assert [len(p.faces) for p in pieces] == [11, 6]


def test_a_round_cavity_that_touches_the_cutting_plane_stays_whole():
    part = cut_out(box((-2, -2, -2), (4, 4, 4), "b"), ball(O, 1, "c"))
    pieces = checked(without_warnings(lambda: part.Split(level(1))))
    assert [p.mass for p in pieces] == pytest.approx([48 - 4 * math.pi / 3, 16.0], rel=1e-12)
    assert [shells(p) for p in pieces] == [2, 1]


def test_a_hollow_body_split_into_three_by_two_planes_keeps_its_volume():
    low, rest = checked(hollow().Split(level(-0.5)))
    middle, high = checked(rest.Split(level(1.25)))
    assert low.mass + middle.mass + high.mass == pytest.approx(56.0, rel=REL)
    assert middle.mass == pytest.approx(16 * 1.75 - 4 * 1.5, rel=REL)


def test_a_cutter_that_meets_the_cavity_s_wall_only():
    # the ball bulges into the material from inside the cavity: a cap of height 0.4 and radius 0.8 over the cavity's top wall
    cap = math.pi * 0.16 * (2.4 - 0.4) / 3
    pieces = checked(without_warnings(lambda: hollow().Split(ball((0, 0, 0.6), 0.8, "k"))))
    assert sorted(p.mass for p in pieces) == pytest.approx([cap, 56 - cap], rel=1e-9)
    assert sorted(shells(p) for p in pieces) == [1, 2]


def test_two_solids_each_with_its_own_cavity():
    left, right = hollow(), hollow().Translated((10, 0, 0))
    pieces = checked(without_warnings(lambda: OWN._Compound([left, right], None, "").Split(level(1.5))))
    assert sorted(p.mass for p in pieces) == pytest.approx([8.0, 8.0, 48.0, 48.0], rel=REL)
    assert sorted(shells(p) for p in pieces) == [1, 1, 2, 2]


@pytest.mark.parametrize("surface", [False, True])
def test_a_cutter_closed_inside_the_material_gives_the_solid_in_it_and_the_rest_around(surface):
    block, cutter = box((-2, -2, -2), (4, 4, 4), "b"), ball(O, 1, "k")
    cutter = cutter.faces[0] if surface else cutter
    inside = 4 * math.pi / 3
    pieces = checked(without_warnings(lambda: block.Split(cutter)))
    assert [p.mass for p in pieces] == pytest.approx([64 - inside, inside], rel=1e-12)
    assert [shells(p) for p in pieces] == [2, 1]
    occ_cutter = px3occ.Sphere(O, 1)
    occ = px3occ.Box((-2, -2, -2), 4, 4, 4).Split(px3occ.Faces(occ_cutter.faces) if surface else occ_cutter)
    assert [p.mass for p in pieces] == pytest.approx([p.mass for p in occ], rel=1e-9)
    assert block.Trim(cutter, keep_left=True).mass == pytest.approx(64 - inside, rel=1e-12)
    assert block.Trim(cutter, keep_right=True).mass == pytest.approx(inside, rel=1e-12)
    assert block.Trim(cutter, keep_largest=True).mass == pytest.approx(64 - inside, rel=1e-12)


def test_a_closed_cutter_beside_a_cavity_and_one_around_it():
    part = cut_out(box((0, 0, 0), (10, 4, 4), "b"), box((1, 1, 1), (2, 2, 2), "c"))
    beside = checked(without_warnings(lambda: part.Split(ball((7, 2, 2), 1, "k"))))
    assert sorted(p.mass for p in beside) == pytest.approx([4 * math.pi / 3, 160 - 8 - 4 * math.pi / 3], rel=1e-12)
    assert sorted(shells(p) for p in beside) == [1, 3]
    around = checked(without_warnings(lambda: part.Split(box((0.5, 0.5, 0.5), (3, 3, 3), "k"))))
    assert sorted(p.mass for p in around) == pytest.approx([27 - 8, 160 - 27], rel=1e-12)
    assert [shells(p) for p in around] == [2, 2]


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def plain(view):
    return view.id.split(".", 2)[2]


def on_top(sketch_of, kernel=OWN):
    part = box((0, 0, 0), (10, 10, 5), "b") if kernel is OWN else px3occ.Box((0, 0, 0), 10, 10, 5, id="b")
    curve = sketch_of(px.QuickSketch(px.Plane(origin=(0, 0, 5), normal=(0, 0, 1), axis=(1, 0, 0))))
    return part, px3.Projection(curve, part.faces.Max(px.z)[0], id="P")


def square(sk):
    return sk.Move((3, 3)).Line(4, 0).Line(0, 4).Line(-4, 0).Close()


def top_areas(shape):
    return sorted(f.mass for f in shape.faces if abs(f.center[2] - 5) < 1e-9)


def line(*points):
    return OWN._PolylineCurve([tuple(float(c) for c in p) for p in points], False, {}, "L")


def test_a_square_on_a_flat_face_imprints_as_px3occ_s():
    part, curve = on_top(square)
    ours = without_warnings(lambda: part.Imprinted(curve, id="I"))
    occ_part, occ_curve = on_top(square, px3occ)
    theirs = occ_part.Imprinted(occ_curve, id="I")
    assert problems(ours) == [] and len(ours.solids) == 1 and top_areas(ours) == pytest.approx([16.0, 84.0], rel=1e-14)
    assert ours.mass == pytest.approx(500.0, rel=REL) and len(part.faces) == 6
    for kind in ("faces", "edges", "vertices"):
        assert sorted(map(plain, getattr(ours, kind))) == sorted(map(plain, getattr(theirs, kind)))


def test_imprinted_keeps_only_the_stretch_that_separates_a_face():
    block = box((0, 0, 0), (10, 10, 5), "b")
    across = without_warnings(lambda: block.Imprinted(line((5, -3, 5), (5, 13, 5))))
    assert problems(across) == [] and top_areas(across) == pytest.approx([50.0, 50.0], rel=1e-14)
    with pytest.warns(px.PlanexWarning, match="Imprint: the curves split no face"):
        slit = block.Imprinted(line((5, 3, 5), (5, 15, 5)))
    assert (len(slit.faces), len(slit.edges)) == (6, 12)


def test_a_curve_along_an_edge_leaves_nothing():
    block = box((0, 0, 0), (10, 10, 5), "b")
    with pytest.warns(px.PlanexWarning, match="Imprint: the curves split no face"):
        same = block.Imprinted(line((2, 0, 5), (12, 0, 5)))
    assert (len(same.faces), len(same.edges), len(same.vertices)) == (6, 12, 8) and problems(same) == []


def test_a_curve_off_the_face_is_told_by_name_and_changes_nothing():
    block = box((0, 0, 0), (10, 10, 5), "b")
    with pytest.warns(px.PlanexWarning) as told:
        same = block.Imprinted(line((5, -3, 5.001), (5, 13, 5.001)))
    texts = [str(w.message) for w in told]
    assert any("Imprint: the curve L" in t and "lies on no face of the part" in t for t in texts)
    assert any("Imprint: the curves split no face" in t for t in texts)
    assert (len(same.faces), len(same.edges)) == (6, 12) and same.mass == pytest.approx(500.0, rel=REL)
    with pytest.raises(ValueError, match="Imprint: the curves are edges or wires"):
        block.Imprinted(box((0, 0, 5), (1, 1, 1), "x"))


def test_split_by_curves_gives_a_solid_with_its_faces_split_and_a_surface_s_pieces():
    part, curve = on_top(square)
    solid = without_warnings(lambda: part.Split(curve))
    assert len(solid) == 1 and top_areas(solid[0]) == pytest.approx([16.0, 84.0], rel=1e-14)
    surface = px3.Faces(part.faces.Max(px.z))
    pieces = without_warnings(lambda: surface.Split(curve))
    assert sorted(p.mass for p in pieces) == pytest.approx([16.0, 84.0], rel=1e-14)
    assert without_warnings(lambda: surface.Trim(curve, keep_largest=True)).mass == pytest.approx(84.0, rel=1e-14)
    with pytest.warns(px.PlanexWarning, match="Split: the cutter separates nothing"):
        same = part.Split(line((20, 0, 0), (30, 0, 0)))
    assert len(same) == 1 and len(same[0].faces) == 6
    with pytest.warns(px.PlanexWarning, match="Trim: the cutter separates nothing"):
        assert len(part.Trim(curve, keep_largest=True).faces) == 6
    with pytest.raises(ValueError, match="keep_left and keep_right need a cutter with faces"):
        surface.Trim(curve, keep_left=True)


# facing: the direction the label is seen from; the can's seam lies at +x
@pytest.mark.parametrize("facing", [(0, -1, 0), (1, 0, 0), (-1, 0, 0)])
@pytest.mark.parametrize("at, area", [(10, 9 * math.pi), (20, 4.5 * math.pi)])
def test_a_label_developed_on_a_can(facing, at, area):
    can = cylinder(O, 10, 20, "can")
    plane = px.Plane(origin=(10 * facing[0], 10 * facing[1], at), normal=facing, axis=(-facing[1], facing[0], 0))
    label = px3.Develop(px.QuickSketch(plane).Move((0, 0)).Circle(3), can.faces(kind="cylinder")[0])
    ours = without_warnings(lambda: can.Imprinted(label))
    side = sorted(f.mass for f in ours.faces if f.kind == "cylinder")
    assert problems(ours) == [] and ours.mass == pytest.approx(2000 * math.pi, rel=REL)
    assert sum(side[:-1]) == pytest.approx(area, rel=1e-13) and sum(side) == pytest.approx(400 * math.pi, rel=1e-13)
    assert len(side) == (3 if facing == (1, 0, 0) else 2)


def test_a_line_wound_twice_round_a_can():
    can = cylinder(O, 10, 20, "can")
    plane = px.Plane(origin=(0, -10, 0), normal=(0, -1, 0), axis=(1, 0, 0))
    wound = px3.Develop(px.QuickSketch(plane).Move((-1, 0)).Line(40 * math.pi, 20), can.faces(kind="cylinder")[0])
    ours = without_warnings(lambda: can.Imprinted(wound))
    side = [f.mass for f in ours.faces if f.kind == "cylinder"]
    assert problems(ours) == [] and len(side) == 4 and sum(side) == pytest.approx(400 * math.pi, rel=1e-13)


@pytest.mark.parametrize("facing", [(0, -1), (1, 0), (-1, 0)])
def test_a_label_developed_on_a_cone(facing):
    cone = OWN._Part(M._ConeSolid(O, Z, X, 10.0, 4.0, 12.0), "cone")
    plane = px.Plane(origin=(7 * facing[0], 7 * facing[1], 6), normal=(*facing, 0), axis=(-facing[1], facing[0], 0))
    label = px3.Develop(px.QuickSketch(plane).Move((0, 0)).Circle(2), cone.faces(kind="cone")[0])
    ours = without_warnings(lambda: cone.Imprinted(label))
    side = sorted(f.mass for f in ours.faces if f.kind == "cone")
    assert problems(ours) == [] and sum(side[:-1]) == pytest.approx(4 * math.pi, rel=1e-12)
    assert sum(side) == pytest.approx(math.pi * 14 * math.hypot(6, 12), rel=1e-12)


@pytest.mark.parametrize("tilt", [0, 35])
def test_a_circle_in_space_on_a_ball(tilt):
    globe = ball(O, 5, "globe")
    n = (math.sin(math.radians(tilt)), 0.0, math.cos(math.radians(tilt)))
    circle = px.Circle((0, 0), 4, plane=px.Plane(origin=tuple(3 * c for c in n), normal=n, axis=(0, 1, 0)))
    ours = without_warnings(lambda: globe.Imprinted(circle))
    areas = sorted(f.mass for f in ours.faces)
    assert problems(ours) == [] and sum(areas) == pytest.approx(100 * math.pi, rel=1e-9)
    assert min(sum(areas[:-1]), areas[-1]) == pytest.approx(20 * math.pi, rel=1e-13 if tilt == 0 else 1e-8)


def loft():
    rings = [px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z))).Face() for r, z in ((8, 0), (5, 10), (9, 20))]
    made = OWN._Loft(rings, "auto", False, [None, None], [])
    return px3.Faces([f for f in made.faces if f.kind != "plane"])


def test_a_circle_projected_on_a_loft_splits_its_surface():
    skin = loft()
    whole = sum(f.mass for f in skin.faces)
    at = px.QuickSketch(px.Plane(origin=(0, -20, 10), normal=(0, -1, 0), axis=(1, 0, 0))).Move((0, 0)).Circle(2)
    face = min(skin.faces, key=lambda f: f.center[1])
    curve = px3.Projection(at, face)
    pieces = without_warnings(lambda: skin.Split(curve))
    assert len(pieces) == 2 and sum(p.mass for p in pieces) == pytest.approx(whole, rel=1e-10)
    assert all(problems(p) == [] for p in pieces)
    # the same hole cut by the cylinder through the circle
    rod = OWN._Part(M._CylinderSolid((0.0, -20.0, 10.0), (0.0, 1.0, 0.0), X, 2.0, 20.0), "rod")
    cut = skin.Split(px3.Faces(rod.faces(kind="cylinder")))
    assert min(p.mass for p in pieces) == pytest.approx(min(p.mass for p in cut), rel=1e-10)
    assert sorted(len(p.edges) for p in pieces) == sorted(len(p.edges) for p in cut) == [4, 7]


def test_a_free_spline_in_a_flat_face_splits_it():
    from planex._partbody import _OwnPart
    block = box((0, 0, 0), (10, 10, 5), "b")
    points = [(-1.0, 4.0, 5.0), (3.0, 6.0, 5.0), (7.0, 3.0, 5.0), (11.0, 5.0, 5.0)]
    made = _OwnPart(id="P")
    made.Spline(points)
    curve = made._curves.items["Spline.1"]
    flat = without_warnings(lambda: block.Imprinted(curve))
    assert problems(flat) == [] and len(top_areas(flat)) == 2 and sum(top_areas(flat)) == pytest.approx(100.0, rel=1e-13)
    assert len(flat.edges) == 12 + 3


def test_a_circle_through_the_poles_of_a_ball_halves_it():
    globe = ball(O, 5, "globe")
    n = (math.sin(0.7), -math.cos(0.7), 0.0)
    ours = without_warnings(lambda: globe.Imprinted(px.Circle((0, 0), 5, plane=px.Plane(origin=O, normal=n, axis=(math.cos(0.7), math.sin(0.7), 0.0)))))
    assert problems(ours) == [] and sum(f.mass for f in ours.faces) == pytest.approx(100 * math.pi, rel=1e-12)
    half = sum(f.mass for f in ours.faces if f.center[0] * n[0] + f.center[1] * n[1] > 0)
    assert half == pytest.approx(50 * math.pi, rel=1e-12)


def test_a_small_circle_through_a_pole_is_refused_with_its_reason():
    globe = ball(O, 5, "globe")
    n = (math.sin(0.5), 0.0, math.cos(0.5))
    d = 5 * math.cos(0.5)
    circle = px.Circle((0, 0), 5 * math.sin(0.5), plane=px.Plane(origin=tuple(d * c for c in n), normal=n, axis=(0, 1, 0)))
    with pytest.raises(ValueError, match="Imprint: the curve .* lies in face .* but is not drawn on it yet"):
        globe.Imprinted(circle)


def test_a_thread_s_crest_takes_a_line_across_its_turns():
    # the side of a can between two lines wound twice round: one face wider than a turn in its (u, v)
    can = cylinder(O, 10, 20, "can")
    plane = px.Plane(origin=(0, -10, 0), normal=(0, -1, 0), axis=(1, 0, 0))
    side = can.faces(kind="cylinder")[0]
    wound = [px3.Develop(px.QuickSketch(plane).Move((-1, z)).Line(44 * math.pi, 22), side) for z in (-1, 3)]
    split = can.Imprinted(wound[0]).Imprinted(wound[1])
    upright = px3.Develop(px.QuickSketch(plane).Move((3, -1)).Line(0, 22), side)
    ours = without_warnings(lambda: split.Imprinted(upright))
    assert problems(ours) == [] and len(ours.faces) > len(split.faces)
    assert sum(f.mass for f in ours.faces if f.kind == "cylinder") == pytest.approx(400 * math.pi, rel=1e-13)
