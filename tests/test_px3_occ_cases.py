# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's operations that run on OpenCASCADE, on the arrangements where its results went wrong (faces of two parts on one
cylinder or one plane, tangent cylinders, a profile on a part's edge): each result has the exact volume of its
primitives, is a valid solid, keeps the names of the parts and leaves the parts as they were. Then flat faces with the
faults of drawings read from elsewhere (zero-length edges, arcs past a full turn, a short edge next to a wide vertex
tolerance; written by OpenCASCADE's own builder): planex takes them in 2D, exactly."""
import math
import re
import warnings
from pathlib import Path

import pytest

import planex as px
from planex import px3

DATA = Path(__file__).parent / "data" / "flat_faults"
# OCC's Boolean results with the faces on one surface still apart (px3's own merge them)
APART = Path(__file__).parent / "data" / "merge_faces"
REL = 1e-12


def xy_at(z):
    return px.Plane(origin=(0, 0, z), normal=(0, 0, 1), axis=(1, 0, 0))


def disc(c, r, plane):
    return px.QuickSketch(plane).Circle(c, r).Face()


def tangent_quad(c1, r1, c2, r2, plane):
    """the quad between the outer tangents of two circles"""
    dx, dy = c2[0] - c1[0], c2[1] - c1[1]
    d = math.hypot(dx, dy)
    ux, uy, s = dx / d, dy / d, (r1 - r2) / d
    c = math.sqrt(1 - s * s)
    sides = []
    for sign in (1, -1):
        nx, ny = s * ux - sign * c * uy, s * uy + sign * c * ux
        sides.append(((c1[0] + r1 * nx, c1[1] + r1 * ny), (c2[0] + r2 * nx, c2[1] + r2 * ny)))
    return px.Face([px.FromPolyline([sides[0][0], sides[0][1], sides[1][1], sides[1][0]], closed=True, plane=plane)])


def hull(c1, r1, c2, r2, plane):
    return tangent_quad(c1, r1, c2, r2, plane) + disc(c1, r1, plane) + disc(c2, r2, plane)


def hull_end_and_boss():
    """a link's web (the hull of r 45 and r 35, 24 thick, a pad and two cylinders united) and a boss of r 35 on its small
    end's own cylinder, reaching past both faces"""
    h, plane, boss = 24.0, xy_at(0), math.pi * 35**2
    web = px3.Pad(tangent_quad((0, 0), 45, (250, 0), 35, plane), h) + px3.Cylinder((0, 0, 0), 45, h)
    web = web + px3.Cylinder((250, 0, 0), 35, h)
    area = hull((0, 0), 45, (250, 0), 35, plane).mass
    return web, px3.Cylinder((250, 0, -6), 35, 42), {"+": area * h + boss * 18, "*": boss * h, "-": area * h - boss * h,
                                                     "r-": boss * 18}


def wishbone_and_ball_boss():
    """a wishbone plate (30 thick: two hulls of r 34 at the ball joint and r 28 at the eyes, a web, rounded and holed)
    and a boss of r 34 on the outline's arcs at the ball joint, reaching past both faces"""
    plane, ball, boss = xy_at(-15), (320.0, 0.0), math.pi * 34**2
    legs = hull(ball, 34, (0, 170), 28, plane) + hull(ball, 34, (0, -170), 28, plane)
    web = px.Face([px.FromPolyline([(140, -70), (300, 0), (140, 70)], closed=True, plane=plane)])
    face = (legs + web).Face()
    face.Fillet([v for v in face.vertices if 100 < v.x < 310 and abs(v.y) < 120], 10)
    planform = face - disc((205, 0), 25, plane)
    plate = px3.Pad(planform, 30)
    return plate, px3.Cylinder((ball[0], ball[1], -22), 34, 44), {
        "+": planform.mass * 30 + boss * 14, "*": boss * 30, "-": planform.mass * 30 - boss * 30, "r-": boss * 14}


def boxes_side_by_side():
    return px3.Box((0, 0, 0), 10, 10, 10), px3.Box((10, 0, 0), 10, 10, 10), {"+": 2000, "*": 0, "-": 1000, "r-": 1000}


def a_box_on_a_box():
    return px3.Box((0, 0, 0), 10, 10, 10), px3.Box((5, 5, 10), 10, 10, 5), {"+": 1500, "*": 0, "-": 1000, "r-": 500}


def a_cylinder_tangent_inside_another():
    return px3.Cylinder((0, 0, 0), 5, 10), px3.Cylinder((2, 0, 0), 3, 10), {
        "+": 250 * math.pi, "*": 90 * math.pi, "-": 160 * math.pi, "r-": 0}


def cylinders_touching():
    return px3.Cylinder((0, 0, 0), 5, 10), px3.Cylinder((10, 0, 0), 5, 10), {
        "+": 500 * math.pi, "*": 0, "-": 250 * math.pi, "r-": 250 * math.pi}


def a_pad_on_a_box_edge():
    """a profile on the box's top whose three sides lie on the top face's edges"""
    profile = px.Face([px.FromPolyline([(0, 0), (4, 0), (4, 10), (0, 10)], closed=True, plane=xy_at(10))])
    return px3.Box((0, 0, 0), 10, 10, 10), px3.Pad(profile, 5), {"+": 1200, "*": 0, "-": 1000, "r-": 200}


CASES = [hull_end_and_boss, wishbone_and_ball_boss, boxes_side_by_side, a_box_on_a_box, a_cylinder_tangent_inside_another,
         cylinders_touching, a_pad_on_a_box_edge]
OPERATIONS = {"+": lambda a, b: a + b, "*": lambda a, b: a * b, "-": lambda a, b: a - b, "r-": lambda a, b: b - a,
              "glue": lambda a, b: px3.Glue([a, b])}


def state(part):
    return part.mass, len(part.faces), len(part.edges), len(part.vertices)


def is_valid_solid(part):
    check = px.debug.CheckShape(part)
    return check["valid"] and check["free_edges"] == 0


@pytest.mark.parametrize("case", CASES, ids=lambda case: case.__name__)
def test_booleans_are_exact_valid_named_and_leave_the_parts_as_they_were(case):
    a, b, expected = case()
    expected["glue"] = expected["+"]
    a.faces.name, b.faces.name = "a", "b"
    before, common = (state(a), state(b)), (a * b).mass
    for op, size in expected.items():
        result = OPERATIONS[op](a, b)
        assert result.mass == pytest.approx(size, rel=REL, abs=REL * a.mass), op
        if size > 0:
            assert is_valid_solid(result), op
            assert sorted({f.name for f in result.faces}) in (["a"], ["b"], ["a", "b"]), op
        assert (state(a), state(b)) == before, op
    assert (a * b).mass == pytest.approx(common, rel=REL, abs=REL * a.mass)



@pytest.mark.parametrize("case", CASES, ids=lambda case: case.__name__)
def test_split_and_trim_by_the_other_part_are_exact_valid_and_leave_the_parts_as_they_were(case):
    a, b, expected = case()
    before = (state(a), state(b))
    pieces = a.Split(b)
    want = sorted(v for v in (expected["*"], expected["-"]) if v > REL * a.mass)
    assert sorted(p.mass for p in pieces) == pytest.approx(want, rel=REL, abs=REL * a.mass)
    assert all(is_valid_solid(p) for p in pieces)
    assert a.Trim(b, keep_largest=True).mass == pytest.approx(want[-1], rel=REL, abs=REL * a.mass)
    assert (state(a), state(b)) == before


def test_a_shell_of_a_merged_union_is_exact_and_leaves_it_as_it_was():
    a, b, _ = boxes_side_by_side()
    united = a + b
    before = state(united)
    hollow = px3.Shell(united, united.faces.Max(px.z), 1)
    assert hollow.mass == pytest.approx(20 * 10 * 10 - 18 * 8 * 9, rel=REL) and is_valid_solid(hollow)
    assert state(united) == before

@pytest.mark.xfail(strict=True, reason="OpenCASCADE's union of a cylinder tangent inside another that pokes out at one end "
                                       "leaves an open shell (OpenCASCADE 7.8 and 8)")
def test_a_cylinder_tangent_inside_another_and_poking_out_unites_into_a_closed_solid():
    a = 1.0
    big = px3.Cylinder((0, 0, 0), 1, 1)
    small = px3.Cylinder((0.5 * math.cos(a), 0.5 * math.sin(a), -0.5), 0.5, 1)
    union = big + small
    assert union.mass == pytest.approx(math.pi * (1 + 0.25 * 0.5), rel=REL) and is_valid_solid(union)


def test_a_fillet_and_a_chamfer_leave_their_part_as_it_was():
    part, other = px3.Box((0, 0, 0), 10, 10, 10), px3.Box((5, 5, 5), 10, 10, 10)
    before, common = state(part), (part * other).mass
    top = part.edges.Max(px.z)
    assert is_valid_solid(part.Filleted(top, 1)) and is_valid_solid(part.Chamfered(top, 1))
    assert state(part) == before and (part * other).mass == pytest.approx(common, rel=REL)


def test_thickness_merges_the_slabs_sides_with_the_faces_they_continue():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    box.faces.name = "box"
    thick = px3.Thickness(box, box.faces[5], 1)
    assert len(thick.faces) == 6 and len(thick.edges) == 12 and len(thick.vertices) == 8
    assert sorted(str(f.id).split(".", 2)[-1] for f in thick.faces) == [f"b.Face.{k}" for k in range(1, 7)]
    assert {f.name for f in thick.faces} == {"box"} and is_valid_solid(thick)
    assert thick.mass == pytest.approx(1100, rel=REL) and box.mass == pytest.approx(1000, rel=REL)
    assert state(box)[1:] == (6, 12, 8)


def test_thickness_keeps_a_plates_round_sides_one_face_each():
    outline = px.Face([px.FromPolyline([(0, 0), (20, 0), (20, 10), (0, 10)], closed=True, plane=px.XY)])
    outline.Fillet(outline.vertices, 2)
    plate = px3.Pad(outline, 5)
    thick = px3.Thickness(plate, plate.faces.Max(px.z), 1)
    assert len(thick.faces) == len(plate.faces) and len(thick.edges) == len(plate.edges)
    assert thick.mass == pytest.approx(plate.mass * 6 / 5, rel=REL) and is_valid_solid(thick)


def test_thickness_warns_where_a_moved_face_meets_one_that_stays_tangentially():
    body = px3.Cylinder((0, 0, 0), 49, 304) + px3.Cylinder((0, 0, 304), 100, 20)
    neck = [e for e in body.edges if e.kind == "circle" and abs(e.radius - 49) < 1e-9 and e.center[2] > 300]
    necked = body.Filleted(neck, 6)
    fillet = [f for f in necked.faces if f.kind == "torus"]
    pipe = [f for f in necked.faces if f.kind == "cylinder" and abs(f.bounding_box[1][0] - 49) < 1e-9]
    with pytest.warns(px.PlanexWarning, match=r"meet tangentially; the first of each moves by 3, the second stays, and a band "
                                              r"joins them .*give it too \(propagate=px\.Tangent .*thicken without the fillet"):
        stepped = px3.Thickness(necked, pipe + fillet, 3)
    assert is_valid_solid(stepped)
    box = px3.Box((0, 0, 0), 10, 10, 10)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        px3.Thickness(box, box.faces.Max(px.z), 1)


def test_draft_names_the_floor_of_a_recess_it_cannot_draft_without():
    tray = px3.Box((0, 0, 0), 240, 160, 48) - px3.Box((80, -1, 20), 80, 2, 20)
    bottom = tray.faces(kind="plane").Min(px.z)[0]
    front = [f for f in tray.faces(kind="plane") if abs(f.center[1]) < 1e-6]
    floor = [f for f in tray.faces(kind="plane") if abs(f.center[1] - 1) < 1e-6]
    with pytest.raises(ValueError, match=r"^Draft: OCC could not draft \S+ with the recess in it; give its floor \S+ too \(the "
                                         r"recess then stays parallel to the drafted face\), or draft before cutting the recess$"):
        px3.Draft(tray, front, 2, bottom)
    assert px3.Draft(tray, front + floor, 2, bottom).mass == pytest.approx(1831945.106, rel=1e-9)


def test_non_destructive_is_on_by_default_and_can_be_turned_off(monkeypatch):
    assert px.config.non_destructive is True
    monkeypatch.setattr(px.config, "non_destructive", False)
    a, b, expected = hull_end_and_boss()
    assert (a + b).mass == pytest.approx(expected["+"], rel=REL) and (a * b).mass == pytest.approx(expected["*"], rel=REL)




def test_parts_whose_corners_lie_apart_within_occs_tolerance_unite_exactly():
    from planex._planex import _px3
    a, b = px3.Box((0, 0, 0), 10, 10, 1), px3.Box((10, 0, 0), 10, 10, 1 + 3e-8)
    _px3._PreSplitCounts()
    united = a + b
    assert "two parts' corners apart within OCC's tolerance" in _px3._PreSplitCounts()["reasons"]
    assert united.mass == pytest.approx(200 + 100 * 3e-8, rel=REL) and len(united.faces) == 7 and is_valid_solid(united)

@pytest.mark.parametrize("op, volume", [("+", 2 * math.pi), ("*", math.pi), ("-", math.pi)])
def test_coincident_circles_with_their_corners_apart_split_in_planex(op, volume):
    from planex._planex import _px3
    a = px3.Cylinder((0, 0, 0), 1, 2)
    b = px3.Cylinder((0, 0, 0), 1, 1).Rotated((0, 0, 0), (0, 0, 1), 45)
    _px3._PreSplitCounts()
    r = {"+": lambda: a + b, "*": lambda: a * b, "-": lambda: a - b}[op]()
    assert _px3._PreSplitCounts()["left_to_occ"] == 0
    assert r.mass == pytest.approx(volume, rel=REL) and px.debug.CheckShape(r)["valid"]

def phi_skin():
    """the free-form sheet of the 3D post's phi figure: a loft through five wavy sections"""
    def section(x):
        plane = px.Plane(origin=(x, 0, 0), normal=(1, 0, 0), axis=(0, 1, 0))
        amp = 8 + 10 * x / 100
        pts = [(y, amp * math.sin(y / 15 + x / 45)) for y in range(0, 101, 5)]
        return px.QuickSketch(plane).Move(pts[0]).Spline(pts[1:])

    return px3.MultiSections([section(x) for x in (0, 25, 50, 75, 100)])


def phi_patches():
    """a maker of patches on the phi skin: squares at z = 60 projected onto it"""
    face = phi_skin().faces[0]
    top = px.Plane(px.XY, 60)

    def patch(x0, y0, s):
        outline = px.QuickSketch(top).Move((x0, y0)).Rectangle(s, s)
        return px3.Face(px3.Projection(outline, face, direction=(0, 0, -1)), surface=face)

    return patch

@pytest.mark.parametrize("pre_split", [False, True])
def test_the_halves_of_a_loft_between_two_equal_circles_unite_whole(monkeypatch, pre_split):
    monkeypatch.setattr(px.config, "occ_fuse_pre_split", pre_split)
    circles = [px.QuickSketch(px.Plane(px.XY, (0.0, 0.0, z))).Circle((0.0, 0.0), 1.0).Face() for z in (0.0, 1.0)]
    a, b = px3.MultiSections(circles, solid=True).Split(px.Plane((0.0, 0.0, 0.5), (1.0, 0.0, 0.0)))
    united = a + b
    assert united.mass == pytest.approx(math.pi, rel=1e-9) and px.debug.CheckShape(united)["valid"]

def test_free_form_pieces_read_back_from_files_unite_in_planex_into_one_face(tmp_path):
    from planex._planex import _px3
    skin = phi_skin()
    read = []
    for k, half in enumerate(skin.Split(px.Plane((50.0, 0.0, 0.0), (1.0, 0.0, 0.0)))):
        half.WriteBrep(str(tmp_path / f"half{k}.brep"))
        read.append(px3.FromBrep(str(tmp_path / f"half{k}.brep")))
    _px3._PreSplitCounts()
    united = read[0] + read[1]
    assert _px3._PreSplitCounts()["left_to_occ"] == 0
    assert len(united.faces) == 1 and united.mass == pytest.approx(skin.mass, rel=1e-9)

def test_a_padded_spline_and_a_copy_moved_along_it_unite_into_one_wall():
    profile = px.QuickSketch(px.XY).Move((0, 0)).Spline([(10, 4), (20, 0)]).Line((20, -10)).Line((0, -10)).Close().Face()
    low = px3.Pad(profile, 10)
    united = low + low.Translated((0, 0, 5))
    assert united.mass == pytest.approx(1.5 * low.mass, rel=1e-9) and px.debug.CheckShape(united)["valid"]
    assert len(united.faces) == len(low.faces)

def test_a_revolved_spline_and_a_copy_turned_about_its_axis_unite_into_itself():
    profile = px.QuickSketch(px.XZ).Move((5, 0)).Spline([(7, 4), (5, 8)]).Line((3, 8)).Line((3, 0)).Close().Face()
    ring = px3.Revolve(profile, px.V)
    united = ring + ring.Rotated((0, 0, 0), (0, 0, 1), 30)
    assert united.mass == pytest.approx(ring.mass, rel=1e-9) and px.debug.CheckShape(united)["valid"]
    assert len(united.faces) == len(ring.faces)

def test_patches_made_on_one_free_form_surface_unite_in_planex_into_one_face():
    from planex._planex import _px3
    patch = phi_patches()
    a, b, overlap = patch(14, 16, 42), patch(40, 42, 42), patch(40, 42, 16)
    _px3._PreSplitCounts()
    united = a + b
    assert _px3._PreSplitCounts()["left_to_occ"] == 0
    assert len(united.faces) == 1 and px.debug.CheckShape(united)["valid"]
    assert united.mass == pytest.approx(a.mass + b.mass - overlap.mass, rel=1e-6)

def test_the_cleanup_on_a_free_form_surface_closes_a_slit_between_two_patches(monkeypatch):
    loose = {"remove_edges_smaller": 1e-3, "close_gaps_smaller": 1e-3, "merge_collinear_closer": 1e-3}
    monkeypatch.setattr(px.config, "occ_fuse_pre_split_cleanup", {**dict(px.config.occ_fuse_pre_split_cleanup), **loose})
    patch = phi_patches()
    check = px.debug.CheckShape(patch(20, 20, 30) + patch(50 + 1e-4, 20, 30))
    assert check["valid"] and check["free_edges"] == 6

def test_two_patches_touching_along_an_edge_on_a_free_form_surface_merge_into_one_face(monkeypatch):
    loose = {"remove_edges_smaller": 1e-3, "close_gaps_smaller": 1e-3, "merge_collinear_closer": 1e-3}
    monkeypatch.setattr(px.config, "occ_fuse_pre_split_cleanup", {**dict(px.config.occ_fuse_pre_split_cleanup), **loose})
    patch = phi_patches()
    united = patch(20, 20, 30) + patch(50, 20 + 1e-4, 30)
    assert len(united.faces) == 1 and px.debug.CheckShape(united)["valid"]

def test_the_cleanup_on_a_free_form_surface_moves_the_edges_with_a_corner(monkeypatch):
    loose = {"remove_edges_smaller": 1e-3, "close_gaps_smaller": 1e-3, "merge_collinear_closer": 1e-3}
    monkeypatch.setattr(px.config, "occ_fuse_pre_split_cleanup", {**dict(px.config.occ_fuse_pre_split_cleanup), **loose})
    patch = phi_patches()
    a, b = patch(20, 20, 30), patch(50, 20 + 1e-4, 30)
    united = a + b
    assert px.debug.CheckShape(united)["valid"] and min(e.mass for e in united.edges) > 1e-3
    corner = min((tuple(v.center) for v in a.vertices), key=lambda p: math.dist(p[:2], (50, 20)))
    piece = px3.ThickSurface(united, 2) * px3.Box(tuple(c - 3e-4 for c in corner), 6e-4, 6e-4, 6e-4)
    low, high = piece.bounding_box
    assert all(l >= c - 3e-4 - 1e-6 and h <= c + 3e-4 + 1e-6 for l, h, c in zip(low, high, corner))

def test_the_merge_after_booleans_is_on_by_default_and_can_be_turned_off(monkeypatch):
    a, b = px3.Box((0, 0, 0), 10, 10, 10), px3.Box((10, 0, 0), 10, 10, 10)
    assert px.config.occ_fuse_merge_faces is True and len((a + b).faces) == 6
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    united = a + b
    assert len(united.faces) == 10 and united.mass == pytest.approx(2000.0, rel=REL)
    assert len(px3.MergeFaces(united).faces) == 6


@pytest.mark.parametrize("centre, r", [((-0.9, 0.0, 0.0), 0.5), ((-0.8, 0.0, 0.1), 0.42)])
def test_a_spherical_dent_split_and_united_merges_back_into_one_face(centre, r, monkeypatch):
    dented = px3.Box((-0.5, -0.5, -0.5), 1, 1, 1) - px3.Sphere(centre, r)
    halves = dented.Split(px.Plane((0, 0.02, 0), (0, 1, 0.3)))
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    pieces = px3.Unify(list(halves))
    assert len(pieces.faces) > len(dented.faces)
    merged = px3.MergeFaces(pieces)
    assert len(merged.faces) == len(dented.faces) and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(dented.mass, rel=1e-9)


@pytest.mark.parametrize("angle", [0, 37, 90, 180])
def test_a_sphere_caps_halves_from_turned_frames_merge_into_one_face(angle, monkeypatch):
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    right = px3.Sphere((0, 0, 0), 10) * px3.Box((0, -20, 5), 20, 40, 15)
    left = px3.Sphere((0, 0, 0), 10).Rotated((0, 0, 0), (0, 0, 1), angle) * px3.Box((-20, -20, 5), 20, 40, 15)
    cap = px3.Unify([right, left])
    merged = px3.MergeFaces(cap)
    assert len(merged.faces) == 2 and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(math.pi * 5 ** 2 * (3 * 10 - 5) / 3, rel=1e-9)


def test_halves_on_turned_frames_merge_where_two_merged_faces_share_an_edge(monkeypatch):
    body = px3.Cylinder((0, 0, 0), 5, 10) + px3.Cone((0, 0, 10), 5, 3, 4)
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    right = body * px3.Box((0, -10, -1), 10, 20, 16)
    left = body.Rotated((0, 0, 0), (0, 0, 1), 90) * px3.Box((-10, -10, -1), 10, 20, 16)
    merged = px3.MergeFaces(px3.Unify([right, left]))
    assert len(merged.faces) == len(body.faces) and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(math.pi * (25 * 10 + 4 * (25 + 15 + 9) / 3), rel=1e-9)


def test_faces_whose_shared_edge_lies_loose_merge_within_its_tolerance():
    part = px3.FromBrep(Path(__file__).parent / "data" / "loose_shapes" / "boxes_loose_top_edge.brep")
    assert len(part.faces) == 10 and px._planex.CheckShape(part)["valid"]
    merged = px3.MergeFaces(part)
    assert len(merged.faces) == 6 and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(1000, rel=1e-12)


# OCC's volume moved by 0.08 % with this merge, and the merge was refused as too loose to check; planex's integrals read
# the faces' own (u, v) regions and see the size kept
def test_a_part_with_edges_of_tolerance_30_merges_with_its_volume_kept():
    tube = px3.FromBrep(Path(__file__).parent / "data" / "loose_shapes" / "crossed_tube_edges_tolerance_30.brep")
    assert len(tube.faces) == 7 and px._planex.CheckShape(tube)["valid"]
    merged = px3.MergeFaces(tube)
    check = px._planex.CheckShape(merged)
    assert len(merged.faces) == 5 and check["valid"] and check["closed"]
    assert merged.mass == pytest.approx(tube.mass, rel=1e-12)


def test_a_cylinder_united_from_stacked_pieces_keeps_one_seam_edge_and_chamfers():
    rods = [px3.Cylinder((0, 0, 10 * k), 5, 10) for k in range(3)]
    united = px3.Unify(rods)
    assert len(united.faces) == 3 and len(united.edges) == 3
    top = [e for e in united.edges if e.kind == "circle" and e.center[2] > 29]
    assert px.debug.CheckShape(united.Chamfered(top, 1))["valid"]


def test_a_pipe_in_four_quarters_merges_into_one_torus_face():
    pipe = px3.FromBrep(Path(__file__).parent / "data" / "closed_surfaces" / "pipe_in_quarters.brep")
    assert len(pipe.faces) == 4
    merged = px3.MergeFaces(pipe)
    assert len(merged.faces) == 1 and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(2 * math.pi ** 2 * 3 * 0.5 ** 2, rel=1e-9)


def test_a_torus_groove_cut_by_occ_in_halves_at_the_seam_line_merges_into_one_face():
    ring = px3.FromBrep(Path(__file__).parent / "data" / "closed_surfaces" / "ring_torus_groove.brep")
    assert len(ring.faces) == 7
    merged = px3.MergeFaces(ring)
    assert len(merged.faces) == 6 and px._planex.CheckShape(merged)["valid"]
    r = 2.55
    a = (r * r * math.pi / 2 - math.sqrt(r * r - 1) - r * r * math.asin(1 / r)) / 2
    assert merged.mass == pytest.approx(180 * math.pi - 4 * math.pi * (7 * a + (r * r - 1) ** 1.5 / 3), rel=1e-9)


# the comparison tool's drape case 23: a cylinder's cells, two converted to B-splines, one of them flipped (its flat B-spline
# caps the other's with one direction reversed)
def test_flat_bspline_caps_of_a_flipped_cell_merge_with_their_copy():
    part = px3.FromBrep(Path(__file__).parent / "data" / "turned_frames" / "drape_flipped_bspline_caps.brep")
    merged = px3.MergeFaces(part)
    assert len(merged.faces) == 3 and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(75428.2952683, rel=1e-8)


def test_a_cone_side_from_a_bspline_cell_and_a_mirrored_cell_merges_whole_at_its_apex():
    part = px3.FromBrep(Path(__file__).parent / "data" / "turned_frames" / "drape_cone_bspline_apex.brep")
    merged = px3.MergeFaces(part)
    check = px._planex.CheckShape(merged)
    assert len(part.faces) == 7 and len(merged.faces) == 2 and check["valid"] and check["closed"]
    assert merged.mass == pytest.approx(116703.656184, rel=1e-10)


def test_a_slot_wall_pinched_where_it_touches_the_tube_merges_into_one_face():
    part = px3.FromBrep(Path(__file__).parent / "data" / "turned_frames" / "crossed_tube_pinched_slot.brep")
    merged = px3.MergeFaces(part)
    check = px._planex.CheckShape(merged)
    assert len(part.faces) == 9 and len(merged.faces) == 8 and check["valid"] and check["closed"]
    assert merged.mass == pytest.approx(part.mass, rel=1e-12)


@pytest.mark.parametrize("pre_split", [False, True])
def test_a_bspline_cylinders_wedge_and_its_mirrored_copy_unite_subtract_and_intersect(monkeypatch, pre_split):
    monkeypatch.setattr(px.config, "occ_fuse_pre_split", pre_split)
    data = Path(__file__).parent / "data" / "turned_frames"
    a, b = (px3.FromBrep(data / f"bspline_cylinder_wedge{name}.brep") for name in ("", "_mirrored"))
    full = math.pi * 10.0**2 * 20.0
    for op, degrees in ((px3.Unify, 200.0), (px3.Subtract, 80.0), (px3.Intersect, 40.0)):
        r = op([a, b])
        assert px._planex.CheckShape(r)["valid"]
        assert r.mass == pytest.approx(full * degrees / 360.0, rel=1e-6)


def test_a_cylinders_quarters_cut_apart_unite_into_the_cylinder():
    c = px3.Cylinder((0, 0, 0), 10.0, 20.0)
    r = 100.0
    upper, lower = px3.Box((-r, 0, -r), (r, r, r)), px3.Box((-r, -r, -r), (r, 0, r))
    right, left = lower.Rotated((0, 0, 0), (0, 0, 1), 90.0), upper.Rotated((0, 0, 0), (0, 0, 1), 90.0)
    quarters = [c * half * side for half in (upper, lower) for side in (right, left)]
    seam_side = px3.Unify(quarters[:2])
    assert px._planex.CheckShape(seam_side)["valid"] and seam_side.mass == pytest.approx(1000 * math.pi, rel=1e-12)
    whole = px3.Unify(quarters)
    assert len(whole.faces) == 3 and px._planex.CheckShape(whole)["valid"]
    assert whole.mass == pytest.approx(2000 * math.pi, rel=1e-12)


def test_tori_touching_along_a_circle_keep_the_contact_as_an_edge():
    tori = px3.FromBrep(Path(__file__).parent / "data" / "closed_surfaces" / "tori_touching_along_a_circle.brep")
    assert len(tori.faces) == 4
    merged = px3.MergeFaces(tori)
    assert len(merged.faces) == 4 and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(4 * math.pi ** 2 * 24 * 8 ** 2, rel=1e-9)
    lower = tori.faces[px.y < 9]
    assert len(lower) == 2
    with pytest.raises(ValueError, match="touches itself"):
        px3.MergeFaces(tori, lower)


ANALYTIC_BSPLINE = [
    ("box_and_flat_loft_side", 10, 29706.25),
    ("ball_half_as_bspline", 1, 4000 * math.pi / 3),
    ("cylinder_half_as_bspline", 3, 250 * math.pi),
    ("torus_half_as_bspline", 1, 2 * math.pi ** 2 * 20 * 25),
]


@pytest.mark.parametrize("name, faces, volume", ANALYTIC_BSPLINE)
def test_a_bspline_face_on_its_neighbours_analytic_surface_merges_with_it(name, faces, volume):
    from netgen import occ
    part = px3.FromBrep(Path(__file__).parent / "data" / "analytic_bspline" / f"{name}.brep")
    merged = px3.MergeFaces(part)
    assert len(merged.faces) == faces and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(volume, rel=1e-9)
    assert occ.OCCGeometry(merged.ToOCCShape()).GenerateMesh(maxh=4).ne > 0


def test_a_bspline_face_off_its_neighbours_surface_or_with_recognition_off_stays_apart(monkeypatch):
    data = Path(__file__).parent / "data" / "analytic_bspline"
    assert len(px3.MergeFaces(px3.FromBrep(data / "ball_half_stretched.brep")).faces) == 2
    assert px.config.occ_recognize_analytic_faces is True
    monkeypatch.setattr(px.config, "occ_recognize_analytic_faces", False)
    assert len(px3.MergeFaces(px3.FromBrep(data / "ball_half_as_bspline.brep")).faces) == 2


def test_coplanar_faces_of_a_part_far_from_the_origin_merge():
    slab = px3.FromBrep(Path(__file__).parent / "data" / "merge_faces" / "slab_far_from_origin.brep")
    assert len(slab.faces) == 7
    merged = px3.MergeFaces(slab)
    assert len(merged.faces) == 6 and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(30 * 20 * 5, rel=1e-9)


# lofted elbows on z = 0 (11 circles along a cubic), the small one's cap touching the large one's from inside (OCC's loft
# makes the caps' circles B-splines of one span, which cross twice near the touching point) or inside it, apart from its edge
ELBOWS = [("elbow_small.brep", False), ("elbow_small_inside.brep", True)]


@pytest.mark.parametrize("small, split", ELBOWS)
def test_lofted_elbows_whose_caps_share_a_plane_unite_cut_and_intersect_as_occ_alone(small, split, monkeypatch):
    from planex._planex import _px3
    data = Path(__file__).parent / "data" / "lofts"
    a, b = px3.FromBrep(data / small), px3.FromBrep(data / "elbow_large.brep")
    ops = [lambda: a + b, lambda: a * b, lambda: a - b, lambda: b - a]
    _px3._PreSplitCounts()
    results = [op() for op in ops]
    counts = _px3._PreSplitCounts()
    assert counts["left_to_occ"] == (0 if split else 4) and (counts["planes"] >= 4) == split
    assert split or counts["why"] in ("a piece thinner than OCC's precision", "a piece pinched where two parts' curves touch")
    monkeypatch.setattr(px.config, "occ_fuse_pre_split", False)
    for result, op in zip(results, ops):
        alone = op()
        assert px._planex.CheckShape(result)["valid"] and len(result.faces) == len(alone.faces)
        assert result.mass == pytest.approx(alone.mass, rel=1e-9)


# a ring (polar angle 20 to 60 degrees) or a cap (0 to 60) between radii 10 and 12 turned about z, as rational B-splines,
# its inner face on the ball's sphere
DRAPE = [
    ("drape_ring_nurbs", 5, math.cos(math.radians(20)) - 0.5),
    ("drape_cap_nurbs", 3, 0.5),
]


@pytest.mark.parametrize("name, faces, polar", DRAPE)
def test_a_bspline_face_lying_on_another_parts_sphere_is_split_on_it_in_planex(name, faces, polar):
    from planex._planex import _px3
    data = Path(__file__).parent / "data" / "analytic_bspline"
    ball, drape = px3.FromBrep(data / "drape_ball.brep"), px3.FromBrep(data / f"{name}.brep")
    _px3._PreSplitCounts()
    united = ball + drape
    counts = _px3._PreSplitCounts()
    assert counts["planes"] >= 1 and counts["left_to_occ"] == 0
    assert len(united.faces) == faces and px._planex.CheckShape(united)["valid"]
    assert united.mass == pytest.approx(4000 * math.pi / 3 + 2 * math.pi / 3 * (12 ** 3 - 10 ** 3) * polar, rel=1e-7)


def test_a_bspline_face_lifting_off_the_sphere_or_with_recognition_off_is_left_to_occ(monkeypatch):
    from planex._planex import _px3
    data = Path(__file__).parent / "data" / "analytic_bspline"
    ball = px3.FromBrep(data / "drape_ball.brep")
    _px3._PreSplitCounts()
    united = ball + px3.FromBrep(data / "drape_ring_partial.brep")
    assert _px3._PreSplitCounts()["planes"] == 0
    assert len(united.faces) == 6 and px._planex.CheckShape(united)["valid"]
    monkeypatch.setattr(px.config, "occ_recognize_analytic_faces", False)
    _px3._PreSplitCounts()
    united = ball + px3.FromBrep(data / "drape_ring_nurbs.brep")
    assert _px3._PreSplitCounts()["planes"] == 0
    assert len(united.faces) == 5 and px._planex.CheckShape(united)["valid"]



TURNED_FRAMES = [
    ("cylinder_mirrored_half", 3, 8471.33730603),
    ("cone_flipped_half", 2, 40765.4712671),
    ("frustum_flipped_half", 3, 37743.0267971),
    ("sphere_half_turned", 1, 1458.3246948),
    ("torus_half_turned", 1, 163.59936764),
    ("torus_quarter_turned", 1, 710400.463796),
    ("torus_quarters_one_turned", 1, 55.4780832111),
    ("cylinder_rows_one_mirrored", 3, 24246.8373356),
    ("frustum_flipped_half_seam_on_it", 3, 31131.4984569),
    ("cone_quarters_one_flipped", 2, 35475.8018891),
]


@pytest.mark.parametrize("name, faces, volume", TURNED_FRAMES)
def test_pieces_of_one_surface_from_turned_mirrored_or_flipped_frames_merge(name, faces, volume):
    part = px3.FromBrep(Path(__file__).parent / "data" / "turned_frames" / f"{name}.brep")
    merged = px3.MergeFaces(part)
    assert len(merged.faces) == faces and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(volume, rel=1e-9)



def test_a_cone_merged_from_a_flipped_half_meshes():
    from netgen import occ
    merged = px3.MergeFaces(px3.FromBrep(Path(__file__).parent / "data" / "turned_frames" / "frustum_flipped_half_seam_on_it.brep"))
    assert occ.OCCGeometry(merged.ToOCCShape()).GenerateMesh(maxh=20).ne > 0

SEAM_CUT = [
    ("cylinder_seam_same", 3, 2000 * math.pi),
    ("cone_seam_same", 2, 2000 * math.pi / 3),
    ("sphere_seam_same", 1, 4000 * math.pi / 3),
    ("torus_seam_same", 1, 180 * math.pi ** 2),
    ("torus_equator_same", 1, 180 * math.pi ** 2),
]


@pytest.mark.parametrize("name, faces, volume", SEAM_CUT)
def test_halves_cut_through_the_bodys_own_seam_merge_back(name, faces, volume):
    part = px3.FromBrep(Path(__file__).parent / "data" / "seam_cut" / f"{name}.brep")
    merged = px3.MergeFaces(part)
    assert len(merged.faces) == faces and px._planex.CheckShape(merged)["valid"]
    assert merged.mass == pytest.approx(volume, rel=1e-9)

def test_the_pre_split_is_on_by_default_and_can_be_turned_off(monkeypatch):
    from planex._planex import _px3
    assert px.config.occ_fuse_pre_split is True
    a, b, expected = hull_end_and_boss()
    _px3._PreSplitCounts()
    on = a + b
    assert _px3._PreSplitCounts()["planes"] > 0
    monkeypatch.setattr(px.config, "occ_fuse_pre_split", False)
    off = a + b
    assert _px3._PreSplitCounts()["planes"] == 0
    for r in (on, off):
        assert r.mass == pytest.approx(expected["+"], rel=REL) and is_valid_solid(r)


def pads_on_a_plate():
    """a 20 x 20 x 2 plate with 16 pads of 2 x 2 x 1 on it, 864 in all: the pads' sides cross the plate's top only along
    their bottom edges"""
    plate = px3.Box((0, 0, 0), (20.0, 20.0, 2.0))
    pads = [px3.Box((5 * i + 1.5, 5 * j + 1.5, 2.0), (5 * i + 3.5, 5 * j + 3.5, 3.0)) for i in range(4) for j in range(4)]
    return [plate, *pads]


EDGE_CONTACTS = {
    "Unify": (lambda: px3.Unify(pads_on_a_plate()), [864.0]),
    "Glue": (lambda: px3.Glue(pads_on_a_plate()), [864.0]),
    "Split": (lambda: px3.Unify(pads_on_a_plate()).Split(px.Plane((10.0, 0.0, 0.0), (1.0, 0.0, 0.0))), [432.0, 432.0]),
    "Pocket": (lambda: px3.Pocket(px3.Unify(pads_on_a_plate()), px.Move((4.0, 4.0), plane=xy_at(2.0)).Rectangle(2.0, 2.0).Face(), 1.0),
               [860.0]),
    "Pocket tangent to two sides": (lambda: px3.Pocket(px3.Box((0, 0, 0), (40.0, 30.0, 8.0)), disc((20.0, 15.0), 15.0, xy_at(8.0)), 2.0),
                                    [9600.0 - 450.0 * math.pi]),
}


# the pocket's bottom disc touches the block's sides only where its circle is tangent to them: OCC finds that point from the
# faces, not from the circle's edge
@pytest.mark.parametrize("name", EDGE_CONTACTS)
def test_skipping_the_face_pairs_that_meet_only_along_edges_is_on_by_default_and_changes_no_result(name, monkeypatch):
    assert px.config.occ_fuse_skip_edge_contacts is True
    run, volumes = EDGE_CONTACTS[name]
    faces = []
    for skip in (True, False):
        monkeypatch.setattr(px.config, "occ_fuse_skip_edge_contacts", skip)
        out = run()
        shapes = out if isinstance(out, list) else [out]
        assert sorted(s.mass for s in shapes) == pytest.approx(volumes, rel=REL)
        assert all(px.debug.CheckShape(s)["valid"] for s in shapes)
        faces.append(sorted(len(s.faces) for s in shapes))
    assert faces[0] == faces[1]


@pytest.mark.parametrize("op", ["+", "*", "-", "r-"])
def test_faces_on_one_sphere_split_in_planex_give_the_exact_volume(op):
    from planex._planex import _px3
    ball, wedge = px3.Sphere((0, 0, 0), 10), px3.Sphere((0, 0, 0), 10, angle=90)
    volume = {"+": 4000 * math.pi / 3, "*": 1000 * math.pi / 3, "-": 1000 * math.pi, "r-": 0.0}[op]
    _px3._PreSplitCounts()
    result = OPERATIONS[op](ball, wedge)
    counts = _px3._PreSplitCounts()
    assert counts["planes"] >= 1 and counts["left_to_occ"] == 0
    assert result.mass == pytest.approx(volume, abs=4000 * REL)
    # a sphere's edges of no length at its poles count as free edges in OCC's own results too
    assert volume == 0.0 or px.debug.CheckShape(result)["valid"]


@pytest.mark.parametrize("op", ["+", "*", "-", "r-"])
def test_faces_on_one_torus_split_in_planex_give_the_exact_volume(op):
    from planex._planex import _px3
    ring, wedge = px3.Torus((0, 0, 0), 10, 3), px3.Torus((0, 0, 0), 10, 3, angle=90)
    whole = 2 * math.pi**2 * 10 * 3**2
    volume = {"+": whole, "*": whole / 4, "-": whole * 3 / 4, "r-": 0.0}[op]
    _px3._PreSplitCounts()
    result = OPERATIONS[op](ring, wedge)
    counts = _px3._PreSplitCounts()
    assert counts["planes"] >= 1 and counts["left_to_occ"] == 0
    assert result.mass == pytest.approx(volume, abs=2000 * REL)
    assert volume == 0.0 or is_valid_solid(result)


def test_a_face_bounded_by_a_loft_s_closed_section_curve_reads_whole():
    def circle(x, z, r):
        return px.QuickSketch(px.Plane(px.XY, (0, 0, z))).Circle((x, 0), r).Face()
    loft = px3.MultiSections([circle(0, 0, 10), circle(3, 20, 6)], solid=True)
    lower = min(loft.Split(px.Plane(px.XY, (0, 0, 10))), key=lambda p: p.Measure()["bounding_box"][0][2])
    top = [f for f in lower.faces if f.kind == "plane" and abs(f.center[2] - 10) < 1e-6][0]
    flat = px.FromOCC(px3.Faces([top]).ToOCCShape())
    assert len(flat.edges) == 1 and flat.mass == pytest.approx(top.mass, rel=1e-9)


# the halves share their cut face, bounded by one closed spline that planex exports as two edges: each half keeps its
# closed edge whole (the section at height z is the circle of radius 10 - z / 5)
@pytest.mark.parametrize("op", ["+", "*", "-", "r-"])
def test_a_loft_s_halves_sharing_a_face_bounded_by_a_closed_spline_give_the_exact_volume(op):
    from planex._planex import _px3

    def circle(x, z, r):
        return px.QuickSketch(px.Plane(px.XY, (0, 0, z))).Circle((x, 0), r).Face()
    loft = px3.MultiSections([circle(0, 0, 10), circle(3, 20, 6)], solid=True)
    lower, upper = sorted(loft.Split(px.Plane(px.XY, (0, 0, 10))), key=lambda p: p.Measure()["bounding_box"][0][2])
    below, above = math.pi * 2440 / 3, math.pi * 1480 / 3
    volume = {"+": below + above, "*": 0.0, "-": below, "r-": above}[op]
    _px3._PreSplitCounts()
    result = OPERATIONS[op](lower, upper)
    counts = _px3._PreSplitCounts()
    assert counts["planes"] >= 1 and counts["left_to_occ"] == 0
    assert result.mass == pytest.approx(volume, rel=1e-9, abs=1e-9)
    assert volume == 0.0 or is_valid_solid(result)


def flat_at(part, axis, value):
    return [f for f in part.faces if f.kind == "plane" and abs(f.bounding_box[0][axis] - value) < 1e-9
            and abs(f.bounding_box[1][axis] - value) < 1e-9]


def apart(name):
    return px.FromBrep(APART / f"{name}.brep", id=name)


def local_id(f):
    return str(f.id).split(".", 2)[-1]


def test_faces_on_one_plane_merge_into_one_and_the_rest_stays():
    two = apart("two_boxes")
    assert len(two.faces) == 10
    groups = [sorted(flat_at(two, axis, value), key=lambda f: f.center[0]) for axis in (1, 2) for value in (0, 1)]
    one = px3.MergeFaces(two, groups)
    assert len(one.faces) == 6 and len(one.edges) == 12 and len(one.vertices) == 8
    assert one.mass == pytest.approx(2, rel=REL) and is_valid_solid(one) and len(two.faces) == 10
    ends = flat_at(two, 0, 0) + flat_at(two, 0, 2)
    assert sorted(local_id(f) for f in one.faces) == sorted([local_id(g[0]) for g in groups] + [local_id(f) for f in ends])


def test_faces_on_one_cylinder_or_cone_merge_into_one():
    stacked = px3.Cylinder((0, 0, 0), 5, 10, id="low") + px3.Cylinder((0, 0, 10), 5, 10, id="high")
    side = px3.MergeFaces(stacked, [stacked.faces(kind="cylinder")])
    assert len(side.faces) == 3 and side.mass == pytest.approx(500 * math.pi, rel=REL) and is_valid_solid(side)
    frustum = px3.Cone((0, 0, 0), 10, 6, 8) + px3.Cone((0, 0, 8), 6, 2, 8)
    cone = px3.MergeFaces(frustum, [frustum.faces(kind="cone")])
    assert len(cone.faces) == 3 and is_valid_solid(cone)
    assert cone.mass == pytest.approx(math.pi * 16 / 3 * (100 + 20 + 4), rel=REL)


def test_unions_merge_the_faces_on_one_sphere_torus_or_loft_side():
    def circle(x, z, r):
        return px.QuickSketch(px.Plane(px.XY, (0, 0, z))).Circle((x, 0), r).Face()
    ball, ring = px3.Sphere((0, 0, 0), 5), px3.Torus((0, 0, 0), 10, 3)
    above, below = px3.Box((-20, -20, 0), 40, 40, 20), px3.Box((-20, -20, -20), 40, 40, 20)
    wedges = px3.Sphere((0, 0, 0), 5, angle=90) + px3.Sphere((0, 0, 0), 5, angle=90).Rotated((0, 0, 0), (0, 0, 1), 90)
    loft = px3.MultiSections([circle(0, 0, 10), circle(3, 20, 6)], solid=True)
    lower, upper = sorted(loft.Split(px.Plane(px.XY, (0, 0, 10))), key=lambda p: p.Measure()["bounding_box"][0][2])
    for united, kinds, volume in ((ball * above + ball * below, ["sphere"], 4 / 3 * math.pi * 125),
                                  (ring * above + ring * below, ["torus"], 2 * math.pi**2 * 10 * 9),
                                  (wedges, ["plane", "sphere"], 2 / 3 * math.pi * 125),
                                  (lower + upper, ["bspline", "plane", "plane"], math.pi * 3920 / 3)):
        assert sorted(f.kind for f in united.faces) == kinds
        # a sphere's edges of no length at its poles count as free edges in OCC's own results too
        assert united.mass == pytest.approx(volume, rel=1e-9) and px.debug.CheckShape(united)["valid"]


def test_faces_crossing_a_cylinders_seam_line_without_going_round_merge_without_a_seam():
    both = apart("sectors")
    merged = px3.MergeFaces(both)
    assert len(both.faces) > len(merged.faces) == 5 and is_valid_solid(merged)
    assert merged.mass == pytest.approx(1000 * math.pi / 6, rel=REL)
    side = merged.faces(kind="cylinder")
    assert len(side) == 1 and side[0].mass == pytest.approx(10 * 10 * math.pi / 3, rel=REL)


def test_a_boss_and_the_hull_end_it_continues_merge_into_one_face():
    linked = apart("hull_end_and_boss")
    ring = [f for f in linked.faces if f.kind == "cylinder" and f.bounding_box[0][0] > 200]
    one = px3.MergeFaces(linked, [ring])
    assert len(ring) > 1 and len(one.faces) == len(linked.faces) - len(ring) + 1
    assert one.mass == pytest.approx(linked.mass, rel=REL) and is_valid_solid(one)


def test_the_wishbone_and_its_ball_boss_merge_where_a_seam_was_imprinted():
    expected = wishbone_and_ball_boss()[2]
    for op, name in (("+", "wishbone_fused"), ("*", "wishbone_common")):
        part = apart(name)
        merged = px3.MergeFaces(part)
        assert len(merged.faces) < len(part.faces) and is_valid_solid(merged)
        assert merged.mass == pytest.approx(expected[op], rel=REL)


def test_without_groups_every_set_on_one_surface_merges_and_a_group_takes_its_forms():
    two = apart("two_boxes")
    whole = px3.MergeFaces(two)
    assert len(whole.faces) == 6 and len(whole.edges) == 12 and whole.mass == pytest.approx(2, rel=REL)
    stacked = apart("stacked_cylinders")
    assert len(px3.MergeFaces(stacked).faces) == 3
    assert len(px3.MergeFaces(stacked, stacked.faces(kind="cylinder")).faces) == 3
    assert len(px3.MergeFaces(stacked, [local_id(f) for f in stacked.faces(kind="cylinder")]).faces) == 3
    stacked.faces(kind="cylinder").name = "wall"
    assert len(px3.MergeFaces(stacked, "wall").faces) == 3
    bottom, top = flat_at(two, 2, 0), flat_at(two, 2, 1)
    assert len(px3.MergeFaces(two, [bottom, top]).faces) == 8


def test_a_mirrored_parts_faces_have_outward_normals_and_merge():
    box = px3.Box((1, 0, 0), 1, 1, 1).Mirrored(px.YZ)
    c = box.center
    for f in box.faces:
        n, out = f.Measure()["normal"], [f.center[k] - c[k] for k in range(3)]
        assert sum(n[k] * out[k] for k in range(3)) > 0
    assert [f.center[0] for f in box.faces[px.normal == (1, 0, 0)]] == [pytest.approx(-1, abs=1e-12)]
    two = (px3.Box((0, 0, 0), 1, 1, 1) + px3.Box((1, 0, 0), 1, 1, 1)).Mirrored(px.YZ)
    merged = px3.MergeFaces(two)
    assert len(merged.faces) == 6 and merged.mass == pytest.approx(2, rel=REL) and is_valid_solid(merged)


def test_a_sheet_glued_onto_a_solid_adds_no_volume():
    box = px3.Box((0, 0, 0), 1, 1, 1)
    sheet = px.Move((0.25, 0.25)).Rectangle(0.5, 0.5).Face() - px.Move((0.4, 0.4)).Rectangle(0.2, 0.2).Face()
    for placed in (sheet, sheet.Translated((0, 0, 1))):
        glued = px3.Glue([box, placed.ToOCCShape()])
        assert glued.mass == pytest.approx(1, rel=REL) and glued.Measure()["volume"] == pytest.approx(1, rel=REL)


def test_sheets_glued_onto_a_solid_give_one_part_in_either_order():
    copper = px.Unify([px.Move((0.5 + 1.5 * i, 0.5 + 1.5 * j)).Rectangle(1, 1).Face() for i in range(2) for j in range(2)])
    top, bottom = copper.Translated((0, 0, 1)).ToOCCShape(), copper.ToOCCShape()
    board = lambda: px3.Box((0, 0, 0), 4, 4, 1)
    sheets_first, solid_first = px3.Glue([top, bottom, board()]), px3.Glue([board(), top, bottom])
    for glued in (sheets_first, solid_first):
        assert glued.mass == pytest.approx(16, rel=REL) and px.debug.CheckShape(glued)["valid"]
    assert (len(sheets_first.faces), len(sheets_first.edges)) == (len(solid_first.faces), len(solid_first.edges))


def test_faces_that_cannot_merge_are_refused_by_name():
    box = px3.Box((0, 0, 0), 1, 1, 1, id="box")
    with pytest.raises(ValueError, match=r"^MergeFaces: box\.Face\.2 does not lie on the plane of box\.Face\.1"):
        px3.MergeFaces(box, [[box.faces[0], box.faces[1]]])
    apart = px3.Box((0, 0, 0), 1, 1, 1, id="p") + px3.Box((3, 0, 0), 1, 1, 1, id="q")
    with pytest.raises(ValueError, match=r"does not touch"):
        px3.MergeFaces(apart, [flat_at(apart, 2, 1)])



def test_a_refused_merge_names_three_faces_and_counts_the_others(monkeypatch):
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    part = None
    for x, y in [(0, 0), (0, -1), (1, -1), (2, -1), (2, 0), (2, 1), (1, 1)]:
        box = px3.Box((x, y, 0), 1, 1, 1)
        part = box if part is None else part + box
    tops = [f for f in part.faces if f.kind == "plane" and abs(f.center[2] - 1) < 1e-9]
    with pytest.raises(RuntimeError, match=r"^MergeFaces: merging \S+, \S+, \S+ and 4 more gives a shape OCC's check"):
        px3.MergeFaces(part, [tops])


def test_a_shape_occs_check_refuses_as_given_is_refused_by_what_fails():
    box = px3.FromBrep(Path(__file__).parent / "data" / "invalid_shapes" / "open_meshed_box.brep")
    with pytest.raises(RuntimeError, match=r"^MergeFaces: OCC's check refuses the shape as given \(1 shell\), so no merge"):
        px3.MergeFaces(box)
    assert len(box.faces) == 11


FLAT_FAULTS = {
    "strokes_zero_length_edges": 3.4375 + 5 * math.pi / 64,
    "arc_stroke_past_a_full_turn": 0.82 * math.pi + 1.0 - 0.2 * math.sqrt(1.4) - 1.44 * math.asin(1 / 6),
    "short_edge_wide_vertex_tolerance": 3.4375 + 5 * math.pi / 64,
    "board_corner_past_a_full_turn": 184 + 3.5 * math.pi,
}


def united(read):
    return px.Unify(list(read) if isinstance(read, px.Compound) else [read])


@pytest.mark.parametrize("name", FLAT_FAULTS)
def test_flat_faces_with_faults_read_exact_and_pad_into_valid_solids(name):
    face = united(px.FromBrep(DATA / f"{name}.brep"))
    assert face.mass == pytest.approx(FLAT_FAULTS[name], rel=REL)
    pad = px3.Pad(face, 1)
    assert pad.mass == pytest.approx(FLAT_FAULTS[name], rel=REL) and is_valid_solid(pad)


def occ_shape(name):
    from netgen import occ
    try:
        return occ.OCCGeometry(str(DATA / f"{name}.brep")).shape
    except RuntimeError as e:
        if "U1 == U2" not in str(e):
            raise
        pytest.xfail(f"OpenCASCADE {occ.occ_version} does not read a zero-length edge: {e}")


@pytest.mark.parametrize("name", FLAT_FAULTS)
def test_flat_faces_with_faults_come_from_occ_exact(name):
    assert united(px.FromOCC(occ_shape(name))).mass == pytest.approx(FLAT_FAULTS[name], rel=REL)


def test_a_gap_that_occs_tolerance_closes_is_closed_when_read_from_occ():
    assert px.FromOCC(occ_shape("square_gap_within_tolerance")).mass == pytest.approx(100, rel=REL)


def test_closing_a_gap_that_would_collapse_an_edge_raises_naming_it():
    with pytest.raises(ValueError, match=r"^FromOCC: the edge \S+, 0\.003 long, is shorter than the gap of 0\.005 to the edge before it"):
        px.FromOCC(occ_shape("short_edge_in_a_gap"))


@pytest.mark.xfail(strict=True, reason="OpenCASCADE's glue of these faces loses or adds area (both OpenCASCADE 7.8 and 8)")
@pytest.mark.parametrize("name", FLAT_FAULTS)
def test_occs_own_glue_of_flat_faces_with_faults_keeps_their_area(name):
    from netgen import occ
    glued = occ.Glue(list(occ.OCCGeometry(str(DATA / f"{name}.brep")).shape.faces))
    assert sum(f.mass for f in glued.faces) == pytest.approx(FLAT_FAULTS[name], rel=REL)


def report_cylinder(base, axis, x, r, h):
    from netgen import occ
    return px3.FromOCC(occ.Cylinder(occ.Axes(base, axis, x), r, h))


def occ_1852():
    # two radius-3 cylinders tangent at the seam corner of the first one's end circle (the report's axes)
    drill = report_cylinder((96, 0, 0), (-0.63240063852734207, 0.27383750916708915, -0.72462573164591293),
                            (-0.75342465753424670, -2.7626190331806641e-17, 0.65753424657534232), 3, 75.901251636583694)
    return drill, report_cylinder((96, 21, 0), (0, -1, 0), (0, 0, 1), 3, 42)


def test_a_boolean_that_occ_leaves_with_the_meeting_line_inside_a_face_raises():
    # OCC 1852: OCC's cut comes back as the first cylinder and its fuse as the two, each with the meeting line's edges inside
    # a face
    drill, cross = occ_1852()
    for call, run in (("Subtract", lambda: drill - cross), ("Unify", lambda: drill + cross)):
        with pytest.raises(ValueError, match=rf"^{call}: OCC found where the parts meet but did not cut their faces there"):
            run()
    # OCC 1767: crossing cylinders of radii 1 and 1.00001 (gp_Ax2's own x directions): the fuse is OCC's invalid one; the
    # common and the cut are right on OpenCASCADE 8, where 7.8 leaves the common's meeting line inside a face too
    a = report_cylinder((2, 2, 1), (0, 0, 1), (0, 1, 0), 1.0, 2.0)
    b = report_cylinder((2, 1, 2), (0, 1, 0), (0, 0, 1), 1.00001, 2.0)
    with pytest.raises(ValueError, match=r"^Unify: OCC found where the parts meet but did not cut their faces there"):
        a + b
    try:
        common, cut = a * b, a - b
    except ValueError as e:
        assert re.match(r"^(Intersect|Subtract): OCC found where the parts meet but did not cut their faces there", str(e)), str(e)
    else:
        assert common.mass == pytest.approx(5.3334, rel=1e-4) and cut.mass + common.mass == pytest.approx(a.mass, rel=1e-6)


def test_a_common_that_occ_returns_empty_although_the_solids_overlap_raises():
    # OCC 1852: OCC's common of the two cylinders comes back empty, IsDone and without an error (it is 74.8615085)
    drill, cross = occ_1852()
    try:
        common = drill * cross
    except ValueError as e:
        assert re.match(r"^Intersect: OCC's common of the solids came back empty, but they overlap \(.+ lies inside every other part\)$",
                        str(e)), str(e)
    else:
        assert common.mass == pytest.approx(74.8615085, rel=1e-7)
    apart = px3.Box((0, 0, 0), (1, 1, 1)) * px3.Box((5, 5, 5), (6, 6, 6))
    assert apart.mass == 0 and len(apart.solids) == 0


@pytest.mark.parametrize("name, volumes", [
    ("a rod against a box's side", (500 + 20 * math.pi, 500, 0)),
    ("a ball on a box's top", (500 + 32 / 3 * math.pi, 500, 0)),
    ("two rods side by side", (40 * math.pi, 20 * math.pi, 0)),
])
def test_solids_that_only_touch_unite_cut_and_meet_without_raising(name, volumes):
    box = px3.Box((0, 0, 0), (10, 10, 5))
    a, b = {"a rod against a box's side": (box, px3.Cylinder((12, 5, 0), 2, 5)),
            "a ball on a box's top": (box, px3.Sphere((5, 5, 7), 2)),
            "two rods side by side": (px3.Cylinder((0, 0, 0), 2, 5), px3.Cylinder((4, 0, 0), 2, 5))}[name]
    for out, volume in zip((a + b, a - b, a * b), volumes):
        assert out.mass == pytest.approx(volume, rel=REL, abs=1e-9)


def test_booleans_of_nearly_coincident_spheres_raise_naming_the_faces():
    # OCC 1766: radius 100, 1e-3 apart: OCC's cut is empty and its common the whole first sphere, without an error
    a, b = px3.Sphere((0, 0, 0), 100), px3.Sphere((1e-3, 0, 0), 100)
    for call, run in (("Subtract", lambda: a - b), ("Intersect", lambda: a * b), ("Unify", lambda: a + b)):
        with pytest.raises(ValueError, match=rf"^{call}: \S+ and \S+ lie within 0\.00\d+ of one another over most of the first one's area"):
            run()


def test_the_check_of_nearly_coincident_faces_can_be_turned_off(monkeypatch):
    assert px.config.occ_refuse_nearly_coincident_faces is True
    monkeypatch.setattr(px.config, "occ_refuse_nearly_coincident_faces", False)
    a, b = px3.Sphere((0, 0, 0), 100), px3.Sphere((1e-3, 0, 0), 100)
    a - b


def test_nearly_coincident_spheres_go_through_planexs_own_intersection_when_switched_on(monkeypatch):
    # OCC 1766 (radius 100, 1e-3 apart): refused by default; with the prototype on, exact
    assert px.config.occ_planex_intersects_analytic_faces is False
    monkeypatch.setattr(px.config, "occ_planex_intersects_analytic_faces", True)
    r, d = 100.0, 1e-3
    a, b = px3.Sphere((0, 0, 0), r), px3.Sphere((d, 0, 0), r)
    lens = math.pi * (4 * r + d) * (2 * r - d) ** 2 / 12
    whole = 4 / 3 * math.pi * r**3
    for out, volume in ((a + b, 2 * whole - lens), (a * b, lens), (a - b, whole - lens)):
        assert px.debug.CheckShape(out)["valid"] and len(out.solids) == 1
        assert out.mass == pytest.approx(volume, rel=1e-7)


def spheres_one_apart():
    return px3.Sphere((0, 0, 0), 100.0), px3.Sphere((1.0, 0, 0), 100.0)


def test_spheres_farther_apart_than_the_near_band_cut_meet_and_unite():
    a, b = spheres_one_apart()
    for out in (a - b, a * b, a + b):
        assert px.debug.CheckShape(out)["valid"] and len(out.solids) == 1


@pytest.mark.xfail(strict=True, reason="px3's measure of sphere pieces cut by another sphere is 0.1 off (2.4e-8 of the sphere; "
                                       "OCC's measure of the same solids is exact)")
def test_spheres_farther_apart_than_the_near_band_cut_meet_and_unite_exactly():
    r, d = 100.0, 1.0
    a, b = spheres_one_apart()
    lens = math.pi * (4 * r + d) * (2 * r - d) ** 2 / 12
    whole = 4 / 3 * math.pi * r**3
    assert (a - b).mass == pytest.approx(whole - lens, rel=1e-9)
    assert (a * b).mass == pytest.approx(lens, rel=1e-9)
    assert (a + b).mass == pytest.approx(2 * whole - lens, rel=1e-9)
