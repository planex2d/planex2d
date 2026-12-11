# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def cube(x=0.0, y=0.0, z=0.0, a=1.0):
    return px3.Box((x, y, z), a, a, a)


def at(part, axis, value):
    return [f for f in part.faces if abs(f.center[axis] - value) < 1e-9]


def test_a_compound_counts_as_the_union_of_its_solids():
    pair = px3.Compound([px3.Box((0, 0, 0), 2, 1, 1), px3.Box((1, 0, 0), 2, 1, 1)])
    plate = px3.Box((-1, -1, 0), 5, 3, 1)
    assert px3.Subtract([plate, pair]).mass == pytest.approx(12, rel=1e-9)
    assert px3.Intersect([plate, pair]).mass == pytest.approx(3, rel=1e-9)
    united = px3.Unify([pair])
    assert len(united.solids) == 1 and united.mass == pytest.approx(3, rel=1e-9)


def test_booleans_merge_the_faces_on_one_surface_and_keep_their_names():
    two = px3.Unify([cube(), cube(1)])
    assert len(two.solids) == 1 and len(two.faces) == 6
    named = cube()
    named.faces.Max(px.z)[0].name = "a"
    merged = px3.Unify([named, cube(1)])
    assert len(merged.faces) == 6 and sorted(f.name or "" for f in merged.faces).count("a") == 1
    steel = cube()
    steel.name = "steel"
    assert (steel + cube(1)).name == "steel"


def test_a_linear_pattern_unites_its_instances():
    row = px3.LinearPattern(cube(), (1, 0, 0), 3, 2)
    assert len(row.solids) == 3 and row.mass == pytest.approx(3, rel=1e-9)
    overlapping = px3.LinearPattern(cube(), (1, 0, 0), 3, 0.5)
    assert len(overlapping.solids) == 1 and len(overlapping.faces) == 6
    assert overlapping.mass == pytest.approx(2, rel=1e-9)
    loose = px3.LinearPattern(cube(), (1, 0, 0), 3, 0.5, unify=False)
    assert loose.kind == "compound" and len(loose.solids) == 3
    plate = px3.Box((-1, -1, 0), 5, 3, 1)
    assert px3.Subtract([plate, loose]).mass == pytest.approx(13, rel=1e-9)


def test_a_linear_pattern_with_a_grid_lists_and_skips():
    grid = px3.LinearPattern(cube(), (1, 0, 0), 3, 2, (0, 1, 0), 2, 2, skip=[(1, 1)])
    assert len(grid.solids) == 5
    uneven = px3.LinearPattern(cube(), (1, 0, 0), 3, [2, 3])
    assert uneven.bounding_box[1][0] == pytest.approx(6, abs=1e-9)
    back = px3.LinearPattern(cube(), (2, 0, 0), 2, 3, reverse=True, skip=1)
    assert len(back.solids) == 1
    edge = [e for e in cube().edges if abs(e.center[1]) < 1e-9 and abs(e.center[2]) < 1e-9][0]
    (x0, _, _), (x1, _, _) = px3.LinearPattern(cube(), edge, 2, 2).bounding_box
    assert x1 - x0 == pytest.approx(3, abs=1e-9)
    flat = px3.LinearPattern(px3.Face(px.Move((0, 0), plane=px.XZ).Rectangle(1, 1)), (1, 0, 0), 2, 2)
    assert isinstance(flat, px3.Shape) and flat.mass == pytest.approx(2, rel=1e-12)


def test_a_linear_pattern_raises():
    with pytest.raises(TypeError, match=r"^LinearPattern: dir2, count2 and spacing2 go together"):
        px3.LinearPattern(cube(), (1, 0, 0), 2, 2, (0, 1, 0))
    with pytest.raises(ValueError, match=r"^LinearPattern\(spacing=\): 1 steps for 3 instances"):
        px3.LinearPattern(cube(), (1, 0, 0), 3, [2])
    with pytest.raises(ValueError, match=r"^LinearPattern\(skip=\): \(0, 0\) is the part itself"):
        px3.LinearPattern(cube(), (1, 0, 0), 2, 2, (0, 1, 0), 2, 2, skip=(0, 0))
    with pytest.raises(ValueError, match=r"^LinearPattern\(skip=\): 5 is no instance"):
        px3.LinearPattern(cube(), (1, 0, 0), 2, 2, skip=5)
    with pytest.raises(ValueError, match=r"^LinearPattern: a single instance"):
        px3.LinearPattern(cube(), (1, 0, 0), 1, 2)
    with pytest.raises(ValueError, match=r"^LinearPattern\(dir\): the direction is \(0, 0, 0\)"):
        px3.LinearPattern(cube(), (0, 0, 0), 2, 2)


def test_a_circular_pattern_turns_its_instances():
    ring = px3.CircularPattern(cube(2), ((0, 0, 0), (0, 0, 1)), 4)
    assert len(ring.solids) == 4 and ring.mass == pytest.approx(4, rel=1e-9)
    (x0, y0, _), (x1, y1, _) = ring.bounding_box
    assert (x0, y0, x1, y1) == pytest.approx((-3, -3, 3, 3), abs=1e-9)
    half = px3.CircularPattern(cube(2), ((0, 0, 0), (0, 0, 1)), 3, angle=90, skip=1)
    assert len(half.solids) == 2 and half.bounding_box[0][0] == pytest.approx(-3, abs=1e-9)
    steps = px3.CircularPattern(cube(2), ((0, 0, 0), (0, 0, 1)), 3, angle=[90, 180])
    assert steps.bounding_box[0][1] == pytest.approx(-3, abs=1e-9)
    post = px3.Cylinder((0, 0, 0), 0.1, 5)
    axis = [e for e in post.edges if e.kind == "line"][0]
    assert len(px3.CircularPattern(cube(2), axis, 2).solids) == 2
    with pytest.raises(TypeError, match=r"^CircularPattern\(axis\)"):
        px3.CircularPattern(cube(2), px.H, 2)
    with pytest.raises(ValueError, match=r"^CircularPattern: a single instance"):
        px3.CircularPattern(cube(2), ((0, 0, 0), (0, 0, 1)), 1)


def test_mirror_takes_a_plane_or_a_flat_face():
    image = cube(1).Mirrored(px.YZ)
    assert image.bounding_box[0][0] == pytest.approx(-2, abs=1e-9)
    beside = cube().Mirrored(cube().faces.Max(px.x)[0])
    assert beside.bounding_box[1][0] == pytest.approx(2, abs=1e-9)
    whole = px3.Unify([cube(), cube().Mirrored(px.YZ)])
    assert len(whole.solids) == 1 and len(whole.faces) == 6 and whole.mass == pytest.approx(2, rel=1e-9)
    with pytest.raises(ValueError, match=r"^Mirror\(plane\): the face is not flat"):
        cube().Mirrored(px3.Cylinder((0, 0, 0), 1, 1).faces(kind="cylinder")[0])


def test_split_and_trim_by_a_plane():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    plane = px.Plane(px.XY, (0, 0, 4))
    assert sorted(p.mass for p in box.Split(plane)) == pytest.approx([400, 600], rel=1e-9)
    assert box.Trim(plane, keep_left=True).mass == pytest.approx(600, rel=1e-9)
    assert box.Trim(plane, keep_right=True).mass == pytest.approx(400, rel=1e-9)
    assert box.Trim(plane, keep_smallest=True).mass == pytest.approx(400, rel=1e-9)
    assert box.Trim(plane, keep_closest_to=(0, 0, 9)).mass == pytest.approx(600, rel=1e-9)
    assert box.Trim(plane, remove_closest_to=(0, 0, 9)).mass == pytest.approx(400, rel=1e-9)
    far = px3.Box((20, 20, 3), 1, 1, 1).faces.Max(px.z)[0]
    assert box.Trim(far, keep_left=True).mass == pytest.approx(600, rel=1e-9)
    assert box.mass == pytest.approx(1000, rel=1e-12)
    with pytest.raises(ValueError, match=r"^Trim: give exactly one of"):
        box.Trim(plane, keep_left=True, keep_largest=True)


def test_split_and_trim_by_a_surface():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    skin = px3.Faces(px3.Cylinder((5, 5, -1), 3, 12).faces(kind="cylinder"))
    assert sorted(p.mass for p in box.Split(skin)) == pytest.approx([90 * math.pi, 1000 - 90 * math.pi], rel=1e-7)
    assert box.Trim(skin, keep_left=True).mass == pytest.approx(1000 - 90 * math.pi, rel=1e-7)
    ball = px3.Faces(px3.Sphere((50, 50, 50), 1).faces)
    unchanged = box.Split(ball)
    assert len(unchanged) == 1 and unchanged[0].mass == pytest.approx(1000, rel=1e-12)
    assert box.Trim(ball, keep_left=True).mass == pytest.approx(1000, rel=1e-12)


def test_split_a_surface_and_a_curve():
    tube = px3.Faces(px3.Cylinder((0, 0, 0), 1, 5).faces(kind="cylinder"))
    plane = px.Plane(px.XY, (0, 0, 2))
    assert sorted(p.mass for p in tube.Split(plane)) == pytest.approx([4 * math.pi, 6 * math.pi], rel=1e-9)
    assert tube.Trim(plane, keep_left=True).mass == pytest.approx(6 * math.pi, rel=1e-9)
    pts = [occ.Pnt(0, 0, 0), occ.Pnt(1, 0, 0), occ.Pnt(1, 1, 0), occ.Pnt(1, 1, 1)]
    path = px3.Join([occ.Segment(a, b) for a, b in zip(pts, pts[1:])])
    pieces = path.Split(px.Plane(px.XY, (0, 0, 0.5)))
    assert len(pieces) == 2
    assert any(isinstance(p, px3.Shape) and p.mass == pytest.approx(2.5, rel=1e-9) for p in pieces)
    assert px3.Box((0, 0, 0), 1, 1, 1).Trim(path, keep_left=True).mass == pytest.approx(1, rel=1e-12)
    across = occ.Segment(occ.Pnt(0.5, -1, 0), occ.Pnt(0.5, 1, 0))
    assert len(path.Split(across)) == 2
    with pytest.raises(ValueError, match=r"^Trim: keep_left and keep_right need a cutter with faces"):
        path.Trim(across, keep_left=True)


def test_remove_faces_heals_the_solid():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    box.faces.Max(px.z)[0].name = "top"
    box.Fillet(box.edges.Max(px.z).Max(px.x), 2)
    plain = px3.RemoveFaces(box, box.faces(kind="cylinder"))
    assert plain.mass == pytest.approx(1000, rel=1e-9) and len(plain.faces) == 6
    assert "top" in [f.name for f in plain.faces]
    holed = px3.Subtract([px3.Box((0, 0, 0), 10, 10, 10), px3.Cylinder((5, 5, 0), 1, 10)])
    assert px3.RemoveFaces(holed, holed.faces(kind="cylinder")).mass == pytest.approx(1000, rel=1e-9)


def test_remove_faces_grows_up_to_the_faces_kept():
    part = px3.Unify([px3.Box((0, 0, 0), 10, 10, 2), px3.Box((3, 3, 2), 2, 2, 3)])
    side = [f for f in at(part, 0, 3) if f.center[2] > 2][0]
    base = at(part, 2, 2)
    plain = px3.RemoveFaces(part, side, keep=base)
    assert plain.mass == pytest.approx(200, rel=1e-9) and len(plain.faces) == 6
    with pytest.raises(ValueError, match=r"^RemoveFaces: Box\.\d+\.Face\.\d+ is both to remove and to keep"):
        px3.RemoveFaces(part, side, keep=[side])
    with pytest.raises(ValueError, match=r"^RemoveFaces: the faces to remove reach every face not kept"):
        px3.RemoveFaces(part, part.faces.Min(px.z), keep=side)
    box = px3.Box((0, 0, 0), 1, 1, 1)
    with pytest.raises(ValueError, match=r"^RemoveFaces: OCC cannot remove Face\.\d+"):
        px3.RemoveFaces(box, box.faces.Max(px.z))
    with pytest.raises(ValueError, match=r"^RemoveFaces: the part has no solid"):
        tube = px3.Faces(px3.Cylinder((0, 0, 0), 1, 5).faces(kind="cylinder"))
        px3.RemoveFaces(tube, tube.faces[0])


def test_remove_faces_takes_off_rounds_occ_refuses_in_the_order_given():
    def rounded_box(x0, x1, y0, y1, z0, z1, r):
        block = px3.Box((x0, y0, z0), x1 - x0, y1 - y0, z1 - z0)
        return block.Filleted(block.edges(kind="line")[(px.z > z0 + 1e-6) & (px.z < z1 - 1e-6)], r)

    def boss(x, y, r, length):
        return px3.Cylinder((0, 0, 0), r, length, plane=px.Plane(origin=(x, y, 80), normal=(0, 1, 0), axis=(1, 0, 0)))

    body = rounded_box(-110, 110, -65, 65, 0, 140, 12)
    body.faces("Fillet.**").name = "round"
    body = px3.Shell(body, body.faces.Max(px.z), 8)
    body.faces("Shell.**")(kind="cylinder").name = "round"
    part = body + (rounded_box(-124, 124, -79, 79, 128, 140, 26) - rounded_box(-102, 102, -57, 57, 127, 141, 4))
    for x, r_boss, r_bore in ((-55, 40, 26), (60, 46, 31)):
        part = part + boss(x, -77, r_boss, 20) + boss(x, 57, r_boss, 20)
        part = part + px3.Box((x - 5, -77, 10), 10, 12, 80 - r_boss) + px3.Box((x - 5, 65, 10), 10, 12, 80 - r_boss)
        part = part - boss(x, -78, r_bore, 156)
    plain = px3.RemoveFaces(part, part.faces(name="round"))
    assert plain.mass == pytest.approx(1141727.748610, rel=1e-9)


def test_a_cut_and_the_faces_beside_it_on_one_plane_merge_as_in_a_boolean():
    body = px3.Unify([px3.Box((0, 0, 0), 70, 20, 45), px3.Box((20, 0, 0), 30, 20, 60)])
    plane = px.Plane(px.XY, (0, 0, 45))
    lower = min(body.Split(plane), key=lambda p: p.Measure()["bounding_box"][1][2])
    trimmed = body.Trim(plane, keep_right=True)
    for piece in (lower, trimmed):
        top = [f for f in piece.faces if abs(f.center[2] - 45) < 1e-9]
        assert len(top) == 1 and top[0].mass == pytest.approx(70 * 20, rel=1e-9)


def test_an_axis_takes_a_selection_of_one_edge():
    post = px3.Box((-1, -1, 0), 2, 2, 20)
    axis = post.edges(kind="line")[(px.x > 0.5) & (px.y > 0.5)]
    arms = px3.CircularPattern(px3.Box((1, -1, 8), 10, 2, 4), axis, 4)
    assert arms.mass == pytest.approx(px3.CircularPattern(px3.Box((1, -1, 8), 10, 2, 4), axis[0], 4).mass, rel=1e-9)
    with pytest.raises(ValueError, match=r"the selection has \d+ elements; an axis is one straight edge"):
        px3.CircularPattern(px3.Box((1, -1, 8), 10, 2, 4), post.edges, 4)
