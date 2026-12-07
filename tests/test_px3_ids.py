# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import re

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def local(view):
    """the id within its part, whose own id is automatic: Box.1.Face.6 of Shape.3.Box.1.Face.6"""
    return re.sub(r"^Shape\.\d+\.", "", view.id)


def ids(views):
    return [local(v) for v in views]


def scope(part):
    """the scope its first solid is numbered under: Box.4 of Box.4.Solid.1"""
    return ids(part.solids)[0].rsplit(".", 2)[0]


def centers(views):
    return [tuple(round(c, 9) for c in v.center) for v in views]


def test_a_box_numbers_everything_under_its_scope_in_a_pads_order():
    box = px3.Box((0, 0, 0), 10, 20, 5)
    s = scope(box)
    assert box.id.startswith("Shape.") and s.startswith("Box.")
    assert ids(box.solids) == [s + ".Solid.1"]
    assert ids(box.faces) == [f"{s}.Face.{k}" for k in range(1, 7)]
    assert centers(box.faces) == [(5, 10, 0), (5, 0, 2.5), (10, 10, 2.5), (5, 20, 2.5), (0, 10, 2.5), (5, 10, 5)]
    assert ids(box.edges) == [f"{s}.Edge.{k}" for k in range(1, 13)]
    assert ids(box.vertices) == [f"{s}.Vertex.{k}" for k in range(1, 9)]
    assert box.faces[5].id == f"{box.id}.{s}.Face.6"
    assert box.mass == pytest.approx(1000.0)


def test_scopes_count_across_the_session_and_id_replaces_the_scope():
    a, b = px3.Box((0, 0, 0), 1, 1, 1), px3.Box((0, 0, 0), 1, 1, 1)
    assert int(scope(b).split(".")[1]) == int(scope(a).split(".")[1]) + 1
    block = px3.Box((0, 0, 0), 1, 1, 1, id="block")
    assert ids(block.faces)[5] == "block.Face.6" and block.faces[5].id == block.id + ".block.Face.6"
    with pytest.raises(ValueError, match="must start with a letter"):
        px3.Box((0, 0, 0), 1, 1, 1, id="1block")


def number(part):
    return int(part.id.split(".")[1])


def test_a_part_is_numbered_when_a_call_makes_it_whatever_is_looked_at_first():
    first, second = px3.Box((0, 0, 0), 1, 1, 1), px3.Box((0, 0, 0), 1, 1, 1)
    assert second.id.startswith("Shape.") and number(first) == number(second) - 1
    boss = px3.Box((0, 0, 0), 2, 2, 2)
    repr(boss)
    row = px3.LinearPattern(boss, (1, 0, 0), 3, 5)
    after = px3.Box((0, 0, 0), 1, 1, 1)
    assert number(after) == number(row) + 1 and number(row) == number(boss) + 1
    copied = boss.Copy()
    assert number(copied) == number(after) + 1


def test_a_part_takes_an_id_and_the_full_ids_follow_it():
    a = px3.Box((0, 0, 0), 1, 1, 1)
    inside = ids(a.faces)
    a.id = "housing"
    assert [f.id for f in a.faces] == ["housing." + i for i in inside]
    assert a.faces(inside[5])[0].id == a.faces("housing." + inside[5])[0].id == "housing." + inside[5]
    with pytest.raises(ValueError, match="must start with a letter"):
        a.id = "1housing"


def test_cylinders_and_cones_list_bottom_side_top():
    cylinder = px3.Cylinder((0, 0, 0), 2, 10, id="pin")
    assert ids(cylinder.faces) == ["pin.Face.1", "pin.Face.2", "pin.Face.3"]
    assert [f.kind for f in cylinder.faces] == ["plane", "cylinder", "plane"]
    assert [round(f.center[2], 9) for f in cylinder.faces] == [0, 5, 10]
    sector = px3.Cylinder((0, 0, 0), 2, 10, angle=90)
    assert [f.kind for f in sector.faces] == ["plane", "plane", "cylinder", "plane", "plane"]
    assert round(sector.faces[1].center[2], 9) == 0 and round(sector.faces[3].center[2], 9) == 10
    assert [round(sector.faces[k].center[2], 9) for k in (0, 4)] == [5, 5]
    assert sector.faces[0].center[1] == pytest.approx(0, abs=1e-9) and sector.faces[4].center[0] == pytest.approx(0, abs=1e-9)
    pointed = px3.Cone((0, 0, 0), 3, 0, 5)
    assert [f.kind for f in pointed.faces] == ["plane", "cone"]
    assert pointed.mass == pytest.approx(3.141592653589793 * 9 * 5 / 3)


def test_a_ramp_lists_its_five_faces_in_a_pads_order():
    ramp = px3.Wedge((0, 0, 0), 10, 4, 3, 0)
    assert len(ramp.faces) == 5
    assert centers(ramp.faces)[0] == (5, 2, 0)
    assert centers(ramp.faces)[-1] == (0, 2, 1.5)
    assert ramp.mass == pytest.approx(10 * 4 * 3 / 2)


def test_a_cut_keeps_the_ids_of_the_faces_it_trims():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    pin = px3.Cylinder((5, 5, -1), 2, 12, id="pin")
    drilled = px3.Subtract([block, pin])
    assert sorted(ids(drilled.faces)) == sorted([f"block.Face.{k}" for k in range(1, 7)] + ["pin.Face.2"])
    assert ids(drilled.solids) == ["block.Solid.1"]


def test_a_split_face_numbers_its_pieces_under_its_id_in_the_order_of_their_centres():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    slot = px3.Box((4, -1, 8), 2, 12, 3, id="slot")
    grooved = px3.Subtract([block, slot])
    by_id = {local(f): f for f in grooved.faces if local(f).startswith("block.Face.6")}
    assert sorted(by_id) == ["block.Face.6.1", "block.Face.6.2"]
    assert by_id["block.Face.6.1"].center[0] == pytest.approx(2.0)
    assert by_id["block.Face.6.2"].center[0] == pytest.approx(8.0)
    assert {"block.Face.2", "block.Face.4", "slot.Face.1", "slot.Face.3", "slot.Face.5"} <= set(ids(grooved.faces))


def test_pieces_whose_centres_tie_in_x_are_numbered_by_y():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    slots = [px3.Box((-1, y, 8), 12, 1, 3, id=f"slot{k}") for k, y in enumerate((2, 6))]
    grooved = px3.Subtract([block, *slots])
    by_id = {local(f): f for f in grooved.faces if local(f).startswith("block.Face.6")}
    assert sorted(by_id) == ["block.Face.6.1", "block.Face.6.2", "block.Face.6.3"]
    assert [by_id[f"block.Face.6.{k}"].center[1] for k in (1, 2, 3)] == pytest.approx([1.0, 4.5, 8.5])


def test_a_union_keeps_the_first_parts_solid_and_every_face_it_keeps():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    boss = px3.Box((2, 2, 10), 3, 3, 4, id="boss")
    joined = px3.Unify([block, boss])
    assert ids(joined.solids) == ["block.Solid.1"]
    assert sorted(ids(joined.faces)) == sorted([f"block.Face.{k}" for k in range(1, 7)] + [f"boss.Face.{k}" for k in range(2, 7)])


def test_a_move_in_place_keeps_every_id():
    box = px3.Box((0, 0, 0), 1, 2, 3, id="moved")
    before = [v.id for v in box.faces] + [v.id for v in box.edges] + [v.id for v in box.vertices]
    box.Translate((5, 0, 0))
    assert [v.id for v in box.faces] + [v.id for v in box.edges] + [v.id for v in box.vertices] == before


def rectangle(x=0, y=0, l=4, w=2, plane=px.XY):
    return px.Move((x, y), plane=plane).Rectangle(l, w).Face()


def test_a_pad_lists_start_cap_the_sides_in_the_profiles_edge_order_end_cap():
    face = rectangle()
    for k, e in enumerate(face.edges):
        e.name = f"e{k}"
    pad = px3.Pad(face, 3, id="pad")
    assert pad.id.startswith("Shape.")
    assert ids(pad.faces) == [f"pad.Face.{k}" for k in range(1, 7)]
    assert round(pad.faces[0].center[2], 9) == 0 and round(pad.faces[-1].center[2], 9) == 3
    assert [f.name for f in pad.faces[1:-1]] == ["e0", "e1", "e2", "e3"]
    assert ids(pad.solids) == ["pad.Solid.1"]
    assert ids(pad.edges) == [f"pad.Edge.{k}" for k in range(1, 13)]


def test_a_pad_both_ways_starts_at_its_back_end_drafted_too():
    face = rectangle()
    for k, e in enumerate(face.edges):
        e.name = f"e{k}"
    for pad in (px3.Pad(face, 3, length2=1), px3.Pad(face, 3, length2=1, draft=5), px3.Pad(face, 0, length2=1, draft=5)):
        assert pad.faces[0].center[2] == pytest.approx(-1)
        assert pad.faces[-1].center[2] == pytest.approx(pad.bounding_box[1][2])
        sides = [f.name for f in pad.faces[1:-1]]
        assert sides == ["e0", "e1", "e2", "e3"] or sides == ["e0", "e0", "e1", "e1", "e2", "e2", "e3", "e3"]
    drafted = px3.Pad(face, 3, draft=5)
    assert [f.name for f in drafted.faces] == [None, "e0", "e1", "e2", "e3", None]


def test_a_pocket_keeps_the_targets_ids_and_numbers_its_walls_and_floor():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    pocketed = px3.Pocket(block, rectangle(3, 3, 4, 4, px.Plane(px.XY, (0, 0, 10))), 2, id="pocket")
    assert pocketed.id != block.id
    own = sorted(i for i in ids(pocketed.faces) if not i.startswith("block."))
    assert own == [f"pocket.Face.{k}" for k in range(2, 7)]
    assert pocketed.faces("pocket.Face.6")[0].center[2] == pytest.approx(8.0)
    assert "block.Face.6" in ids(pocketed.faces)
    every = ids(pocketed.faces) + ids(pocketed.edges) + ids(pocketed.vertices)
    assert len(every) == len(set(every))
    assert all(i.startswith(("block.", "pocket.")) for i in every)


def test_a_revolve_numbers_its_sides_and_a_partial_turn_its_caps_first_and_last():
    ring = px.Move((1, 0)).Rectangle(2, 5).Face()
    tube = px3.Revolve(ring, px.V, id="tube")
    assert ids(tube.faces) == [f"tube.Face.{k}" for k in range(1, 5)]
    quarter = px3.Revolve(ring, px.V, 90)
    assert len(quarter.faces) == 6
    assert quarter.faces[0].center == pytest.approx((2, 2.5, 0))


def test_a_hole_keeps_the_targets_ids_and_numbers_its_wall():
    block = px3.Box((0, 0, 0), 20, 20, 10, id="block")
    sk = px.QuickSketch(px.Plane(px.XY, (0, 0, 10)))
    sk.Circle((5, 5), 2)
    drilled = px3.Hole(block, sk, id="hole")
    assert drilled.id != block.id
    own = [i for i in ids(drilled.faces) if not i.startswith("block.")]
    assert own and all(i.startswith("hole.Face.") for i in own)
    assert {"block.Face.1", "block.Face.6"} <= set(ids(drilled.faces))


def test_a_sweep_lists_start_cap_side_end_cap():
    rod = px3.Sweep(px.Circle((0, 0), 1, plane=px.YZ).Face(), px.Line((0, 0), (10, 0)), id="rod")
    assert ids(rod.faces) == ["rod.Face.1", "rod.Face.2", "rod.Face.3"]
    assert rod.faces[0].center[0] == pytest.approx(0, abs=1e-9)
    assert rod.faces[-1].center[0] == pytest.approx(10)


def test_a_multi_sections_loft_lists_start_cap_sides_end_cap():
    loft = px3.MultiSections([rectangle(), rectangle(plane=px.Plane(px.XY, (0, 0, 5)))], solid=True, id="loft")
    assert ids(loft.faces) == [f"loft.Face.{k}" for k in range(1, 7)]
    assert loft.faces[0].center[2] == pytest.approx(0, abs=1e-9)
    assert loft.faces[-1].center[2] == pytest.approx(5)


def test_a_fillet_keeps_the_parts_ids_and_numbers_its_faces_in_the_order_the_edges_came():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    own = box.id
    first, second = box.edges[0], box.edges[5]
    ends = first.midpoint, second.midpoint
    box.Fillet([first, second], 1, id="round")
    assert box.id == own
    new = {local(f): f for f in box.faces if not local(f).startswith("b.")}
    assert sorted(new) == ["round.Face.1", "round.Face.2"]
    for face, at in ((new["round.Face.1"], ends[0]), (new["round.Face.2"], ends[1])):
        assert sum((a - b) ** 2 for a, b in zip(face.center, at)) < 1.0
    assert {f"b.Face.{k}" for k in range(1, 7)} <= set(ids(box.faces))
    every = ids(box.faces) + ids(box.edges) + ids(box.vertices)
    assert len(every) == len(set(every)) and all(i.startswith(("b.", "round.")) for i in every)


def test_filleted_and_chamfered_keep_the_ids_and_number_only_their_new_faces_call_after_call():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    before = ids(box.faces)
    front, back, left = (box.edges(near=p)[0] for p in ((5, 0, 10), (5, 10, 10), (0, 5, 10)))
    once = box.Filleted(front, 1, id="r1")
    twice = once.Filleted(once.edges(local(back)), 1, id="r2")
    assert len({box.id, once.id, twice.id}) == 3
    assert local(twice.faces.Max(px.z)[0]) == "b.Face.6"
    assert sorted(i for i in ids(twice.faces) if not i.startswith("b.")) == ["r1.Face.1", "r2.Face.1"]
    every = ids(twice.faces) + ids(twice.edges) + ids(twice.vertices)
    assert len(every) == len(set(every)) and all(i.startswith(("b.", "r1.", "r2.")) for i in every)
    cut = box.Chamfered(left, 1, id="cut")
    assert "cut.Face.1" in ids(cut.faces) and "b.Face.6" in ids(cut.faces)
    assert ids(box.faces) == before


def test_a_copy_is_a_part_of_its_own_with_the_same_ids_in_it():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    before = ids(box.faces)
    moved = box.Translated((20, 0, 0))
    assert moved.id != box.id and ids(moved.faces) == before
    assert moved.faces[5].id == moved.id + ".b.Face.6"
    again = moved.Translated((20, 0, 0)).Rotated((0, 0, 0), (0, 0, 1), 90).Scaled((0, 0, 0), 2)
    assert ids(again.faces) == before
    copy = box.Copy()
    assert ids(copy.faces) == before and copy.id not in (box.id, moved.id)
    assert ids([box.faces[5].Copy().faces[0]]) == ["b.Face.6"]
    assert ids(box.faces) == before


def test_faces_sewn_together_keep_their_ids():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    top = box.faces.Max(px.z)[0]
    holed = top.ToPX() - px.Circle((5, 5), 2, plane=px.Plane(px.XY, (0, 0, 10))).Face()
    sewn = px3.Join([f for f in box.faces if f.id != top.id] + [holed.ToOCCShape()], tol=1e-6)
    assert sewn.kind == "shell" and len(sewn.edges) == 13
    assert {f"b.Face.{k}" for k in range(1, 6)} <= set(ids(sewn.faces))


def test_id_on_a_copy_names_the_new_part():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    right = box.Translated((20, 0, 0), id="right")
    assert right.id == "right" and right.faces[5].id == "right.b.Face.6"
    assert box.Rotated((0, 0, 0), (0, 0, 1), 90, id="turned").id == "turned"
    assert box.Mirrored((0, 0, 0), (1, 0, 0), id="mirror").id == "mirror"
    assert box.Scaled((0, 0, 0), 2, id="big").id == "big"
    assert box.Copy(id="twin").id == "twin" and box.faces[5].Copy(id="lid").faces[0].id == "lid.b.Face.6"
    assert box.Translated(20, 0, 0).id.startswith("Shape.")
    with pytest.raises(ValueError, match="must start with a letter"):
        box.Translated((1, 0, 0), id="1right")


def test_a_part_unified_with_its_copy_keeps_the_ids_apart_where_they_clash():
    half = px3.Box((0, 0, 0), 10, 10, 10, id="half")
    apart = half.Translated((20, 0, 0))
    both = px3.Unify([half, apart], id="both")
    assert sorted(ids(both.solids)) == ["both.2.half.Solid.1", "half.Solid.1"]
    assert sorted(ids(both.faces)) == sorted([f"half.Face.{k}" for k in range(1, 7)] + [f"both.2.half.Face.{k}" for k in range(1, 7)])
    every = ids(both.faces) + ids(both.edges) + ids(both.vertices)
    assert len(every) == len(set(every))
    assert both.faces("both.2.half.Face.6")[0].center == pytest.approx((25, 5, 10))
    summed = half + apart
    assert len(set(ids(summed.faces))) == 12 and all(re.fullmatch(r"(Unify\.\d+\.2\.)?half\.Face\.\d", i) for i in ids(summed.faces))
    pair = px3.Compound([half, apart], id="pair")
    assert sorted(ids(pair.solids)) == ["half.Solid.1", "pair.2.half.Solid.1"]
    assert ids(half.faces) == [f"half.Face.{k}" for k in range(1, 7)] and ids(apart.faces) == ids(half.faces)


def test_a_patterns_instances_carry_their_place_and_the_part_keeps_its_ids():
    boss = px3.Box((0, 0, 0), 2, 2, 2, id="boss")
    row = px3.LinearPattern(boss, (1, 0, 0), 3, 5, id="row")
    assert row.id.startswith("Shape.")
    assert sorted(ids(row.solids)) == ["boss.Solid.1", "row.1.boss.Solid.1", "row.2.boss.Solid.1"]
    ring = px3.CircularPattern(boss, ((10, 0, 0), (0, 0, 1)), 4, unify=False)
    others = sorted(i for i in ids(ring.solids) if i != "boss.Solid.1")
    assert len(others) == 3 and all(re.fullmatch(r"CircularPattern\.\d+\.[123]\.boss\.Solid\.1", i) for i in others)
    grid = px3.LinearPattern(boss, (1, 0, 0), 2, 5, (0, 1, 0), 2, 5, skip=(1, 1), unify=False, id="grid")
    assert sorted(ids(grid.solids)) == ["boss.Solid.1", "grid.0.1.boss.Solid.1", "grid.1.0.boss.Solid.1"]
    gap = px3.LinearPattern(boss, (1, 0, 0), 4, 5, skip=2, unify=False, id="gap")
    assert sorted(ids(gap.solids)) == ["boss.Solid.1", "gap.1.boss.Solid.1", "gap.3.boss.Solid.1"]


def test_a_shell_numbers_its_inner_walls_and_the_outer_faces_keep_their_ids():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    hollow = px3.Shell(box, box.faces[5], 1, id="wall")
    assert hollow.id != box.id
    assert [i for i in ids(hollow.faces) if i.startswith("wall.")] == [f"wall.Face.{k}" for k in range(1, 6)]
    assert {f"b.Face.{k}" for k in range(1, 6)} <= set(ids(hollow.faces))


def test_thickness_and_draft_keep_the_faces_ids_and_names():
    box = px3.Box((0, 0, 0), 10, 10, 10, id="b")
    box.faces[1].name = "front"
    for part in (px3.Thickness(box, box.faces[5], 1), px3.Draft(box, box.faces[1], 5, box.faces[0])):
        assert part.id != box.id
        assert sorted(ids(part.faces)) == [f"b.Face.{k}" for k in range(1, 7)]
        assert part.faces("b.Face.2")[0].name == "front"


def test_removing_faces_heals_the_neighbour_which_keeps_its_id():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    boss = px3.Box((2, 2, 10), 2, 2, 2, id="boss")
    joined = px3.Unify([block, boss])
    healed = px3.RemoveFaces(joined, [f for f in joined.faces if local(f).startswith("boss.")])
    assert sorted(ids(healed.faces)) == sorted(f"block.Face.{k}" for k in range(1, 7))


def test_a_boolean_is_a_new_part_and_numbers_the_edges_it_makes():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    pin = px3.Cylinder((5, 5, -1), 2, 12, id="pin")
    drilled = px3.Subtract([block, pin], id="drill")
    assert drilled.id not in (block.id, pin.id)
    rims = [i for i in ids(drilled.edges) if i.startswith("drill.")]
    assert rims and rims == [f"drill.Edge.{k}" for k in range(1, len(rims) + 1)]
    assert {e.kind for e in drilled.edges("drill")} == {"circle"}
    every = ids(drilled.faces) + ids(drilled.edges) + ids(drilled.vertices)
    assert len(every) == len(set(every)) and all(i.startswith(("block.", "pin.", "drill.")) for i in every)
    for made, word in ((px3.Unify([block, pin]), "Unify."), (block + pin, "Unify."), (block - pin, "Subtract."), (block * pin, "Intersect.")):
        assert any(i.startswith(word) for i in ids(made.edges))


def test_joins_and_compounds_are_parts_of_their_own():
    block = px3.Box((0, 0, 0), 1, 1, 1, id="block")
    both = px3.Compound([block, px3.Box((2, 0, 0), 1, 1, 1, id="other")], id="pair")
    assert both.id.startswith("Shape.")
    assert ids(both.solids) == ["block.Solid.1", "other.Solid.1"]


def test_a_file_read_through_occ_is_numbered_under_its_format_and_id_names_it(tmp_path):
    path = str(tmp_path / "bracket.step")
    px3.Box((0, 0, 0), 2, 3, 4).WriteStep(path)
    read = px3.FromStep(path)
    s = scope(read)
    assert s.startswith("STEP.") and read.id.startswith("Shape.")
    assert ids(read.faces) == [f"{s}.Face.{k}" for k in range(1, 7)]
    again = px3.FromStep(path, id="housing")
    assert ids(again.faces)[11 % 6] == "housing.Face.6"
    wrapped = px3.FromOCC(occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 1, 1)))
    assert scope(wrapped).startswith("OCC.")
    named = px.FromOCC(occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 1, 1)), id="cube")
    assert ids(named.faces)[0] == "cube.Face.1"


def test_flat_px3_results_stay_px3_and_to_px_converts_on_request():
    sheet = px3.Faces([rectangle()], id="sheet")
    assert isinstance(sheet, px3.Shape)
    assert ids(sheet.faces) == ["sheet.Face.1"]
    flat = sheet.ToPX()
    assert isinstance(flat, px.Shape) and flat.Measure()["area"] == pytest.approx(8.0)
    top = px3.Box((0, 0, 0), 2, 3, 4).faces[5]
    assert isinstance(top.Copy(), px3.Shape) and top.ToPX().Measure()["area"] == pytest.approx(6.0)
    with pytest.raises(ValueError):
        px3.Box((0, 0, 0), 1, 1, 1).ToPX()


def test_a_part_chooses_by_id_by_what_lies_under_an_id_and_by_glob():
    block = px3.Box((0, 0, 0), 10, 10, 10, id="block")
    boss = px3.Box((2, 2, 10), 3, 3, 4, id="boss")
    joined = px3.Unify([block, boss], id="joined")
    assert ids(joined.faces("block.Face.6")) == ["block.Face.6"]
    assert ids(joined.faces(joined.id + ".block.Face.6")) == ["block.Face.6"]
    assert ids(joined.faces("block.Face.-1")) == ["block.Face.6"]
    assert sorted(ids(joined.faces("boss"))) == [f"boss.Face.{k}" for k in range(2, 7)]
    assert sorted(ids(joined.faces("**.Face.2"))) == ["block.Face.2", "boss.Face.2"]
    everything_boss = joined("boss")
    assert {local(x).split(".")[1] for x in everything_boss} == {"Face", "Edge", "Vertex"}
    assert all(local(x).startswith("boss.") for x in everything_boss)
    with pytest.raises(ValueError, match="no element"):
        joined.faces(block.id + ".block.Face.6")
    drilled = px3.Subtract([block, px3.Cylinder((5, 5, -1), 2, 12)], id="drill")
    rims = drilled("drill")
    assert rims and {x.kind for x in rims} == {"circle", "vertex"} or {x.kind for x in rims} == {"circle"}
    assert all(local(x).startswith(("drill.Edge.", "drill.Vertex.")) for x in rims)


def test_a_name_given_as_an_id_says_how_to_choose_it():
    block = px3.Box((0, 0, 0), 10, 10, 10)
    block.faces[5].name = "lid"
    assert block.faces(name="lid")[0].id == block.faces[5].id
    with pytest.raises(ValueError, match="'lid' is a name: choose it with name='lid'"):
        block.faces("lid")
    with pytest.raises(ValueError) as plain:
        block.faces("rim")
    assert "is a name" not in str(plain.value)


def _key(p):
    return tuple(round(c, 6) for c in ((p.x, p.y, p.z) if hasattr(p, "x") else p))


def _once(keys):
    out = []
    for k in keys:
        if k not in out:
            out.append(k)
    return out


def _step_read(tmp_path):
    path = str(tmp_path / "part.step")
    px3.Box((0, 0, 0), 2, 3, 4).WriteStep(path)
    return px3.FromStep(path)


MADE = {
    "box": lambda tmp: px3.Box((0, 0, 0), 2, 3, 4),
    "pad": lambda tmp: px3.Pad(rectangle(), 3),
    "fillet": lambda tmp: _filleted(),
    "drilled": lambda tmp: px3.Subtract([px3.Box((0, 0, 0), 10, 10, 10), px3.Cylinder((5, 5, -1), 2, 12)]),
    "union": lambda tmp: px3.Unify([px3.Box((0, 0, 0), 10, 10, 10), px3.Box((2, 2, 10), 3, 3, 4)]),
    "glue": lambda tmp: px3.Glue([px3.Box((0, 0, 0), 1, 1, 1), px3.Box((1, 0, 0), 1, 1, 1)]),
    "pattern": lambda tmp: px3.LinearPattern(px3.Box((0, 0, 0), 1, 1, 1), (1, 0, 0), 3, 2),
    "step": _step_read,
}


def _filleted():
    box = px3.Box((0, 0, 0), 4, 4, 4)
    return box.Fillet(box.edges[0], 1)


@pytest.mark.parametrize("made", sorted(MADE))
def test_the_lists_follow_netgens_first_appearance_order(made, tmp_path):
    part = MADE[made](tmp_path)
    shape = part.ToOCCShape()
    for mine, theirs in ((part.solids, shape.solids), (part.faces, shape.faces), (part.edges, shape.edges)):
        assert [_key(v.center) for v in mine] == _once([_key(s.center) for s in theirs])
    assert [_key(v.p) for v in part.vertices] == _once([_key(v.p) for v in shape.vertices])


def test_netgens_mesh_numbers_the_faces_in_the_lists_order():
    from netgen.occ import OCCGeometry

    box = px3.Box((0, 0, 0), 1, 2, 3, id="m")
    for f in box.faces:
        f.name = local(f).replace(".", "_")
    mesh = OCCGeometry(box.ToOCCShape()).GenerateMesh(maxh=1.0)
    assert [fd.bcname for fd in mesh.FaceDescriptors()] == [f"m_Face_{k}" for k in range(1, 7)]


def test_an_element_takes_an_id_of_its_own_and_keeps_it_through_later_calls():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    top = box.faces.Max(px.z)[0]
    top.id = "lid"
    assert top.id == box.id + ".lid" and top._local == "lid"
    assert box.faces("lid")[0] == top and box("lid")[0] == top
    box.Fillet(box.edges[px.z > 9].Max(px.x), 1)
    assert len(box.faces("lid")) == 1 and box.faces("lid")[0].center[2] == pytest.approx(10)
    slotted = px3.Subtract([box, px3.Box((4, -1, 5), 2, 12, 10)])
    assert sorted(f._local for f in slotted.faces("lid")) == ["lid.1", "lid.2"]


def test_an_own_id_is_unique_in_its_part_and_checked():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    box.faces[5].id = "lid"
    with pytest.raises(ValueError, match="'lid' is taken in this shape"):
        box.faces[0].id = "lid"
    with pytest.raises(ValueError, match="'Box' is taken in this shape"):
        box.edges[0].id = "Box"
    with pytest.raises(ValueError, match="must start with a letter"):
        box.vertices[0].id = "1corner"
    with pytest.raises(ValueError, match="separates scopes"):
        box.solids[0].id = "a.b"
    box.vertices[0].id = "corner"
    box.solids[0].id = "block"
    assert box("corner")[0] == box.vertices[0] and box.solids("block")[0] == box.solids[0]


def test_a_parts_face_takes_an_id_that_its_features_keep():
    part = px3.Part()
    part.Pad(part.Sketch(px.XY).Move((0, 0)).Rectangle(40, 30), 8)
    part.faces.Max(px.z)[0].id = "top"
    assert part.faces("top")[0].id == part.id + ".top"
    part.Fillet(part.edges[px.z > 7].Max(px.x), 1)
    lid = part.Sketch("top")
    lid.Move((15, 10)).Rectangle(10, 10)
    part.Pocket("Sketch.-1", 2)
    assert len(part.faces("top")) == 1 and part.faces("top")[0].center[2] == pytest.approx(8)


def test_each_element_reduces_to_the_reference_an_assembly_takes():
    plate = px3.Box((0, 0, 0), 20, 20, 5) - px3.Cylinder((10, 10, -1), 3, 7)
    top = plate.faces.Max(px.z)[0]._reference
    assert top["primitive"] == "plane" and top["direction"] == pytest.approx((0, 0, 1)) and top["point"][2] == pytest.approx(5)
    bottom = plate.faces.Min(px.z)[0]._reference
    assert bottom["direction"] == pytest.approx((0, 0, -1))
    hole = plate.faces(kind="cylinder")[0]._reference
    assert hole["primitive"] == "cylinder" and hole["radius"] == pytest.approx(3) and not hole["convex"]
    assert hole["point"][:2] == pytest.approx((10, 10)) and abs(hole["direction"][2]) == pytest.approx(1)
    shaft = px3.Cylinder((0, 0, 0), 2, 10).faces(kind="cylinder")[0]._reference
    assert shaft["convex"] and shaft["radius"] == pytest.approx(2)
    rim = plate.edges(kind="circle").Max(px.z)[0]._reference
    assert rim["primitive"] == "circle" and rim["point"] == pytest.approx((10, 10, 5)) and rim["radius"] == pytest.approx(3)
    edge = plate.edges(kind="line")[0]._reference
    assert edge["primitive"] == "line" and sum(c * c for c in edge["direction"]) == pytest.approx(1)
    corner = plate.vertices.Min(px.x)[0]._reference
    assert corner["primitive"] == "point" and corner["point"][0] == pytest.approx(0)
    ball = px3.Sphere((1, 2, 3), 4).faces[0]._reference
    assert ball["primitive"] == "sphere" and ball["point"] == pytest.approx((1, 2, 3)) and ball["radius"] == pytest.approx(4) and ball["convex"]
    taper = px3.Cone((0, 0, 0), 5, 3, 10).faces(kind="cone")[0]._reference
    assert taper["primitive"] == "cone" and taper["point"] == pytest.approx((0, 0, 25)) and taper["direction"] == pytest.approx((0, 0, -1))
    assert taper["half_angle"] == pytest.approx(11.309932474, abs=1e-6) and taper["convex"]
    with pytest.raises(ValueError, match="an assembly takes a plane, cylinder, cone or sphere face"):
        plate.solids[0]._reference


def test_a_selection_of_one_element_passes_its_id_on_and_several_refuse():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    box.faces.Max(px.z).id = "lid"
    assert box.faces("lid")[0].center[2] == pytest.approx(10) and box.faces.Max(px.z).id == box.id + ".lid"
    assert box.faces.id is None
    with pytest.raises(ValueError, match="an id names one element, the selection has 6"):
        box.faces.id = "all"


def test_a_px3_id_chooses_its_own_element_and_a_glob_every_copy_s():
    block = px3.Box((0, 0, 0), 60, 40, 20)
    block.faces.Max(px.z).id = "top"
    pair = px3.Unify([block, block.Translated((0, 50, 0))], id="pair")
    assert [local(f) for f in pair.faces("top")] == ["top"]
    assert [local(f) for f in pair.faces("pair.2.top")] == ["pair.2.top"]
    assert sorted(local(f) for f in pair.faces("**.top")) == ["pair.2.top", "top"]
    bottom = local(block.faces.Min(px.z)[0])
    assert [local(f) for f in pair.faces(bottom)] == [bottom]


def test_a_long_session_drops_the_ids_and_properties_of_shapes_nothing_holds():
    from planex._planex import _px3
    kept = px3.Box((0, 0, 0), 10, 10, 10) + px3.Box((5, 5, 5), 10, 10, 10)
    names = sorted(f.id for f in kept.faces)
    for _ in range(150):
        px3.Box((0, 0, 0), 10, 10, 10) + px3.Box((5, 5, 5), 10, 10, 10)
    held, properties = _px3._MapSizes()
    assert held < 9000 and properties < 9000
    assert sorted(f.id for f in kept.faces) == names
