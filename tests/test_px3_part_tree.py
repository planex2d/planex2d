# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math
import time

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def block(width=40):
    part = px3.Part()
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(width, 30, id="r")
    return part.Pad(sk, 8)


def hv(sketch, point):
    plane = px.Plane(sketch)
    d = [point[k] - plane.origin[k] for k in range(3)]
    return (sum(d[k] * plane.h[k] for k in range(3)), sum(d[k] * plane.v[k] for k in range(3)))


def test_a_sketch_on_a_face_view_follows_the_face_like_one_by_id():
    part = block()
    top = part.faces.Max(px.z)[0]
    lid = part.QuickSketch(top)
    lid.Circle(hv(lid, (20, 15, 8)), 2)
    part.Pocket(lid, 2)
    part.Update({"Pad.1.length": 20})
    assert px.Plane(lid).origin[2] == pytest.approx(20)
    assert part.Measure()["volume"] == pytest.approx(40 * 30 * 20 - math.pi * 4 * 2, rel=1e-6)
    assert repr(part).endswith("2 features, 2 sketches)") and len(part.vertices) > 8


def test_deleting_a_feature_in_the_middle_rebuilds_the_later_ones():
    part = block()
    part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 8))).Move((10, 10)).Rectangle(10, 5), 4)
    part.Fillet("Pad.1.Edge.1", 1)
    part.Delete("Pad.2")
    plain = block().Fillet("Pad.1.Edge.1", 1)
    assert [f.kind for f in part.features] == ["Pad", "Fillet"]
    assert part.Measure()["volume"] == pytest.approx(plain.Measure()["volume"], rel=1e-9)


def test_delete_is_refused_while_a_sketch_or_a_formula_uses_the_feature():
    part = block()
    part.Sketch("Pad.1.Face.-1")
    with pytest.raises(ValueError, match="Delete: Sketch.2 use Pad.1; nothing changed"):
        part.Delete("Pad.1")
    other = block().Fillet("Pad.1.Edge.1", 1)
    other.Expression("Fillet.1.r = Pad.1.length / 8")
    with pytest.raises(ValueError, match="Fillet.1, the formula 'Fillet.1.r = Pad.1.length / 8' use Pad.1"):
        other.Delete("Pad.1")
    assert len(other.features) == 2


def test_a_failing_rebuild_changes_nothing_whatever_started_it():
    part = block().Fillet("Pad.1.Edge.1", 1)
    volume = part.Measure()["volume"]
    with pytest.raises((ValueError, RuntimeError)):
        part.Update({"Fillet.1.r": 50})
    assert part.values["Fillet.1.r"] == 1 and part.Measure()["volume"] == pytest.approx(volume)
    with pytest.raises((ValueError, RuntimeError)):
        part.Expression("Fillet.1.r = 50")
    with pytest.raises(ValueError, match="no formula drives"):
        part.RemoveExpression("Fillet.1.r")
    with pytest.raises((ValueError, RuntimeError)):
        part.Edit("Fillet.1", r=50)
    assert part.values["Fillet.1.r"] == 1 and part.Measure()["volume"] == pytest.approx(volume)


def test_formula_errors_name_what_is_wrong_and_add_nothing():
    part = block().Use(px.Parameters(th=4))
    with pytest.raises(ValueError, match="the left side is one of the part's values"):
        part.Expression("th = 3")
    part.Expression("Pad.1.length = 2 * th")
    with pytest.raises(ValueError, match="driven by 'Pad.1.length = 2 \\* th' already"):
        part.Expression("Pad.1.length = 3")
    with pytest.raises(ValueError):
        part.Expression("Pad.1.offset = nowhere + 1")
    part.Expression("Pad.1.length2 = Pad.1.draft + 1")
    with pytest.raises(ValueError, match="read each other in a circle"):
        part.Expression("Pad.1.draft = Pad.1.length2 - 1")
    assert part.values["Pad.1.draft"] == 0 and part.values["Pad.1.length2"] == 1


def test_inputs_from_outside_are_checked():
    part = block()
    with pytest.raises(ValueError, match="no finite number"):
        part.Update({"Pad.1.length": float("nan")})
    with pytest.raises(TypeError, match="a px.Parameters set"):
        part.Use(3)
    with pytest.raises(ValueError, match="has no input 'height'"):
        part.Edit("Pad.1", height=3)
    with pytest.raises(ValueError, match="no feature 'Pocket.9'"):
        part.Delete("Pocket.9")
    part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 8))).Move((0, 0)).Rectangle(4, 4), 2, id="boss")
    with pytest.raises(ValueError, match="'boss' is taken"):
        part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 10))).Move((0, 0)).Rectangle(2, 2), 2, id="boss")
    with pytest.raises(ValueError, match="must start with a letter"):
        part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 10))).Move((0, 0)).Rectangle(2, 2), 2, id="2nd")
    part.Expression("boss.length = 3")
    with pytest.raises(ValueError, match="driven by a formula"):
        part.Edit("boss", length=5)
    assert [f.id[len(part.id) + 1:] for f in part.features] == ["Pad.1", "boss"]


def test_a_sketch_goes_on_a_plane_or_a_planar_face():
    part = block().Fillet("Pad.1.Edge.1", 1)
    with pytest.raises(ValueError):
        part.Sketch("Fillet.1.Face.1")
    with pytest.raises(ValueError, match="chooses 6 faces"):
        part.Sketch("Pad.1")


def test_a_sketch_whose_face_is_gone_stops_the_rebuild_and_nothing_moves():
    part = block()
    part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 8))).Move((10, 10)).Rectangle(10, 5), 4)
    lid = part.QuickSketch("Pad.2.Face.-1")
    lid.Circle(hv(lid, (15, 12.5, 12)), 1)
    part.Pocket(lid, 1)
    before = px.Plane(lid).origin
    with pytest.raises(ValueError, match="was drawn on Pad.2.Face.6, which is gone"):
        part.Deactivate("Pad.2")
    assert part.features[1].active and px.Plane(lid).origin == pytest.approx(before)


def test_a_part_sketch_projects_and_constrains_to_the_bodys_edges_by_their_ids():
    part = block()
    edge = part.edges[(px.z > 7) & (px.y < 1)][0]
    lid = part.Sketch("Pad.1.Face.-1")
    lid.Project(edge)
    assert f"Projection.1.{edge._local}" in lid.elements["Line"]
    lid.Circle(hv(lid, (20, 10, 8)), 2, id="c")
    lid.Constrain("c.center", f"Projection.1.{edge._local}", px.Distance, 5)
    part.Pocket(lid, 2)
    hole = part.faces(kind="cylinder")[0]
    assert abs(hole._reference["point"][1]) == pytest.approx(5, abs=1e-9)
    part.Update({"Pad.1.length": 12})
    hole = part.faces(kind="cylinder")[0]
    assert abs(hole._reference["point"][1]) == pytest.approx(5, abs=1e-9)


def deep_block():
    part = px3.Part()
    base = part.Sketch(px.XY)
    base.Move((0, 0)).Rectangle(40, 30, id="r")
    base.Constrain("r.Line.2", px.Distance, 30, id="depth")
    part.Pad(base, 8)
    return part, base


def test_a_projection_follows_its_edge_when_the_face_grows():
    part, base = deep_block()
    edge = part.edges[(px.z > 7) & (px.y < 1)][0]
    lid = part.Sketch("Pad.1.Face.-1")
    lid.Project(edge)
    lid.Circle(hv(lid, (20, 10, 8)), 2, id="c")
    lid.Constrain("c.center", f"Projection.1.{edge._local}", px.Distance, 5)
    part.Pocket(lid, 2)
    base.Update({"depth": 50})
    part.Update()
    low = part.Measure()["bounding_box"][0][1]
    hole = part.faces(kind="cylinder")[0]
    assert hole._reference["point"][1] - low == pytest.approx(5, abs=1e-6)


def test_a_constraint_to_a_body_edge_follows_it_in_a_sketch_on_a_plane():
    part, base = deep_block()
    back = part.edges[(px.z > 7) & (px.y > 29)][0]
    lid = part.Sketch(px.Plane(px.XY, (0, 0, 8)))
    lid.Circle((20, 20), 2, id="c")
    lid.Constrain("c.center", part(back._local), px.Distance, 4)
    assert lid._projections == [("Projection.1", part.id, [back._local])]
    part.Pocket(lid, 2)
    base.Update({"depth": 50})
    part.Update()
    high = part.Measure()["bounding_box"][1][1]
    hole = part.faces(kind="cylinder")[0]
    assert high - hole._reference["point"][1] == pytest.approx(4, abs=1e-6)
    part.id = "bracket"
    base.Update({"depth": 40})
    part.Update()
    high = part.Measure()["bounding_box"][1][1]
    hole = part.faces(kind="cylinder")[0]
    assert high - hole._reference["point"][1] == pytest.approx(4, abs=1e-6)


def test_a_projected_edge_gone_at_a_rebuild_raises_and_nothing_changes():
    part = block()
    part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 8))).Move((10, 10)).Rectangle(10, 5), 4)
    edge = part.edges[(px.z > 11) & (px.y < 10.5)][0]
    lid = part.Sketch(px.Plane(px.XY, (0, 0, 12)))
    lid.Project(part(edge._local))
    lid.Circle((15, 12), 1, id="c")
    lid.Constrain("c.center", f"Projection.1.{edge._local}", px.Distance, 2.5)
    part.Pocket(lid, 1)
    volume, state = part.Measure()["volume"], lid._state
    with pytest.raises(ValueError, match=f"Sketch.3: Projection.1 was projected from {edge._local}, which is gone"):
        part.Deactivate("Pad.2")
    assert part.features[1].active and lid._state == state and part.Measure()["volume"] == pytest.approx(volume)
    with pytest.raises(ValueError, match="Delete: Sketch.3 use Pad.2; nothing changed"):
        part.Delete("Pad.2")


def test_a_projection_the_sketch_cannot_follow_raises_and_nothing_changes():
    part, base = deep_block()
    front = part.edges[(px.z > 7) & (px.y < 1)][0]
    back = part.edges[(px.z > 7) & (px.y > 29)][0]
    lid = part.Sketch(px.Plane(px.XY, (0, 0, 8)))
    lid.Circle((20, 15), 15, id="c")
    lid.Constrain("c", front, px.Tangent)
    lid.Constrain("c", back, px.Tangent)
    with pytest.warns(px.PlanexWarning, match="follows from Tangent.1, Tangent.2"):
        lid.Constrain("c", px.Radius, 15)
    part.Pocket(lid, 2)
    volume, state = part.Measure()["volume"], lid._state
    base.Update({"depth": 50})
    with pytest.raises(ValueError, match="no solution with Projection.1, Projection.2 projected again"):
        part.Update()
    assert lid._state == state
    with pytest.warns(px.PlanexWarning, match="the inputs of Pad.1 changed since the last Update"):
        assert part.Measure()["volume"] == pytest.approx(volume)


def test_a_quick_sketch_and_an_unused_sketch_follow_the_body_too():
    part, base = deep_block()
    back = part.edges[(px.z > 7) & (px.y > 29)][0]
    marks = part.QuickSketch(px.Plane(px.XY, (0, 0, 8)))
    marks.Project(back)
    line = f"Projection.1.{back._local}"
    base.Update({"depth": 50})
    part.Update()
    high = part.Measure()["bounding_box"][1][1]
    assert marks.Location(line + ".start")[1] == pytest.approx(high, abs=1e-9)


def test_a_projection_of_another_shape_stays_a_copy():
    part = block()
    other = px3.Box((0, 0, 0), 5, 5, 5)
    lid = part.QuickSketch(px.Plane(px.XY, (0, 0, 8)))
    lid.Project(other.edges[0])
    before = lid._state
    part.Update({"Pad.1.length": 10})
    assert lid._projections == [("Projection.1", other.id, [other.edges[0]._local])] and lid._state == before


def test_a_late_change_rebuilds_only_the_later_features():
    part = block()
    for k in range(1, 5):
        part.Fillet(f"Pad.1.Edge.{k}", 0.5)
    for k in range(2, 6):
        sketch = part.QuickSketch(px.Plane(px.XY, (0, 0, 8)))
        sketch.Circle((8 * k - 4, 15), 1)
        part.Pocket(sketch, 2)
    bodies = [st.body for st in part._steps]
    start = time.perf_counter()
    part.Update({"Pocket.4.length": 3})
    late = time.perf_counter() - start
    assert all(part._steps[k].body is bodies[k] for k in range(len(bodies) - 1))
    start = time.perf_counter()
    part.Update({"Pad.1.length": 9})
    full = time.perf_counter() - start
    assert all(part._steps[k].body is not bodies[k] for k in range(len(bodies)))
    assert late < full and full < 2.0


def test_what_needs_a_body_or_a_known_sketch_says_so():
    empty = px3.Part()
    with pytest.raises(ValueError, match="has no body yet"):
        empty.faces
    with pytest.raises(ValueError, match="has no body yet"):
        empty.Fillet("Pad.1.Edge.1", 1)
    part = block()
    with pytest.raises(ValueError, match="no sketch 'Sketch.9' here"):
        part.Pad("Sketch.9", 2)
    with pytest.raises(ValueError, match="neutral chooses 6 faces; it takes one face"):
        part.Draft("Pad.1.Face.2", 5, "Pad.1")
    face = px3.Part().Add(px.Move((0, 0)).Rectangle(3, 3).Face())
    assert [f.kind for f in face.features] == ["Add"] and len(face.faces) == 1


def test_a_parameter_update_whose_rebuild_fails_leaves_everything_as_it_was():
    p = px.Parameters(r=1)
    part = block().Fillet("Pad.1.Edge.1", 1).Use(p).Expression("Fillet.1.r = r")
    with pytest.raises(ValueError, match="every sketch stays as it was"):
        p.Update(r=50)
    assert p["r"] == 1 and part.values["Fillet.1.r"] == 1
    with pytest.raises(ValueError, match="Expression 'Pad.1.offset = sqrt\\(0 - r\\)'"):
        part.Expression("Pad.1.offset = sqrt(0 - r)")


def test_own_ids_on_a_part_stay_through_its_rebuilds_and_links_by_feature_id_still_find_them():
    part = block()
    lid = part.QuickSketch(part.faces.Max(px.z)[0])
    lid.Circle(hv(lid, (20, 15, 8)), 2)
    part.faces.Max(px.z)[0].id = "top"
    part.faces.Min(px.x)[0].id = "left"
    part.Pocket(lid, 2)
    part.Update({"Pad.1.length": 20})
    assert part.faces("top").ids == [f"{part.id}.top"] and part.faces("top")[0].center[2] == pytest.approx(20)
    assert part.faces("left")[0].center[0] == pytest.approx(0) and px.Plane(lid).origin[2] == pytest.approx(20)
    part.faces("top")[0].id = "deck"
    part.Update({"Pad.1.length": 12})
    assert part.faces("deck")[0].center[2] == pytest.approx(12)
    with pytest.raises(ValueError, match="no element 'top'"):
        part.faces("top")


def boss():
    part = block()
    return part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 8))).Move((10, 10)).Rectangle(10, 5), 4)


def test_a_later_feature_may_remove_an_own_id_but_a_change_that_loses_it_raises_and_changes_nothing():
    part = boss()
    part.faces.Max(px.z)[0].id = "boss_top"
    cut = part.QuickSketch("boss_top")
    cut.Circle(hv(cut, (15, 12.5, 12)), 8)
    part.Pocket(cut, 2)
    with pytest.raises(ValueError, match="no element 'boss_top'"):
        part.faces("boss_top")
    part.Update({"Pad.2.length": 6})
    assert px.Plane(cut).origin[2] == pytest.approx(14) and part.faces.Max(px.z)[0].center[2] == pytest.approx(12)
    volume = part.Measure()["volume"]
    with pytest.raises(ValueError, match=r"boss_top was set on Pad\.2\.Face\.\d+, which is gone from"):
        part.Deactivate("Pad.2")
    assert part.features[1].active and part.Measure()["volume"] == pytest.approx(volume)


def test_names_colors_and_mesh_sizes_on_a_part_stay_through_its_rebuilds():
    part = block()
    part.faces.col = (0.8, 0.2, 0.2)
    part.faces.name = "steel"
    part.faces.maxh = 2.0
    part.faces.Max(px.z)[0].name = "top"
    part.faces.Max(px.z)[0].edges.hpref = 1.0
    part.Update({"Pad.1.length": 12})
    assert {tuple(round(c, 6) for c in f.col[:3]) for f in part.faces} == {(0.8, 0.2, 0.2)}
    assert sorted(f.name for f in part.faces) == ["steel"] * 5 + ["top"] and {f.maxh for f in part.faces} == {2.0}
    assert part.faces(name="top")[0].center[2] == pytest.approx(12)
    assert [e.hpref for e in part.faces(name="top")[0].edges] == [1.0] * 4 and {e.hpref for e in part.faces.Min(px.z)[0].edges} == {None}
    p = px.Parameters(th=10)
    plate = px3.Part(id="plate").Use(p)
    plate.Pad(plate.QuickSketch(px.XY).Rectangle((0, 0), (40, 20)), 10)
    plate.Expression("Pad.1.length = th")
    plate.faces.col = (0.2, 0.2, 0.8)
    p.Update(th=14)
    assert plate.faces.Max(px.z)[0].center[2] == pytest.approx(14)
    assert {tuple(round(c, 6) for c in f.col[:3]) for f in plate.faces} == {(0.2, 0.2, 0.8)}


def test_a_change_that_loses_a_named_element_raises_and_changes_nothing():
    part = boss()
    part.faces.Max(px.z)[0].name = "boss_top"
    volume = part.Measure()["volume"]
    with pytest.raises(ValueError, match=r"'s name cannot stay: Pad\.2\.Face\.\d+ is gone from"):
        part.Deactivate("Pad.2")
    assert part.features[1].active and part.Measure()["volume"] == pytest.approx(volume)
    assert part.faces(name="boss_top")[0].center[2] == pytest.approx(part.faces.Max(px.z)[0].center[2])


def test_a_setting_on_all_faces_belongs_to_the_part_and_follows_its_changes():
    part = boss()
    red, blue = (0.8, 0.2, 0.2), (0.2, 0.2, 0.8)
    part.faces.col = red
    part.faces.Min(px.z)[0].col = blue
    part.edges.maxh = 0.5
    count = len(part.faces)
    part.Deactivate("Pad.2")
    colors = [tuple(round(c, 6) for c in f.col[:3]) for f in part.faces]
    assert len(part.faces) < count and colors.count(blue) == 1 and set(colors) == {red, blue}
    assert tuple(round(c, 6) for c in part.faces.Min(px.z)[0].col[:3]) == blue and {e.maxh for e in part.edges} == {0.5}
    part.Activate("Pad.2")
    colors = [tuple(round(c, 6) for c in f.col[:3]) for f in part.faces]
    assert len(part.faces) == count and colors.count(blue) == 1 and set(colors) == {red, blue}
    assert {e.maxh for e in part.edges} == {0.5}


def test_an_assembly_keeps_its_constraints_on_a_parts_own_ids_when_the_part_changes():
    plate = px3.Box((0, 0, 0), 40, 40, 5) - px3.Cylinder((20, 20, -1), 3, 7)
    plate.id = "plate"
    plate.faces(kind="cylinder")[0].id = "bore"
    plate.faces.Max(px.z)[0].id = "top"
    pin = px3.Part(id="pin")
    pin.Pad(pin.QuickSketch(px.XY).Circle((0, 0), 3), 12)
    pin.faces(kind="cylinder")[0].id = "shaft"
    pin.faces.Min(px.z)[0].id = "foot"
    asm = px3.Assembly().Add(plate).Add(pin, at=(5, 3, 20)).Constrain("plate", px3.Fix)
    asm.Constrain("pin.shaft", "plate.bore", px3.Concentric).Constrain("pin.foot", "plate.top", px3.Contact)
    pin.Update({"Pad.1.length": 30})
    asm.Update()
    assert asm("pin").placement.origin == pytest.approx((20, 20, 5), abs=1e-6)
    assert asm("pin").shape.faces("pin.shaft")[0].mass == pytest.approx(2 * math.pi * 3 * 30, rel=1e-9)
