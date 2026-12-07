# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math
import time
import warnings

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def plate_and_pin(pin_radius=3):
    plate = px3.Box((0, 0, 0), 40, 40, 5) - px3.Cylinder((20, 20, -1), 3, 7)
    plate.id = "plate"
    plate.faces(kind="cylinder")[0].id = "bore"
    plate.faces.Max(px.z)[0].id = "top"
    plate.faces.Min(px.z)[0].id = "bottom"
    pin = px3.Cylinder((0, 0, 0), pin_radius, 12)
    pin.id = "pin"
    pin.faces(kind="cylinder")[0].id = "shaft"
    pin.faces.Min(px.z)[0].id = "foot"
    return plate, pin


def seated():
    plate, pin = plate_and_pin()
    asm = px3.Assembly().Add(plate).Add(pin, at=(5, 3, 20))
    asm.Constrain("plate", px3.Fix)
    asm.Constrain("pin.shaft", "plate.bore", px3.Concentric).Constrain("pin.foot", "plate.top", px3.Contact)
    return asm, plate, pin


def origin(asm, instance):
    return asm(instance).placement.origin


def test_a_pin_seats_in_its_bore_on_the_plate_and_the_plate_stays():
    asm, plate, pin = seated()
    assert origin(asm, "pin") == pytest.approx((20, 20, 5), abs=1e-9)
    assert origin(asm, "plate") == pytest.approx((0, 0, 0), abs=1e-12)
    assert asm("pin").placement.normal == pytest.approx((0, 0, 1), abs=1e-9)
    assert asm.constraints == ["Fix.1", "Concentric.1", "Contact.1"]
    assert asm("pin").shape.faces("pin.foot")[0].center == pytest.approx((20, 20, 5), abs=1e-9)


def test_moves_respect_the_constraints_unless_told_not_to():
    asm, plate, pin = seated()
    asm.Translate("pin", (5, 0, 3))
    assert origin(asm, "pin") == pytest.approx((20, 20, 5), abs=1e-9)
    asm.Rotate("pin", (20, 20, 0), (0, 0, 1), 40)
    assert origin(asm, "pin") == pytest.approx((20, 20, 5), abs=1e-9)
    asm.Translate("pin", (30, 0, 0), respect_constraints=False)
    assert origin(asm, "pin") == pytest.approx((50, 20, 5), abs=1e-9)
    asm.Update()
    assert origin(asm, "pin") == pytest.approx((20, 20, 5), abs=1e-6)
    asm.Drag("pin", (20, 20, 40))
    assert origin(asm, "pin") == pytest.approx((20, 20, 5), abs=1e-6)


def test_a_distance_walks_to_its_new_value():
    plate, pin = plate_and_pin()
    asm = px3.Assembly().Add(plate).Add(pin, at=(18, 21, 9))
    asm.Constrain("plate", px3.Fix).Constrain("pin.shaft", "plate.bore", px3.Concentric)
    asm.Constrain("pin.foot", "plate.top", px3.Distance, 2, id="lift")
    assert origin(asm, "pin") == pytest.approx((20, 20, 7), abs=1e-9)
    asm.Update({"lift": 10}, steps=4)
    assert origin(asm, "pin") == pytest.approx((20, 20, 15), abs=1e-9)
    with pytest.raises(ValueError, match="no constraint 'height'"):
        asm.Update({"height": 3})
    with pytest.raises(ValueError, match="is a Concentric, it has no value"):
        asm.Update({"Concentric.1": 3})


def test_a_part_changed_after_add_enters_with_update_and_warns_before():
    asm, plate, pin = seated()
    pin.Fillet(pin.edges[px.z > 11].Max(px.z), 1)
    with pytest.warns(px.PlanexWarning, match="pin changed since the last Update"):
        asm.ToOCCShape()
    asm.Update()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        asm.ToOCCShape()
    assert len(asm("pin").shape.faces) == len(pin.faces)


def test_replace_keeps_the_ids_or_raises_and_changes_nothing():
    asm, plate, pin = seated()
    long_pin = px3.Cylinder((0, 0, 0), 3, 30)
    long_pin.faces(kind="cylinder")[0].id = "shaft"
    long_pin.faces.Min(px.z)[0].id = "foot"
    asm.Replace("pin", long_pin)
    assert asm("pin").part is long_pin and asm("pin").shape.bounding_box[1][2] == pytest.approx(35, abs=1e-6)
    block = px3.Box((0, 0, 0), 1, 1, 1)
    with pytest.raises(ValueError, match="Replace: 'pin.shaft': the part of pin has no face, edge or vertex 'shaft'"):
        asm.Replace(long_pin, block)
    assert asm("pin").part is long_pin


def test_instances_take_their_parts_id_then_their_place():
    plate, pin = plate_and_pin()
    asm = px3.Assembly(id="rig").Add(plate).Add(pin).Add(pin).Add(pin, id="spare")
    assert [i.id for i in asm.instances] == ["plate", "pin", "pin.2", "spare"] and asm.id == "rig"
    with pytest.raises(ValueError, match="an instance 'spare' is in this assembly already"):
        asm.Add(pin, id="spare")


def test_glued_instances_share_their_faces_and_overlapping_ones_raise():
    plate, pin = plate_and_pin()
    cap = px3.Box((0, 0, 0), 10, 10, 3)
    cap.id = "cap"
    cap.faces.Min(px.z)[0].id = "under"
    asm = px3.Assembly().Add(plate).Add(cap, at=(2, 2, 9)).Constrain("plate", px3.Fix)
    asm.Constrain("cap.under", "plate.top", px3.Contact)
    assert origin(asm, "cap") == pytest.approx((2, 2, 5), abs=1e-9)

    def shared(shape):
        return sum(len(s.faces) for s in shape.solids) - len(px3.FromOCC(shape).faces)

    assert shared(asm.ToOCCShape()) == 0 and shared(asm.ToOCCShape(glue=["cap", "plate"])) == 1
    fat = px3.Cylinder((0, 0, 0), 3.5, 12)
    fat.id = "fat"
    overlap = px3.Assembly().Add(plate).Add(fat, at=(20, 20, -1))
    with pytest.raises(ValueError, match="the glued instances .* overlap"):
        overlap.ToOCCShape(glue=True)


def test_wrong_elements_and_impossible_constraints_raise_and_change_nothing():
    asm, plate, pin = seated()
    with pytest.raises(ValueError, match="Concentric takes two axes"):
        asm.Constrain("pin.foot", "plate.top", px3.Concentric)
    with pytest.raises(ValueError, match="names no instance's element"):
        asm.Constrain("nut.shaft", "plate.bore", px3.Concentric)
    with pytest.raises(ValueError, match="a hole touches no plane"):
        asm.Constrain("plate.bore", "pin.foot", px3.Contact)
    with pytest.raises(ValueError, match="no placement satisfies it"):
        asm.Constrain("pin.foot", "plate.top", px3.Distance, 4)
    assert asm.constraints == ["Fix.1", "Concentric.1", "Contact.1"]
    assert origin(asm, "pin") == pytest.approx((20, 20, 5), abs=1e-9)
    with pytest.raises(TypeError, match="takes one value"):
        asm.Constrain("pin.foot", "plate.top", px3.Distance)


def test_an_angle_turns_a_lever_about_its_hinge():
    base = px3.Box((0, 0, 0), 20, 20, 2)
    base.id = "base"
    base.faces.Max(px.z)[0].id = "top"
    base.faces.Max(px.x)[0].id = "side"
    lever = px3.Box((0, 0, 0), 30, 4, 2) + px3.Cylinder((0, 2, 0), 2, 2)
    lever.id = "lever"
    lever.faces(kind="cylinder")[0].id = "eye"
    lever.faces.Min(px.z)[0].id = "under"
    lever.faces.Max(px.x)[0].id = "end"
    pin_axis = px3.Cylinder((10, 10, 0), 1, 6)
    pin_axis.id = "axle"
    pin_axis.faces(kind="cylinder")[0].id = "shaft"
    asm = px3.Assembly().Add(base).Add(pin_axis).Add(lever, at=(10, 8, 2))
    asm.Constrain("base", px3.Fix).Constrain("axle", px3.Fix)
    asm.Constrain("lever.eye", "axle.shaft", px3.Concentric).Constrain("lever.under", "base.top", px3.Contact)
    asm.Constrain("lever.end", "base.side", px3.Angle, 30, id="swing")
    n = asm("lever").shape.faces("lever.end")[0]._reference["direction"]
    assert abs(n[0]) == pytest.approx(0.8660254037844, abs=1e-9)
    asm.Update({"swing": 60}, steps=3)
    n = asm("lever").shape.faces("lever.end")[0]._reference["direction"]
    assert abs(n[0]) == pytest.approx(0.5, abs=1e-9) and origin(asm, "lever")[2] == pytest.approx(2, abs=1e-9)


def test_a_step_file_keeps_the_structure_one_part_and_its_instances(tmp_path):
    plate, pin = plate_and_pin()
    asm = px3.Assembly(id="rig").Add(plate).Add(pin, at=(5, 5, 5)).Add(pin, at=(30, 30, 5))
    asm.WriteStep(tmp_path / "rig", unit=px.mm, scale=1)
    text = (tmp_path / "rig.step").read_text()
    assert text.count("NEXT_ASSEMBLY_USAGE_OCCURRENCE") == 3
    assert "'pin.2'" in text and "'rig'" in text
    back = px3.FromStep(tmp_path / "rig.step", unit=px.mm, scale=1)
    assert len(back.solids) == 3
    centers = sorted(round(s.center[0]) for s in back.solids)
    assert centers == [5, 20, 30]


def test_a_step_file_carries_the_names_of_the_parts_solids_and_faces(tmp_path):
    plate = px3.Box((0, 0, 0), 100, 60, 10) - px3.Cylinder((30, 30, 0), 5, 10) - px3.Cylinder((70, 30, 0), 5, 10)
    plate.solids.name = "steel"
    plate.faces.Max(px.z)[0].name = "deck"
    pin = px3.Cylinder((0, 0, 0), 5, 30)
    pin.solids.name = "brass"
    asm = px3.Assembly(id="rig").Add(plate, id="plate").Constrain("plate", px3.Fix)
    asm.Add(pin, at=(30, 30, 0)).Add(pin, at=(70, 30, 0))
    asm.WriteStep(tmp_path / "rig")
    text = (tmp_path / "rig.step").read_text()
    assert "MANIFOLD_SOLID_BREP('steel'" in text and "MANIFOLD_SOLID_BREP('brass'" in text and "ADVANCED_FACE('deck'" in text
    assert len(px3.FromStep(tmp_path / "rig.step").solids) == 3


def test_a_sub_assembly_is_one_rigid_part_named_through_it(tmp_path):
    plate, pin = plate_and_pin()
    peg = px3.Assembly(id="peg").Add(plate).Add(pin, at=(0, 0, 9)).Constrain("plate", px3.Fix)
    peg.Constrain("pin.shaft", "plate.bore", px3.Concentric).Constrain("pin.foot", "plate.top", px3.Contact)
    base = px3.Box((0, 0, 0), 100, 100, 10)
    base.id = "base"
    base.faces.Max(px.z)[0].id = "deck"
    rig = px3.Assembly(id="rig").Add(base).Add(peg, at=(10, 10, 30)).Constrain("base", px3.Fix)
    rig.Constrain("peg.plate.bottom", "base.deck", px3.Contact)
    assert origin(rig, "peg") == pytest.approx((10, 10, 10), abs=1e-9)
    assert rig("peg").shape.faces("peg.pin.foot")[0].center == pytest.approx((30, 30, 15), abs=1e-9)
    rig.WriteStep(tmp_path / "rig", unit=px.mm, scale=1)
    text = (tmp_path / "rig.step").read_text()
    assert text.count("NEXT_ASSEMBLY_USAGE_OCCURRENCE") == 4 and "'peg'" in text
    assert len(px3.FromStep(tmp_path / "rig.step", unit=px.mm, scale=1).solids) == 3
    pin.Fillet(pin.edges[px.z > 11].Max(px.z), 1)
    with pytest.warns(px.PlanexWarning, match="peg changed since the last Update"):
        rig.ToOCCShape()


def test_a_sub_assembly_placed_under_the_id_of_an_instance_inside_it_keeps_both_in_its_ids():
    pin = px3.Part(id="pin")
    pin.Pad(pin.QuickSketch(px.XY).Circle((0, 0), 5), 20, id="body")
    group = px3.Assembly(id="group").Add(pin, id="pin").Constrain("pin", px3.Fix)
    plate = px3.Part(id="plate")
    plate.Pad(plate.QuickSketch(px.XY).Rectangle((-20, -20), (20, 20)), 5, id="body")
    asm = px3.Assembly(id="top").Add(plate, id="plate").Constrain("plate", px3.Fix)
    asm.Add(group, id="pin", at=(0, 0, 8))
    bottom = [f for f in asm("pin").faces(kind="plane") if abs(f.center[2] - 8) < 1e-9][0]
    assert str(bottom.id).endswith("pin.pin.body.Face.1")
    asm.Constrain(bottom, asm("plate").faces(kind="plane").Max(px.z), px3.Contact)
    assert min(f.center[2] for f in asm("pin").faces(kind="plane")) == pytest.approx(5, abs=1e-9)


def test_the_status_counts_what_can_still_move_and_names_redundant_constraints():
    asm, plate, pin = seated()
    assert asm.dof == 1 and asm.status == "under" and asm.redundant == []
    asm.Constrain("pin.foot", "plate.top", px3.Coincident)
    assert "Coincident.1" in asm.redundant and "Concentric.1" not in asm.redundant and asm.dof == 1
    plate2, pin2 = plate_and_pin()
    free = px3.Assembly().Add(plate2).Add(pin2)
    assert free.dof == 12 and free.status == "under"
    free.Constrain("plate", px3.Fix).Constrain("pin", px3.Fix)
    assert free.dof == 0 and free.status == "full"


def test_measures_reach_across_instances():
    plate, pin = plate_and_pin()
    asm = px3.Assembly().Add(plate).Add(pin, at=(20, 20, 9)).Constrain("plate", px3.Fix)
    asm.Constrain("pin.foot", "plate.top", px3.Distance, 2)
    assert asm.Measure("pin.foot", to="plate.top")["distance"] == pytest.approx(2, abs=1e-9)
    assert asm.Measure("pin.shaft", to="plate.bore")["axis_distance"] == pytest.approx(0, abs=1e-9)
    assert asm.Measure()["volume"] == pytest.approx(plate.Measure()["volume"] + pin.Measure()["volume"], rel=1e-9)


def bar_on_base():
    base = px3.Box((0, 0, 0), 50, 50, 5)
    base.id = "base"
    base.faces.Max(px.z)[0].id = "top"
    base.faces.Max(px.x)[0].id = "side"
    bar = px3.Box((0, 0, 0), 20, 4, 4)
    bar.id = "bar"
    bar.faces.Max(px.x)[0].id = "end"
    bar.faces.Min(px.z)[0].id = "under"
    asm = px3.Assembly().Add(base).Add(bar, at=(10, 10, 5)).Constrain("base", px3.Fix)
    asm.Rotate("bar", (10, 10, 5), (0, 0, 1), 20, respect_constraints=False)
    return asm.Constrain("bar.under", "base.top", px3.Contact)


def test_parallel_and_perpendicular_turn_a_bar_on_its_base():
    asm = bar_on_base().Constrain("bar.end", "base.side", px3.Parallel)
    assert abs(asm("bar").shape.faces("bar.end")[0]._reference["direction"][0]) == pytest.approx(1, abs=1e-9)
    assert asm.dof == 2
    asm = bar_on_base().Constrain("bar.end", "base.side", px3.Perpendicular)
    assert asm("bar").shape.faces("bar.end")[0]._reference["direction"][0] == pytest.approx(0, abs=1e-9)


def test_an_axis_perpendicular_to_a_face_stands_along_its_normal_and_parallel_lies_along_it():
    def pinned(kind, *value):
        plate = px3.Box((0, 0, 0), 100, 60, 10)
        plate.id = "plate"
        plate.faces.Min(px.y)[0].id = "front"
        pin = px3.Cylinder((0, 0, 0), 4, 30)
        pin.id = "pin"
        pin.faces(kind="cylinder")[0].id = "shaft"
        asm = px3.Assembly().Add(plate).Constrain("plate", px3.Fix)
        asm.Add(pin, at=px.Plane(origin=(50, -20, 20), normal=(0.3, 0.4, 1), axis=(1, 0, -0.3)))
        return asm.Constrain("pin.shaft", "plate.front", kind, *value)
    standing = pinned(px3.Perpendicular)
    assert abs(standing.Measure("pin.shaft")["axis"][1][1]) == pytest.approx(1, abs=1e-9)
    assert standing.Measure("pin.shaft", to="plate.front")["angle"] == pytest.approx(90, abs=1e-6)
    lying = pinned(px3.Parallel)
    assert lying.Measure("pin.shaft")["axis"][1][1] == pytest.approx(0, abs=1e-9)
    assert lying.Measure("pin.shaft", to="plate.front")["angle"] == pytest.approx(0, abs=1e-6)
    tilted = pinned(px3.Angle, 30)
    assert tilted.Measure("pin.shaft", to="plate.front")["angle"] == pytest.approx(30, abs=1e-6)


def test_a_pinned_orientation_turns_the_instance_round_and_auto_keeps_it():
    plate, pin = plate_and_pin()
    same = px3.Assembly().Add(plate).Add(pin, at=(18, 21, 20)).Constrain("plate", px3.Fix)
    same.Constrain("pin.shaft", "plate.bore", px3.Concentric)
    assert same("pin").placement.normal == pytest.approx((0, 0, 1), abs=1e-9)
    flipped = px3.Assembly().Add(plate).Add(pin, at=(18, 21, 20)).Constrain("plate", px3.Fix)
    flipped.Constrain("pin.shaft", "plate.bore", px3.Concentric, orientation=px3.Opposite)
    assert flipped("pin").placement.normal == pytest.approx((0, 0, -1), abs=1e-9)
    assert flipped("pin").placement.origin[:2] == pytest.approx((20, 20), abs=1e-9)
    kept = px3.Assembly().Add(plate).Add(pin, at=(18, 21, 20)).Constrain("plate", px3.Fix)
    kept.Constrain("pin.shaft", "plate.bore", px3.Concentric, orientation=px3.Same)
    assert kept("pin").placement.normal == pytest.approx((0, 0, 1), abs=1e-9)
    with pytest.raises(TypeError, match="orientation="):
        kept.Constrain("pin.foot", "plate.top", px3.Parallel, orientation="opposite")


def hv(sketch, point):
    plane = px.Plane(sketch)
    d = [point[k] - plane.origin[k] for k in range(3)]
    return (sum(d[k] * plane.h[k] for k in range(3)), sum(d[k] * plane.v[k] for k in range(3)))


def holed_plate():
    plate = px3.Part(id="plate")
    plate.Pad(plate.Sketch(px.XY).Move((0, 0)).Rectangle(100, 100), 5)
    holes = plate.QuickSketch("Pad.1.Face.-1")
    for i in range(4):
        for j in range(4):
            holes.Circle(hv(holes, (12.5 + 25 * i, 12.5 + 25 * j, 5)), 3)
    plate.Pocket(holes, 5).Expression("Pocket.1.length = Pad.1.length")
    return plate


def test_sixteen_pins_seat_in_a_plate_follow_it_when_it_thickens_and_export_quickly(tmp_path):
    plate = holed_plate()
    pin = px3.Cylinder((0, 0, 0), 3, 12)
    pin.id = "pin"
    pin.faces(kind="cylinder")[0].id = "shaft"
    pin.faces.Min(px.z)[0].id = "foot"
    holes = sorted(plate.faces(kind="cylinder"), key=lambda f: (round(f.center[0]), round(f.center[1])))
    start = time.perf_counter()
    asm = px3.Assembly().Add(plate).Constrain("plate", px3.Fix)
    for hole in holes:
        asm.Add(pin, at=(hole.center[0] + 1, hole.center[1] - 1, 20))
        name = asm.instances[-1].id
        asm.Constrain(f"{name}.shaft", f"plate.{hole._local}", px3.Concentric)
        asm.Constrain(f"{name}.foot", "plate.Pad.1.Face.6", px3.Contact)
    built = time.perf_counter() - start
    assert len(asm.instances) == 17 and asm.dof == 16
    assert [i.placement.origin for i in asm.instances[1:]] == pytest.approx(
        [(12.5 + 25 * i, 12.5 + 25 * j, 5) for i in range(4) for j in range(4)], abs=1e-9)
    plate.Update({"Pad.1.length": 10})
    assert plate.values["Pocket.1.length"] == 10
    start = time.perf_counter()
    with pytest.warns(px.PlanexWarning, match="plate changed since the last Update"):
        asm.ToOCCShape()
    asm.Update()
    updated = time.perf_counter() - start
    assert all(i.placement.origin[2] == pytest.approx(10, abs=1e-9) for i in asm.instances[1:])
    start = time.perf_counter()
    asm.WriteStep(tmp_path / "board", unit=px.mm, scale=1)
    glued = asm.ToOCCShape(glue=True)
    exported = time.perf_counter() - start
    assert (tmp_path / "board.step").read_text().count("NEXT_ASSEMBLY_USAGE_OCCURRENCE") == 17 and len(glued.solids) == 17
    assert built < 5.0 and updated < 5.0 and exported < 10.0


def test_an_assembly_update_stops_where_a_referenced_face_is_gone_and_changes_nothing():
    plate = px3.Part(id="plate")
    plate.Pad(plate.Sketch(px.XY).Move((0, 0)).Rectangle(40, 40), 5)
    boss = plate.QuickSketch("Pad.1.Face.-1")
    boss.Move(hv(boss, (10, 10, 5))).Rectangle(10, 10)
    plate.Pad(boss, 3)
    pin = plate_and_pin()[1]
    asm = px3.Assembly().Add(plate).Add(pin, at=(15, 15, 20)).Constrain("plate", px3.Fix)
    asm.Constrain("pin.foot", "plate.Pad.2.Face.6", px3.Contact)
    before = origin(asm, "pin")
    plate.Deactivate("Pad.2")
    with pytest.raises(ValueError, match="the part of plate has no face, edge or vertex 'Pad.2.Face.6'"):
        asm.Update()
    assert origin(asm, "pin") == pytest.approx(before) and before[2] == pytest.approx(8, abs=1e-9)


def test_instances_hand_out_their_elements_and_constraints_take_them():
    plate, pin = plate_and_pin()
    asm = px3.Assembly().Add(plate).Add(pin, at=(5, 3, 20)).Constrain("plate", px3.Fix)
    asm.Constrain(asm("pin").faces("pin.shaft")[0], asm("plate").faces("plate.bore")[0], px3.Concentric)
    assert origin(asm, "pin")[:2] == pytest.approx((20, 20), abs=1e-9)
    assert len(asm("pin").faces) == 3 and len(asm("pin").edges) > 0 and len(asm("pin").vertices) > 0
    assert repr(asm("pin")) == "<instance pin of pin>" and repr(asm).startswith("px3.Assembly(Assembly.")
    with pytest.raises(TypeError, match="is no element"):
        asm.Constrain(3, "plate.top", px3.Contact)


def test_assembly_inputs_from_outside_are_checked():
    plate, pin = plate_and_pin()
    asm = px3.Assembly()
    asm.id = "rig"
    assert asm.id == "rig"
    with pytest.raises(ValueError, match="no instance 'nope' here"):
        asm("nope")
    with pytest.raises(TypeError, match="is no px3.Part, px3.Shape or px3.Assembly"):
        asm.Add(3)
    with pytest.raises(TypeError, match="at= is a point"):
        asm.Add(pin, at="here")
    asm.Add(pin, at=px.Plane(px.XZ, (1, 2, 3), origin=(1, 2, 3))).Add(plate)
    assert asm("pin").placement.normal == pytest.approx(px.XZ.normal) and origin(asm, "pin") == pytest.approx((1, 2, 3))
    with pytest.raises(TypeError, match="give one kind"):
        asm.Constrain("pin.foot", "plate.top")
    with pytest.raises(TypeError, match="px3.Fix takes one instance's id"):
        asm.Constrain("pin", "plate", px3.Fix)
    with pytest.raises(TypeError, match="Concentric takes two elements"):
        asm.Constrain("pin.shaft", px3.Concentric)
    with pytest.raises(ValueError, match="is placed in no instance here"):
        asm.Replace(px3.Box((0, 0, 0), 1, 1, 1), pin)
    with pytest.raises(TypeError, match="give the point, the direction and the angle"):
        asm.Rotate("pin", (0, 0, 0), (0, 0, 1))
    with pytest.raises(TypeError, match="give the instances' ids first"):
        asm.Translate((1, 0, 0), (2, 0, 0))


def test_the_whole_assembly_moves_freely_and_an_instance_drags_to_a_plane():
    asm, plate, pin = seated()
    asm.Translate((100, 0, 0))
    assert origin(asm, "plate") == pytest.approx((100, 0, 0)) and origin(asm, "pin") == pytest.approx((120, 20, 5), abs=1e-9)
    asm.Rotate((100, 0, 0), (0, 0, 1), 90)
    assert origin(asm, "pin") == pytest.approx((80, 20, 5), abs=1e-9)
    loose = px3.Assembly().Add(pin)
    loose.Drag("pin", px.Plane(px.XZ, (1, 2, 3), origin=(1, 2, 3)))
    assert origin(loose, "pin") == pytest.approx((1, 2, 3)) and loose("pin").placement.normal == pytest.approx(px.XZ.normal)


def test_glue_groups_that_share_an_instance_glue_as_one():
    plate, pin = plate_and_pin()
    cap = px3.Box((0, 0, 0), 10, 10, 3)
    cap.id = "cap"
    asm = px3.Assembly().Add(plate).Add(cap, at=(2, 2, 5)).Add(cap, at=(25, 25, 5))
    shape = asm.ToOCCShape(glue=[["cap", "plate"], ["cap.2", "plate"]])
    assert sum(len(s.faces) for s in shape.solids) - len(px3.FromOCC(shape).faces) == 2
    apart = asm.ToOCCShape(glue=[["cap", "plate"]])
    assert sum(len(s.faces) for s in apart.solids) - len(px3.FromOCC(apart).faces) == 1


def test_free_motions_name_each_instances_slide_or_turn():
    asm, plate, pin = seated()
    motions = asm.FreeMotions()
    assert len(motions) == asm.dof == 1 and list(motions[0]) == ["pin"]
    turn = motions[0]["pin"]["turn"]
    assert "slide" not in motions[0]["pin"] and abs(turn["axis"][2]) == pytest.approx(1, abs=1e-9)
    assert turn["point"] == pytest.approx((20, 20, 5), abs=1e-9)
    plate2, pin2 = plate_and_pin()
    loose = px3.Assembly().Add(plate2).Add(pin2, at=(18, 21, 20)).Constrain("plate", px3.Fix)
    loose.Constrain("pin.shaft", "plate.bore", px3.Concentric)
    slide, spin = loose.FreeMotions()
    assert list(slide["pin"]) == ["slide"] and abs(slide["pin"]["slide"][2]) == pytest.approx(1, abs=1e-9)
    assert list(spin["pin"]) == ["turn"] and spin["pin"]["turn"]["point"][:2] == pytest.approx((20, 20), abs=1e-9)
    free = px3.Assembly().Add(pin2).FreeMotions()
    assert [list(m["pin"]) for m in free] == [["slide"]] * 3 + [["turn"]] * 3
    assert px3.Assembly().Add(plate2).Constrain("plate", px3.Fix).FreeMotions() == []


def test_a_lever_on_its_hinge_turns_about_the_axle():
    base = px3.Box((0, 0, 0), 20, 20, 2)
    base.id = "base"
    base.faces.Max(px.z)[0].id = "top"
    lever = px3.Box((0, 0, 0), 30, 4, 2) + px3.Cylinder((0, 2, 0), 2, 2)
    lever.id = "lever"
    lever.faces(kind="cylinder")[0].id = "eye"
    lever.faces.Min(px.z)[0].id = "under"
    axle = px3.Cylinder((10, 10, 0), 1, 6)
    axle.id = "axle"
    axle.faces(kind="cylinder")[0].id = "shaft"
    asm = px3.Assembly().Add(base).Add(axle).Add(lever, at=(10, 8, 2)).Constrain("base", px3.Fix).Constrain("axle", px3.Fix)
    asm.Constrain("lever.eye", "axle.shaft", px3.Concentric).Constrain("lever.under", "base.top", px3.Contact)
    (motion,) = asm.FreeMotions()
    turn = motion["lever"]["turn"]
    assert turn["point"][:2] == pytest.approx((10, 10), abs=1e-9) and abs(turn["axis"][2]) == pytest.approx(1, abs=1e-9)


def test_a_pin_made_square_to_its_bore_goes_in():
    plate = px3.Box((-20, -20, 0), 40, 40, 10) - px3.Cylinder((0, 0, 0), 5, 10)
    plate.faces(kind="cylinder").id = "bore"
    pin = px3.Cylinder((0, 0, 0), 5, 30, plane=px.Plane(normal=(0, 1, 0), axis=(1, 0, 0)))
    pin.faces(kind="cylinder").id = "shaft"
    asm = px3.Assembly().Add(plate, id="plate").Add(pin, id="pin")
    asm.Constrain("plate", px3.Fix)
    asm.Constrain("pin.shaft", "plate.bore", px3.Concentric)
    axis = asm("pin").faces("pin.shaft")[0]._reference
    assert abs(axis["direction"][2]) == pytest.approx(1, abs=1e-9) and axis["point"][0] == pytest.approx(0, abs=1e-9)
    assert asm.dof == 2


def table_and_slider(at=(0, 0, 0)):
    """a base held whole and a slider beside it, so that moving the slider alone respects the constraints"""
    base = px3.Box((-50, -50, -5), 100, 100, 5)
    base.id = "base"
    block = px3.Box((0, 0, 0), 10, 6, 4)
    block.id = "slider"
    return px3.Assembly().Add(base).Constrain("base", px3.Fix).Add(block, at=at)


def test_fixz_keeps_a_slider_on_its_table_sliding_and_turning():
    asm = table_and_slider(at=(5, 3, 20)).Constrain("slider", px3.FixZ)
    assert asm.constraints == ["Fix.1", "FixZ.1"] and asm.dof == 3
    motions = asm.FreeMotions()
    assert [list(m["slider"]) for m in motions] == [["slide"]] * 2 + [["turn"]]
    assert abs(motions[2]["slider"]["turn"]["axis"][2]) == pytest.approx(1, abs=1e-9)
    asm.Translate("slider", (4, -2, 7))
    assert origin(asm, "slider") == pytest.approx((9, 1, 20), abs=1e-9)
    asm.Rotate("slider", (9, 1, 20), (1, 0, 0), 30)
    assert origin(asm, "slider")[2] == pytest.approx(20, abs=1e-9)
    assert asm("slider").placement.normal == pytest.approx((0, 0, 1), abs=1e-9)
    asm.Place("slider", (0, 0, 5))
    asm.Update().Translate("slider", (0, 0, 3))
    assert origin(asm, "slider") == pytest.approx((0, 0, 5), abs=1e-9)


def test_fix_with_a_direction_holds_the_coordinate_along_it():
    asm = table_and_slider().Constrain("slider", px3.Fix, dir=(1, 1, 0))
    assert asm.constraints == ["Fix.1", "Fix.2"] and asm.dof == 3
    asm.Translate("slider", (3, 3, 0))
    assert origin(asm, "slider") == pytest.approx((0, 0, 0), abs=1e-9)
    asm.Translate("slider", (3, -3, 2))
    assert origin(asm, "slider") == pytest.approx((3, -3, 2), abs=1e-9)


def test_a_direction_goes_only_with_fix():
    asm = table_and_slider()
    with pytest.raises(TypeError, match="only px3.Fix takes a direction, not px3.FixZ"):
        asm.Constrain("slider", px3.FixZ, dir=(0, 0, 1))
    with pytest.raises(ValueError, match=r"the direction is \(0, 0, 0\)"):
        asm.Constrain("slider", px3.Fix, dir=(0, 0, 0))
    assert asm.constraints == ["Fix.1"] and asm.dof == 6


def test_a_selection_of_one_element_is_that_element_in_constrain():
    plate, pin = plate_and_pin()
    plate.faces(kind="cylinder")[0].name = "bore"
    pin.faces(kind="cylinder")[0].name = "seat"
    asm = px3.Assembly().Add(plate).Add(pin, at=(5, 3, 20)).Constrain("plate", px3.Fix)
    asm.Constrain(asm("pin").faces(name="seat"), asm("plate").faces(name="bore"), px3.Concentric)
    assert origin(asm, "pin")[:2] == pytest.approx((20, 20), abs=1e-9)
    with pytest.raises(TypeError, match="the selection holds 3 elements; a constraint takes one"):
        asm.Constrain(asm("pin").faces, "plate.top", px3.Contact)


def slider_crank(r=40.0, length=135.0):
    """a block (a main bearing along x, a cylinder bore along z), a crankshaft in the bearing held along x, a rod on its
    pin held along x, a piston in the bore on the rod's small end: one degree of freedom, the crank's turn"""
    def along(axis, origin):
        return px.Plane(origin=origin, normal={"x": (1, 0, 0), "z": (0, 0, 1)}[axis], axis={"x": (0, 1, 0), "z": (1, 0, 0)}[axis])

    def rod(axis, start, radius, h, name=None):
        c = px3.Cylinder((0, 0, 0), radius, h, plane=along(axis, start))
        if name:
            c.faces(kind="cylinder").name = name
        return c

    block = (rod("x", (-40, 0, 0), 45, 80) - rod("x", (-41, 0, 0), 30, 82, "main_bore")
             + rod("z", (0, 0, 150), 50, 160) - rod("z", (0, 0, 149), 40, 162, "cyl_bore"))
    crank = (rod("x", (-40, 0, 0), 30, 25, "journal") + rod("x", (15, 0, 0), 30, 25, "journal")
             + rod("x", (-15, 0, r), 24, 30, "pin"))
    conrod = (rod("x", (-12, 0, 0), 34, 24) - rod("x", (-13, 0, 0), 24, 26, "big_bore")
              + rod("x", (-10, 0, length), 20, 20) - rod("x", (-11, 0, length), 12, 22, "small_bore")
              + px3.Box((-8, -10, 30), 16, 20, length - 46))
    piston = rod("z", (0, 0, -40), 40, 70, "skirt") - rod("x", (-41, 0, 0), 12, 82, "pin_bore")
    asm = px3.Assembly().Add(block, id="block").Constrain("block", px3.Fix).Add(crank, id="crankshaft")
    asm.Constrain(asm("crankshaft").faces(name="journal")[0], asm("block").faces(name="main_bore")[0], px3.Concentric)
    asm.Constrain("crankshaft", px3.Fix, dir=(1, 0, 0))
    asm.Add(conrod, id="rod", at=(0, 0, r)).Add(piston, id="piston", at=(0, 0, r + length))
    asm.Constrain(asm("rod").faces(name="big_bore")[0], asm("crankshaft").faces(name="pin")[0], px3.Concentric)
    asm.Constrain("rod", px3.Fix, dir=(1, 0, 0))
    asm.Constrain(asm("piston").faces(name="skirt")[0], asm("block").faces(name="cyl_bore")[0], px3.Concentric)
    asm.Constrain(asm("piston").faces(name="pin_bore")[0], asm("rod").faces(name="small_bore")[0], px3.Concentric)
    return asm


def test_an_update_after_an_exact_turn_keeps_the_turned_part_and_moves_the_others():
    r, length = 40.0, 135.0
    asm = slider_crank(r, length)
    assert asm.dof == 1
    for step in range(1, 5):
        asm.Rotate("crankshaft", (0, 0, 0), (1, 0, 0), 30, respect_constraints=False)
        asm.Update()
        c = asm("crankshaft").faces(name="pin")[0].Measure()["center"]
        a = math.radians(30 * step)
        assert math.degrees(math.atan2(-c[1], c[2])) % 360 == pytest.approx(30 * step, abs=1e-9)
        assert asm("piston").placement.origin[2] == pytest.approx(r * math.cos(a) + math.sqrt(length**2 - (r * math.sin(a))**2),
                                                                 abs=1e-9)
