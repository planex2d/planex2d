# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import sys
import types

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def ids(views, part):
    return [v.id[len(part.id) + 1:] for v in views]


def block(**kwargs):
    part = px3.Part(**kwargs)
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(40, 30)
    return part.Pad(sk, 8)


def test_a_part_is_numbered_when_made_and_takes_an_id():
    a, b = px3.Part(), px3.Part()
    assert a.id.startswith("Part.") and int(b.id.split(".")[1]) == int(a.id.split(".")[1]) + 1
    assert px3.Part(id="housing").id == "housing"
    with pytest.raises(ValueError, match="must start with a letter"):
        px3.Part(id="1housing")
    with pytest.raises(ValueError, match="no body yet"):
        a.Pocket(px.Move((0, 0)).Rectangle(1, 1).Face(), 1)


def test_features_and_sketches_are_numbered_within_the_part_behind_its_id():
    part = block()
    other = block()
    assert [f.kind for f in part.features] == ["Pad"] and part.features[0].id == part.id + ".Pad.1"
    assert ids(part.faces, part) == [f"Pad.1.Face.{k}" for k in range(1, 7)]
    assert ids(other.faces, other) == ids(part.faces, part) and other.faces[5].id == other.id + ".Pad.1.Face.6"
    assert [sk.id for sk in part.sketches] == [part.id + ".Sketch.1"]


def test_a_sketch_on_a_face_id_a_pocket_by_the_sketchs_id_and_a_fillet_by_edge_ids_chain():
    part = block(id="bracket")
    lid = part.Sketch("Pad.1.Face.-1")
    lid.Move((15, 10)).Rectangle(10, 10)
    assert part.Pocket("Sketch.-1", 2) is part
    part.Fillet("Pad.1.Edge.1", 1).Chamfer("Pad.1.Edge.3", 0.5)
    assert [f.id for f in part.features] == ["bracket.Pad.1", "bracket.Pocket.1", "bracket.Fillet.1", "bracket.Chamfer.1"]
    assert {"Pocket.1.Face.6", "Fillet.1.Face.1", "Chamfer.1.Face.1"} <= set(ids(part.faces, part))
    assert part("Pocket.1.Face.6")[0].center[2] == pytest.approx(6)
    assert part.Measure()["volume"] == pytest.approx(40 * 30 * 8 - 10 * 10 * 2, rel=1e-2)
    assert part.sketches[-1].id == "bracket.Sketch.2"


def test_a_second_pad_unites_and_what_only_it_brings_keeps_its_ids():
    part = block()
    top = part.Sketch(px.Plane(px.XY, (0, 0, 8)))
    top.Move((10, 10)).Rectangle(10, 5)
    part.Pad(top, 4)
    assert len(part.solids) == 1 and part.Measure()["volume"] == pytest.approx(40 * 30 * 8 + 10 * 5 * 4)
    assert {f"Pad.2.Face.{k}" for k in range(2, 7)} <= set(ids(part.faces, part))
    assert "Pad.1.Face.6" in ids(part.faces, part)


def test_parts_are_bodies_combined_by_booleans_and_the_shape_is_a_copy():
    part = block()
    pin = px3.Cylinder((5, 5, -1), 2, 12)
    part.Remove(pin)
    assert part.Measure()["volume"] == pytest.approx(40 * 30 * 8 - 3.141592653589793 * 4 * 8, rel=1e-9)
    boss = block()
    assert px3.Unify([part, boss.shape]).Measure()["volume"] == pytest.approx(40 * 30 * 8, rel=1e-9)
    shape = part.shape
    assert isinstance(shape, px3.Shape) and shape.id.startswith("Shape.") and shape.id != part.id
    assert [f.id[len(shape.id) + 1:] for f in shape.faces] == ids(part.faces, part)
    added = px3.Part().Add(px3.Box((0, 0, 0), 1, 2, 3))
    assert added.Measure()["volume"] == pytest.approx(6) and [f.kind for f in added.features] == ["Add"]


def test_renaming_the_part_moves_its_ids():
    part = block()
    part.id = "lever"
    assert part.faces[5].id == "lever.Pad.1.Face.6" and part.sketches[0].id == "lever.Sketch.1"
    assert part.features[0].id == "lever.Pad.1"


def test_the_part_draws_writes_and_hands_over_its_body(tmp_path, monkeypatch):
    part = block()
    calls = []
    viewer = types.ModuleType("planex2d_webgpu")
    viewer.plot3d = lambda shape, **kwargs: calls.append(kwargs) or "view"
    monkeypatch.setitem(sys.modules, "planex2d_webgpu", viewer)
    assert part.Plot3d() == "view" and px3.Plot3d([part]) == "view"
    assert calls[0]["info"]("face", 5, None)["id"] == part.id + ".Pad.1.Face.6"
    assert len(part.ToOCCShape().faces) == 6
    part.WriteStep(tmp_path / "block")
    assert px3.FromStep(tmp_path / "block.step").Measure()["volume"] == pytest.approx(40 * 30 * 8, rel=1e-9)


def test_a_value_changed_rebuilds_from_its_feature_and_the_later_ones_follow():
    part = block()
    part.Fillet("Pad.1.Edge.1", 1)
    first_body = part._steps[0].body
    part.Update({"Fillet.1.r": 2})
    assert part._steps[0].body is first_body and part.values["Fillet.1.r"] == 2
    part.Update({"Pad.1.length": 12})
    assert part._steps[0].body is not first_body
    assert part.Measure()["bounding_box"][1][2] == pytest.approx(12)
    assert [f.id[len(part.id) + 1:] for f in part.features] == ["Pad.1", "Fillet.1"]
    with pytest.raises(ValueError, match="no value 'Pad.1.height'"):
        part.Update({"Pad.1.height": 3})


def test_a_sketch_on_a_face_follows_it_and_a_pocket_by_its_id_too():
    part = block()
    lid = part.Sketch("Pad.1.Face.-1")
    lid.Move((15, 10)).Rectangle(10, 10)
    part.Pocket("Sketch.-1", 2)
    part.Update({"Pad.1.length": 20})
    assert px.Plane(lid).origin[2] == pytest.approx(20)
    assert part("Pocket.1.Face.6")[0].center[2] == pytest.approx(18)
    assert part.Measure()["volume"] == pytest.approx(40 * 30 * 20 - 10 * 10 * 2, rel=1e-6)


def test_a_sketch_changed_directly_enters_with_update_and_warns_before():
    part = px3.Part()
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(40, 30, id="r")
    sk.Constrain("r.Line.1", px.Distance, 40, id="w")
    part.Pad(sk, 8)
    sk.Update({"w": 50})
    with pytest.warns(px.PlanexWarning, match="Pad.1 changed since the last Update"):
        part.Measure()
    part.Update()
    low, high = part.Measure()["bounding_box"]
    assert high[0] - low[0] == pytest.approx(50)


def test_formulas_drive_values_from_parameters_other_values_and_sketch_dimensions():
    p = px.Parameters(th=4)
    part = block().Use(p)
    part.Fillet("Pad.1.Edge.1", 1)
    part.Expression("Pad.1.length = 2 * th").Expression("Fillet.1.r = Pad.1.length / 8")
    assert part.values["Pad.1.length"] == pytest.approx(8) and part.values["Fillet.1.r"] == pytest.approx(1)
    p.Update(th=6)
    assert part.values["Pad.1.length"] == pytest.approx(12) and part.values["Fillet.1.r"] == pytest.approx(1.5)
    assert part.Measure()["bounding_box"][1][2] == pytest.approx(12)
    with pytest.raises(ValueError, match="driven by the formula"):
        part.Update({"Pad.1.length": 3})
    with pytest.raises(ValueError, match="reads itself"):
        part.Expression("Pad.1.length2 = Pad.1.length2 + 1")
    part.RemoveExpression("Fillet.1.r").Update({"Fillet.1.r": 0.5})
    assert part.values["Fillet.1.r"] == 0.5


def test_a_lost_link_raises_and_nothing_changes():
    part = block()
    part.Pad(part.Sketch(px.Plane(px.XY, (0, 0, 8))).Move((10, 10)).Rectangle(10, 5), 4)
    part.Fillet("Pad.2.Edge.5", 1)
    volume = part.Measure()["volume"]
    with pytest.raises(ValueError, match="Pad.2.Edge.5 is gone from"):
        part.Deactivate("Pad.2")
    assert part.features[1].active and part.Measure()["volume"] == pytest.approx(volume)
    with pytest.raises(ValueError, match="Delete: Fillet.1 use Pad.2; nothing changed"):
        part.Delete("Pad.2")
    with pytest.raises(ValueError):
        part.Edit("Fillet.1", edges="Pad.2.Edge.99")
    assert part.Measure()["volume"] == pytest.approx(volume)


def test_features_are_edited_deleted_deactivated_and_activated():
    part = block()
    part.Fillet("Pad.1.Edge.1", 1)
    full = part.Measure()["volume"]
    part.Deactivate("Fillet.1")
    assert part.Measure()["volume"] == pytest.approx(40 * 30 * 8) and not part.features[1].active
    part.Activate("Fillet.1")
    assert part.Measure()["volume"] == pytest.approx(full)
    part.Edit("Fillet.1", edges="Pad.1.Edge.3", r=2)
    assert part.values["Fillet.1.r"] == 2
    part.Delete("Fillet.1")
    assert [f.kind for f in part.features] == ["Pad"] and part.Measure()["volume"] == pytest.approx(40 * 30 * 8)
    part.Pad(part.Sketch(px.Plane(px.XY, (0, 0, 8))).Move((0, 0)).Rectangle(5, 5), 2, id="boss")
    assert "boss.length" in part.values and part.features[-1].id == part.id + ".boss"


def test_the_part_members_take_the_px3_calls_arguments():
    import json
    import pathlib

    pin = json.loads((pathlib.Path(__file__).parent / "data" / "public_api.json").read_text())

    def split(inside):
        depth, start, parts = 0, 0, []
        for k, c in enumerate(inside):
            depth += c in "[(" and 1 or c in "])" and -1 or 0
            if c == "," and depth == 0:
                parts.append(inside[start:k])
                start = k + 1
        return parts + [inside[start:]]

    def names(signature, skip):
        inside = signature[signature.index("(") + 1:signature.rindex(")")]
        out = []
        for part in split(inside):
            part = part.strip()
            name = part.split(":")[0].split("=")[0].strip()
            if name and name not in ("/", "*", "self", "id") and not name.startswith("*"):
                out.append(name)
        return out[skip:]

    calls = {"Pad": ("px3.Pad", 0), "Pocket": ("px3.Pocket", 1), "Hole": ("px3.Hole", 1), "Revolve": ("px3.Revolve", 0),
             "RevolvedCut": ("px3.RevolvedCut", 1), "Sweep": ("px3.Sweep", 0), "SweptCut": ("px3.SweptCut", 1),
             "MultiSections": ("px3.MultiSections", 0), "Shell": ("px3.Shell", 1), "Thickness": ("px3.Thickness", 1),
             "Draft": ("px3.Draft", 1), "RemoveFaces": ("px3.RemoveFaces", 1), "Fillet": ("px3.Shape.Fillet", 0),
             "Chamfer": ("px3.Shape.Chamfer", 0), "Trim": ("px3.Shape.Trim", 0)}
    # the forms for the part's curves add these
    curve_forms = {"Fillet": ("continuity",), "Trim": ("b", "reverse")}
    for member, (call, skip) in calls.items():
        import inspect

        mine = [n for n in inspect.signature(getattr(px3.Part, member)).parameters
                if n not in ("self", "id") and n not in curve_forms.get(member, ())]
        assert mine == names(pin[call][0], skip), member
