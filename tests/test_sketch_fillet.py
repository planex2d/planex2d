# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

TOL = 1e-9


def plate(make=px.QuickSketch):
    """the square (0, 0) to (4, 4), drawn a, b, c, d counterclockwise from the origin"""
    sk = make()
    sk.Move((0, 0)).Line((4, 0), id="a").Line((4, 4), id="b").Line((0, 4), id="c").Close(id="d")
    return sk


def drawing(sk):
    return {g["id"]: (g["kind"], bool(g["construction"])) for g in sk._Drawing()}


def test_a_sketch_fillet_names_the_arc_and_keeps_the_corner_as_construction():
    sk = plate()
    assert sk.Fillet("a.end", 1) is sk
    d = drawing(sk)
    assert d["Fillet.1"] == ("Arc", False)
    assert d["a"] == ("Line", False) and d["b"] == ("Line", False)
    assert d["a.trimmed.1"] == ("Line", True) and d["b.trimmed.1"] == ("Line", True)
    assert sk.Location("a.trimmed.1.end") == pytest.approx((4, 0), abs=TOL)
    assert sk.Location("a.end") == pytest.approx((3, 0), abs=TOL) and sk.Location("b.start") == pytest.approx((4, 1), abs=TOL)
    g = sk._Geometry("Fillet.1")
    assert g["r"] == pytest.approx(1, abs=TOL) and g["center"] == pytest.approx((3, 1), abs=TOL)
    assert sk.Face().mass == pytest.approx(16 - (1 - math.pi / 4), rel=TOL)


def test_a_sketch_chamfer_by_two_lengths_and_reversed():
    sk = plate().Chamfer("b.end", 1, d2=2)
    # b is drawn before c: d on b, d2 on c
    assert sk.Location("b.end") == pytest.approx((4, 3), abs=TOL) and sk.Location("c.start") == pytest.approx((2, 4), abs=TOL)
    assert drawing(sk)["Chamfer.1"] == ("Line", False)
    assert sk.Face().mass == pytest.approx(15, rel=TOL)
    back = plate().Chamfer("b.end", 1, d2=2, reverse=True)
    assert back.Location("b.end") == pytest.approx((4, 2), abs=TOL) and back.Location("c.start") == pytest.approx((3, 4), abs=TOL)


def test_several_corners_count_on_and_take_ids():
    sk = plate().Fillet(["a.end", (4, 4)], 0.5)
    assert {"Fillet.1.1", "Fillet.1.2"} <= set(drawing(sk))
    sk.Fillet("c.end", 0.5, id="round")
    assert drawing(sk)["round"] == ("Arc", False)
    assert sk.Face().mass == pytest.approx(16 - 3 * 0.25 * (1 - math.pi / 4), rel=TOL)


def test_a_corner_that_is_no_corner_raises_and_changes_nothing():
    sk = plate()
    before = drawing(sk)
    with pytest.raises(ValueError, match="Fillet"):
        sk.Fillet("a.end", 5)
    with pytest.raises(ValueError, match="Fillet"):
        sk.Fillet((2, 2), 1)
    assert drawing(sk) == before
    open_chain = px.QuickSketch().Move((0, 0)).Line((4, 0), id="a").Line((4, 4), id="b")
    with pytest.raises(ValueError):
        open_chain.Fillet("a.start", 1)


def test_a_fillet_may_use_an_element_up():
    sk = plate().Fillet(["a.end", "b.end", "c.end", "d.end"], 2)
    assert sk.Face().mass == pytest.approx(4 * math.pi, rel=TOL)
    assert sum(1 for kind, construction in drawing(sk).values() if kind == "Arc" and not construction) == 4


def test_a_sketch_fillet_at_a_spline_corner():
    sk = px.QuickSketch()
    sk.Move((0, 0)).Line((4, 0), id="a").Line((4, 4), id="b")
    sk.Spline([(2, 5), (0, 4)], id="s")
    sk.Line((0, 0), id="d")
    area = sk.Face().mass
    sk.Fillet("b.end", 0.3)
    g = sk._Geometry("Fillet.1")
    assert g["r"] == pytest.approx(0.3, abs=TOL)
    assert sk.Face().mass < area


def fixed_plate():
    """plate in a constraint sketch with a and c fixed (so b and d too), so only the fillet or chamfer can move"""
    sk = px.Sketch()
    sk.Move((0, 0)).Line((4, 0), px.Fix, id="a").Line((4, 4), id="b").Line((0, 4), px.Fix, id="c")
    sk.Close(id="d")
    return sk


@pytest.mark.constraints
def test_the_radius_of_a_sketch_fillet_drives_it():
    sk = fixed_plate().Fillet("a.end", 1)
    assert sk["Fillet.1.r"] == pytest.approx(1)
    sk["Fillet.1.r"] = 2
    sk.Update()
    g = sk._Geometry("Fillet.1")
    assert g["r"] == pytest.approx(2, abs=TOL) and g["center"] == pytest.approx((2, 2), abs=TOL)
    assert sk.Location("a.end") == pytest.approx((2, 0), abs=TOL) and sk.Location("b.start") == pytest.approx((4, 2), abs=TOL)
    assert sk.Location("a.trimmed.1.end") == pytest.approx((4, 0), abs=TOL)
    assert sk.Face().mass == pytest.approx(16 - 4 * (1 - math.pi / 4), rel=TOL)


@pytest.mark.constraints
def test_the_values_of_a_sketch_chamfer_are_editable():
    sk = fixed_plate().Chamfer("b.end", 1, d2=2)
    assert sk["Chamfer.1.d"] == pytest.approx(1) and sk["Chamfer.1.d2"] == pytest.approx(2)
    sk["Chamfer.1.d"] = 0.5
    sk.Update()
    assert sk.Location("b.end") == pytest.approx((4, 3.5), abs=TOL) and sk.Location("c.start") == pytest.approx((2, 4), abs=TOL)
    sk["Chamfer.1.reverse"] = True
    sk.Update()
    assert sk.Location("b.end") == pytest.approx((4, 2), abs=TOL) and sk.Location("c.start") == pytest.approx((3.5, 4), abs=TOL)
    angled = fixed_plate().Chamfer("b.end", 1, angle=45)
    assert angled["Chamfer.1.angle"] == pytest.approx(45)
    assert angled.Location("c.start") == pytest.approx((3, 4), abs=TOL)


@pytest.mark.constraints
def test_a_sketch_fillet_follows_its_lines():
    sk = px.Sketch()
    sk.Move((0, 0)).Line((4, 0), px.Fix, id="a").Line((4, 4), id="b")
    sk.Constrain("b", px.Vertical)
    sk.Constrain("b", px.Distance, 4, id="len")
    sk.Fillet("a.end", 1)
    sk["len"] = 6
    sk.Update()
    g = sk._Geometry("Fillet.1")
    assert g["r"] == pytest.approx(1, abs=TOL) and g["center"] == pytest.approx((3, 1), abs=TOL)


def test_the_new_element_takes_the_properties_given():
    sk = plate()
    sk("a").maxh, sk("b").maxh, sk("a").name = 0.2, 0.1, "floor"
    sk.Fillet("a.end", 1)
    assert (sk("Fillet.1").name, sk("Fillet.1").maxh) == ("floor", 0.1)
    sk.Fillet("b.end", 1, name="round", maxh=0.5)
    assert (sk("Fillet.2").name, sk("Fillet.2").maxh) == ("round", 0.5)
    sk.Chamfer(["c.end", "d.end"], 0.5, name=["r1", "r2"], col=[(1, 0, 0), (0, 0, 1)], layer=3)
    assert [sk(i).name for i in ("Chamfer.1.1", "Chamfer.1.2")] == ["r1", "r2"]
    assert [sk(i).layer for i in ("Chamfer.1.1", "Chamfer.1.2")] == [3, 3]
    assert sk("Chamfer.1.2").col[:3] == pytest.approx((0, 0, 1))
    with pytest.raises(ValueError, match="one value for all or one per corner"):
        plate().Fillet(["a.end", "b.end"], 1, name=["x", "y", "z"])
    with pytest.raises(TypeError, match="partition"):
        plate().Fillet("a.end", 1, partition=[0.5])


@pytest.mark.constraints
def test_a_constraint_sketch_fillet_takes_the_properties_given():
    sk = fixed_plate().Fillet(["a.end", "b.end"], 1, name=["r1", "r2"])
    assert [sk(i).name for i in ("Fillet.1.1", "Fillet.1.2")] == ["r1", "r2"]


def test_a_fillet_of_a_wire_rounds_every_corner_under_one_call():
    for at in ("plate", lambda sk: sk("plate"), lambda sk: sk.Wire()):
        sk = px.QuickSketch().RectangleC(150, 56, id="plate")
        sk.Fillet(at if isinstance(at, str) else at(sk), 8)
        arcs = sorted(i for i, (kind, construction) in drawing(sk).items() if kind == "Arc" and not construction)
        assert arcs == ["Fillet.1.1", "Fillet.1.2", "Fillet.1.3", "Fillet.1.4"]
        assert sk.Face().mass == pytest.approx(150 * 56 - (4 - math.pi) * 64, rel=TOL)


def test_tangent_joints_are_no_corners_and_one_corner_keeps_its_own_id():
    sk = plate().Fillet("a.end", 1)
    assert "Fillet.1" in drawing(sk)
    sk.Fillet(["a", "b", "c", "d", "Fillet.1"], 0.5, id="rest")
    arcs = sorted(i for i, (kind, construction) in drawing(sk).items() if kind == "Arc" and not construction)
    assert arcs == ["Fillet.1", "rest.1", "rest.2", "rest.3"]
    slot = px.QuickSketch().Move((0, 0)).Slot(10, 0, 2, id="slot")
    with pytest.raises(ValueError, match="meet at no corner"):
        slot.Fillet("slot", 0.2)
    with pytest.raises(TypeError, match="the call's id"):
        plate().Fillet(["a.end", "b.end"], 1, id=["x", "y"])


@pytest.mark.constraints
def test_a_constraint_sketch_fillet_of_a_wire_has_one_radius():
    sk = fixed_plate().Fillet("Chain.-1", 1)
    assert [n for n in sk.dimensions if n.startswith("Fillet")] == ["Fillet.1.r"]
    sk["Fillet.1.r"] = 0.5
    sk.Update()
    assert all(sk._Geometry(f"Fillet.1.{k}")["r"] == pytest.approx(0.5, abs=1e-9) for k in range(1, 5))
    assert sk.Face().mass == pytest.approx(16 - 4 * 0.25 * (1 - math.pi / 4), rel=1e-9)
    ch = fixed_plate().Chamfer("Chain.-1", 0.5, d2=1)
    assert sorted(n for n in ch.dimensions if n.startswith("Chamfer")) == ["Chamfer.1.d", "Chamfer.1.d2", "Chamfer.1.reverse"]
    ch["Chamfer.1.d"] = 0.8
    ch.Update()
    assert ch.Face().mass == pytest.approx(16 - 4 * 0.5 * 0.8 * 1, rel=1e-9)
    ch["Chamfer.1.reverse"] = True
    ch.Update()
    assert ch.Face().mass == pytest.approx(16 - 4 * 0.5 * 0.8 * 1, rel=1e-9)
    assert all(ch._Geometry(f"Chamfer.1.{k}")["length"] == pytest.approx(math.hypot(0.8, 1), abs=1e-9) for k in range(1, 5))


def test_a_sketchs_two_corners_on_a_short_edge_are_left_together():
    sk = px.QuickSketch()
    sk.Move((0, 0)).Line((10, 0), id="a").Line((10, 3), id="b").Line((0, 3), id="c").Close(id="d")
    with pytest.warns(px.PlanexWarning, match=r"the corners at \(10, [03]\) and \(10, [03]\): radius 2 does not fit at both on the "
                                              r"edge between them, the largest both fit is radius 1\.5, both left as they are"):
        sk.Fillet(["b.start", "b.end", "a.start"], 2)
    assert len(sk(kind="arc")) == 1
