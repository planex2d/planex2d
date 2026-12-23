# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.Assembly with its parts on the own kernel"""
import math
import re

import pytest

pytest.importorskip("netgen.occ")

import planex as px
from planex import px3

if not hasattr(px._planex._px3own, "_Assembly"):
    pytest.skip("planex was built without the constraint solver", allow_module_level=True)
from planex._assembly import _OwnAssembly

OWN = px._planex._px3own


def plate():
    block = OWN.Box((0, 0, 0), 40, 20, 5, id="block")
    out = OWN._Subtract([block, OWN.Cylinder((10, 10, 0), 3, 5, id="left"), OWN.Cylinder((30, 10, 0), 3, 5, id="right")], True)
    for f in out.faces:
        if f.kind == "cylinder":
            f.name = "left" if f.center[0] < 20 else "right"
        elif abs(f.center[2] - 5) < 1e-9:
            f.name = "top"
    return out


def pin(r=3.0):
    out = OWN._Unify([OWN.Cylinder((0, 0, 0), r, 5, id="shaft"), OWN.Cylinder((0, 0, 5), 5, 2, id="head")], True)
    for f in out.faces:
        if f.kind == "cylinder" and abs(f._reference["radius"] - r) < 1e-12:
            f.name = "shaft"
        elif f.kind == "plane" and abs(f.center[2] - 5) < 1e-9:
            f.name = "collar"
    return out


def named(asm, instance, name):
    (face,) = [f for f in asm(instance).shape.faces if f.name == name]
    return face


def riveted():
    p, bolt = plate(), pin()
    asm = _OwnAssembly(id="rig").Add(p, id="plate").Add(bolt, id="a", at=(1, 2, 30)).Add(bolt, id="b", at=(35, 3, 25)).Constrain("plate", px3.Fix)
    for instance, bore in (("a", "left"), ("b", "right")):
        asm.Constrain(named(asm, instance, "shaft"), named(asm, "plate", bore), px3.Concentric)
        asm.Constrain(named(asm, instance, "collar"), named(asm, "plate", "top"), px3.Contact)
    return asm, p, bolt


def test_pins_find_their_bores():
    asm, p, bolt = riveted()
    assert tuple(asm("a").placement.origin) == pytest.approx((10, 10, 0), abs=1e-9)
    assert tuple(asm("b").placement.origin) == pytest.approx((30, 10, 0), abs=1e-9)
    assert asm.dof == 2 and all("turn" in m[i] for m in asm.FreeMotions() for i in m)
    assert asm.Measure()["volume"] == pytest.approx(p.mass + 2 * bolt.mass, rel=1e-12)


def test_glued_pins_share_the_faces_they_touch_and_an_overlap_raises():
    asm, p, bolt = riveted()
    glued = asm._asm._Exported([[0, 1, 2]])
    assert glued.Measure()["volume"] == pytest.approx(p.mass + 2 * bolt.mass, rel=1e-10)
    assert len(glued.solids) == 3 and len(glued.faces) == len(p.faces) + 2 * len(bolt.faces) - 2 * 2 + 2 * 1
    thick = pin(3.1)
    wrong = _OwnAssembly().Add(p, id="plate").Add(thick, id="a", at=(10, 10, 0))
    with pytest.raises(ValueError, match="the glued instances plate and a overlap"):
        wrong._asm._Exported([[0, 1]])


def test_a_part_used_at_two_levels_is_one_product_in_the_file(tmp_path):
    p, bolt = plate(), pin()
    pair = _OwnAssembly(id="pair").Add(bolt, id="u").Add(bolt, id="w", at=(20, 0, 0))
    asm = _OwnAssembly(id="rig").Add(p, id="plate").Add(pair, id="low", at=(10, 10, 0)).Add(pair, id="high", at=(10, 10, 50))
    asm.WriteStep(tmp_path / "rig", unit=px.mm, scale=1)
    text = (tmp_path / "rig.step").read_text()
    names = re.findall(r"=\s*PRODUCT\('([^']*)'", text)
    assert sorted(names) == sorted(["rig", "pair", "plate", "u"])
    assert len(re.findall(r"=\s*NEXT_ASSEMBLY_USAGE_OCCURRENCE\(", text)) == 3 + 2


def test_a_turn_and_back_keeps_every_digit():
    bolt = pin()
    before = [tuple(v) for v in bolt.vertices]
    asm = _OwnAssembly().Add(bolt, id="p", at=(100, -50, 20))
    for degrees in (37, -37):
        asm._asm._Rotate([0], (100, -50, 20), (1, 2, 3), degrees, False)
    size = 120
    for a, b in zip(asm("p").shape.vertices, before):
        assert math.dist(tuple(a), (b[0] + 100, b[1] - 50, b[2] + 20)) <= 4e-16 * size * 4
    placed = asm("p").shape
    assert px._planex._SolidOut(placed._shape)["problems"] == [] and placed.mass == pytest.approx(bolt.mass, rel=1e-13)


def test_update_reads_a_changed_part_anew():
    asm, p, bolt = riveted()
    bolt.Translate((0, 0, 1))
    asm.Update()
    assert tuple(asm("a").placement.origin) == pytest.approx((10, 10, -1), abs=1e-9)
    with pytest.raises(ValueError, match="has no face, edge or vertex"):
        asm.Constrain("a.nothing", "plate.block.Face.1", px3.Distance, 1)
    with pytest.raises(ValueError, match="this face is a torus"):
        _OwnAssembly().Add(OWN.Torus((0, 0, 0), 5, 1, id="tor"), id="ring").Add(p, id="plate").Constrain("ring.tor.Face.1", "plate.block.Face.1", px3.Distance, 1)


def test_a_rounded_edge_on_a_cylinder_turns_with_its_part():
    part = OWN._Unify([OWN.Cylinder((0, 0, 0), 10, 30), OWN.Cylinder((0, 0, 15), (0, 25, 15), 4)], True)
    curved = [e for e in part.edges if e.kind not in ("line", "circle") and e.center[1] > 5]
    rounded = part.Filleted(curved, 1)
    assert any(f.kind == "fillet" for f in rounded.faces)
    turned = rounded.Rotated((3, 1, 2), (1, 1, 4), 50)
    assert px._planex._SolidOut(turned._shape)["problems"] == []
    assert turned.mass == pytest.approx(rounded.mass, rel=1e-9) and turned.Measure()["area"] == pytest.approx(rounded.Measure()["area"], rel=1e-9)
