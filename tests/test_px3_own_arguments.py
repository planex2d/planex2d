# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
"""what the calls of px3's own kernel take: netgen's shapes, planex faces and sketches, edges in any order"""
import itertools
import math

import pytest

occ = pytest.importorskip("netgen.occ")

import planex as px
from planex import px3
from planex._part import _multi_sections, _revolve, _sweep

M = px._planex
OWN = M._px3own


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def test_booleans_take_netgens_solids():
    box, drill = OWN.Box((0, 0, 0), 10, 10, 4), occ.Cylinder(occ.Pnt(5, 5, -1), occ.Z, 2, 6)
    for made, volume in ((OWN._Subtract([box, drill], True), 400 - 16 * math.pi), (OWN._Intersect([box, drill], True), 16 * math.pi),
                         (OWN._Unify([drill, box], True), 400 + 8 * math.pi)):
        assert problems(made) == [] and made.Measure()["volume"] == pytest.approx(volume, rel=1e-12)


def test_planex_and_netgen_faces_are_sheets_in_join_and_compound():
    sheet = px.Move((1, 1)).Rectangle(2, 2).Face() - px.Move((1.5, 1.5)).Rectangle(1, 1).Face()
    sheet.name = "copper"
    beside = px.Move((3, 1)).Rectangle(1, 2).Face()
    joined = px3.Join([OWN._Faces([sheet.ToOCCShape().faces[0]]), OWN._Compound([beside])])
    assert joined.mass == pytest.approx(3 + 2, rel=1e-14) and len(joined.faces) == 2
    both = OWN._Compound([OWN.Box((0, 0, 0), 4, 4, 1), sheet.Translated((0, 0, 1))])
    (copper,) = [f for f in both.faces if f.name == "copper"]
    assert copper.mass == pytest.approx(3, rel=1e-14)


def test_the_edges_of_a_chain_come_in_any_order():
    box = OWN.Box((0, 0, 0), 4, 3, 2)
    rim = [e for e in box.edges if all(v[2] == 2 for v in e.vertices)]
    assert len(rim) == 4
    for order in itertools.permutations(rim):
        face = OWN._Face([list(order)], None, [], [], None)
        assert face.Measure()["area"] == pytest.approx(12, rel=1e-14)
    top = OWN.Box((0, 0, 5), 4, 3, 2)
    above = [e for e in top.edges if all(v[2] == 5 for v in e.vertices)]
    walls = OWN._Blend((rim[::-1],), ([above[2], above[0], above[3], above[1]],), 1, False, True, "auto", None, None, None)
    assert walls.Measure()["area"] == pytest.approx(2 * (4 + 3) * 3, rel=1e-12)
    with pytest.raises(ValueError, match="no single chain"):
        OWN._Blend((rim[:1] + above[:1],), (above,), 1, False, True, "auto", None, None, None)


def test_sections_and_spines_are_netgens_curves_a_parts_faces_or_sketches():
    low = px.Move((0, 0)).Rectangle(4, 3)
    high = px.Move((0, 0), plane=px.Plane((0, 0, 5), (0, 0, 1))).Rectangle(4, 3)
    faces = [OWN.Box((0, 0, 0), 4, 3, 1).faces.Min(px.z)[0], OWN.Box((0, 0, 5), 4, 3, 1).faces.Min(px.z)[0]]
    for sections in ([low, high], [low.ToOCCWire(), high.ToOCCWire()], faces, [low.ToOCCFace(), high.ToOCCFace()]):
        solid = _multi_sections(OWN, sections, solid=True, ruled=True)
        assert problems(solid) == [] and solid.Measure()["volume"] == pytest.approx(60, rel=1e-12)
    path = occ.Wire([occ.Segment(occ.Pnt(2, 1.5, 0), occ.Pnt(2, 1.5, 7))])
    assert _sweep(OWN, low.ToOCCFace(), path).Measure()["volume"] == pytest.approx(84, rel=1e-12)
    ring = _revolve(OWN, high.ToOCCFace(), ((-1, 0, 5), (0, 1, 0)))
    assert ring.Measure()["volume"] == pytest.approx(2 * math.pi * 3 * 12, rel=1e-12)


def test_an_elements_reference_is_occs():
    from planex import px3occ

    for make in (lambda k: k.Box((0, 0, 0), 20, 20, 8), lambda k: k.Cone((5, 5, 2), 1, 4, 6), lambda k: k.Cone((5, 5, 2), 4, 0, 6),
                 lambda k: k.Sphere((1, 2, 3), 4), lambda k: k.Cylinder((3, 1, 0), 2, 9, angle=200)):
        own, theirs = make(OWN), make(px3occ)
        for kind in ("faces", "edges", "vertices"):
            ours = [x._reference for x in getattr(own, kind)]
            occs = [x._reference for x in getattr(theirs, kind) if kind != "edges" or x.mass > 1e-9]
            assert sorted(r["primitive"] for r in ours) == sorted(r["primitive"] for r in occs)
            for r in ours:
                def distance(q):
                    if q["primitive"] != r["primitive"] or q["convex"] != r["convex"] or abs(q["radius"] - r["radius"]) + abs(q["half_angle"] - r["half_angle"]) > 1e-11:
                        return math.inf
                    away = [a - b for a, b in zip(q["point"], r["point"])]
                    d = r["direction"]
                    along = sum(a * b for a, b in zip(away, d))
                    if r["primitive"] == "plane":
                        return abs(along) + math.dist(q["direction"], d)
                    if r["primitive"] in ("line", "cylinder"):
                        return math.hypot(*(a - along * b for a, b in zip(away, d))) + abs(abs(sum(a * b for a, b in zip(q["direction"], d))) - 1)
                    return math.hypot(*away)
                assert min(map(distance, occs)) < 1e-11
    drilled = OWN._Subtract([OWN.Box((0, 0, 0), 20, 20, 8), OWN.Cylinder((10, 10, 0), 3, 8)], True)
    (bore,) = [f._reference for f in drilled.faces if f.kind == "cylinder"]
    assert not bore["convex"] and bore["radius"] == 3 and bore["point"][:2] == pytest.approx((10, 10), abs=1e-14)
    with pytest.raises(ValueError, match="this face is a torus"):
        OWN.Torus((0, 0, 0), 5, 1).faces[0]._reference


def test_a_flat_faces_section_values_are_occs():
    from planex import px3occ

    profile = px.Wire([px.Line((0, 0), (12, 0)), px.Line((12, 0), (12, 3)), px.Line((12, 3), (4, 9)), px.Line((4, 9), (0, 0))])
    place = px.Plane((1, 2, 3), (1, -2, 2))
    for make in (lambda k: k.Pad(px.Face([profile]), 2), lambda k: k.Pad(px.Sketch(place).Rectangle(4, 7), 2)):
        ours, theirs = make(OWN), make(px3occ)
        for f in ours.faces:
            a = f.Measure()
            b = min((g.Measure() for g in theirs.faces), key=lambda m: math.dist(m["center"], a["center"]))
            for key in ("Ih", "Iv", "Ihv", "I1", "I2"):
                assert a[key] == pytest.approx(b[key], rel=1e-9, abs=1e-9)


def test_a_part_is_numbered_when_it_is_made():
    number = lambda part: int(part.id.rsplit(".", 1)[1])
    profile = px.Sketch().Rectangle(1, 1).Face()
    first, second, third = OWN.Box((0, 0, 0), 1, 1, 1), OWN.Pad(profile, 1), OWN.Box((0, 0, 0), 1, 1, 1)
    assert number(first) < number(second) < number(third)
    assert number(OWN.Box((0, 0, 0), 1, 1, 1)) == number(third) + 1
    pair = OWN._Compound([first, OWN.Box((0.5, 0, 0), 1, 1, 1)])
    union = OWN._Unify([pair], True)
    assert len(union.solids) == 1 and union.mass == pytest.approx(1.5, rel=1e-14)


def test_a_continuity_without_a_face_takes_the_edges_own():
    lower, upper = OWN._Faces(OWN.Cylinder((0, 0, 0), 20, 60).faces(kind="cylinder")), OWN._Faces(OWN.Cylinder((0, 50, 120), 20, 60).faces(kind="cylinder"))
    rim, other = lower.edges.Max(px.z), upper.edges.Min(px.z)
    named = px3.Blend((rim, lower.faces[0], px.Tangent), (other, upper.faces[0], px.Tangent))
    alone = px3.Blend((rim, px.Tangent), (other, px.Tangent))
    assert alone.mass == pytest.approx(named.mass, rel=1e-12)
    block = OWN.Box((0, 0, 0), 1, 1, 1)
    with pytest.raises(ValueError, match=r"Blend\(first\): Edge.1 bounds 2 faces; give the face"):
        px3.Blend((block.edges[0], px.Tangent), (other, px.Tangent))
