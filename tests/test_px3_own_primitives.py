# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
"""px3's primitives on its own kernel: every call form against OCC's, face by face"""
import math

import pytest

pytest.importorskip("netgen.occ")

import planex as px
from planex import px3occ

M = px._planex
OWN = M._px3own
TILTED = px.Plane((1, 2, 3), (1, 2, 2))

FORMS = {
    "box": ("Box", ((1, 2, 3), 10, 20, 5), {}),
    "box on a plane": ("Box", ((0, 0, 0), 1, 2, 3), {"plane": px.XZ}),
    "box between corners": ("Box", ((4, 5, 6), (1, 9, -2)), {"plane": TILTED}),
    "cylinder": ("Cylinder", ((1, 0, 0), 2, 10), {"plane": TILTED}),
    "cylinder sector": ("Cylinder", ((1, 0, 0), 2, 10), {"angle": 75}),
    "cylinder sector over half": ("Cylinder", ((1, 0, 0), 2, 10), {"angle": 250, "plane": px.YZ}),
    "cylinder between points": ("Cylinder", ((0, 0, 0), (40, 0, 0), 5), {"angle": 90}),
    "cylinder between tilted points": ("Cylinder", ((0, 1, 0), (4, 5, 6), 5), {}),
    "cone": ("Cone", ((0, 0, 0), 3, 1, 5), {}),
    "cone widening": ("Cone", ((0, 0, 0), 1, 3, 5), {"plane": TILTED}),
    "cone to a tip": ("Cone", ((0, 0, 0), 3, 0, 5), {}),
    "cone sector": ("Cone", ((0, 0, 0), 3, 1, 5), {"angle": 120}),
    "cone sector to a tip": ("Cone", ((0, 0, 0), 3, 0, 5), {"angle": 120}),
    "cone sector from a tip": ("Cone", ((0, 0, 0), 0, 3, 5), {"angle": 200}),
    "cone between points": ("Cone", ((0, 0, 0), (0, 3, 5), 3, 1), {}),
    "sphere": ("Sphere", ((0, 0, 5), 3), {"plane": TILTED}),
    "sphere wedge": ("Sphere", ((0, 0, 5), 3), {"angle": 60}),
    "torus": ("Torus", ((1, 0, 0), 10, 2), {"plane": TILTED}),
    "torus sector": ("Torus", ((1, 0, 0), 10, 2), {"angle": 100}),
    "wedge": ("Wedge", ((0, 0, 0), 10, 4, 3, 6), {"plane": TILTED}),
    "wedge longer on top": ("Wedge", ((0, 0, 0), 10, 4, 3, 14), {}),
    "ramp": ("Wedge", ((1, 1, 1), 10, 4, 3, 0), {}),
}


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def points(part):
    return sorted(tuple(round(float(x), 9) + 0.0 for x in v) for v in part.vertices)


def faces(part):
    return [(f.kind, round(f.Measure()["area"], 8), tuple(round(float(x), 8) for x in f.Measure()["center"])) for f in part.faces]


def test_a_sectors_cut_faces_are_the_first_and_the_last():
    for part in (OWN.Cylinder((0, 0, 0), 2, 3, angle=90), OWN.Cone((0, 0, 0), 2, 1, 3, angle=90), OWN.Sphere((0, 0, 0), 2, angle=90),
                 OWN.Torus((0, 0, 0), 5, 1, angle=90)):
        first, last = part.faces[0].Measure(), part.faces[-1].Measure()
        assert part.faces[0].kind == part.faces[-1].kind == "plane"
        assert first["center"][1] == pytest.approx(0, abs=1e-12) and last["center"][0] == pytest.approx(0, abs=1e-12)


@pytest.mark.parametrize("form", FORMS)
def test_a_primitive_is_occs_face_by_face(form):
    name, args, options = FORMS[form]
    own, occ = getattr(OWN, name)(*args, **options), getattr(px3occ, name)(*args, **options)
    assert problems(own) == []
    # OCC lists a tip and a pole as an edge without length
    drawn = [e for e in occ.edges if e.mass > 1e-9]
    assert (len(own.faces), len(own.edges), len(own.vertices)) == (len(occ.faces), len(drawn), len(occ.vertices))
    for a, b in zip(points(own), points(occ)):
        assert a == pytest.approx(b, abs=1e-9)
    ours, theirs = [faces(own), faces(occ)] if name not in ("Sphere", "Torus") else [sorted(faces(own)), sorted(faces(occ))]
    assert [f[0] for f in ours] == [f[0] for f in theirs]
    for (_, area, center), (_, their_area, their_center) in zip(ours, theirs):
        assert area == pytest.approx(their_area, rel=1e-9) and center == pytest.approx(their_center, abs=1e-8)
    for key in ("volume", "area"):
        assert own.Measure()[key] == pytest.approx(occ.Measure()[key], rel=1e-9)


def test_a_primitives_ids_and_refusals_are_px3s():
    assert OWN.Box((0, 0, 0), 1, 1, 1, id="Base").faces[0].id.endswith("Base.Face.1")
    for call, error, words in ((lambda k: k.Box((0, 0, 0), 1, 1), TypeError, "missing the argument 'h'"),
                               (lambda k: k.Box((0, 0, 0), (1, 1, 0)), ValueError, "lie level"),
                               (lambda k: k.Cylinder((0, 0, 0), -1, 3), ValueError, "a size is positive"),
                               (lambda k: k.Cylinder((0, 0, 0), 1, 3, angle=400), ValueError, "the angle is in"),
                               (lambda k: k.Cone((0, 0, 0), 0, 0, 3), ValueError, "not both 0"),
                               (lambda k: k.Torus((0, 0, 0), 1, 2), ValueError, "is not below r1")):
        for kernel in (OWN, px3occ):
            with pytest.raises(error, match=words):
                call(kernel)


def test_a_sector_takes_part_in_booleans():
    quarter = OWN.Cylinder((0, 0, 0), 5, 4, angle=90) - OWN.Box((1, 1, -1), 2, 2, 6)
    assert problems(quarter) == [] and quarter.Measure()["volume"] == pytest.approx(25 * math.pi - 16, rel=1e-12)


@pytest.mark.parametrize("turn", [0, 37, 180, 290])
def test_a_boss_on_a_rounded_ends_own_cylinder(turn):
    """a rounded end's face runs over the line the boss's cylinder closes at, which reaches past both faces"""
    plate = OWN._Unify([OWN.Box((150, -35, 0), 100, 70, 24), OWN.Cylinder((250, 0, 0), 35, 24)], True)
    boss = OWN.Cylinder((250, 0, -6), 35, 42).Rotated((250, 0, 0), (0, 0, 1), turn)
    disc, area = math.pi * 35**2, 7000 + math.pi * 35**2 / 2
    for made, volume in ((OWN._Unify([plate, boss], True), area * 24 + disc * 18), (OWN._Intersect([plate, boss], True), disc * 24),
                         (OWN._Subtract([plate, boss], True), (area - disc) * 24), (OWN._Subtract([boss, plate], True), disc * 18)):
        assert problems(made) == [] and made.Measure()["volume"] == pytest.approx(volume, rel=1e-12)
    assert len(OWN._Unify([plate, boss], True).faces) == 8


@pytest.mark.parametrize("turn", [0, 90, 200])
@pytest.mark.parametrize("cut", ["across the axis", "through the axis"])
def test_a_ring_cut_through_its_seam_circles_is_halved(cut, turn):
    ring = OWN.Torus((0, 0, 0), 10, 3).Rotated((0, 0, 0), (0, 0, 1), turn)
    box = OWN.Box((-20, -20, 0), 40, 40, 20) if cut == "across the axis" else OWN.Box((-20, 0, -20), 40, 40, 40)
    half = math.pi**2 * 90
    for made in (OWN._Intersect([ring, box], True), OWN._Subtract([ring, box], True)):
        assert problems(made) == [] and made.Measure()["volume"] == pytest.approx(half, rel=1e-12)
        assert sorted(f.kind for f in made.faces) == (["plane", "torus"] if cut == "across the axis" else ["plane", "plane", "torus"])
    united = OWN._Unify([OWN._Intersect([ring, box], True), OWN._Subtract([ring, box], True)], True)
    assert united.Measure()["volume"] == pytest.approx(2 * half, rel=1e-12) and [f.kind for f in united.faces] == ["torus"]
