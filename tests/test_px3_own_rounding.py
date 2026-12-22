# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""A face asked whether it is a fillet, and the part without its fillets, on px3's own kernel."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")

import planex as px
from planex import px3occ  # noqa: F401
from netgen import occ

OWN = px._planex._px3own
R = 1.0


def plate(x0, y0, x1, y1, z0, z1):
    sketch = px.QuickSketch(px.Plane((0, 0, z0), (0, 0, 1))).Move((x0, y0)).Line((x1, y0)).Line((x1, y1)).Line((x0, y1)).Close()
    return OWN.Pad(sketch, z1 - z0)


def rod(x, y, r, z0, z1):
    return OWN.Pad(px.QuickSketch(px.Plane((0, 0, z0), (0, 0, 1))).Move((x, y)).Circle(r), z1 - z0)


def bracket():
    return OWN.Pad(px.QuickSketch().Move((0, 0)).Line((40, 0)).Line((40, 10)).Line((10, 10)).Line((10, 40)).Line((0, 40)).Close(), 100)


def boss():
    return OWN._Unify([plate(-30, -30, 30, 30, 0, 10), rod(0, 0, 12, 10, 30)], True, None)


def drilled():
    return OWN._Subtract([plate(-30, -30, 30, 30, 0, 20), rod(0, 0, 10, 0, 20)], True, None)


def wedge():
    return OWN.Pad(px.QuickSketch().Move((0, 0)).Line((40, 0)).Line((25, 25)).Close(), 60)


def ribbed():
    return OWN._Unify([rod(0, 0, 20, 0, 60), plate(18, -3, 40, 3, 0, 60)], True, None)


def upright(part, *at):
    return [e for x, y in at for e in part.edges
            if e.kind == "line" and abs(e.center[0] - x) < 1e-6 and abs(e.center[1] - y) < 1e-6 and e.mass > 50]


def rings(part, r, *heights):
    return [e for z in heights for e in part.edges if e.kind == "circle" and abs(e.radius - r) < 1e-6 and abs(e.center[2] - z) < 1e-6]


def fillets(part):
    return [f for f in part.faces if not isinstance(OWN._RoundingOf(f), str)]


def reasons(part):
    return [a for a in map(OWN._RoundingOf, part.faces) if isinstance(a, str) and "no ball" not in a]


CORNERS = [(10, 10), (0, 0), (40, 0), (40, 10), (10, 40), (0, 40)]
CASES = {
    "inner edge": (bracket, lambda p: upright(p, (10, 10)), [False]),
    "outer edge": (bracket, lambda p: upright(p, (0, 0)), [True]),
    "six edges": (bracket, lambda p: upright(p, *CORNERS), [False] + [True] * 5),
    "foot and rim": (boss, lambda p: rings(p, 12, 10, 30), [False, True]),
    "both rims of a hole": (drilled, lambda p: rings(p, 10, 0, 20), [True, True]),
    "sharp and blunt": (wedge, lambda p: upright(p, (0, 0), (40, 0), (25, 25)), [True] * 3),
    "beside a cylinder": (ribbed, lambda p: [e for e in p.edges if e.kind == "line" and 18 < math.hypot(*e.center[:2]) < 21 and e.mass > 50], [False, False]),
}


@pytest.mark.parametrize("name", CASES)
def test_the_part_without_its_fillets_is_the_part_before_them(name):
    make, pick, outer = CASES[name]
    before = make()
    edges = pick(before)
    assert len(edges) == len(outer)
    part = before.Filleted(edges, R)
    found = fillets(part)
    answers = [OWN._RoundingOf(f) for f in found]
    assert sorted(a["outer"] for a in answers) == sorted(outer)
    assert all(abs(a["radius"] - R) < 1e-12 for a in answers)
    after, at, now = OWN._Unrounded(part, found, None)
    assert (len(after.faces), len(after.edges), len(after.vertices)) == (len(before.faces), len(before.edges), len(before.vertices))
    assert after.mass == pytest.approx(before.mass, rel=1e-14)
    assert sorted(tuple(np.round(after.edges[k].center, 9) + 0.0) for k in at) == sorted(tuple(np.round(e.center, 9) + 0.0) for e in edges)
    assert [n is None for n in now] == [f.id in {g.id for g in found} for f in part.faces]


def test_the_answers_edges_touch_both_neighbours_and_the_ball():
    before = bracket()
    part = before.Filleted(upright(before, (10, 10)), R)
    (face,) = fillets(part)
    a = OWN._RoundingOf(face)
    lines = [part.edges[k].center for k in a["contacts"]]
    assert sorted(tuple(np.round(p, 9)) for p in lines) == [(10.0, 11.0, 50.0), (11.0, 10.0, 50.0)]
    assert OWN._BallCentreNear(face, (10, 10, 30)) == pytest.approx((11, 11, 30), abs=1e-12)
    assert sorted(tuple(np.round(part.faces[k].center, 9)) for k in a["sides"]) == [(10.0, 25.5, 50.0), (25.5, 10.0, 50.0)]
    assert len(a["ends"]) == 2


def test_an_arc_drawn_in_the_profile_is_a_fillet_too():
    c = 1 - math.sqrt(0.5)
    profile = (px.QuickSketch().Move((0, 0)).Line((40, 0)).Line((40, 10)).Line((11, 10)).Arc((10, 11), through=(10 + c, 10 + c))
               .Line((10, 40)).Line((0, 40)).Close())
    part = OWN.Pad(profile, 100)
    after, _, _ = OWN._Unrounded(part, fillets(part), None)
    assert (len(part.faces), len(after.faces)) == (9, 8)
    assert after.mass == pytest.approx(70000.0, rel=1e-14)


def test_a_hole_drilled_later_stays():
    before, drill = bracket(), rod(28, 5, 2, 20, 80)
    part = OWN._Subtract([before.Filleted(upright(before, (10, 10), (0, 0)), R), drill], True, None)
    after, _, _ = OWN._Unrounded(part, fillets(part), None)
    assert after.mass == pytest.approx(OWN._Subtract([before, drill], True, None).mass, rel=1e-13)


@pytest.mark.parametrize("moved", ["as it is", "turned", "small"])
def test_an_imported_part_answers_as_one_made_here(moved):
    b = occ.Box((-30, -30, 0), (30, 30, 10)) + occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, 12, 30)
    f = b.MakeFillet([b.edges.Nearest(occ.Pnt(-12, 0, z)) for z in (10, 30)], R)
    volume = b.mass
    if moved == "turned":
        f = f.Rotate(occ.Axis((3, 4, 5), occ.Dir(1, 2, 3)), 37)
    if moved == "small":
        f, volume = f.Scale((0, 0, 0), 0.01), volume * 1e-6
    part = OWN._Part(px._planex._ImportedShape3d(f), "Import.1")
    found = fillets(part)
    assert len(found) == 2
    after, _, _ = OWN._Unrounded(part, found, None)
    assert after.mass == pytest.approx(volume, rel=1e-13)


def test_what_is_no_fillet_of_one_edge_says_why():
    thin = plate(0, 0, 40, 4, 0, 20)
    full = thin.Filleted([e for e in thin.edges if abs(e.center[2] - 20) < 1e-6 and abs(e.center[0] - 20) < 1e-6], 2)
    assert fillets(full) == [] and all("full round" in a for a in reasons(full))
    pin = OWN._Unify([plate(-30, -30, 30, 30, 0, 10), rod(0, 0, 1, 10, 30)], True, None)
    assert fillets(pin) == [] and reasons(pin) == ["it runs on smoothly into 0 faces, a rounding of one edge into 2"]
    box = plate(0, 0, 40, 30, 0, 20)
    corner = box.Filleted([e for e in box.edges if sum(abs(x) < 1e-6 for x in e.center) == 2], R)
    assert fillets(corner) == [] and all("into 3 faces" in a for a in reasons(corner))
    with pytest.raises(ValueError, match="is no rounding"):
        OWN._Unrounded(pin, [pin.faces[0]], None)
