# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""spindle tori on the own kernel: an arc whose centre lies nearer to the axis than its radius, turned about it, on the outer side (an apple) or the inner one (a lemon):
closed forms, Booleans, the way out to OCC and back"""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401

M = px._planex
OWN = M._px3own
O, X, Z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
REL = 1e-12


def turned(edges, turn=360.0):
    return M._RevolvedSolid(px.Face(edges), O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), turn)


def body(R, r=2.0, turn=360.0, top=None):
    """the arc of radius r about (R, 0) from the axis up to the axis, or up to the height top and straight in"""
    h = math.sqrt(r * r - R * R)
    if top is None:
        return turned([px.Arc((0, -h), (0, h), (R, 0)), px.Line((0, h), (0, -h))], turn)
    out = R + math.sqrt(r * r - top * top)
    return turned([px.Arc((0, -h), (out, top), (R, 0)), px.Line((out, top), (0, top)), px.Line((0, top), (0, -h))], turn)


def volume(R, r=2.0, z0=None, z1=None):
    """pi times the integral of (R + sqrt(r^2 - z^2))^2"""
    h = math.sqrt(r * r - R * R)
    z0, z1 = -h if z0 is None else z0, h if z1 is None else z1

    def f(z):
        root = math.sqrt(max(r * r - z * z, 0.0))
        return R * R * z + R * (z * root + r * r * math.asin(max(-1.0, min(1.0, z / r)))) + r * r * z - z ** 3 / 3
    return math.pi * (f(z1) - f(z0))


def outer_volume(R, r=2.0):
    """the outer part's body: between |z| = h, where the arc meets the axis, and r the profile is a ring from R - root to R + root"""
    h = math.sqrt(r * r - R * R)

    def halves(z):
        return 0.5 * (z * math.sqrt(max(r * r - z * z, 0.0)) + r * r * math.asin(min(1.0, z / r)))
    return volume(R, r) + 2 * math.pi * 4 * R * (halves(r) - halves(h))


def area(R, r=2.0):
    t = math.acos(-R / r)
    return 2 * math.pi * r * (2 * R * t + 2 * r * math.sin(t))


def faces(s):
    return [(f.kind, f.mass) for f in OWN._Part(s, "").faces]


@pytest.mark.parametrize("R", [1.0, 0.3, 1.9, -1.0, -0.3, -1.9])
def test_a_whole_turn_has_its_closed_volume_and_area(R):
    s = body(R)
    assert M._SolidOut(s)["problems"] == []
    assert OWN._Part(s, "").mass == pytest.approx(outer_volume(R) if R > 0 else volume(R), rel=REL)
    kinds = faces(s)
    assert [k for k, _ in kinds] == ["torus"] and kinds[0][1] == pytest.approx(area(R), rel=REL)


@pytest.mark.parametrize("R", [1.0, -1.0])
def test_a_quarter_turn_and_an_arc_that_stops_before_the_axis(R):
    quarter = body(R, turn=90.0)
    assert OWN._Part(quarter, "").mass == pytest.approx(OWN._Part(body(R), "").mass / 4, rel=REL)
    cut = body(R, top=0.5)
    low = volume(R, z0=-math.sqrt(4 - R * R), z1=0.5) + (0.5 * (outer_volume(R) - volume(R)) if R > 0 else 0.0)
    assert OWN._Part(cut, "").mass == pytest.approx(low, rel=REL)


@pytest.mark.parametrize("R", [1.0, -1.0])
def test_points_and_their_places_on_the_face(R):
    m = M._TorusMap(O, Z, X, R, 2.0)
    end = 2.0 * math.acos(-R / 2.0)
    for u in (0.0, 0.7, 2.5, (R + 2.0) * 6.0):
        for share in (-0.99, -0.4, 0.0, 0.3, 0.99):
            uv = m.ToUV(m.ToXYZ((u, share * end)))
            assert uv == pytest.approx((u, share * end), abs=1e-12)


TOOLS = {"a plane through the axis": lambda: M._BoxSolid((0.0, -9.0, -9.0), Z, X, 18.0, 18.0, 18.0), "a plane beside the axis": lambda: M._BoxSolid((0.4, -9.0, -9.0), Z, X, 18.0, 18.0, 18.0),
         "square to the axis": lambda: M._BoxSolid((-9.0, -9.0, 0.3), Z, X, 18.0, 18.0, 18.0), "leaning": lambda: M._SolidTurned(M._BoxSolid((-9.0, -9.0, 0.2), Z, X, 18.0, 18.0, 18.0), O, X, 25),
         "a cylinder on the axis": lambda: M._CylinderSolid((0.0, 0.0, -9.0), Z, X, 0.5, 18.0), "a cylinder beside it": lambda: M._CylinderSolid((0.5, 0.1, -9.0), Z, X, 0.3, 18.0),
         "a ball": lambda: M._SphereSolid((0.8, 0.2, 0.9), Z, X, 0.6)}


@pytest.mark.parametrize("tool", TOOLS)
@pytest.mark.parametrize("R", [1.0, -1.0], ids=["outer", "inner"])
def test_booleans_add_up_and_agree_with_occ(R, tool):
    s, t = body(R), TOOLS[tool]()
    out = []
    for op in "-*":
        r = M._SolidBoolean(s, t, op)
        assert r["refused"] is None, (op, r["refused"])
        assert M._SolidOut(r["result"])["problems"] == [], op
        out.append(OWN._Part(r["result"], "").mass)
    whole = OWN._Part(s, "").mass
    # a cut of degree four has fitted pictures, one on each face, within 1e-9 of the curve
    assert sum(out) == pytest.approx(whole, rel=1e-11)
    if tool == "a plane through the axis":
        assert out[0] == pytest.approx(whole / 2, rel=REL)
    if tool == "a cylinder on the axis" and R < 0:
        z = math.sqrt(4 - 1.5 ** 2)
        assert out[1] == pytest.approx(math.pi * 0.25 * 2 * z + 2 * volume(-1.0, z0=z), rel=REL)


@pytest.mark.parametrize("R", [1.0, 0.3, -1.0, -1.9])
def test_out_to_occ_and_back(R):
    from planex import px3occ
    s = body(R)
    occ = M._SolidOcc(s)
    assert occ.mass == pytest.approx(OWN._Part(s, "").mass, rel=1e-6)
    back = M._SolidOf(px3occ.FromOCC(occ))
    assert [k for k, _ in faces(back)] == ["torus"]
    assert OWN._Part(back, "").mass == pytest.approx(OWN._Part(s, "").mass, rel=REL)


def test_a_fillet_on_a_spindle_stays_refused():
    s = body(1.0, top=0.5)
    circle = next(e._index for e in OWN._Part(s, "").edges if e.kind == "circle")
    with pytest.raises(ValueError):
        M._SolidFillet(s, [circle], 0.1)


# netgen projects onto the exported face: the tube's range within one turn of its circle
@pytest.mark.parametrize("R", [1.0, -1.0, -0.3])
@pytest.mark.parametrize("maxh", [0.5, 0.2])
def test_netgen_meshes_it(R, maxh):
    import netgen.occ as occ
    mesh = occ.OCCGeometry(M._SolidOcc(body(R))).GenerateMesh(maxh=maxh)
    assert len(mesh.Elements3D()) > 100
