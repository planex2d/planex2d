# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The own kernel's local measures: a face's curvature at a point, how two faces meet along an edge; values by hand."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex._partbody import _OwnPart

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
XZ = px.Plane(px.XZ, O)


def _face(shape, kind):
    return next(f for f in OWN._Part(shape, "S").faces if f.kind == kind)


def _turned(edges):
    from planex._part import _revolve
    return _revolve(OWN, px.Wire(edges), ((0, 0, 0), (0, 0, 1)), solid=False)


def test_the_curvature_of_the_plain_faces():
    box = OWN._Part(M._BoxSolid(O, Z, X, 2, 2, 2), "B")
    flat = OWN._FaceCurvatureAt(box.faces.Max(px.z)[0], (1, 1, 2))
    assert (flat["k1"], flat["k2"]) == (0.0, 0.0)
    rod = OWN._FaceCurvatureAt(_face(M._CylinderSolid(O, Z, X, 2.0, 5.0), "cylinder"), (2, 0, 1))
    assert (rod["k1"], rod["k2"]) == pytest.approx((0.0, -0.5), abs=1e-15)
    assert abs(rod["d1"][2]) == pytest.approx(1.0, abs=1e-15)
    ball = _face(M._SphereSolid(O, Z, X, 4.0), "sphere")
    for p in ((4, 0, 0), (0, 0, 4)):
        k = OWN._FaceCurvatureAt(ball, p)
        assert (k["k1"], k["k2"], k["gaussian"], k["mean"]) == pytest.approx((-0.25, -0.25, 1 / 16, -0.25), rel=1e-14)
    ring = _turned([px.Circle((5, 0), 1, plane=XZ)]).faces[0]
    signs = []
    for p, expected in (((6, 0, 0), (1 / 6, 1.0)), ((4, 0, 0), (-1 / 4, 1.0))):
        k = OWN._FaceCurvatureAt(ring, p)
        found = sorted((k["k1"], k["k2"]), key=abs)
        signs.append(math.copysign(1.0, found[1]))
        assert [x * signs[-1] for x in found] == pytest.approx(expected, rel=1e-13)
    assert signs[0] == signs[1]


def test_the_curvature_of_a_bspline_copy_and_a_cones_tip():
    arc = px.Wire([px.Spline([(2 * math.cos(t), 2 * math.sin(t)) for t in np.linspace(0, 1.5, 40)])])
    shape = OWN._SweptSurface(arc, px.Wire([px.Line((0, 0), (0, 3), plane=XZ)]), None, None, False, None, False, None, px.Sharp, None)
    k = OWN._FaceCurvatureAt(shape.faces[0], OWN._PointAlong(next(e for e in shape.edges if e.kind == "bspline"), 0.5)[0])
    assert sorted(map(abs, (k["k1"], k["k2"]))) == pytest.approx([0.0, 0.5], abs=1e-3)
    cone = _turned([px.Line((0, 0), (3, 3), plane=XZ)]).faces[0]
    with pytest.raises(ValueError, match="a cone's tip has none"):
        OWN._FaceCurvatureAt(cone, (0, 0, 0))
    with pytest.raises(ValueError, match="it lies 1 off"):
        OWN._FaceCurvatureAt(OWN._Part(M._BoxSolid(O, Z, X, 2, 2, 2), "B").faces.Max(px.z)[0], (1, 1, 3))


def _along(edge):
    out = OWN._ContinuityAlong(edge)
    for m in (out["angle"], out["curvature"]):
        assert m is None or m["bound"] is None or m["most"] <= m["bound"] + 1e-12
    return out


def test_a_boxs_edge_is_a_crease():
    c = _along(OWN._Part(M._BoxSolid(O, Z, X, 2, 2, 2), "B").edges[0])
    assert c["angle"]["most"] == pytest.approx(0.5 * math.pi, abs=1e-14) and c["curvature"] is None and c["gap"]["most"] < 1e-15


def test_a_round_meets_its_faces_tangent_with_a_jump():
    part = _OwnPart(id="P")
    part.Sketch(px.XY).Rectangle(20, 20)
    part.Pad("Sketch.1", 10)
    part.Fillet([e for e in part.edges if e.kind == "line" and abs(e.Measure()["center"][2] - 5) < 1e-9][:1], 2)
    seams = [e for e in part.faces(kind="cylinder")[0].edges if e.kind == "line"]
    assert len(seams) == 2
    for e in seams:
        c = _along(e)
        assert c["angle"]["bound"] < 1e-12 and c["curvature"]["most"] == pytest.approx(0.5, rel=1e-12)
        assert c["curvature"]["bound"] == pytest.approx(0.5, abs=1e-4)


def test_a_general_round_touches_by_construction():
    part = _OwnPart(id="P")
    half = px.Wire([px.Arc((3, 0), (-3, 0), (0, 0)), px.Line((-3, 0), (3, 0))]).Face()
    part.Pad(half, until=px.Plane((0, 0, 4), (0.3, 0, 1)))
    part.Fillet([e for e in part.edges if e.kind != "line" and e.Measure()["center"][2] > 2], 0.5)
    face = next(f for f in part.faces if f.kind not in ("plane", "cylinder"))
    rounds = [e for e in face.edges if e.Measure()["length"] > 4]
    found = [_along(e) for e in rounds]
    assert len(found) == 2
    for c in found:
        assert c["angle"]["bound"] == 0.0 and c["gap"]["bound"] == 0.0
    assert max(c["curvature"]["most"] for c in found) == pytest.approx(2.0, rel=1e-9)


def test_a_slight_crease():
    slight = _turned([px.Line((2, 0), (2, 3), plane=XZ), px.Line((2, 3), (2 + 3e-3, 6), plane=XZ)])
    seam = next(e for e in slight.edges if abs(OWN._PointAlong(e, 0.0)[0][2] - 3) < 1e-9 and e.kind == "circle")
    c = _along(seam)
    assert c["angle"]["most"] == pytest.approx(math.atan(1e-3), rel=1e-9) and c["angle"]["bound"] == pytest.approx(1e-3, abs=2e-4)
    assert c["curvature"] is None


def test_a_free_edge_has_no_continuity():
    pipe = _turned([px.Line((2, 0), (2, 3), plane=XZ)])
    with pytest.raises(ValueError, match="borders 1 faces, not two"):
        OWN._ContinuityAlong(pipe.edges[0])
