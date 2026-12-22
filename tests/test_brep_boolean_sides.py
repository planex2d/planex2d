import math

import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px

M = px._planex


def pairs():
    box = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1.5, 1))
    yield "box and sphere at its corner", box, occ.Sphere(occ.Pnt(2, 1.5, 1), 0.8)
    yield "cylinder through a box", box, occ.Cylinder(occ.Pnt(1, 0.75, -1), occ.Dir(0.1, 0.05, 1.0), r=0.4, h=3.0)
    yield "two spheres", occ.Sphere(occ.Pnt(0, 0, 0), 1.0), occ.Sphere(occ.Pnt(1.2, 0.3, 0.1), 0.9)
    yield "torus and box", occ.Face(occ.Wire([occ.Circle(occ.Pnt(1.2, 0, 0), occ.Y, 0.4)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360), \
        occ.Box(occ.Pnt(0.5, -2, -1), occ.Pnt(3, 2, 0.2))
    yield "cone and cylinder", occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Z), 1.0, 0.2, 2.0, 2 * math.pi), \
        occ.Cylinder(occ.Pnt(-2, 0, 0.8), occ.X, r=0.5, h=4.0)


@pytest.mark.parametrize("name,a,b", list(pairs()), ids=[p[0] for p in pairs()])
def test_each_piece_lies_on_one_side(name, a, b):
    told = M._BooleanSides(a, b)
    assert told["refused"] is None, name
    for label in ("a", "b"):
        pieces = told[label]
        sides = [p["side"] for p in pieces]
        assert set(sides) == {"inside", "outside"}, (name, label, sides)
        for p in pieces:
            assert set(p["face_sides"]) == {p["side"]}, (name, label, p)
            assert set(p["occ_sides"]) == {p["side"]}, (name, label, p)
