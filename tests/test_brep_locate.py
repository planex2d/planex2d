import math
import random

import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px

M = px._planex


def shapes():
    yield "box", occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 3))
    yield "cylinder", occ.Cylinder(occ.Pnt(0.3, -0.2, 0.1), occ.Dir(0.2, 0.3, 1.0), r=0.7, h=2.0)
    yield "pointed cone", occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0.1, -0.4, 1.0)), 1.0, 0.0, 2.0, 2 * math.pi)
    yield "frustum", occ.Cone(occ.gp_Ax2(occ.Pnt(1, 0, 0), occ.Z), 1.2, 0.5, 1.5, 2 * math.pi)
    yield "sphere", occ.Sphere(occ.Pnt(0.2, 0.1, -0.3), 1.3)
    yield "torus", occ.Face(occ.Wire([occ.Circle(occ.Pnt(1.2, 0, 0), occ.Y, 0.4)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)
    yield "box minus cylinder", occ.Box(occ.Pnt(-1, -1, 0), occ.Pnt(1, 1, 1)) - occ.Cylinder(occ.Pnt(0, 0, -1), occ.Z, r=0.5, h=3)


def points(shape, n, seed):
    rng = random.Random(seed)
    lo, hi = ((p.x, p.y, p.z) for p in shape.bounding_box)
    pad = [0.2 * (h - l) + 0.1 for l, h in zip(lo, hi)]
    return [tuple(rng.uniform(l - p, h + p) for l, h, p in zip(lo, hi, pad)) for _ in range(n)]


@pytest.mark.parametrize("name,shape", list(shapes()), ids=[n for n, _ in shapes()])
def test_points_agree_with_occs_classifier(name, shape):
    told = M._LocatePoints(shape, points(shape, 300, 7))
    pairs = [(o, c) for o, c in zip(told["ours"], told["occ"]) if c in ("inside", "outside")]
    assert len(pairs) > 250, name
    assert [o for o, c in pairs if o != c] == [], name


def test_points_on_faces_are_on_the_boundary():
    sphere = occ.Sphere(occ.Pnt(0.2, 0.1, -0.3), 1.3)
    rng = random.Random(3)
    on = []
    for _ in range(40):
        d = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in d))
        on.append(tuple(c + 1.3 * x / n for c, x in zip((0.2, 0.1, -0.3), d)))
    assert set(M._LocatePoints(sphere, on)["ours"]) == {"boundary"}
    box = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 3))
    centres = [(1, 0.5, 0), (1, 0.5, 3), (0, 0.5, 1.5), (2, 0.5, 1.5), (1, 0, 1.5), (1, 1, 1.5)]
    assert set(M._LocatePoints(box, centres)["ours"]) == {"boundary"}
