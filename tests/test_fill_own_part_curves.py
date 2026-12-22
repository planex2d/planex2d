import numpy as np
from planex import _planex as _pl
from planex import px3
from planex._partbody import _OwnPart

own = _pl._px3own


def _pieces(ps):
    return [(list(p[0]),) + p[1:] if isinstance(p, tuple) else list(p) for p in ps]


def _loft_part():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (0, 1, 0.3), (0, 2, 0)], id="X1")
    part.Spline([(1, 0, 0), (1, 1, 0.4), (1, 2, 0)], id="X2")
    part.MultiSections(["X1", "X2"], solid=False)
    return part


def test_face_of_part_curves_runs_on_the_own_kernel():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (0.5, 0.1, 0.2), (1, 0, 0)], id="A")
    part.Spline(["A.p2", (1.1, 0.5, 0.4), (1, 1, 1)], id="B")
    part.Spline([(0, 1, 0), (0.5, 0.9, 0.1), "B.p2"], id="C")
    part.Spline(["A.p0", (-0.1, 0.5, 0.2), "C.p0"], id="D")
    fill = px3.Face([part("A"), part("B"), part("C"), part("D")])
    assert (len(fill.faces), len(fill.edges), len(fill.vertices)) == (1, 4, 4)


def test_five_pieces_two_on_a_lofted_face_are_tangent_within_the_bound():
    part = _loft_part()
    face = part.faces[0]
    part.Split("X2", "X2.p1")
    part.Spline(["X2.p2", (1.6, 2.2, 0.1), (2.0, 1.0, 0.2)], id="E3")
    part.Spline(["E3.p2", (1.6, -0.2, 0.1), "X2.p0"], id="E4")
    part.Split("E3", "E3.p1")
    pieces = [(part("X2.1"), face), (part("X2.2"), face), part("E3.1"), part("E3.2"), part("E4")]
    out = _pl._SolidOut(own._FillShape(_pieces(pieces), None, [], [], None), [])
    assert out["counts"][:3] == (6, 9, 4) and out["problems"] == []
    fill = own._Face(_pieces(pieces), None, [], [], None)
    for k, name in enumerate(("X2.1", "X2.2")):
        edge = list(part(name))[0]
        worst = 0.0
        for i in range(1, 40):
            q = own._PointAlong(edge, i / 40)[0]
            worst = max(worst, np.linalg.norm(np.cross(own._NormalNear(face, q), own._NormalNear(fill.faces[k], q))))
        assert worst <= 1e-4
