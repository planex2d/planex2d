import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px


def shapes():
    yield occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 3))
    yield occ.Cylinder(occ.Pnt(0.3, -0.2, 0.1), occ.Dir(0.2, 0.3, 1.0), r=0.7, h=2.0)
    yield occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0.1, -0.4, 1.0)), 1.0, 0.0, 2.0, 6.283185307179586)
    yield occ.Cone(occ.gp_Ax2(occ.Pnt(1, 0, 0), occ.Z), 1.2, 0.5, 1.5, 6.283185307179586)
    yield occ.Sphere(occ.Pnt(0.2, 0.1, -0.3), 1.3)
    yield occ.Face(occ.Wire([occ.Circle(occ.Pnt(1.2, 0, 0), occ.Y, 0.4)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)


def test_partials_match_central_differences():
    seen = {}
    for shape in shapes():
        for kind, worst in px._planex._MapPartialsCheck(shape).items():
            seen[kind] = max(worst, seen.get(kind, 0.0))
    assert set(seen) == {"plane", "cylinder", "cone", "sphere", "torus"}
    for kind, worst in seen.items():
        assert worst < 1e-7, (kind, worst)
