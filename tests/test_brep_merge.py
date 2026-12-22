import math

import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px

M = px._planex


def box(x0, y0, z0, x1, y1, z1):
    return occ.Box(occ.Pnt(x0, y0, z0), occ.Pnt(x1, y1, z1))


@pytest.mark.parametrize("name,a,b,op,counts,volume", [
    ("boxes side by side unite into one box", box(0, 0, 0, 1, 1, 1), box(1, 0, 0, 2, 1, 1), "+", (8, 12, 6, 1, 1), 2.0),
    ("a box stacked on another unites into one box", box(0, 0, 0, 1, 1, 1), box(0, 0, 1, 1, 1, 2), "+", (8, 12, 6, 1, 1), 2.0),
    ("a box less one that only touches it is the box", box(0, 0, 0, 1, 1, 1), box(1, 0.5, 0, 2, 1.5, 1), "-", (8, 12, 6, 1, 1), 1.0),
    ("touching boxes have nothing in common", box(0, 0, 0, 1, 1, 1), box(1, 0.5, 0, 2, 1.5, 1), "*", (0, 0, 0, 0, 0), 0.0),
    ("coaxial cylinders unite into one cylinder", occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=0.5, h=1.0),
     occ.Cylinder(occ.Pnt(0, 0, 0.5), occ.Z, r=0.5, h=1.0), "+", None, 1.5 * math.pi * 0.25),
    ("two half cylinders unite into a cylinder: its halves joined across the seam, its arcs into circles",
     occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=1.0) * box(-2, -2, -1, 0, 2, 2),
     occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=1.0) * box(0, -2, -1, 2, 2, 2), "+", (2, 3, 3, 1, 1), math.pi),
])
def test_faces_on_one_surface_merge_after_a_boolean(name, a, b, op, counts, volume):
    ours = M._Boolean3d(a, b, op)["ours"]
    assert ours["refused"] is None, (name, ours["refused"])
    assert ours["problems"] == [], (name, ours["problems"])
    if counts:
        assert tuple(ours["counts"]) == counts, (name, ours["counts"])
    else:
        assert ours["counts"][2] == 3, (name, ours["counts"])
    assert abs(sum(ours["volumes"]) - volume) <= 1e-12, (name, ours["volumes"], volume)


# a cone's two pieces across its seam stay two faces for now (the joined face would need its own copy of the
# surface: OCC's seam on our frame crosses it)
def test_a_cone_patch_across_its_seam_stays_two_faces():
    cone = occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Z), 1.0, 0.2, 2.0, 2 * math.pi)
    cylinder = occ.Cylinder(occ.Pnt(-2, 0, 0.8), occ.X, r=0.5, h=4.0)
    t = M._Boolean3d(cone, cylinder, "*")
    ours = t["ours"]
    assert ours["refused"] is None and ours["problems"] == [], ours
    assert ours["counts"][2] == 4, ours["counts"]
    assert abs(sum(ours["volumes"]) - t["occ"]["adaptive_volume"]) <= 1e-7, (ours["volumes"], t["occ"]["adaptive_volume"])
