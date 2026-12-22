import pathlib

import pytest
from netgen.occ import Axis, Box, Cylinder, OCCGeometry, Pnt, Rotation, Y, Z

import planex as px

M = px._planex
DATA = pathlib.Path(__file__).parent / "data" / "analytic_bspline"


def _cylinders():
    return Cylinder(Pnt(0, 0, 0), Z, r=5.0, h=10.0), OCCGeometry(str(DATA / "cylinder_half_as_bspline.brep")).shape


def _volumes(shape, box, op):
    ours = M._Boolean3d(shape, box, op)["ours"]
    assert ours["refused"] is None
    assert ours["problems"] == []
    return ours["volumes"]


@pytest.mark.parametrize("op", ["+", "-", "*"])
def test_a_box_whose_edge_lies_on_a_bspline_cylinder_as_on_the_analytic_one(op):
    twin, spline = _cylinders()
    box = Box(Pnt(5, 0, 2), Pnt(8, 3, 6))
    assert _volumes(spline, box, op) == pytest.approx(_volumes(twin, box, op), rel=1e-14)


@pytest.mark.parametrize("op", ["+", "-", "*"])
def test_a_box_whose_edge_grazes_a_bspline_cylinder_at_a_point_as_on_the_analytic_one(op):
    twin, spline = _cylinders()
    box = Rotation(Axis(Pnt(5, 0, 5), Y), 45)(Box(Pnt(5, -3, 5), Pnt(9, 3, 9)))
    assert _volumes(spline, box, op) == pytest.approx(_volumes(twin, box, op), rel=1e-14)
