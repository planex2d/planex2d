# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's export, stage one step 8: px3's own B-rep written as OCC shapes. The hand-built solids and free curves
are exported and checked by OCC (valid, volume and area, every tolerance at most 1e-7), then imported again; free edges
made with netgen.occ are imported as px3's free curves."""
import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
M = px._planex
FRACTIONS = [0.0, 0.2, 0.5, 0.7, 1.0]
TOL = 1e-7
ROUNDING = 1e-11


def checked(told):
    assert told["valid"]
    assert max(told["edge_tolerances"]) <= TOL
    assert max(told["vertex_tolerances"]) <= TOL


def reimported(shape):
    (vertices, edges, faces, _, solids, problems), told = M._Shape3dOf(shape, FRACTIONS)
    assert problems == []
    return vertices, edges, faces, solids, told


def same_points(a, b, bound=ROUNDING):
    assert len(a) == len(b)
    for p in a:
        assert min(math.dist(p, q) for q in b) <= bound, p


def test_cylinder_exports_as_a_valid_solid():
    r, h = 4.0, 10.0
    shape, told = M._ExportedCylinder((1, 2, 3), (1, 2, 2), (2, -1, 0), r, h, FRACTIONS)
    checked(told)
    assert told["volume"] == pytest.approx(math.pi * r * r * h, rel=1e-10)
    assert told["area"] == pytest.approx(2 * math.pi * r * (r + h), rel=1e-10)
    assert [c[0] for c in told["curves"]] == ["Geom_Circle", "Geom_Circle", "Geom_Line"]
    built = M._CylinderShape((1, 2, 3), (1, 2, 2), (2, -1, 0), r, h, FRACTIONS)
    vertices, edges, faces, solids, back = reimported(shape)
    same_points(vertices, built[0])
    same_points([q for e in edges for q in e[5]], [q for e in built[1] for q in e[5]])
    assert sorted(back["face_maps"]) == ["cylinder", "plane", "plane"]
    assert [len(s) for s in solids] == [1]


TETRA = [(0, 0, 0), (3, 0, 0), (0, 4, 0), (0, 0, 5)]
FACES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]


def triangle_area(a, b, c):
    u = [b[k] - a[k] for k in range(3)]
    v = [c[k] - a[k] for k in range(3)]
    return 0.5 * math.hypot(u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def test_tetrahedron_exports_as_a_valid_solid():
    shape, told = M._ExportedTriangles(TETRA, FACES, [[0, 1, 2, 3]], FRACTIONS)
    checked(told)
    assert told["volume"] == pytest.approx(10.0, rel=1e-12)
    assert told["area"] == pytest.approx(sum(triangle_area(*(TETRA[v] for v in t)) for t in FACES), rel=1e-12)
    assert set(c[0] for c in told["curves"]) == {"Geom_Line"}
    vertices, edges, faces, solids, back = reimported(shape)
    same_points(vertices, TETRA)
    assert (len(edges), len(faces)) == (6, 4)


def test_two_solids_share_their_common_triangle():
    points = TETRA + [(2, 2, 3)]
    triangles = FACES + [(1, 2, 4), (1, 3, 4), (2, 3, 4)]
    shape, told = M._ExportedTriangles(points, triangles, [[0, 1, 2, 3], [3, 4, 5, 6]], FRACTIONS)
    checked(told)
    vertices, edges, faces, solids, back = reimported(shape)
    assert (len(vertices), len(edges), len(faces), len(solids)) == (5, 9, 7, 2)


PERIODIC = [(2, 0, 0), (0, 2, 1), (-2, 0, 0), (0, -2, -1)]
FREE_CURVES = {
    "line": (("line", (1, 2, 3), (4, -1, 5)), "Geom_Line", "Line3d"),
    "arc": (("arc", (1, 0, 0), (0, 1, 0.5), (-1, 0, 1)), "Geom_Circle", "Arc3d"),
    "circle": (("circle", (1, 2, 3), (1, 1, 1), 2.5), "Geom_Circle", "Circle3d"),
    "rational": (("spline", [(1, 0, 0), (1, 1, 1), (0, 1, 2)], [1.0, 0.5, 1.0], [0, 0, 0, 1, 1, 1], 2, False), "Geom_BSplineCurve",
                 "FreeSpline3d"),
    "periodic": (("spline", PERIODIC + PERIODIC[:3], [], list(range(-3, 8)), 3, True), "Geom_BSplineCurve", "FreeSpline3d"),
}


@pytest.mark.parametrize("name", FREE_CURVES)
def test_free_curve_exports_exactly(name):
    spec, occ_kind, kind = FREE_CURVES[name]
    shape, told, (ours,) = M._ExportedFreeCurves([spec], FRACTIONS)
    checked(told)
    (curve_kind, periodic, weights, along), = told["curves"]
    assert curve_kind == occ_kind
    if spec[0] == "spline":
        assert periodic == spec[5]
        assert weights == (spec[2] or None)
    assert max(math.dist(p, q) for p, q in zip(along, ours)) <= ROUNDING
    vertices, edges, faces, solids, back = reimported(shape)
    assert (len(edges), faces, solids) == (1, [], [])
    assert back["edge_kinds"] == [(kind, "plane" if kind != "FreeSpline3d" else None)]
    assert max(math.dist(p, q) for p, q in zip(edges[0][5], ours)) <= ROUNDING


def test_free_curves_keep_their_order():
    shape, told, ours = M._ExportedFreeCurves([spec for spec, _, _ in FREE_CURVES.values()], FRACTIONS)
    checked(told)
    assert [c[0] for c in told["curves"]] == [occ_kind for _, occ_kind, _ in FREE_CURVES.values()]


NETGEN_EDGES = {
    "segment": (lambda: occ.Segment(occ.Pnt(1, 2, 3), occ.Pnt(4, -1, 5)), "Line3d"),
    "circle": (lambda: occ.Circle(occ.Pnt(1, 2, 3), occ.Dir(1, 1, 1), 2.5), "Circle3d"),
    "arc": (lambda: occ.ArcOfCircle(occ.Pnt(1, 0, 0), occ.Pnt(0, 1, 0.5), occ.Pnt(-1, 0, 1)), "Arc3d"),
    "spline": (lambda: occ.Edge(occ.SplineInterpolation([occ.Pnt(0, 0, 0), occ.Pnt(1, 2, 1), occ.Pnt(3, 1, 2), occ.Pnt(4, 3, 0)])),
               "FreeSpline3d"),
    "rational": (lambda: occ.BSplineCurve([occ.Pnt(1, 0, 0), occ.Pnt(1, 1, 1), occ.Pnt(0, 1, 2), occ.Pnt(-1, 0, 2)], [0, 0.4, 1],
                                          [3, 1, 3], 2, [1.0, 0.6, 1.4, 1.0]), "FreeSpline3d"),
}


@pytest.mark.parametrize("name", NETGEN_EDGES)
def test_netgen_free_edge_imports_on_its_curve(name):
    make, kind = NETGEN_EDGES[name]
    vertices, edges, faces, solids, told = reimported(occ.Compound([make()]))
    assert (len(edges), faces, solids) == (1, [], [])
    assert told["edge_kinds"][0][0] == kind
    assert max(math.dist(p, q) for p, q in zip(edges[0][5], told["free_points"][0])) <= ROUNDING
