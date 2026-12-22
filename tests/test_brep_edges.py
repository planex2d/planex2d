# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's shared edge, stage one step 2: the mapped curve kinds (a core 2D curve on a surface map) and the link of
a face's 2D edge to its 3D edge, carried by the edge's properties through splits, cleaning and overlaps."""
import math

import pytest

import planex as px

M = px._planex
TAU = 2.0 * math.pi
O = (3.0, -2.0, 5.0)
N = (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)
X = (2.0 / math.sqrt(5.0), -1.0 / math.sqrt(5.0), 0.0)
TOL = 1e-10
CYLINDER_R = 7.0
FRACTIONS = [0.0, 0.1, 0.25, 0.5, 0.8, 1.0]


def add(a, b):
    return tuple(p + q for p, q in zip(a, b))


def sub(a, b):
    return tuple(p - q for p, q in zip(a, b))


def mul(a, s):
    return tuple(p * s for p in a)


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(dot(a, a))


Y = cross(N, X)


def radial(theta):
    return add(mul(X, math.cos(theta)), mul(Y, math.sin(theta)))


def close(a, b, tol=TOL):
    return norm(sub(a, b)) <= tol


MAPS = {
    "plane": lambda: M._PlaneMap(O, N, X),
    "cylinder": lambda: M._CylinderMap(O, N, X, CYLINDER_R),
    "cone": lambda: M._ConeMap(O, N, X, 0.6),
    "sphere": lambda: M._SphereMap(O, N, X, 6.0),
    "torus": lambda: M._TorusMap(O, N, X, 9.0, 2.5),
}

EDGES = {
    "line": lambda: px.LineEdge((1.0, -1.0), (4.0, 1.0)),
    "arc": lambda: px.ArcEdge((3.0, -1.0), (3.0, 1.0), (2.0, 0.0)),
    "circle": lambda: px.CircleEdge((2.5, 0.2), 0.8),
    "spline": lambda: px.Spline([(1.0, 0.0), (2.0, 0.8), (3.0, -0.5), (4.0, 0.3)]),
}


@pytest.mark.parametrize("edge", EDGES)
@pytest.mark.parametrize("kind", MAPS)
def test_mapped_points_are_the_map_of_the_2d_points(kind, edge):
    surface = MAPS[kind]()
    start, end, along = M._MappedPoints(surface, EDGES[edge](), FRACTIONS)
    for uv, xyz in [start, end] + along:
        assert close(xyz, surface.ToXYZ(uv))
    assert close(along[0][0], start[0])
    assert close(along[-1][0], end[0])


def test_mapped_line_uv_is_the_line():
    start, end, along = M._MappedPoints(MAPS["plane"](), EDGES["line"](), FRACTIONS)
    assert close(start[0], (1.0, -1.0)) and close(end[0], (4.0, 1.0))
    for t, (uv, _) in zip(FRACTIONS, along):
        assert close(uv, (1.0 + 3.0 * t, -1.0 + 2.0 * t))


def test_line_along_u_on_a_cylinder_is_a_circle():
    h = 1.5
    start, end, along = M._MappedPoints(MAPS["cylinder"](), px.LineEdge((0.0, h), (TAU * CYLINDER_R, h)), FRACTIONS)
    assert close(start[1], end[1])
    for _, p in along:
        q = sub(p, O)
        assert abs(dot(q, N) - h) <= TOL
        assert abs(norm(sub(q, mul(N, h))) - CYLINDER_R) <= TOL


def test_diagonal_line_on_a_cylinder_is_a_helix():
    pitch = 4.0
    _, _, along = M._MappedPoints(MAPS["cylinder"](), px.LineEdge((0.0, 0.0), (TAU * CYLINDER_R, pitch)), FRACTIONS)
    for t, (_, p) in zip(FRACTIONS, along):
        assert close(p, add(add(O, mul(radial(TAU * t), CYLINDER_R)), mul(N, pitch * t)))


def test_arc_on_a_plane_keeps_its_radius():
    surface = MAPS["plane"]()
    centre = surface.ToXYZ((2.0, 0.0))
    _, _, along = M._MappedPoints(surface, EDGES["arc"](), FRACTIONS)
    for _, p in along:
        assert abs(norm(sub(p, centre)) - math.sqrt(2.0)) <= TOL


def test_shape3d_add_counts_up():
    edges = [EDGES[k]() for k in ("line", "arc", "circle", "spline")]
    assert M._Shape3dIndices(MAPS["cylinder"](), edges) == [0, 1, 2, 3]


def polygon(points):
    return px.Wire([px.LineEdge(points[k], points[(k + 1) % len(points)]) for k in range(len(points))])


def links_on(x, on):
    return [(mid, link) for mid, link in M._Edge3dOf(x) if on(mid)]


def test_split_pieces_keep_the_link():
    square = M._WithEdge3d(polygon([(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]), (2.0, 0.0), 7).Face()
    box = polygon([(1.5, -1.0), (2.5, -1.0), (2.5, 1.0), (1.5, 1.0)]).Face()
    result = M._Edge3dOf(square - box)
    bottom = [(mid, link) for mid, link in result if abs(mid[1]) < 1e-9]
    assert sorted(round(mid[0], 9) for mid, _ in bottom) == [0.75, 3.25]
    assert all(link == 7 for _, link in bottom)
    assert all(link is None for mid, link in result if abs(mid[1]) >= 1e-9)


def split_bottom(first, second):
    wire = polygon([(0.0, 0.0), (2.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)])
    if first is not None:
        wire = M._WithEdge3d(wire, (1.0, 0.0), first)
    if second is not None:
        wire = M._WithEdge3d(wire, (3.0, 0.0), second)
    return links_on(wire.Face().Simplified(), lambda mid: abs(mid[1]) < 1e-9)


def test_no_join_across_different_links():
    assert sorted((round(mid[0], 9), link) for mid, link in split_bottom(1, 2)) == [(1.0, 1), (3.0, 2)]


@pytest.mark.parametrize("links", [(1, 1), (None, None)])
def test_join_with_the_same_link_or_none(links):
    assert [(round(mid[0], 9), link) for mid, link in split_bottom(*links)] == [(2.0, links[0])]


def test_overlap_keeps_the_first_operands_link():
    a = M._WithEdge3d(polygon([(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]), (1.0, 0.0), 1).Face()
    b = M._WithEdge3d(polygon([(1.0, 0.0), (3.0, 0.0), (3.0, 1.0), (1.0, 1.0)]), (2.0, 0.0), 2).Face()
    bottom = links_on(a + b, lambda mid: abs(mid[1]) < 1e-9)
    assert len(bottom) >= 2
    for mid, link in bottom:
        assert link == (1 if mid[0] < 2.0 else 2)
