# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's free curves, stage one step 3: lines, arcs and circles from 3D points, each a core curve on a plane it
builds, and splines that are a core spline on their plane when the points (and tangents) lie in one up to rounding,
else a 3D spline."""
import math

import pytest

import planex as px

M = px._planex
TAU = 2.0 * math.pi
O = (3.0, -2.0, 5.0)
N = (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)
X = (2.0 / math.sqrt(5.0), -1.0 / math.sqrt(5.0), 0.0)
TOL = 1e-12
FRACTIONS = [0.0, 0.1, 0.25, 0.5, 0.8, 1.0]
AXES = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), N]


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


def unit(a):
    return mul(a, 1.0 / norm(a))


Y = cross(N, X)


def size(points):
    return max(max(abs(c) for c in p) for p in points)


def close(a, b, scale=10.0):
    return norm(sub(a, b)) <= TOL * scale


def on_plane(uv):
    return add(add(O, mul(X, uv[0])), mul(Y, uv[1]))


def axis_across(d):
    x, y, z = (abs(c) for c in d)
    if x <= y and x <= z:
        return (1.0, 0.0, 0.0)
    return (0.0, 1.0, 0.0) if y <= z else (0.0, 0.0, 1.0)


@pytest.mark.parametrize("d", AXES + [(0.3, -0.8, 0.5)])
def test_line(d):
    a = O
    b = add(a, mul(d, 6.5))
    kind, start, end, along = M._FreeLine(a, b, FRACTIONS)
    assert kind == "Line3d"
    assert start == a
    assert close(end, b)
    for t, p in zip(FRACTIONS, along):
        assert close(p, add(a, mul(sub(b, a), t)))


def test_line_with_coincident_ends():
    with pytest.raises(ValueError, match="coincide"):
        M._FreeLine(O, O, FRACTIONS)


def radial(theta):
    return add(mul(X, math.cos(theta)), mul(Y, math.sin(theta)))


@pytest.mark.parametrize("sweep", [0.4, 4.0, 6.2])
def test_arc(sweep):
    r, first = 4.0, 0.3
    through_angle = first + sweep / 3.0
    a, through, b = (add(O, mul(radial(s), r)) for s in (first, through_angle, first + sweep))
    kind, start, end, along = M._FreeArc(a, through, b, FRACTIONS + [(through_angle - first) / sweep])
    assert kind == "Arc3d"
    assert close(start, a) and close(end, b)
    for p in along:
        assert abs(norm(sub(p, O)) - r) <= TOL * 10.0
        assert abs(dot(sub(p, O), N)) <= TOL * 10.0
    assert close(along[-1], through)


@pytest.mark.parametrize("points, match", [
    ((O, add(O, (1.0, 1.0, 1.0)), add(O, (2.0, 2.0, 2.0))), "one line"),
    ((O, O, add(O, (2.0, 0.0, 0.0))), "coincide"),
    ((O, add(O, (2.0, 0.0, 0.0)), O), "coincide"),
])
def test_arc_refuses(points, match):
    with pytest.raises(ValueError, match=match):
        M._FreeArc(*points, FRACTIONS)


@pytest.mark.parametrize("normal", AXES + [(-0.2, 0.9, 0.4)])
def test_circle(normal):
    r = 2.5
    n = unit(normal)
    kind, start, end, along = M._FreeCircle(O, normal, r, FRACTIONS)
    assert kind == "Circle3d"
    assert close(start, add(O, mul(unit(cross(axis_across(n), n)), r)))
    assert close(start, end)
    for p in along:
        assert abs(norm(sub(p, O)) - r) <= TOL * 10.0
        assert abs(dot(sub(p, O), n)) <= TOL * 10.0


@pytest.mark.parametrize("normal, radius, match", [
    (N, 0.0, "radius"), (N, -1.0, "radius"), ((0.0, 0.0, 0.0), 1.0, "normal"),
])
def test_circle_refuses(normal, radius, match):
    with pytest.raises(ValueError, match=match):
        M._FreeCircle(O, normal, radius, FRACTIONS)


PLANAR = [on_plane(uv) for uv in [(0.0, 0.0), (3.0, 1.0), (6.0, -1.0), (9.0, 2.0), (12.0, 0.0)]]


def passes_through(points, through, periodic=False):
    expected = list(points) + ([points[0]] if periodic else [])
    assert len(through) == len(expected)
    return all(close(p, q, size(points)) for p, q in zip(through, expected))


@pytest.mark.parametrize("periodic", [False, True])
def test_planar_spline(periodic):
    kind, start, end, along, through = M._FreeSpline(PLANAR, FRACTIONS, periodic=periodic)
    assert kind == "Spline3d"
    assert passes_through(PLANAR, through, periodic)
    for p in along + [start, end]:
        assert abs(dot(sub(p, O), N)) <= TOL * size(PLANAR)
    if periodic:
        assert close(start, end, size(PLANAR))


def test_point_off_the_plane_gives_a_3d_spline():
    points = list(PLANAR)
    points[2] = add(points[2], mul(N, 1e-9))
    kind, _, _, _, through = M._FreeSpline(points, FRACTIONS)
    assert kind == "FreeSpline3d"
    assert passes_through(points, through)


@pytest.mark.parametrize("tangent, expected", [(add(X, mul(N, 0.1)), "FreeSpline3d"), (X, "Spline3d")])
def test_tangent_off_the_plane_gives_a_3d_spline(tangent, expected):
    kind, _, _, _, through = M._FreeSpline(PLANAR, FRACTIONS, tangents={0: tangent})
    assert kind == expected
    assert passes_through(PLANAR, through)


def test_twisted_spline_whose_first_chord_is_the_normal():
    points = [add(O, q) for q in [(0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (5.0, 0.0, 0.0), (0.0, 5.0, 0.0)]]
    kind, _, _, _, through = M._FreeSpline(points, FRACTIONS)
    assert kind == "FreeSpline3d"
    assert passes_through(points, through)


def test_collinear_spline():
    d = unit((0.3, -0.8, 0.5))
    points = [add(O, mul(d, s)) for s in (0.0, 1.0, 2.5, 4.0)]
    kind, _, _, along, through = M._FreeSpline(points, FRACTIONS)
    assert kind == "Spline3d"
    assert passes_through(points, through)
    for p in along:
        assert norm(cross(sub(p, O), d)) <= TOL * size(points)


@pytest.mark.parametrize("lift, caught", [(0.0, False), (1e-9, False), (1e-5, True)])
def test_check_measures_a_free_curve_s_picture(lift, caught):
    problems = M._FreeEdgeTriangle((1.0, 2.0, 3.0), (4.0, 1.0, 5.0), (2.0, 5.0, 4.0), lift)[5]
    assert len(problems) == caught
    for p in problems:
        assert p.startswith("edge 0, face 0: its picture lies ") and 0.9e-5 <= float(p.split()[7]) <= 1e-5
