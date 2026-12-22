# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The SSI's maths in the core, the cut's sub-step A: Chebyshev roots; the quadric of each of our maps (0 on its surface
to rounding, its roots along a line on it); the plane pair two equal cylinders on crossing axes differ by; the box search
finding a circle's folds and the point where its slopes vanish."""
import math

import pytest

import planex as px

M = px._planex
O = (1.0, -2.0, 3.0)
N = (1.0, 2.0, 2.0)
X = (2.0, -1.0, 0.0)
MAPS = {
    "plane": lambda: M._PlaneMap(O, N, X),
    "cylinder": lambda: M._CylinderMap(O, N, X, 2.5),
    "cone": lambda: M._ConeMap(O, N, X, 0.4),
    "sphere": lambda: M._SphereMap(O, N, X, 2.5),
}
UVS = [(0.3, 0.7), (1.9, -0.4), (4.1, 1.3), (-2.2, 0.5)]


def test_chebyshev_roots_of_a_cubic():
    d = 6
    values = [(x - 0.3) * (x + 0.5) * (x - 0.9) for x in (math.cos(math.pi * j / d) for j in range(d + 1))]
    assert sorted(M._SsiChebyshevRoots(values)) == pytest.approx([-0.5, 0.3, 0.9], abs=1e-14)


@pytest.mark.parametrize("name", list(MAPS))
def test_a_maps_quadric_is_zero_on_its_surface_and_its_line_roots_lie_on_it(name):
    m = MAPS[name]()
    points = [m.ToXYZ(uv) for uv in UVS]
    values, _ = M._SsiQuadric(m, points, O, N)
    assert max(abs(v) for v in values) <= 1e-12
    p, d = points[0], tuple(a - b for a, b in zip(points[1], points[0]))
    p = tuple(a - 0.5 * b for a, b in zip(p, d))
    _, roots = M._SsiQuadric(m, [], p, d)
    roots = [t for t in roots if math.isfinite(t)]
    assert roots
    on, _ = M._SsiQuadric(m, [tuple(a + t * b for a, b in zip(p, d)) for t in roots], O, N)
    assert max(abs(v) for v in on) <= 1e-11


def test_two_equal_cylinders_on_crossing_axes_differ_by_two_planes():
    a = M._CylinderMap((0, 0, 0), (0, 0, 1), (1, 0, 0), 1.5)
    b = M._CylinderMap((0, 0, 0), (1, 0, 0), (0, 1, 0), 1.5)
    planes = M._SsiCrossingPlanes(a, b)
    assert planes is not None
    normals = sorted(tuple(round(c / math.sqrt(sum(x * x for x in n)), 12) for c in n) for n, _ in planes)
    expected = sorted([(round(1 / math.sqrt(2), 12), 0.0, round(-1 / math.sqrt(2), 12)), (round(1 / math.sqrt(2), 12), 0.0, round(1 / math.sqrt(2), 12))])
    flipped = [tuple(-c for c in n) for n in normals]
    assert all(n in expected or f in expected for n, f in zip(normals, flipped))
    assert all(abs(w) <= 1e-12 for _, w in planes)


def test_two_cylinders_of_different_radii_have_no_plane_pair():
    a = M._CylinderMap((0, 0, 0), (0, 0, 1), (1, 0, 0), 1.5)
    b = M._CylinderMap((0, 0, 0), (1, 0, 0), (0, 1, 0), 1.0)
    assert M._SsiCrossingPlanes(a, b) is None


def test_the_box_search_finds_a_circles_folds_and_centre():
    folds, slopes = M._SsiCircleSearch((0.2, -0.1), 0.5)
    assert [c for p in sorted(folds) for c in p] == pytest.approx([-0.3, -0.1, 0.7, -0.1], abs=1e-12)
    assert [c for p in slopes for c in p] == pytest.approx([0.2, -0.1], abs=1e-12)
