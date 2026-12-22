# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
"""a solid split by a plane through its own edges or along its walls, and Booleans through a reflex edge"""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401


M = px._planex
OWN = M._px3own
O, X, Y, Z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
C = math.sqrt(0.5)


def box(at, a, b, c):
    return M._BoxSolid(at, Z, X, float(a), float(b), float(c))


def boolean(a, op, b):
    r = M._SolidBoolean(a, b, op)
    assert r["refused"] is None, r["refused"]
    return r["result"]


def cube():
    return box(O, 1, 1, 1)


def ell():
    return boolean(box(O, 2, 2, 1), "-", box((1.0, 1.0, -1.0), 2, 2, 3))


def rounded():
    s = ell()
    corner = [k for k, e in enumerate(OWN._Part(s, "").edges) if abs(e.center[0] - 1) < 1e-9 and abs(e.center[1] - 1) < 1e-9]
    return M._SolidFillet(s, corner, 0.25)


def tee():
    return boolean(box(O, 3, 1, 1), "+", box((1.0, 0.0, 0.0), 1, 3, 1))


def bore():
    return M._CylinderSolid(O, Z, X, 1.0, 1.0)


def half_cylinder():
    return boolean(bore(), "*", box((-2.0, 0.0, -1.0), 4, 4, 3))


def block():
    return boolean(box((-2.0, -2.0, 0.0), 4, 4, 1), "-", bore())


def boss():
    return boolean(box(O, 3, 3, 1), "+", M._CylinderSolid((1.5, 1.5, 1.0), Z, X, 1.0, 2.0))


def plate():
    # its middle a hole that touches the corner notch along an edge
    return boolean(boolean(box(O, 3, 3, 1), "-", box((1.0, 1.0, 0.0), 1, 1, 1)), "-", box((2.0, 2.0, 0.0), 1, 1, 1))


ROUND = (1 - math.pi / 4) * 0.25 ** 2


@pytest.mark.parametrize("body, at, normal, expected", [
    (cube, O, (C, -C, 0.0), [0.5, 0.5]),
    (cube, O, (0.8, -0.6, 0.0), [0.375, 0.625]),
    (cube, O, (0.6, -0.48, -0.64), [0.19375, 0.80625]),
    (bore, O, Y, [math.pi / 2, math.pi / 2]),
    (half_cylinder, O, X, [math.pi / 4, math.pi / 4]),
    (half_cylinder, X, (C, C, 0.0), [math.pi / 4 - 0.5, math.pi / 4 + 0.5]),
    (block, O, Y, [8 - math.pi / 2, 8 - math.pi / 2]),
    (block, X, X, [4, 12 - math.pi]),
    (ell, (1.0, 1.0, 0.0), (C, C, 0.0), [0.5, 0.5, 2]),
    (ell, O, (C, -C, 0.0), [1.5, 1.5]),
    (ell, X, X, [1, 2]),
    (rounded, X, X, [1 + ROUND, 2]),
    (rounded, Y, Y, [1 + ROUND, 2]),
    (rounded, O, (C, -C, 0.0), [1.5 + ROUND / 2, 1.5 + ROUND / 2]),
    (tee, Y, Y, [2, 3]),
    (tee, X, X, [1, 4]),
    (tee, (1.0, 1.0, 0.0), (0.6, 0.8, 0.0), [5 / 3, 10 / 3]),
    (boss, Z, Z, [2 * math.pi, 9]),
    (plate, (2.0, 2.0, 0.0), (C, C, 0.0), [0.5, 0.5, 6]),
    (plate, (2.0, 2.0, 0.0), (C, -C, 0.0), [3.5, 3.5]),
], ids=["cube through two edges", "cube through one edge", "cube through a corner", "cylinder's seam", "half cylinder's middle", "half cylinder's edge", "bore's seam",
        "tangent to the bore", "L through its reflex edge", "L's diagonal", "L along a wall", "rounded L along a wall", "rounded L along the other", "rounded L's diagonal",
        "T along its bar", "T along its web", "T through its inner corner", "plate and boss", "touching hole, through the material", "touching hole, through the holes"])
@pytest.mark.parametrize("is_turned", [False, True])
def test_a_split_through_edges_or_along_walls(body, at, normal, expected, is_turned):
    n = tuple(-x for x in normal) if is_turned else normal
    pieces = OWN._Split(OWN._Part(body(), ""), px.Plane(at, n), None)
    assert sorted(p.mass for p in pieces) == pytest.approx(sorted(expected), abs=1e-9)
    assert all(len(p.solids) == 1 for p in pieces)


@pytest.mark.parametrize("angle, above", [(-45, [0.5, 0.5]), (-60, [math.tan(math.radians(30)) / 2, 1 - math.tan(math.radians(30)) / 2])], ids=["even", "steep"])
def test_a_half_space_through_a_reflex_edge_leaves_two_solids(angle, above):
    half = M._SolidMoved(M._SolidTurned(box((-20.0, 0.0, -5.0), 40, 40, 11), O, Z, angle), (1.0, 1.0, 0.0))
    s = OWN._Part(boolean(ell(), "*", half), "")
    assert sorted(x.mass for x in s.solids) == pytest.approx(sorted(above), abs=1e-9)
    rest = OWN._Part(boolean(ell(), "-", half), "")
    assert len(rest.solids) == 1 and rest.mass == pytest.approx(3 - sum(above), abs=1e-9)
