# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's vertices, stage one step 4: one stored point each, shared by the edges that start or end there; an
edge's own ends come from its map and agree with its vertices' points up to rounding."""
import math

import pytest

import planex as px

M = px._planex
TOL = 1e-12
POINTS = [(3.0, -2.0, 5.0), (7.5, 1.0, 4.0), (6.0, 6.5, -1.0), (-2.0, 4.0, 2.5)]


def sub(a, b):
    return tuple(p - q for p, q in zip(a, b))


def norm(a):
    return math.sqrt(sum(p * p for p in a))


def close(a, b):
    return norm(sub(a, b)) <= TOL * 10.0


@pytest.mark.parametrize("closed", [False, True])
def test_line_chain_shares_its_vertices(closed):
    vertices, edges, *_ = M._Chain(POINTS, closed=closed)
    assert vertices == POINTS
    n = len(POINTS)
    assert [(s, e) for s, e, *_ in edges] == [(k, (k + 1) % n) for k in range(n if closed else n - 1)]
    for s, e, start, end, *_ in edges:
        assert start == vertices[s]
        assert close(end, vertices[e])


def test_arc_chain_shares_its_vertices():
    throughs = [(5.0, -1.0, 6.0), (7.5, 4.0, 2.0), (2.0, 6.0, 1.0), (0.0, 0.0, 5.0)]
    vertices, edges, *_ = M._Chain(POINTS, throughs=throughs, closed=True)
    assert [(s, e) for s, e, *_ in edges] == [(0, 1), (1, 2), (2, 3), (3, 0)]
    for s, e, start, end, *_ in edges:
        assert close(start, vertices[s])
        assert close(end, vertices[e])


def test_full_circle_has_one_vertex():
    vertices, edges, *_ = M._CircleShape((3.0, -2.0, 5.0), (1.0, 2.0, 2.0), 2.5)
    assert len(vertices) == 1
    assert len(edges) == 1
    s, e, start, end, *_ = edges[0]
    assert s == e == 0
    assert start == vertices[0] and end == vertices[0]
