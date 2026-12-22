# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's faces, stage one step 5: a surface map with its 2D domain, whose edges are the face's pictures of its 3D
edges; checked on a closed cylinder and a tetrahedron built by hand."""
import math

import pytest

import planex as px

M = px._planex
O = (3.0, -2.0, 5.0)
N = (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)
X = (2.0 / math.sqrt(5.0), -1.0 / math.sqrt(5.0), 0.0)
R, H = 2.5, 4.0
TETRA = [(3.0, -2.0, 5.0), (7.5, 1.0, 4.0), (6.0, 6.5, -1.0), (4.0, 2.0, 9.0)]
TRIANGLES = [(0, 1, 2), (0, 3, 1), (1, 3, 2), (0, 2, 3)]
FRACTIONS = [0.0, 0.1, 0.25, 0.5, 0.8, 1.0]
TOL = 1e-11


def add(a, b):
    return tuple(p + q for p, q in zip(a, b))


def sub(a, b):
    return tuple(p - q for p, q in zip(a, b))


def mul(a, s):
    return tuple(p * s for p in a)


def dot(a, b):
    return sum(p * q for p, q in zip(a, b))


def norm(a):
    return math.sqrt(dot(a, a))


def close(a, b):
    return norm(sub(a, b)) <= TOL


def cylinder():
    return M._CylinderShape(O, N, X, R, H, FRACTIONS)


def tetra():
    return M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2, 3]], fractions=FRACTIONS)


def test_face_lists():
    _, edges, faces, *_ = cylinder()
    assert len(faces) == 3
    assert [e[4] for e in edges] == [[0, 2], [1, 2], [2]]
    _, edges, faces, *_ = tetra()
    assert len(faces) == 4 and len(edges) == 6
    assert all(len(e[4]) == 2 for e in edges)


def test_edges3d_lists_each_edge_once():
    _, _, faces, *_ = cylinder()
    assert [sorted(f[0]) for f in faces] == [[0], [1], [0, 1, 2]]
    _, _, faces, *_ = tetra()
    assert all(len(f[0]) == 3 == len(set(f[0])) for f in faces)


def on_cylinder_edge(link, p):
    q = sub(p, O)
    height = dot(q, N)
    across = sub(q, mul(N, height))
    if link == 2:
        return close(across, mul(X, R)) and -TOL <= height <= H + TOL
    return abs(height - (0.0 if link == 0 else H)) <= TOL and abs(norm(across) - R) <= TOL


def test_cylinder_pictures_lie_on_their_edges():
    _, edges, faces, *_ = cylinder()
    for k, e in enumerate(edges):
        assert all(on_cylinder_edge(k, p) for p in e[5])
    for _, pictures in faces:
        for link, _, _, along in pictures:
            assert all(on_cylinder_edge(link, p) for p in along)


def on_segment(p, a, b):
    d = sub(b, a)
    t = dot(sub(p, a), d) / dot(d, d)
    return -TOL <= t <= 1.0 + TOL and close(p, add(a, mul(d, t)))


def test_tetra_pictures_lie_on_their_edges():
    vertices, edges, faces, *_ = tetra()
    for _, pictures in faces:
        for link, _, _, along in pictures:
            assert all(on_segment(p, vertices[edges[link][0]], vertices[edges[link][1]]) for p in along)


@pytest.mark.parametrize("build", [cylinder, tetra])
def test_pictures_end_at_their_vertices_and_close_bitwise(build):
    vertices, edges, faces, *_ = build()
    for _, pictures in faces:
        for link, _, _, along in pictures:
            ends = [vertices[edges[link][0]], vertices[edges[link][1]]]
            assert any(close(along[0], v) for v in ends) and any(close(along[-1], v) for v in ends)
        for k, picture in enumerate(pictures):
            assert picture[2] == pictures[(k + 1) % len(pictures)][1]


def test_seam_pictures_are_one_period_apart():
    _, _, faces, *_ = cylinder()
    seams = [(start, end) for link, start, end, _ in faces[2][1] if link == 2]
    assert len(seams) == 2
    ((_, shift),) = M._CylinderMap(O, N, X, R).Seams()

    def moved(q):
        return (q[0] + shift[0], q[1] + shift[1])

    (a0, a1), (b0, b1) = seams
    assert (a0, a1) == (moved(b1), moved(b0)) or (b0, b1) == (moved(a1), moved(a0))
