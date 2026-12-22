# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's cleanup before it is built: the core cleans each face, and a cut or a removed edge in one face is made
in every face of that edge."""
import math

import planex as px

M = px._planex
ENDS = [0.0, 1.0]


def close(p, q):
    return math.dist(p, q) <= 1e-12


def test_a_valid_box_stays_as_it_is():
    points = [(0, 0, 0), (2, 0, 0), (2, 3, 0), (0, 3, 0), (0, 0, 1), (2, 0, 1), (2, 3, 1), (0, 3, 1)]
    faces = [[[0, 3, 2, 1]], [[4, 5, 6, 7]], [[0, 1, 5, 4]], [[1, 2, 6, 5]], [[2, 3, 7, 6]], [[3, 0, 4, 7]]]
    vertices, edges, shown, *_ = M._CleanedPolygons(points, faces, ENDS)
    assert (len(vertices), len(edges)) == (8, 12)
    assert [len(pictures) for _, pictures in shown] == [4] * 6


def test_a_hole_touching_an_edge_cuts_it_in_both_faces():
    points = [(0, 0, 0), (4, 0, 0), (4, 4, 0), (0, 4, 0), (2, 0, 0), (3, 2, 0), (1, 2, 0), (4, 0, 3), (0, 0, 3)]
    floor = [[0, 1, 2, 3], [4, 5, 6]]
    wall = [[0, 1, 7, 8]]
    vertices, edges, shown, *_ = M._CleanedPolygons(points, [floor, wall], ENDS)
    assert len(vertices) == 9
    pairs = {(start, end): faces for start, end, _, _, faces, _ in edges}
    assert len(edges) == 11 and (0, 1) not in pairs
    assert pairs[(0, 4)] == [0, 1] and pairs[(4, 1)] == [0, 1]
    _, pictures = shown[1]
    assert len(pictures) == 5
    assert any(close(along[-1], (2, 0, 0)) for _, _, _, along in pictures)


def test_a_rounding_edge_is_removed_and_its_ends_merged_in_every_face():
    points = [(0, 0, 0), (4, 0, 0), (4, 1e-15, 0), (4, 4, 0), (0, 4, 0), (4, 0, 3), (0, 0, 3)]
    floor = [[0, 1, 2, 3, 4]]
    wall = [[0, 1, 5, 6]]
    vertices, edges, shown, *_ = M._CleanedPolygons(points, [floor, wall], ENDS)
    assert (len(vertices), len(edges)) == (6, 7)
    assert [len(pictures) for _, pictures in shown] == [4, 4]
    assert close(vertices[1], (4, 0, 0))
