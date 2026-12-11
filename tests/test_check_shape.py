# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import re

import pytest
from netgen.occ import Box, Pnt

import planex as px


def test_the_shell_of_a_box_is_valid_closed_and_has_no_free_edges():
    assert px.debug.CheckShape(Box(Pnt(0, 0, 0), Pnt(1, 2, 3)).shells[0]) == {"valid": True, "closed": True, "free_edges": 0}


def test_one_face_of_a_box_has_four_free_edges():
    face = Box(Pnt(0, 0, 0), Pnt(1, 2, 3)).faces[0]
    assert px.debug.CheckShape(face) == {"valid": True, "closed": False, "free_edges": 4}


def test_a_sphere_a_pointed_cone_and_a_sphere_united_from_halves_have_no_free_edges():
    px3 = pytest.importorskip("planex.px3")
    ball = px3.Sphere((0, 0, 0), 10)
    halves = ball.Split(px.Plane(px.XZ, (0, 0, 0)))
    for shape in (ball, px3.Cone((0, 0, 0), 5, 0, 10), halves[0] + halves[1]):
        assert px.debug.CheckShape(shape) == {"valid": True, "closed": True, "free_edges": 0}


def test_an_edge_marked_degenerated_that_is_no_point_still_counts_as_free(tmp_path):
    px3 = pytest.importorskip("planex.px3")
    path = tmp_path / "face.brep"
    Box(Pnt(0, 0, 0), Pnt(1, 2, 3)).faces[0].WriteBrep(str(path))
    given = path.read_text()
    marked = re.sub(r"(Ed\n\s*\S+ \d \d )0", r"\g<1>1", given, count=1)
    assert marked != given
    path.write_text(marked)
    assert px.debug.CheckShape(px3.FromBrep(str(path)))["free_edges"] == 4
