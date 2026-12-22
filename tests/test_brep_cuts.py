# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's cuts, stage one step 13: Imprint, Split and Trim by curves in the faces' (u, v), as planex2d's split in
the plane: a face is cut only where a cut separates it; the edge a cut ends on is split in every face using it; Split
separates open shells, a closed one stays one; Trim drops pieces by planex2d's rules, a closed shell that loses one opens
and its solids go."""
import math
import warnings

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")

M = px._planex
EXACT = 1e-12


def box():
    return occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1, 1))


def face_at(shape, point):
    _, told = M._Shape3dOf(shape, [])
    for k in range(len(told["face_maps"])):
        found = M._FaceQueries(shape, k, [], [point])
        back = M._FaceQueries(shape, k, found["uvs"], [])["points"][0]
        if found["where"] == ["inside"] and math.dist(back, point) <= 1e-9:
            return k
    raise AssertionError(point)


def line(shape, face, a, b):
    (u0, v0), (u1, v1) = M._FaceQueries(shape, face, [], [a, b])["uvs"]
    return (face, "line", u0, v0, u1, v1)


def counts(told):
    vertices, edges, faces, shells, solids, problems = told["shape"]
    assert problems == []
    return len(vertices), len(edges), len(faces), len(shells), len(solids)


def ring(shape, z):
    corners = [(0, 0, z), (2, 0, z), (2, 1, z), (0, 1, z)]
    out = []
    for a, b in zip(corners, corners[1:] + corners[:1]):
        middle = tuple((p + q) / 2 for p, q in zip(a, b))
        out.append(line(shape, face_at(shape, (middle[0], middle[1], z / 2)), a, b))
    return out


def test_a_line_across_a_face_splits_it_and_the_two_edges_it_ends_on():
    shape = box()
    top = face_at(shape, (1.0, 0.5, 1.0))
    told = M._Cut(shape, [line(shape, top, (1, 0, 1), (1, 1, 1))], "imprint")
    assert counts(told) == (10, 15, 7, 1, 1)
    assert len(told["made"]) == 1
    assert told["solid_volumes"] == pytest.approx([2.0], rel=EXACT)
    assert told["occ"]["valid"]
    assert told["occ"]["counts"] == (1, 1, 7, 15, 10)
    assert told["occ"]["volume"] == pytest.approx(2.0, rel=1e-9)


def test_a_cut_ending_inside_a_face_changes_nothing_and_a_split_by_it_warns():
    shape = box()
    top = face_at(shape, (1.0, 0.5, 1.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        told = M._Cut(shape, [line(shape, top, (1, 0, 1), (1, 0.5, 1))], "imprint")
    assert counts(told) == (8, 12, 6, 1, 1)
    assert told["made"] == []
    with pytest.warns(px.PlanexWarning, match=r"^Split: the cuts separate no face; the shape stays as it is"):
        told = M._Cut(shape, [line(shape, top, (1, 0, 1), (1, 0.5, 1))], "split")
    assert counts(told) == (8, 12, 6, 1, 1)


def test_two_crossing_cuts_make_four_pieces_meeting_at_a_new_vertex():
    shape = box()
    top = face_at(shape, (1.0, 0.5, 1.0))
    told = M._Cut(shape, [line(shape, top, (0, 0, 1), (2, 1, 1)), line(shape, top, (0, 1, 1), (2, 0, 1))], "imprint")
    assert counts(told) == (9, 16, 9, 1, 1)
    assert sum(told["areas"]) == pytest.approx(10.0, rel=EXACT)
    assert told["occ"]["valid"]


def test_a_ring_around_a_box_imprints_and_splits_it_into_one_solid():
    shape = box()
    for how in ("imprint", "split"):
        told = M._Cut(shape, ring(shape, 0.5), how)
        assert counts(told) == (12, 20, 10, 1, 1)
        assert told["solid_volumes"] == pytest.approx([2.0], rel=EXACT)
        assert told["occ"]["valid"]


@pytest.mark.parametrize("rule, point, below", [("keep_closest", (1.0, 0.5, -1.0), True), ("remove_closest", (1.0, 0.5, -1.0), False)])
def test_trimming_a_box_s_ring_keeps_one_half_as_an_open_shell(rule, point, below):
    shape = box()
    told = M._Cut(shape, ring(shape, 0.5), "trim", rule, point)
    assert counts(told) == (8, 12, 5, 1, 0)
    assert told["shell_volumes"] == [None]
    assert sum(told["areas"]) == pytest.approx(5.0, rel=EXACT)
    assert all((hi[2] <= 0.5 + EXACT) if below else (lo[2] >= 0.5 - EXACT) for lo, hi in told["boxes"])


@pytest.mark.parametrize("rule, area", [("keep_largest", 6.5), ("keep_smallest", 3.5)])
def test_trimming_by_area(rule, area):
    shape = box()
    told = M._Cut(shape, ring(shape, 0.25), "trim", rule)
    assert sum(told["areas"]) == pytest.approx(area, rel=EXACT)


def sheet():
    return occ.WorkPlane().Rectangle(2, 1).Face()


def test_a_sheet_imprinted_stays_one_shell_and_split_becomes_two():
    shape = sheet()
    cut = [line(shape, 0, (1, 0, 0), (1, 1, 0))]
    assert counts(M._Cut(shape, cut, "imprint"))[2:] == (2, 1, 0)
    assert counts(M._Cut(shape, cut, "split"))[2:] == (2, 2, 0)


def test_a_sheet_s_left_and_right_are_its_two_halves():
    shape = sheet()
    cut = [line(shape, 0, (1, 0, 0), (1, 1, 0))]
    left = M._Cut(shape, cut, "trim", "keep_left")
    right = M._Cut(shape, cut, "trim", "keep_right")
    assert left["areas"] == pytest.approx([1.0], rel=EXACT) and right["areas"] == pytest.approx([1.0], rel=EXACT)
    spans = sorted((round(b[0][0], 9), round(b[1][0], 9)) for b in left["boxes"] + right["boxes"])
    assert spans == [(0.0, 1.0), (1.0, 2.0)]


def test_a_cylinder_cut_around_from_seam_to_seam():
    shape = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1, h=4)
    side = face_at(shape, (0.0, 1.0, 2.0))
    u0, _, u1, _ = M._FaceQueries(shape, side, [], [])["box"]
    cut = [(side, "line", u0, 1.0, u1, 1.0)]
    told = M._Cut(shape, cut, "imprint")
    assert counts(told) == (3, 5, 4, 1, 1)
    assert told["solid_volumes"] == pytest.approx([4.0 * math.pi], rel=EXACT)
    assert told["occ"]["valid"]
    kept = M._Cut(shape, cut, "trim", "keep_largest")
    assert sum(kept["areas"]) == pytest.approx(7.0 * math.pi, rel=EXACT)
