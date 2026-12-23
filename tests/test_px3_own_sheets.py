# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""sheets and solids together on px3's own kernel: glued onto a face, cut by a solid, kept inside one"""
import math

import pytest

pytest.importorskip("netgen.occ")

import planex as px
from planex import px3

M = px._planex
OWN = M._px3own


def problems(part):
    return M._SolidOut(part._shape)["problems"]


def frame(z, name="copper"):
    sheet = px.Move((1, 1)).Rectangle(2, 2).Face() - px.Move((1.5, 1.5)).Rectangle(1, 1).Face()
    sheet.name = name
    return sheet.Translated((0, 0, z))


@pytest.mark.parametrize("order", ["solid first", "sheets first"])
def test_copper_on_both_sides_of_a_board(order):
    board = OWN.Box((0, 0, 0), 4, 4, 1)
    board.name = "board"
    parts = [board, frame(1, "top"), frame(0, "bottom")]
    glued = OWN._Glue(parts if order == "solid first" else parts[1:] + parts[:1], True)
    assert problems(glued) == [] and len(glued.solids) == 1 and glued.solids[0].name == "board"
    assert glued.Measure()["volume"] == pytest.approx(16, rel=1e-14)
    # per side the frame, the hole in it and the board around it
    assert len(glued.faces) == 4 + 2 * 3
    for name, z in (("top", 1), ("bottom", 0)):
        (copper,) = [f for f in glued.faces if f.name == name]
        assert copper.mass == pytest.approx(3, rel=1e-14) and copper.center[2] == pytest.approx(z, abs=1e-15)
    mesh = px.OCCGeometry(glued).GenerateMesh(maxh=1)
    names = [d.bcname for d in mesh.FaceDescriptors()]
    assert "top" in names and "bottom" in names
    area = {n: 0.0 for n in names}
    points = [p.p for p in mesh.Points()]
    for e in mesh.Elements2D():
        a, b, c = (points[v.nr - 1] for v in e.vertices)
        u, w = [b[k] - a[k] for k in range(3)], [c[k] - a[k] for k in range(3)]
        cross = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
        area[names[e.index - 1]] += 0.5 * math.hypot(*cross)
    assert area["top"] == pytest.approx(3, rel=1e-9) and area["bottom"] == pytest.approx(3, rel=1e-9)


def test_a_sheet_reaching_past_the_board_keeps_its_rest_beside_it():
    board, tongue = OWN.Box((0, 0, 0), 4, 4, 1), px.Move((3, 1)).Rectangle(3, 2).Face().Translated((0, 0, 1))
    tongue.name = "tongue"
    glued = OWN._Glue([board, tongue], True)
    assert glued.Measure()["volume"] == pytest.approx(16, rel=1e-14)
    named = sorted(f.mass for f in glued.faces if f.name == "tongue")
    assert named == pytest.approx([2, 4], rel=1e-14)
    shared = [e for e in glued.edges if len(e.faces) == 3]
    assert len(shared) == 1 and shared[0].mass == pytest.approx(2, rel=1e-14)


def test_a_sheet_inside_a_solid_is_refused():
    with pytest.raises(ValueError, match=r"^Glue: a sheet runs inside a solid, near .*; a sheet is glued onto a solid's faces"):
        OWN._Glue([OWN.Box((0, 0, 0), 4, 4, 1), frame(0.5)], True)


def test_a_sheet_cut_by_a_solid_and_kept_inside_it():
    pipe = OWN._Faces(OWN.Cylinder((0, 0, 0), 5, 20).faces(kind="cylinder"))
    block = OWN.Box((-10, -10, 5), 20, 20, 5)
    outside, inside = OWN._Subtract([pipe, block], True), OWN._Intersect([pipe, block], True)
    assert problems(outside) == problems(inside) == [] and len(outside.solids) == len(inside.solids) == 0
    assert outside.mass == pytest.approx(2 * math.pi * 5 * 15, rel=1e-13) and inside.mass == pytest.approx(2 * math.pi * 5 * 5, rel=1e-13)
    drill = OWN.Cylinder((0, 0, 0), 2, 50, plane=px.YZ)
    holed, plug = OWN._Subtract([pipe, OWN.Cylinder((0, 0, 0), 2, 50)], True), OWN._Intersect([pipe, drill], True)
    assert holed.mass == pytest.approx(pipe.mass, rel=1e-14) and 0 < plug.mass < 2 * math.pi * 4
    with pytest.raises(ValueError, match="is a surface, which takes nothing away from a solid; Split cuts along it"):
        OWN._Subtract([block, pipe], True)


def test_two_sheets_glued_share_their_border():
    left, right = px.Move((0, 0)).Rectangle(2, 3).Face(), px.Move((2, 0)).Rectangle(1, 3).Face()
    both = OWN._Glue([left, right], True)
    assert both.mass == pytest.approx(9, rel=1e-14) and len(both.faces) == 2 and len(both.edges) == 7
