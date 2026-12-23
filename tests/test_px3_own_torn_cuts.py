# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
import pytest

import planex as px

M = px._planex
OWN = M._px3own


def prism(points, low, z, h):
    ends = [(points[0][0], low), (points[-1][0], low)]
    outline = [px.Line(ends[0], ends[1]), px.Line(ends[1], points[-1]), px.Spline(points[::-1]), px.Line(points[0], ends[0])]
    return M._ExtrudedSolid(px.Face(outline), (0, 0, z), (0, 0, 1), (1, 0, 0), h)


def mass(solid):
    return OWN._Part(solid, "").mass


@pytest.mark.parametrize("move", [0.5, 0.013])
def test_a_prism_against_its_copy_moved_along_its_spline_wall(move):
    points = [(k, 0.3 * (0, 1, 0.2, -0.8, 0.5)[k % 5]) for k in range(11)]
    a = prism(points, -3.0, 0, 4)
    b = M._SolidMoved(a, (0, 0, move))
    for op, share in (("*", 1 - move / 4), ("+", 1 + move / 4), ("-", move / 4)):
        made = M._OwnBoolean(a, b, op)
        assert not isinstance(made, str), made
        assert mass(made) == pytest.approx(share * mass(a), rel=1e-9)
