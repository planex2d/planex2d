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


@pytest.mark.parametrize("height", [0.05, 1e-3, 1e-5])
def test_an_edge_that_crosses_a_flat_spline_wall_at_every_sixteenth_runs_in_it_nowhere(height):
    """17 points of the edge lie on the wall: refused or right, never taken for an edge in the wall"""
    wall = prism([(5 * k, 0) for k in range(3)], -3.0, 0, 4)
    wave = prism([(10 * k / 32, height * (0, 1, 0, -1)[k % 4]) for k in range(33)], -2.0, 1, 2)
    both = {}
    for op in "*+-":
        both[op] = M._OwnBoolean(wall, wave, op)
    made = {op: mass(s) for op, s in both.items() if not isinstance(s, str)}
    # half a bump of the wave, by the 2D kernel
    area = lambda points, low: px.Face([px.Line((0, low), (10, low)), px.Line((10, low), (10, 0)), px.Spline(points[::-1]), px.Line((0, 0), (0, low))])
    common = (area([(5 * k, 0) for k in range(3)], -3.0) * area([(10 * k / 32, height * (0, 1, 0, -1)[k % 4]) for k in range(33)], -2.0)).mass * 2
    want = {"*": common, "+": mass(wall) + mass(wave) - common, "-": mass(wall) - common}
    for op, v in made.items():
        assert v == pytest.approx(want[op], abs=1e-7)
