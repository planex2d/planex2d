# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
import math

import pytest

import planex as px

M = px._planex


@pytest.mark.parametrize("angle", [90, 50])
def test_two_equal_rods_with_spline_walls_cross_with_two_forks(angle):
    """elliptic rods, their walls B-spline faces: above and below both walls have one normal and two branches of the cut cross"""
    a, c = 3.0, 2.0
    turn = math.radians(angle)
    length = 4 * a / math.sin(turn / 2) + 2
    section = px.Face([px.Ellipse((0, 0), a, c)])

    def rod(t):
        x, y = math.cos(t), math.sin(t)
        return M._ExtrudedSolid(section, (-length / 2 * x, -length / 2 * y, 0.0), (x, y, 0.0), (-y, x, 0.0), length)

    common = M._OwnBoolean(rod(0.0), rod(turn), "*")
    assert not isinstance(common, str), common
    out = M._SolidOut(common)
    assert not out["problems"]
    assert sum(out["volumes"]) == pytest.approx(16 * a * a * c / (3 * math.sin(turn)), abs=1e-7)
