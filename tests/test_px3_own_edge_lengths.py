# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own kernel: the length of an edge and the point at a share of it, against lengths worked out by hand: slender ellipses, a hole's rim on a slender cone, the same body at other sizes."""
import math
import time

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
assert px3.Shape


def around(slenderness):
    """an ellipse's length for the half axes 1 and that much, by the arithmetic-geometric mean"""
    a, b, total, share = 1.0, slenderness, 1 - (1 - slenderness**2) / 2, 0.5
    for _ in range(14):
        a, b, c = (a + b) / 2, math.sqrt(a * b), (a - b) / 2
        share *= 2
        total -= share * c * c
    return 2 * math.pi * total / a


@pytest.mark.parametrize("ratio", [2, 10, 33, 100, 333, 1e4])
def test_the_length_of_a_slender_ellipse(ratio):
    disc = OWN._Part(M._ExtrudedSolid(px.Ellipse((0, 0), 1, 1 / ratio).Face(), (0, 0, 0), (0, 0, 1), (1, 0, 0), 0.5), "")
    rim = [e for e in disc.edges if e.kind != "line" and abs(e.start[2]) + abs(e.end[2]) < 1e-12]
    assert sum(e.mass for e in rim) == pytest.approx(around(1 / ratio), rel=1e-13)


@pytest.mark.parametrize("slant", [60, 85, 89])
def test_the_length_of_a_rod_s_slanted_end(slant):
    # fitted within 1e-7
    steep = 1 / math.cos(math.radians(slant))
    rod = OWN.Cylinder((0, 0, -2 * steep), (0, 0, 2 * steep), 1)
    half = OWN.Box((-9 * steep, -3, 0), 18 * steep, 6, 9 * steep).Rotated((0, 0, 0), (0, 1, 0), slant)
    rim = [e for e in OWN._Intersect([rod, half], True, None).edges if e.kind not in ("line", "circle", "arc")]
    assert sum(e.mass for e in rim) == pytest.approx(around(1 / steep) * steep, abs=2e-7)


@pytest.mark.parametrize("size", [1, 100, 1000])
def test_the_length_does_not_change_with_the_size(size):
    def rim(k):
        post = OWN.Cone((0, 0, 0), 5.4 * k, 4.8 * k, 6 * k)
        hole = OWN.Cylinder((0, 0, 3 * k), (9 * k, 0, 3 * k), 0.3 * k)
        return [e for e in OWN._Subtract([post, hole], True, None).edges if e.kind not in ("line", "circle", "arc") and max(abs(e.start[0]), abs(e.end[0])) > 3 * k]

    one, other = rim(1), rim(size)
    assert sum(e.mass for e in other) / size == pytest.approx(sum(e.mass for e in one), rel=1e-7)
    for e in other:
        half = OWN._PointAlong(e, 0.5)
        assert half is not None


@pytest.mark.parametrize("size", [1, 100, 1000])
def test_the_length_of_a_fillet_s_border_over_a_smaller_rounding(size):
    points = [(0, 0), (20 * size, 0), (20 * size, 12 * size), (0, 12 * size)]
    plate = OWN._Part(M._ExtrudedSolid(px.Face([px.Line(p, q) for p, q in zip(points, points[1:] + points[:1])]), (0, 0, 0), (0, 0, 1), (1, 0, 0), 6 * size), "")
    plate = plate.Filleted([e for e in plate.edges if abs(e.start[2] - e.end[2]) > size], size)
    made = plate.Filleted([e for e in plate.edges if abs(e.start[2] - 6 * size) + abs(e.end[2] - 6 * size) < 1e-9 * size], 2 * size)
    border = [e for e in made.edges if {f.kind for f in e.faces} == {"cylinder", "bspline"} and e.kind not in ("circle", "arc")]
    assert len(border) == 8
    # a quarter of an ellipse: 2 upright, from the tip to the rounding
    f = (np.arange(4000) + 0.5) * math.pi / 8000
    length = float(np.sqrt((2 * np.sin(f)) ** 2 + 5 * np.cos(f) ** 2).sum() * math.pi / 8000)
    assert [e.mass / size for e in border] == pytest.approx([length] * 8, abs=1e-6 / size)
    began = time.perf_counter()
    for e in border:
        OWN._PointAlong(e, 0.3)
    assert time.perf_counter() - began < 5
