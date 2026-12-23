# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later
import math

import pytest

from planex import px3  # noqa: F401
import planex as px

M = px._planex
OWN = M._px3own


def test_a_fillet_on_the_rim_of_a_ring_s_chamfer_asks_the_other_chamfer_no_cut():
    """a half ring, both its cut ends chamfered: the band of the fillet lies beside the chamfers, B-spline faces, and crosses none"""
    ring = OWN.Torus((0, 0, 0), 0.87, 0.45)
    half = OWN._Intersect([ring, OWN.Box((0.03, -3, -3), 6, 6, 6)], True, None)
    rims = [e for e in half.edges if e.kind != "line" and any(f.kind == "plane" for f in e.faces)]
    body = half.Chamfered(rims, 0.02)
    rim = next(e for e in body.edges if any(f.kind == "plane" for f in e.faces) and e.mass > 0.5)
    made = body.Filleted([rim], 0.02)
    # by hand to first order: the two faces turn by about 45 degrees at the rim, the whole of it one chain
    whole = 2 * rim.mass
    turn = math.pi / 4
    off = (math.tan(turn / 2) - turn / 2) * 0.02**2 * whole
    before, after = M._SolidOut(body._shape), M._SolidOut(made._shape)
    assert not after["problems"]
    assert sum(before["volumes"]) - sum(after["volumes"]) == pytest.approx(off, rel=0.05)
