# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's Booleans where faces of the two parts lie on one sphere, torus, cylinder or cone: two wedges of one solid, each
turned about the axis by its own angle (their edges often on each other's), the pair placed anywhere. The volumes follow
from how far the wedges overlap round the axis; each result has the exact volume, is valid, and the parts stay as they
were. (Edges closer than a degree that are not on each other are left out: OpenCASCADE takes shapes within its
tolerances as touching.)"""
import math

import pytest

pytest.importorskip("hypothesis")

from hypothesis import assume  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402

REL = 1e-9
KINDS = ("sphere", "torus", "cylinder", "cone")


def angle():
    return st.one_of(st.sampled_from([15.0 * k for k in range(25)]), st.floats(0.0, 360.0))


@st.composite
def wedge_pairs(draw):
    kind = draw(st.sampled_from(KINDS))
    r = draw(st.floats(1.0, 50.0))
    size = (r, draw(st.floats(0.1, 0.9)) * r) if kind == "torus" else (r, draw(st.floats(0.2, 5.0)) * r)
    a1, a2 = (draw(angle()) for _ in range(2))
    t1, t2 = (draw(angle()) for _ in range(2))
    assume(a1 >= 1.0 and a2 >= 1.0)
    edges = [t1 % 360.0, (t1 + a1) % 360.0, t2 % 360.0, (t2 + a2) % 360.0]
    assume(all(abs(x - y) == 0.0 or 1.0 < abs(x - y) < 359.0 for x in edges for y in edges))
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    assume(sum(d * d for d in direction) > 0.01)
    placement = direction, draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return kind, size, (t1, a1), (t2, a2), placement


def solid(kind, size, a):
    r, s = size
    if kind == "sphere":
        return px3.Sphere((0, 0, 0), r, angle=a), 4.0 / 3.0 * math.pi * r**3
    if kind == "torus":
        return px3.Torus((0, 0, 0), r, s, angle=a), 2.0 * math.pi**2 * r * s * s
    if kind == "cylinder":
        return px3.Cylinder((0, 0, 0), r, s, angle=a), math.pi * r * r * s
    return px3.Cone((0, 0, 0), r, 0.5 * r, s, angle=a), math.pi * s / 3.0 * (r * r + 0.5 * r * r + 0.25 * r * r)


def overlap(t1, a1, t2, a2):
    return sum(max(0.0, min(t1 + a1, t2 + a2 + 360.0 * k) - max(t1, t2 + 360.0 * k)) for k in (-2, -1, 0, 1, 2))


def placed(part, placement):
    direction, angle, offset = placement
    return part.Rotated((0, 0, 0), direction, angle).Translated(offset)


def state(part):
    return part.mass, len(part.faces), len(part.edges)


def check_wedges(spec):
    kind, size, (t1, a1), (t2, a2), placement = spec
    first, whole = solid(kind, size, min(a1, 360.0))
    second, _ = solid(kind, size, min(a2, 360.0))
    a = placed(first.Rotated((0, 0, 0), (0, 0, 1), t1), placement)
    b = placed(second.Rotated((0, 0, 0), (0, 0, 1), t2), placement)
    both = overlap(t1, a1, t2, a2) / 360.0 * whole
    expected = {"+": (a1 + a2) / 360.0 * whole - both, "*": both, "-": a1 / 360.0 * whole - both}
    before = state(a), state(b)
    for op, run in (("+", lambda: a + b), ("*", lambda: a * b), ("-", lambda: a - b)):
        out = run()
        assert out.mass == pytest.approx(expected[op], rel=REL, abs=REL * whole), (op, spec)
        if expected[op] > REL * whole:
            assert px.debug.CheckShape(out)["valid"], (op, spec)
        assert (state(a), state(b)) == before, (op, spec)


PINNED = [(kind, (10.0, 3.0) if kind == "torus" else (10.0, 10.0), (0.0, 360.0), (0.0, 90.0), ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0)))
          for kind in KINDS]
PINNED += [(kind, (10.0, 3.0) if kind == "torus" else (10.0, 10.0), (0.0, 90.0), (90.0, 90.0), ((1.0, 1.0, 1.0), 37.0, (3.0, -7.0, 11.0)))
           for kind in KINDS]
# found by fuzzing: a tilted torus, an edge projected a turn off, wedges wrapping past the seam line, a face over half a turn,
# a small wedge inside a larger one placed far off the origin (the plane step's 2D coordinates as large as the 3D ones)
PINNED += [("torus", (1.0, 0.5), (270.0, 90.0), (0.0, 15.0), ((0.0, 1.0, 0.0), 1.0, (0.0, 0.0, 3.0))),
           ("torus", (1.0, 0.5), (0.0, 15.0), (15.0, 15.0), ((0.0, 1.0, 0.0), 1.0, (0.0, 0.0, 3.0))),
           ("cylinder", (1.0, 1.0), (1.0, 30.0), (1.0, 15.0), ((0.0, 0.0, 1.0), 24.0, (0.0, 16.0, 0.0))),
           ("cylinder", (1.0, 2.0), (255.0, 210.0), (0.0, 255.0), ((0.0, 0.0, 1.0), 2.0, (0.0, 0.0, 0.0))),
           ("cylinder", (1.0, 1.0), (0.0, 15.0), (15.0, 241.0), ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0))),
           ("cylinder", (1.1, 1.1), (5.04296875, 30.0), (31.65752365819117, 2.0),
            ((-0.946761774180719, 1.192092896e-07, 1.192092896e-07), 63.580944591963856, (64.0, 0.0, 0.0)))]


@pytest.mark.fuzz
def test_wedges_of_one_sphere_torus_cylinder_or_cone(fuzz_budget):
    fuzzlib.run(check_wedges, wedge_pairs(), fuzz_budget, pinned=PINNED)


@pytest.fixture
def curved_surfaces_left_to_occ():
    from planex._planex import _px3
    _px3._PreSplitCurvedSurfaces(False)
    yield
    _px3._PreSplitCurvedSurfaces(True)


# a Boolean pre-split in part: the planes split in planex, the curved surfaces left to OCC with the edges the planes' steps
# gave them
@pytest.mark.fuzz
def test_wedges_with_their_curved_surfaces_left_to_occ(fuzz_budget, curved_surfaces_left_to_occ):
    fuzzlib.run(check_wedges, wedge_pairs(), fuzz_budget, pinned=PINNED)
