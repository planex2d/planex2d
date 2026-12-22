# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's Booleans of primitives that nearly coincide or nearly touch, the pattern of OpenCASCADE's reports 1766, 1852 and
1767 (robustness batches 3 and 4): a sphere, cylinder, cone, torus or box and a second one moved, turned or grown by a
fraction of its size from 1e-2 down to 1e-9 (or exactly not at all), or touching the first from outside or inside with
such a gap or overlap; the pair placed anywhere. Each of union, common and cut raises a ValueError named after its call
or gives a valid result; where all three come back their volumes keep a + b + a * b = A + B and a - b + a * b = A; the
parts stay as they were. (Left out, OpenCASCADE's faults for px3's own intersections: a solid turned against
itself by 1e-6 or 1e-7 rad, where cones, tori and boxes come back with wrong volumes and no error; a sphere touching
a cylinder, where OpenCASCADE gives no answer in a minute; and gaps of 1e-6 to 1e-8 of the size, between OpenCASCADE's
tolerance and ten times it, below px3's check of nearly coincident faces: spheres 4e-7 apart give an empty common and
the whole sphere as their cut. Tori only on themselves: two moved by 1e-2 of their size miss the volumes' sums by up to
7e-6, and their Booleans take seconds.)"""
import math

import pytest

pytest.importorskip("hypothesis")

from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402

REL = 1e-6
KINDS = ("sphere", "cylinder", "cone", "box")
TOUCHING = ("sphere", "cylinder", "box")
PAIRS = {"moved": [(k, k) for k in KINDS], "grown": [(k, k) for k in KINDS if k != "box"],
         "touching outside": [(a, b) for a in TOUCHING for b in TOUCHING if {a, b} != {"sphere", "cylinder"}],
         "touching inside": [("sphere", "sphere"), ("cylinder", "cylinder")]}
CALLS = {"+": "Unify: ", "*": "Intersect: ", "-": "Subtract: "}


def unit_vectors():
    return st.tuples(*(st.floats(-1.0, 1.0) for _ in range(3))).filter(lambda v: sum(x * x for x in v) > 0.01)


@st.composite
def near_pairs(draw):
    relation = draw(st.sampled_from(sorted(PAIRS)))
    a, b = draw(st.sampled_from(PAIRS[relation]))
    decade = draw(st.sampled_from((None, 2, 3, 4, 5, 9)))
    delta = 0.0 if decade is None else draw(st.sampled_from((-1.0, 1.0))) * 10.0 ** -decade
    placement = draw(unit_vectors()), draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return relation, a, b, delta, draw(st.floats(1.0, 50.0)), draw(unit_vectors()), placement


def normalized(v):
    n = math.sqrt(sum(x * x for x in v))
    return tuple(x / n for x in v)


def at(p, d, t):
    return tuple(p[i] + d[i] * t for i in range(3))


def solid(kind, s, center):
    z = (0.0, 0.0, 1.0)
    if kind == "sphere":
        return px3.Sphere(center, s)
    if kind == "cylinder":
        return px3.Cylinder(at(center, z, -s), at(center, z, s), s)
    if kind == "cone":
        return px3.Cone(at(center, z, -s), at(center, z, s), s, 0.4 * s)
    if kind == "torus":
        return px3.Torus(center, s, 0.3 * s, plane=px.Plane(origin=center, normal=z, axis=(1.0, 0.0, 0.0)))
    return px3.Box(at(center, (1.0, 1.0, 1.0), -s), at(center, (1.0, 1.0, 1.0), s))


def near_pair(spec):
    relation, a, b, delta, s, move, (direction, angle, offset) = spec
    o, side = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)
    first = solid(a, s, o)
    if relation == "moved":
        second = solid(b, s, at(o, normalized(move), delta * s))
    elif relation == "grown":
        second = solid(b, s * (1.0 + delta), o)
    elif relation == "touching outside":
        second = solid(b, 0.6 * s, at(o, side, 1.6 * s + delta * s))
    else:
        second = solid(b, 0.5 * s, at(o, side, 0.5 * s + delta * s))
    return tuple(p.Rotated(o, direction, angle).Translated(offset) for p in (first, second))


def state(part):
    return part.mass, len(part.faces), len(part.edges)


def check_near_pair(spec):
    a, b = near_pair(spec)
    before = state(a), state(b)
    volumes = {}
    for op, run in (("+", lambda: a + b), ("*", lambda: a * b), ("-", lambda: a - b)):
        try:
            out = run()
        except ValueError as x:
            assert str(x).startswith(CALLS[op]), (op, str(x), spec)
            continue
        volumes[op] = out.mass
        if out.mass > REL * (a.mass + b.mass):
            c = px.debug.CheckShape(out)
            assert c["valid"] and c["free_edges"] == 0, (op, c, spec)
    assert (state(a), state(b)) == before, spec
    if len(volumes) == 3:
        assert volumes["+"] + volumes["*"] == pytest.approx(a.mass + b.mass, rel=REL), (volumes, spec)
        assert volumes["-"] + volumes["*"] == pytest.approx(a.mass, rel=REL, abs=REL * b.mass), (volumes, spec)


# OCC 1766's spheres (1e-5 of the radius apart: named), spheres touching from outside and from inside, a torus on itself
PLACE = ((1.0, 1.0, 1.0), 37.0, (3.0, -7.0, 11.0))
PINNED = [("moved", "sphere", "sphere", 1e-5, 100.0, (1.0, 0.0, 0.0), PLACE),
          ("touching outside", "sphere", "sphere", 0.0, 10.0, (1.0, 0.0, 0.0), PLACE),
          ("touching inside", "sphere", "sphere", 0.0, 10.0, (1.0, 0.0, 0.0), PLACE),
          ("moved", "torus", "torus", 0.0, 10.0, (1.0, 0.0, 0.0), PLACE)]


# the acceptance test of px3's own intersections: OpenCASCADE alone fails some of these cases without an error
@pytest.mark.xfail(strict=False, reason="OpenCASCADE's Booleans of nearly coincident primitives (spheres moved by 1e-2 of "
                                        "their size: union and common 4e-4 off without an error)")
@pytest.mark.fuzz
def test_booleans_of_primitives_that_nearly_coincide_or_touch(fuzz_budget):
    fuzzlib.run(check_near_pair, near_pairs(), fuzz_budget, pinned=PINNED)
