# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own B-rep round trip (stage one step 9) on random px3 Booleans: two primitives (a box, a cylinder, a cone, a
sphere, a torus) of random sizes, axes and places, united, intersected and subtracted on OCC; each result imported into
px3's own B-rep and exported again meets test_brep_roundtrip's bar. A Boolean OCC refuses or leaves empty is skipped."""
import pytest

pytest.importorskip("hypothesis")
pytest.importorskip("netgen.occ")

from hypothesis import assume  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402
from test_brep_roundtrip import FRACTIONS, round_trip_misses  # noqa: E402

M = px._planex
KINDS = ("box", "cylinder", "cone", "sphere", "torus")


def point():
    return st.tuples(*(fuzzlib.coordinate(-2.0, 2.0) for _ in range(3)))


@st.composite
def primitives(draw):
    kind = draw(st.sampled_from(KINDS))
    a, b = draw(point()), draw(point())
    assume(sum((p - q) ** 2 for p, q in zip(a, b)) > 0.25)
    if kind == "box":
        assume(all(abs(p - q) > 0.1 for p, q in zip(a, b)))
    return kind, a, b, draw(st.floats(0.3, 2.0)), draw(st.one_of(st.just(0.0), st.floats(0.1, 0.9)))


@st.composite
def pairs(draw):
    return draw(primitives()), draw(primitives()), draw(st.sampled_from("+*-"))


def build(spec):
    kind, a, b, r, t = spec
    if kind == "box":
        return px3.Box(a=a, b=b)
    if kind == "cylinder":
        return px3.Cylinder(a=a, b=b, r=r)
    if kind == "cone":
        return px3.Cone(a=a, b=b, r1=r, r2=t * r)
    if kind == "sphere":
        return px3.Sphere(a, r)
    return px3.Torus(a, r + 0.5, 0.05 + 0.5 * t * r)


def check(spec):
    first, second, op = spec
    a, b = build(first), build(second)
    try:
        out = {"+": lambda: a + b, "*": lambda: a * b, "-": lambda: a - b}[op]()
    except (ValueError, RuntimeError):
        assume(False)
    assume(out.mass > 1e-6)
    _, told = M._RoundTrip(out.ToOCCShape(), FRACTIONS)
    assert round_trip_misses(told) == [], spec


def test_random_booleans_round_trip(fuzz_budget):
    fuzzlib.run(check, pairs(), fuzz_budget)
