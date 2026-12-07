# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's Booleans on OpenCASCADE where faces of the two parts lie on one cylinder and on one plane: a slab's round end and
a coaxial boss of the same radius, and a profile on a box's top whose sides lie on the top's edges, padded on and
pocketed in; sizes, heights (faces level with each other among them), directions and places
drawn at random. Each result has the exact volume, is a valid solid, and the parts stay as they were. (Cylinders that
touch along a line are not fuzzed: OpenCASCADE leaves their line of contact as an open edge and misses their volume by
up to 1e-7; a strict xfail in test_px3_occ_cases.py. Faces closer than 1e-5 of the height that are not level are left
out: OpenCASCADE takes shapes within its tolerances, 1e-7 each, as touching, and its volume is then off by the gap
times the area.)"""
import math

import pytest

pytest.importorskip("hypothesis")

from hypothesis import assume  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402

REL = 1e-9
LEVELS = (-0.5, 0.0, 0.5, 1.0, 1.5)


def level():
    return st.one_of(st.sampled_from(LEVELS), st.floats(-0.5, 1.5))


@st.composite
def placements(draw):
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    assume(sum(d * d for d in direction) > 0.01)
    return direction, draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))


def is_level_or_apart(z):
    return all(z == level or abs(z - level) > 1e-5 for level in (0.0, 1.0))


@st.composite
def slabs_and_bosses(draw):
    r = draw(st.floats(1.0, 50.0))
    z0, z1 = sorted((draw(level()), draw(level())))
    assume(z1 - z0 > 0.05 and is_level_or_apart(z0) and is_level_or_apart(z1))
    return r, draw(st.floats(0.5, 10.0)) * r, draw(st.floats(0.2, 2.0)) * r, z0, z1, draw(placements())


@st.composite
def profiles_on_edges(draw):
    w, d, h = (draw(st.floats(1.0, 50.0)) for _ in range(3))
    a, b = (draw(st.one_of(st.just(1.0), st.floats(0.1, 1.0))) for _ in range(2))
    return w, d, h, a, b, draw(st.floats(0.1, 2.0)), draw(st.floats(0.1, 0.9)), draw(placements())


def placed(part, placement):
    direction, angle, offset = placement
    return part.Rotated((0, 0, 0), direction, angle).Translated(offset)


def state(part):
    return part.mass, len(part.faces), len(part.edges)


def check(a, b, expected, spec):
    before = state(a), state(b)
    for op, result in (("+", lambda: a + b), ("*", lambda: a * b), ("-", lambda: a - b)):
        out = result()
        assert out.mass == pytest.approx(expected[op], rel=REL, abs=REL * a.mass), (op, spec)
        if expected[op] > REL * a.mass:
            c = px.debug.CheckShape(out)
            assert c["valid"] and c["free_edges"] == 0, (op, spec, c)
        assert (state(a), state(b)) == before, (op, spec)


def check_slab_and_boss(spec):
    r, length, h, z0, z1, placement = spec
    rect = px.Face([px.FromPolyline([(0, -r), (length, -r), (length, r), (0, r)], closed=True, plane=px.XY)])
    stadium = rect + px.QuickSketch(px.XY).Circle((0, 0), r).Face() + px.QuickSketch(px.XY).Circle((length, 0), r).Face()
    slab = placed(px3.Pad(stadium, h), placement)
    boss = placed(px3.Cylinder((length, 0, z0 * h), r, (z1 - z0) * h), placement)
    disc = math.pi * r * r
    common = disc * h * max(0.0, min(z1, 1.0) - max(z0, 0.0))
    check(slab, boss, {"+": stadium.mass * h + disc * (z1 - z0) * h - common, "*": common,
                       "-": stadium.mass * h - common}, spec)


# a profile whose sides lie on the part's edges: planex's export moves no point farther than OCC's 1e-7, so no sliver
def check_profile_on_edges(spec):
    w, d, h, a, b, up, down, (direction, angle, offset) = spec
    top = px.Plane(origin=(0, 0, h), normal=(0, 0, 1), axis=(1, 0, 0))
    profile = px.Face([px.FromPolyline([(0, 0), (a * w, 0), (a * w, b * d), (0, b * d)], closed=True, plane=top)])
    profile = profile.Rotated((0, 0, 0), direction, angle).Translated(offset)
    box = placed(px3.Box((0, 0, 0), w, d, h), (direction, angle, offset))
    before, inside = state(box), a * w * b * d
    smallest = 1e-6 * min(w, d, h) ** 2
    for result, volume in ((box + px3.Pad(profile, up * h), w * d * h + inside * up * h),
                           (px3.Pocket(box, profile, down * h), w * d * h - inside * down * h)):
        assert result.mass == pytest.approx(volume, rel=REL), spec
        c = px.debug.CheckShape(result)
        assert c["valid"] and c["free_edges"] == 0 and min(f.mass for f in result.faces) > smallest, (spec, c)
    assert state(box) == before, spec


@pytest.mark.fuzz
def test_a_profile_on_a_parts_edges_padded_on_and_pocketed_in(fuzz_budget):
    fuzzlib.run(check_profile_on_edges, profiles_on_edges(), fuzz_budget,
                pinned=[(10.0, 10.0, 10.0, 1.0, 1.0, 0.5, 0.5, ((1.0, 1.0, 1.0), 37.0, (3.0, -7.0, 11.0)))])


@pytest.mark.fuzz
def test_a_slabs_round_end_and_a_coaxial_boss(fuzz_budget):
    fuzzlib.run(check_slab_and_boss, slabs_and_bosses(), fuzz_budget)
