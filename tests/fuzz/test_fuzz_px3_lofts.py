# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's Booleans on the pieces of a loft (its side one free-form surface): a loft between two circles, or a rectangle and a
circle, of any size, offset and height, placed anywhere, split by a plane in any direction through it. The volumes follow
from the pieces': the two pieces united give the body, their common part nothing, each cut by the other itself, the body
with a piece the piece or the other piece; where a result misses that, it is OpenCASCADE's without the pre-split (a loft's
section curves are approximations, so that its pieces add up to the body only within them); each result is valid, and
the parts stay as they were. (OpenCASCADE alone is no oracle by itself: it unites the halves of a loft between two equal
circles into a third of the body.)"""
import math

import pytest

pytest.importorskip("hypothesis")

from hypothesis import assume  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402

# a volume through the pre-split differs from OCC alone's: a piece made at a corner the 2D work placed ends that work's
# rounding off the part's own corner (1.3e-9 of the body's volume the most in 160 lofts; 2.4e-7 seen while a cut edge's
# new pieces were remade from 2D, so that their curves on a curved face were OCC's projections)
REL = 1e-6


@st.composite
def cut_lofts(draw):
    square = draw(st.booleans())
    r = draw(st.floats(1.0, 20.0))
    top = (draw(st.floats(-0.5, 0.5)) * r, draw(st.floats(-0.5, 0.5)) * r, draw(st.floats(0.5, 3.0)) * r)
    sizes = (r, draw(st.floats(0.3, 1.5)) * r)
    normal = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    assume(sum(n * n for n in normal) > 0.01)
    at = draw(st.floats(0.2, 0.8))
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    assume(sum(d * d for d in direction) > 0.01)
    placement = direction, draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return square, sizes, top, (normal, at), placement


def section(square, size, x, y, z):
    plane = px.Plane(px.XY, (0, 0, z))
    if square:
        return px.Move((x - size / 2, y - size / 2), plane=plane).Rectangle(size, size).Face()
    return px.QuickSketch(plane).Circle((x, y), size).Face()


def placed(part, placement):
    direction, angle, offset = placement
    return part.Rotated((0, 0, 0), direction, angle).Translated(offset)


def rotated(v, axis, degrees):
    n = math.sqrt(sum(x * x for x in axis))
    k = [x / n for x in axis]
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    along = sum(k[i] * v[i] for i in range(3))
    cross = (k[1] * v[2] - k[2] * v[1], k[2] * v[0] - k[0] * v[2], k[0] * v[1] - k[1] * v[0])
    return tuple(v[i] * c + cross[i] * s + k[i] * along * (1 - c) for i in range(3))


def state(part):
    return part.mass, len(part.faces), len(part.edges)


# the loft placed, then split, so that its pieces share its surfaces (as a Split's pieces do): free-form faces count as on one
# surface only on one surface object
def cut_loft(spec):
    square, (r0, r1), (x, y, h), (normal, at), placement = spec
    direction, angle, offset = placement
    loft = px3.MultiSections([section(square, 2 * r0 if square else r0, 0, 0, 0), section(False, r1, x, y, h)], solid=True)
    body = placed(loft, placement)
    point = tuple(p + o for p, o in zip(rotated((at * x, at * y, at * h), direction, angle), offset))
    return body, body.Split(px.Plane(point, rotated(normal, direction, angle)))


def check_cut_loft(spec):
    body, pieces = cut_loft(spec)
    if len(pieces) != 2:
        return
    a, b = pieces
    expected = [(a, b, "+", body.mass), (a, b, "*", 0.0), (a, b, "-", a.mass), (b, a, "-", b.mass),
                (body, a, "*", a.mass), (body, a, "-", b.mass), (body, a, "+", body.mass)]
    before = state(body), state(a), state(b)
    for p, q, op, volume in expected:
        run = {"+": lambda: p + q, "*": lambda: p * q, "-": lambda: p - q}[op]
        out = run()
        if out.mass != pytest.approx(volume, rel=REL, abs=REL * body.mass):
            px.config.occ_fuse_pre_split = False
            try:
                volume = run().mass
            finally:
                px.config.occ_fuse_pre_split = True
            assert out.mass == pytest.approx(volume, rel=REL, abs=REL * body.mass), (op, spec)
        if volume > REL * body.mass:
            assert px.debug.CheckShape(out)["valid"], (op, spec)
    assert (state(body), state(a), state(b)) == before, spec


# the round loft and the square-to-round loft of the probes, cut across and through the axis
PINNED = [(square, (10.0, 6.0) if not square else (8.0, 7.0), (3.0, 0.0, 20.0) if not square else (0.0, 0.0, 20.0),
           (normal, 0.5), ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0)))
          for square in (False, True) for normal in ((0.0, 0.0, 1.0), (1.0, 0.0, 0.0))]
# found by fuzzing: a loft between two coaxial circles is a cone on a trimmed surface, cut by a slanted plane
PINNED += [(False, (1.18, 1.51), (0.0, 0.0, 2.63), ((0.0, -0.78, 0.66), 1 / 3), ((0.84, 0.31, 0.9), 219.0, (0.0, 0.0, 0.0)))]


@pytest.mark.fuzz
def test_booleans_on_the_pieces_of_a_cut_loft(fuzz_budget):
    fuzzlib.run(check_cut_loft, cut_lofts(), fuzz_budget, pinned=PINNED)


# two lofts standing on one plane, each through two to four circles up from z = 0, the smaller base touching the larger
# one inside, inside it apart from its edge, overlapping it, or touching it outside (a loft of more than two sections
# makes its caps' circles B-splines of one span, circles only within its approximation: build123d 1390's elbows)
@st.composite
def lofts_on_one_plane(draw):
    r = draw(st.floats(1.0, 20.0))
    small = draw(st.floats(0.2, 0.9)) * r
    where = draw(st.sampled_from(["inside touching", "inside", "overlapping", "outside touching"]))
    gap = {"inside touching": r - small, "inside": draw(st.floats(0.0, 0.9)) * (r - small),
           "overlapping": r - small + draw(st.floats(0.1, 0.9)) * 2 * small, "outside touching": r + small}[where]
    lofts = []
    for base, (x, y) in ((r, (0.0, 0.0)), (small, (gap, 0.0))):
        n = draw(st.integers(2, 4))
        sections = [(x, y, 0.0, base)]
        for k in range(1, n):
            sections.append((x + draw(st.floats(-0.5, 0.5)) * base, y + draw(st.floats(-0.5, 0.5)) * base,
                             sections[-1][2] + draw(st.floats(0.3, 1.5)) * base, draw(st.floats(0.5, 1.5)) * base))
        lofts.append(sections)
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    assume(sum(d * d for d in direction) > 0.01)
    placement = direction, draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return where, lofts, placement


def standing_loft(sections, placement):
    faces = [section(False, size, x, y, z) for x, y, z, size in sections]
    return placed(px3.MultiSections(faces, solid=True), placement)


# where OCC fails on the parts as given too, px3 names it
OCC_FAILS = ("OCC found where the parts meet but did not cut their faces there", "OCC's union of the solids came back without a solid")


def outcome(run):
    try:
        return run()
    except ValueError as e:
        assert any(m in str(e) for m in OCC_FAILS), str(e)
        return str(e)


def check_lofts_on_one_plane(spec):
    where, lofts, placement = spec
    a, b = (standing_loft(s, placement) for s in lofts)
    ops = {"+": lambda: a + b, "*": lambda: a * b, "-": lambda: a - b, "--": lambda: b - a}
    results = {op: outcome(run) for op, run in ops.items()}
    px.config.occ_fuse_pre_split = False
    try:
        alone = {op: outcome(run) for op, run in ops.items()}
    finally:
        px.config.occ_fuse_pre_split = True
    scale = a.mass + b.mass
    for op, out in results.items():
        if isinstance(out, str) or isinstance(alone[op], str):
            assert out == alone[op], (op, spec)
            continue
        assert out.mass == pytest.approx(alone[op].mass, rel=REL, abs=REL * scale), (op, spec)
        if alone[op].mass > REL * scale and px.debug.CheckShape(alone[op])["valid"]:
            assert px.debug.CheckShape(out)["valid"], (op, spec)


# the elbows' case: three sections each, the smaller base touching the larger one inside
PINNED_PLANE = [("inside touching", [[(0.0, 0.0, 0.0, 20.0), (5.0, 0.0, 15.0, 18.0), (20.0, 0.0, 30.0, 16.0)],
                                     [(-10.0, 0.0, 0.0, 10.0), (-12.0, 0.0, 12.0, 9.0), (-18.0, 0.0, 25.0, 8.0)]],
                 ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0)))]
# found by fuzzing: a union through the pre-split gave the small loft only, or an invalid shape (a base pinched where the
# caps touch)
PINNED_PLANE += [("inside touching", [[(0.0, 0.0, 0.0, 1.0), (0.0, 0.0, 1.0, 1.0), (0.0, 0.0, 2.0, 1.0), (0.0, 0.0, 3.0, 0.5)],
                                      [(0.5, 0.0, 0.0, 0.5), (0.5, 0.0, 0.5, 0.5)]], ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0))),
                 ("inside touching", [[(0.0, 0.0, 0.0, 1.0), (0.5, 0.0, 0.375, 0.5), (0.5, 0.0, 0.875, 0.5), (0.5, 0.0, 1.1796875, 0.5)],
                                      [(0.75, 0.0, 0.0, 0.25), (0.75, 0.0, 0.125, 0.25)]], ((1.0, 0.0, 0.0), 0.0, (0.0, 0.0, 0.0)))]
# OCC's own, alone as with the pre-split: the union gives no solid, the difference an invalid shape; px3 names both
LOFT_0524 = [(0.0, 0.0, 0.0, 17.21612500904694), (-2.3019410315085165, -3.822747675973779e-15, 16.870326733253172, 8.60806250452347),
             (-7.536933906595523, 0.0, 41.18268020149391, 24.17725708417587), (0.0, 5.137009042466035, 62.61430441887245, 8.60806250452347)]
BASE_0524 = [(8.60806250452347, 0.0, 0.0, 8.60806250452347), (9.533686956682413, 0.0, 12.912093756785206, 6.356557571529391),
             (8.60806250452347, -0.9980617596313599, 17.21612500904694, 12.912093756785204)]
PINNED_PLANE += [("inside touching", [LOFT_0524, BASE_0524 + [(10.760078130654339, 0.0, 21.239325340802623, 8.877064457789828)]],
                  ((0.0, 0.0, 1.0), 0.0, (1.5, 1.9375, 0.0))),
                 ("inside touching", [LOFT_0524, BASE_0524 + [(8.234959077847822, 0.0, 21.239325340802623, 9.131431995010805)]],
                  ((0.0, 0.0, -0.38344851550833015), 0.0, (90.75, 1.9375, 0.0)))]


@pytest.mark.fuzz
def test_booleans_of_lofts_standing_on_one_plane(fuzz_budget):
    fuzzlib.run(check_lofts_on_one_plane, lofts_on_one_plane(), fuzz_budget, pinned=PINNED_PLANE)
