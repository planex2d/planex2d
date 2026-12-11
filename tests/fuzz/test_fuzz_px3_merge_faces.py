# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.MergeFaces on parts whose faces OCC left split on one surface: each family builds its cells with OCC alone (no
pre-split, no merge after the Boolean) and unites them, and the merge gives the part back: valid and closed, the exact
volume, and the faces the family knows. The families are those of the comparison with OCC's UnifySameDomain: bodies of
revolution cut through or across their axis, each cell built on its own frame (the same, turned, mirrored in a plane
through the axis, or flipped: the axis reversed, the body in place), the angles often at the seam, its opposite or a
quarter turn; tubes crossed by one to three cylinders square to their axis (their axes through it, on its bore, inside
its wall, on its outer surface or anywhere), maybe notched at an end; prisms on convex polygons far from the origin,
their faces made from their corners, some split into triangles; bodies of revolution whose cells are partly built from an
exact rational B-spline copy of the body (its surface's normal either way), so that analytic and B-spline faces on one
surface merge; two bodies of revolution about one axis touching along a circle (tori stacked, a torus round a cylinder),
each cut into cells on its own frames, which merge as the union of the whole bodies does (the contact kept as an edge).
A part OCC's own Boolean leaves invalid or off its volume
is not the merge's to judge and is skipped; cuts and seams closer than a degree that are not on each other are left out
(OpenCASCADE takes shapes within its tolerances as touching). A crossed tube's slot wall pinched where it touches the
tube is refused by name (MergeFaces does not merge a face whose border passes a corner twice yet); the polygons' corners
stay a few degrees apart round an ellipse of moderate shape and the height near the base's size, since sliver faces
whose fitted planes lie loose stay apart by design."""
import math

import pytest

pytest.importorskip("hypothesis")

from hypothesis import assume  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import fuzzlib  # noqa: E402
import planex as px  # noqa: E402
from planex import px3  # noqa: E402

REL = 1e-9
# OCC measures a face bounded by its section curves' 2D approximations (a torus merged from cells) to a few 1e-9
MEASURED = 1e-8
KINDS = ("cylinder", "cone", "sphere", "torus")
QUARTERS = [0.0, 90.0, 180.0, 270.0]


@pytest.fixture
def occ_alone(monkeypatch):
    monkeypatch.setattr(px.config, "occ_fuse_pre_split", False)
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)


def quarter_or_any():
    return st.one_of(st.sampled_from(QUARTERS), st.floats(0.0, 360.0))


@st.composite
def frames(draw):
    k = draw(st.integers(0, 4))
    if k == 1:
        return "turn", draw(st.one_of(st.sampled_from([37.0, 90.0, 180.0]), st.floats(1.0, 359.0)))
    return ("same", "turn", "mirror", "flip", "same")[k], 0.0


@st.composite
def revolutions(draw):
    kind = draw(st.sampled_from(KINDS))
    r1, h = draw(st.floats(1.0, 50.0)), draw(st.floats(1.0, 100.0))
    r2 = 0.0
    if kind == "cone":
        r2 = draw(st.one_of(st.just(0.0), st.floats(0.1, 0.9))) * r1
    if kind == "torus":
        r2 = draw(st.floats(0.1, 0.8)) * r1
    low, high = span(kind, r1, r2, h)
    cuts = [("through", draw(quarter_or_any()))]
    if draw(st.floats(0.0, 1.0)) < 0.6:
        if draw(st.booleans()):
            cuts.append(("across", draw(st.one_of(st.just(0.5 * (low + high)), st.floats(low + 0.05 * (high - low), high - 0.05 * (high - low))))))
        else:
            value = draw(quarter_or_any())
            if abs(math.remainder(value - cuts[0][1], 180.0)) < 1.0:
                value += 45.0
            cuts.append(("through", value))
    cells = [("same", 0.0)] + [draw(frames()) for _ in range(2 ** len(cuts) - 1)]
    assume(apart_or_on(cuts, cells))
    if kind == "torus":
        assume(all(how == "through" or value == 0.0 or abs(value) >= 0.01 * (high - low) for how, value in cuts))
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    placement = (direction[0], direction[1], direction[2] + 1e-3), draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return kind, (r1, r2, h), cuts, cells, placement


def turned_apart(a, b):
    d = abs(a - b) % 360.0
    return min(d, 360.0 - d)


def apart_or_on(cuts, cells):
    seams = [0.0, 180.0] + [t + k for name, t in cells if name == "turn" for k in (0.0, 180.0)]
    planes = [v + k for how, v in cuts if how == "through" for k in (0.0, 180.0)]
    return all(turned_apart(a, b) == 0.0 or turned_apart(a, b) > 1.0 for a in planes for b in seams)


def span(kind, r1, r2, h):
    if kind in ("cylinder", "cone"):
        return 0.0, h
    return (-r1, r1) if kind == "sphere" else (-r2, r2)


def body(kind, size, frame):
    r1, r2, h = size
    name, turn = frame
    flipped = name == "flip"
    if kind == "cylinder":
        made = px3.Cylinder((0, 0, h), (0, 0, 0), r1) if flipped else px3.Cylinder((0, 0, 0), r1, h)
    elif kind == "cone":
        made = px3.Cone((0, 0, h), (0, 0, 0), r2, r1) if flipped else px3.Cone((0, 0, 0), r1, r2, h)
    elif kind == "sphere":
        made = px3.Sphere((0, 0, 0), r1, px.Plane((0, 0, 0), (0, 0, -1))) if flipped else px3.Sphere((0, 0, 0), r1)
    else:
        made = px3.Torus((0, 0, 0), r1, r2, px.Plane((0, 0, 0), (0, 0, -1))) if flipped else px3.Torus((0, 0, 0), r1, r2)
    if name == "mirror":
        return made.Mirrored((0, 0, 0), (1, 0, 0))
    return made.Rotated((0, 0, 0), (0, 0, 1), turn) if turn else made


def volume_and_faces(kind, size):
    r1, r2, h = size
    if kind == "cylinder":
        return math.pi * r1 * r1 * h, 3
    if kind == "cone":
        return math.pi * h * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0, 2 if r2 == 0.0 else 3
    if kind == "sphere":
        return 4.0 * math.pi * r1 ** 3 / 3.0, 1
    return 2.0 * math.pi ** 2 * r1 * r2 * r2, 1


def side(cut, upper, size):
    how, value = cut
    if how == "across":
        return px3.Box((-size, -size, value if upper else -size), (size, size, size if upper else value))
    half = px3.Box((-size, 0, -size), (size, size, size)) if upper else px3.Box((-size, -size, -size), (size, 0, size))
    return half.Rotated((0, 0, 0), (0, 0, 1), value)


def placed(part, placement):
    direction, angle, offset = placement
    return part.Rotated((0, 0, 0), direction, angle).Translated(offset)


def built(make):
    """the part, or the case skipped where OCC's own Boolean fails on its cells"""
    try:
        return make()
    except RuntimeError:
        assume(False)


def check_merged(part, volume, faces, spec, refused=()):
    given = px.debug.CheckShape(part)
    if not (given["valid"] and given["closed"] and part.mass == pytest.approx(volume, rel=REL)):
        assume(False)
    try:
        merged = px3.MergeFaces(part)
    except ValueError as e:
        if any(text in str(e) for text in refused):
            return
        raise
    check = px.debug.CheckShape(merged)
    assert check["valid"] and check["closed"], (check, spec)
    assert merged.mass == pytest.approx(volume, rel=MEASURED), spec
    assert len(merged.faces) == faces if faces else len(merged.faces) <= len(part.faces), (len(merged.faces), faces, spec)


def check_revolution(spec):
    kind, size, cuts, cells, placement = spec
    r1, r2, h = size
    reach = 10.0 * (r1 + r2 + h)

    def make():
        pieces = []
        for k, frame in enumerate(cells):
            piece = body(kind, size, frame)
            for j, cut in enumerate(cuts):
                piece = piece * side(cut, not (k >> j) & 1, reach)
            pieces.append(piece)
        return placed(px3.Unify(pieces), placement)

    volume, faces = volume_and_faces(kind, size)
    check_merged(built(make), volume, faces, spec)


NOWHERE = ((0.0, 0.0, 1.0), 0.0, (0.0, 0.0, 0.0))
TILTED = ((1.0, 1.0, 1.0), 37.0, (3.0, -7.0, 11.0))
SIZES = {"cylinder": (10.0, 0.0, 20.0), "cone": (10.0, 4.0, 20.0), "sphere": (10.0, 0.0, 1.0), "torus": (10.0, 3.0, 1.0)}
# the grid's corners: a cut at the seam with a turned or mirrored half, two cuts with every kind of frame
PINNED = [(kind, SIZES[kind], [("through", 0.0)], [("same", 0.0), ("turn", 90.0)], NOWHERE) for kind in KINDS]
PINNED += [(kind, SIZES[kind], [("through", 0.0)], [("same", 0.0), ("mirror", 0.0)], TILTED) for kind in KINDS]
PINNED += [(kind, SIZES[kind], [("through", 90.0), ("across", 0.5 * sum(span(kind, *SIZES[kind])))],
            [("same", 0.0), ("turn", 37.0), ("flip", 0.0), ("mirror", 0.0)], TILTED) for kind in KINDS]
PINNED += [("cone", (10.0, 0.0, 20.0), [("through", 180.0)], [("same", 0.0), ("flip", 0.0)], NOWHERE)]
# found by fuzzing: a cap's corner OCC computed at the cutting boxes' scale, a rounding step of 500 off the cap's plane; a
# cone's halves on frames turned apart, the cut line the merged face's seam
PINNED += [("cylinder", (1.9, 0.0, 40.0), [("through", 10.0), ("through", 0.0)], [("same", 0.0)] * 4, NOWHERE),
           ("cone", (1.1, 0.0, 77.74022666578047), [("through", 71.33696930180207)], [("same", 0.0), ("turn", 146.0643542972319)], NOWHERE)]


@pytest.mark.fuzz
def test_bodies_of_revolution_cut_into_cells_on_their_own_frames_merge_back(fuzz_budget, occ_alone):
    fuzzlib.run(check_revolution, revolutions(), fuzz_budget, pinned=PINNED)


def turned_frame(axis, angle):
    """the rotation by angle (degrees) about axis, as rows"""
    n = math.sqrt(sum(a * a for a in axis))
    x, y, z = (a / n for a in axis)
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    return ((c + x * x * (1 - c), x * y * (1 - c) - z * s, x * z * (1 - c) + y * s),
            (y * x * (1 - c) + z * s, c + y * y * (1 - c), y * z * (1 - c) - x * s),
            (z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)))


def far(draw, lo, hi):
    axis = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    out = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(2)) + (draw(st.floats(-1.0, 1.0)) + 2.5,)
    reach = 10.0 ** draw(st.floats(lo, hi))
    n = math.sqrt(sum(o * o for o in out))
    return (axis[0], axis[1], axis[2] + 1e-3), draw(st.floats(0.0, 360.0)), tuple(o / n * reach for o in out)


SLOTS = ("axis", "bore", "inside", "outer", "any")


@st.composite
def crossed_tubes(draw):
    big = draw(st.floats(10.0, 60.0))
    wall, length = draw(st.floats(0.05, 0.3)) * big, draw(st.floats(1.0, 3.0)) * big
    slots = [(draw(st.floats(0.05, 0.3)) * big, draw(st.floats(0.0, 360.0)), draw(st.floats(0.2, 0.8)) * length,
              draw(st.sampled_from(SLOTS)), draw(st.floats(0.0, 1.0))) for _ in range(draw(st.integers(1, 3)))]
    notch = draw(st.one_of(st.none(), st.floats(0.0, 360.0)))
    return big, wall, length, slots, notch, far(draw, 0.0, 2.0)


def check_crossed_tube(spec):
    big, wall, length, slots, notch, placement = spec
    bore = big - wall

    def make():
        tube = px3.Cylinder((0, 0, 0), big, length) - px3.Cylinder((0, 0, -1), bore, length + 2)
        for r, phi, z, where, t in slots:
            d = {"axis": 0.0, "bore": bore, "inside": big - r, "outer": big}.get(where, t * big)
            u = (math.cos(math.radians(phi)), math.sin(math.radians(phi)), 0.0)
            w = (-u[1], u[0], 0.0)
            a = tuple(w[k] * d - u[k] * 2 * big + (z if k == 2 else 0.0) for k in range(3))
            tube = tube - px3.Cylinder(a, tuple(a[k] + 4 * big * u[k] for k in range(3)), r)
        if notch is not None:
            m = 0.5 * (bore + big)
            box = px3.Box((m - wall, -0.15 * big, -0.1 * length), (m + wall, 0.15 * big, 0.1 * length))
            tube = tube - box.Rotated((0, 0, 0), (0, 0, 1), notch)
        return placed(tube, placement)

    part = built(make)
    check_merged(part, part.mass, None, spec, refused=PINCHED + LOOSE)


PINCHED = ("meet only at points", "does not close on the surface")
# a slot's cylinder tangent to the tube leaves OCC's section edges loose enough to blur the part's size
LOOSE = ("too loose to check the merge",)


@st.composite
def far_prisms(draw):
    n = draw(st.integers(3, 8))
    a = draw(st.floats(1.0, 100.0))
    b = a * draw(st.floats(0.2, 5.0))
    h = min(a, b) * draw(st.floats(0.2, 5.0))
    gaps = [draw(st.floats(10.0, 120.0)) for _ in range(n)]
    total = sum(gaps)
    assume(all(g / total * 360.0 >= 10.0 and g / total * 360.0 < 180.0 for g in gaps))
    angles = [sum(gaps[:k]) / total * 360.0 for k in range(n)]
    splits = [draw(st.booleans()) for _ in range(n + 2)]
    return a, b, h, angles, splits, far(draw, 2.0, 5.0)


def far_prism(spec):
    from netgen import occ
    a, b, h, angles, splits, (axis, angle, offset) = spec
    rows = turned_frame(axis, angle)

    def corner(t, z):
        p = (a * math.cos(math.radians(t)), b * math.sin(math.radians(t)), z)
        return occ.Pnt(*(sum(rows[i][j] * p[j] for j in range(3)) + offset[i] for i in range(3)))

    low, high = [corner(t, 0.0) for t in angles], [corner(t, h) for t in angles]
    loops = [low[::-1], high] + [[low[k], low[(k + 1) % len(low)], high[(k + 1) % len(low)], high[k]] for k in range(len(low))]
    faces = []
    for loop, split in zip(loops, splits):
        pieces = [[loop[0], loop[k], loop[k + 1]] for k in range(1, len(loop) - 1)] if split and len(loop) > 3 else [loop]
        faces += [occ.Face(occ.Wire([occ.Segment(p[k], p[(k + 1) % len(p)]) for k in range(len(p))])) for p in pieces]
    part = px3.FromOCC(occ.Solid(occ.Sew(faces, 1e-6 * max(a, b, h))))
    area = 0.5 * a * b * sum(math.sin(math.radians(angles[(k + 1) % len(angles)] - angles[k])) for k in range(len(angles)))
    return part, area * h


def check_far_prism(spec):
    part, volume = far_prism(spec)
    check_merged(part, volume, len(spec[3]) + 2, spec)


@pytest.mark.fuzz
def test_tubes_crossed_by_cylinders_merge_or_refuse_by_name(fuzz_budget, occ_alone):
    fuzzlib.run(check_crossed_tube, crossed_tubes(), fuzz_budget)


@pytest.mark.fuzz
def test_prisms_far_from_the_origin_made_from_their_corners_merge_back(fuzz_budget, occ_alone):
    fuzzlib.run(check_far_prism, far_prisms(), fuzz_budget)


# a fan of thin triangles near the origin: a far one passes its neighbour's plane, not the group's largest face's; it stays
# apart, and the merge goes on
def test_a_triangle_off_its_groups_plane_stays_apart_and_the_rest_merges():
    angles = [0.0, 22.22222222222222, 44.44444444444444, 144.44444444444446, 204.44444444444443, 268.88888888888886,
              291.11111111111114, 313.3333333333333]
    part, volume = far_prism((1.0, 5.0, 1.0, angles, [False, True] + [False] * 8, ((-1.0, 0.0, 1.001), 64.0, (0.0, 0.0, 0.0))))
    merged = px3.MergeFaces(part)
    assert px.debug.CheckShape(merged)["valid"] and 10 <= len(merged.faces) < len(part.faces)
    assert merged.mass == pytest.approx(volume, rel=REL)


# the rational quadratic circle: nine poles round a turn, the corners weighted cos 45 degrees, four spans
CORNER = math.sqrt(0.5)
CIRCLE = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0)]
CIRCLE_WEIGHTS = [1, CORNER, 1, CORNER, 1, CORNER, 1, CORNER, 1]
TURN = ([0, 1, 2, 3, 4], [3, 2, 2, 2, 3])


def revolved(profile, weights, knots, mults, degree):
    """the B-spline surface of revolution about z of a profile [(rho, z)]: u round the axis, v along the profile"""
    import numpy as np
    from netgen import occ
    poles = np.array([[(cx * rho, cy * rho, z) for rho, z in profile] for cx, cy in CIRCLE], dtype=float)
    w = np.array([[cw * pw for pw in weights] for cw in CIRCLE_WEIGHTS], dtype=float)
    return occ.BSplineSurface(poles, TURN[0], TURN[1], knots, mults, 2, degree, w)


def is_cap_ring(edge, h):
    """a ring at one height off the axis, read from the vertices (netgen's edge.start crashes on an apex's degenerated edge)"""
    points = [v.p for v in edge.vertices]
    return all(abs(p.z - points[0].z) <= 1e-9 * h for p in points) and abs(points[0].x) + abs(points[0].y) > 1e-9 * h


def spline_body(kind, size, reversed_):
    """the body of revolution as an exact rational B-spline solid, sewn (the profile backwards where reversed_)"""
    from netgen import occ
    r1, r2, h = size
    if kind in ("cylinder", "cone"):
        profile, weights, knots, mults, degree = [(r1, 0.0), (r1 if kind == "cylinder" else r2, h)], [1, 1], [0, 1], [2, 2], 1
    elif kind == "sphere":
        profile = [(0, -r1), (r1, -r1), (r1, 0), (r1, r1), (0, r1)]
        weights, knots, mults, degree = [1, CORNER, 1, CORNER, 1], [0, 1, 2], [3, 2, 3], 2
    else:
        profile = [(r1 + r2 * cx, r2 * cy) for cx, cy in CIRCLE]
        weights, knots, mults, degree = CIRCLE_WEIGHTS, TURN[0], TURN[1], 2
    if reversed_:
        profile, weights = profile[::-1], weights[::-1]
    surface = revolved(profile, weights, knots, mults, degree)
    faces = [surface]
    if kind in ("cylinder", "cone"):
        faces += [occ.Face(occ.Wire([e])) for e in surface.edges if is_cap_ring(e, h)]
    solid = occ.Solid(occ.Sew(faces, 1e-7))
    # a profile backwards leaves the sewn shell inside out: reversed whole, the B-spline face keeps its surface (normal
    # inwards) and faces out by its orientation
    made = px3.FromOCC(solid)
    return made if made.mass > 0.0 else px3.FromOCC(solid.Reversed())


def spline_cell_body(kind, size, frame, reversed_):
    r1, r2, h = size
    name, turn = frame
    if name == "flip":
        made = spline_body(kind, (r2, r1, h) if kind == "cone" else size, reversed_).Rotated((0, 0, 0), (1, 0, 0), 180.0)
        return made.Translated((0, 0, h)) if kind in ("cylinder", "cone") else made
    made = spline_body(kind, size, reversed_)
    if name == "mirror":
        return made.Mirrored((0, 0, 0), (1, 0, 0))
    return made.Rotated((0, 0, 0), (0, 0, 1), turn) if turn else made


def seam(frame):
    """where a B-spline copy's seam lies round the axis, in degrees"""
    name, turn = frame
    return {"flip": 0.0, "mirror": 180.0}.get(name, turn) % 360.0


@st.composite
def drapes(draw):
    kind, size, cuts, cells, placement = draw(revolutions())
    splines = [draw(st.booleans()) for _ in cells]
    assume(any(splines) and not all(splines))
    # B-spline copies match through reversal, shift and scale: neighbours with their seams elsewhere stay apart (later)
    for k in range(len(cells)):
        for j in range(len(cuts)):
            n = k ^ (1 << j)
            assume(not (splines[k] and splines[n]) or seam(cells[k]) == seam(cells[n]))
    return kind, size, cuts, cells, splines, draw(st.booleans()), placement


def check_drape(spec):
    kind, size, cuts, cells, splines, reversed_, placement = spec
    r1, r2, h = size
    reach = 10.0 * (r1 + r2 + h)

    def make():
        pieces = []
        for k, (frame, spline) in enumerate(zip(cells, splines)):
            piece = spline_cell_body(kind, size, frame, reversed_) if spline else body(kind, size, frame)
            for j, cut in enumerate(cuts):
                piece = piece * side(cut, not (k >> j) & 1, reach)
            pieces.append(piece)
        return placed(px3.Unify(pieces), placement)

    volume, faces = volume_and_faces(kind, size)
    check_merged(built(make), volume, faces, spec)


DRAPED = [("sphere", SIZES["sphere"], [("through", 0.0)], [("same", 0.0), ("turn", 90.0)], [False, True], False, NOWHERE),
          ("cylinder", SIZES["cylinder"], [("through", 90.0)], [("same", 0.0), ("mirror", 0.0)], [True, False], True, TILTED),
          ("torus", SIZES["torus"], [("through", 0.0), ("across", 0.0)], [("same", 0.0), ("turn", 37.0), ("flip", 0.0), ("same", 0.0)],
           [False, True, True, False], False, TILTED)]
# B-spline cells from copies of one body, cut through and across: the one touching only B-spline cells stayed apart
DRAPED += [("cylinder", (1.0, 0.0, 1.0), [("through", 0.0), ("across", 0.5)], [("same", 0.0)] * 4, [False, True, True, True], False, NOWHERE),
           ("cylinder", (1.0, 0.0, 1.0), [("through", 0.0), ("across", 0.5)], [("same", 0.0)] * 4, [True, True, True, True], False, NOWHERE),
           ("cone", (10.0, 0.0, 20.0), [("through", 0.0)], [("same", 0.0), ("turn", 90.0)], [False, True], True, NOWHERE),
           ("cylinder", (1.0, 0.0, 1.0), [("through", 0.0)], [("same", 0.0), ("flip", 0.0)], [True, True], False, NOWHERE),
           ("cone", (10.0, 4.0, 20.0), [("through", 30.0)], [("flip", 0.0), ("same", 0.0)], [True, False], False, NOWHERE)]


@pytest.mark.fuzz
def test_analytic_and_bspline_cells_of_one_body_merge_back(fuzz_budget, occ_alone):
    from netgen import occ
    if not hasattr(occ, "BSplineSurface"):
        pytest.skip("this netgen has no occ.BSplineSurface to build the B-spline bodies with")
    fuzzlib.run(check_drape, drapes(), fuzz_budget, pinned=DRAPED)


def contact_parts(kind, size):
    """the two bodies as (kind, size, height): tori stacked on the axis, or a torus round a cylinder at a height"""
    if kind == "tori":
        big, a, b = size
        return [("torus", (big, a, 0.0), 0.0), ("torus", (big, b, 0.0), a + b)]
    big, r, h, at = size
    return [("cylinder", (big, 0.0, h), 0.0), ("torus", (big + r, r, 0.0), at)]


@st.composite
def contacts(draw):
    kind = draw(st.sampled_from(("tori", "ring")))
    big = draw(st.floats(1.0, 50.0))
    if kind == "tori":
        size = (big, draw(st.floats(0.1, 0.8)) * big, draw(st.floats(0.1, 0.8)) * big)
    else:
        h = draw(st.floats(1.0, 100.0))
        size = (big, draw(st.floats(0.05, 1.0)) * big, h, draw(st.floats(0.1, 0.9)) * h)
    cuts = [("through", draw(quarter_or_any()))]
    if draw(st.booleans()):
        value = draw(quarter_or_any())
        if abs(math.remainder(value - cuts[0][1], 180.0)) < 1.0:
            value += 45.0
        cuts.append(("through", value))
    cells = [[draw(frames()) for _ in range(2 ** len(cuts))] for _ in range(2)]
    assume(all(apart_or_on(cuts, each) for each in cells))
    direction = tuple(draw(st.floats(-1.0, 1.0)) for _ in range(3))
    placement = (direction[0], direction[1], direction[2] + 1e-3), draw(st.floats(0.0, 360.0)), tuple(draw(fuzzlib.coordinate(-100.0, 100.0)) for _ in range(3))
    return kind, size, cuts, cells, placement


def check_contact(spec):
    kind, size, cuts, cells, placement = spec
    parts = contact_parts(kind, size)
    reach = 10.0 * sum(size)

    def whole():
        return placed(px3.Unify([body(k, s, ("same", 0.0)).Translated((0, 0, z)) for k, s, z in parts]), placement)

    def make():
        pieces = []
        for (k, s, z), frames_of_cells in zip(parts, cells):
            for c, frame in enumerate(frames_of_cells):
                piece = body(k, s, frame).Translated((0, 0, z))
                for j, cut in enumerate(cuts):
                    piece = piece * side(cut, not (c >> j) & 1, reach)
                pieces.append(piece)
        return placed(px3.Unify(pieces), placement)

    volume = sum(volume_and_faces(k, s)[0] for k, s, _ in parts)
    reference = built(whole)
    if not (px.debug.CheckShape(reference)["valid"] and reference.mass == pytest.approx(volume, rel=REL)):
        assume(False)
    check_merged(built(make), volume, len(px3.MergeFaces(reference).faces), spec)


# the tori of the touching-tori fixture, and a torus round a cylinder, cut on frames of every kind
CONTACTS = [("tori", (24.0, 8.0, 8.0), [("through", 0.0)], [[("same", 0.0)] * 2, [("same", 0.0), ("turn", 90.0)]], NOWHERE),
            ("ring", (10.0, 3.0, 20.0, 10.0), [("through", 90.0), ("through", 0.0)],
             [[("same", 0.0)] * 4, [("mirror", 0.0), ("same", 0.0), ("flip", 0.0), ("turn", 37.0)]], TILTED)]


@pytest.mark.fuzz
def test_bodies_touching_along_a_circle_merge_as_the_whole_bodies_do(fuzz_budget, occ_alone):
    fuzzlib.run(check_contact, contacts(), fuzz_budget, pinned=CONTACTS)
