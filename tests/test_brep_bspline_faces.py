# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""B-spline faces met by rays, edges and points, by the box search on each knot-span patch, steps
1 and 2): analytic shapes stored as B-splines, every answer against the exact surface they hold"""
import math
from pathlib import Path

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
M = px._planex
DATA = Path(__file__).parent / "data" / "analytic_bspline"
EXACT = 1e-12


def read(name):
    shape = occ.OCCGeometry(str(DATA / f"{name}.brep")).shape
    (*_, problems), told = M._Shape3dOf(shape, [0.0, 0.5, 1.0])
    assert problems == []
    return shape, [f for f, kind in enumerate(told["face_maps"]) if kind == "B-spline"]


def on_ray(origin, direction, t):
    return tuple(o + d * t for o, d in zip(origin, direction))


# the ball of radius 10 about the origin, its upper half (z >= 0, seam at y = 0, x > 0) a B-spline face
BALL = 10.0
RAYS = [((-30, 0.3, 0.2), (1, 0, 0)), ((0.1, -30, 0.2), (0, 1, 0)), ((-20, -15, 25), (0.6, 0.4, -0.7)),
        ((3, 2, 30), (0, 0, -1)), ((30, 0.5, 4), (-1, 0, 0)),
        # through the face's seam (y = 0, x > 0) and its inner knot lines (the meridians at 120 and 240 degrees): each
        # crossing found by two patches, kept once
        ((3, 0, 30), (0, 0, -1)), ((-2, 2 * math.sqrt(3), 30), (0, 0, -1)), ((-2, -2 * math.sqrt(3), 30), (0, 0, -1))]


def ball_crossings(origin, direction):
    d = math.sqrt(sum(c * c for c in direction))
    direction = [c / d for c in direction]
    b = sum(o * c for o, c in zip(origin, direction))
    c = sum(o * o for o in origin) - BALL * BALL
    if b * b - c <= 0.0:
        return []
    root = math.sqrt(b * b - c)
    return [(t / d, on_ray(origin, direction, t)) for t in (-b - root, -b + root)]


@pytest.mark.parametrize("origin, direction", RAYS)
def test_rays_cross_the_half_ball_stored_as_a_bspline_where_the_sphere_is_crossed(origin, direction):
    shape, (face,) = read("ball_half_as_bspline")
    hits = M._FaceRayHits(shape, face, origin, direction, 80.0)
    expected = [t for t, p in ball_crossings(origin, direction) if p[2] > 0.0]
    assert [where for _, where, _ in hits] == ["inside"] * len(expected)
    assert not any(grazing for *_, grazing in hits)
    size = math.sqrt(sum(c * c for c in direction))
    for (t, *_), te in zip(sorted(hits), expected):
        assert abs(t - te) * size <= EXACT * BALL


def test_points_in_and_out_of_the_half_ball_stored_as_a_bspline():
    shape, _ = read("ball_half_as_bspline")
    points = [(0, 0, 0), (1, 2, 3), (3, -4, 2), (20, 0, 0), (0, 9.99, 0.1), (6, 0.001, 7.9), (6, 0.001, 8.1), (-7, -7, 1), (2, 3, 11),
              (2, 3, -9.5)]
    expected = ["inside" if sum(c * c for c in p) < BALL * BALL else "outside" for p in points]
    assert M._LocatePoints(shape, points)["ours"] == expected


def box_crossings(lo, hi, crossings):
    corners = [(x, y, z) for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]
    out = []
    for a in corners:
        for b in corners:
            if a < b and sum(p != q for p, q in zip(a, b)) == 1:
                out += [p for t, p in crossings(a, tuple(q - p for p, q in zip(a, b))) if 0.0 < t < 1.0]
    return out


# the last box's edge along y = 0, z = 6 meets the sphere at x = -8 and 8 on joints of its stretches (t = 2/16, 10/16), the
# latter on the face's seam: each found from two stretches (and two patches), kept once
@pytest.mark.parametrize("lo, hi", [((-3, -4, -5), (4, 15, 6)), ((5, -2, 3), (12, 0, 4)), ((-12, -1, 0.5), (12, 1, 9)), ((-12, 0, 6), (20, 1, 9))])
def test_box_edges_pierce_the_half_ball_stored_as_a_bspline_at_the_sphere_s_points(lo, hi):
    shape, (face,) = read("ball_half_as_bspline")
    found = sorted(p for _, f, _, p in M._BSplinePierces(occ.Box(occ.Pnt(*lo), occ.Pnt(*hi)), shape) if f == face)
    expected = sorted(p for p in box_crossings(lo, hi, ball_crossings) if p[2] > 0.0)
    assert len(found) == len(expected) > 0
    assert all(min(math.dist(p, q) for q in expected) <= EXACT * BALL for p in found)
    assert all(min(math.dist(p, q) for p in found) <= EXACT * BALL for q in expected)


# the B-spline face's seam (y = 0, x > 0): just either side of it a point is found on the face, its (u, v) back on it
@pytest.mark.parametrize("angle", [1e-9, -1e-9, 1e-14, -1e-14, 0.0])
def test_a_point_by_the_seam_of_the_half_ball_s_bspline_face_is_found_on_it(angle):
    shape, (face,) = read("ball_half_as_bspline")
    lift = 0.5
    p = (BALL * math.cos(angle) * math.cos(lift), BALL * math.sin(angle) * math.cos(lift), BALL * math.sin(lift))
    found = M._FaceQueries(shape, face, [], [p])
    assert found["where"] == ["inside"]
    (back,) = M._FaceQueries(shape, face, found["uvs"], [])["points"]
    assert math.dist(back, p) <= EXACT * BALL


# the cylinder of radius 5 about the z axis from z = 0 to 10, its half x >= 0 two B-spline faces, its caps there planes
# stored as B-splines
RADIUS, HEIGHT = 5.0, 10.0


def cylinder_crossings(origin, direction):
    a = direction[0] ** 2 + direction[1] ** 2
    b = origin[0] * direction[0] + origin[1] * direction[1]
    c = origin[0] ** 2 + origin[1] ** 2 - RADIUS * RADIUS
    out = []
    if a > 0.0 and b * b - a * c > 0.0:
        root = math.sqrt(b * b - a * c)
        out += [((-b + s * root) / a, "side") for s in (-1, 1)]
    for z in (0.0, HEIGHT):
        if direction[2] != 0.0:
            out.append(((z - origin[2]) / direction[2], "cap"))
    return [(t, on_ray(origin, direction, t), kind) for t, kind in out]


def on_bspline_half(p):
    return p[0] > 0.0 and -EXACT < p[2] < HEIGHT + EXACT and p[0] ** 2 + p[1] ** 2 < RADIUS ** 2 + EXACT


@pytest.mark.parametrize("origin, direction", [((-20, 0.3, 2.5), (1, 0, 0)), ((0.2, -20, 7.5), (0, 1, 0)), ((2, 1, 20), (0.1, 0.05, -1)),
                                               ((-10, -8, 3), (1, 0.9, 0.2))])
def test_rays_cross_the_half_cylinder_stored_as_bsplines_where_the_cylinder_is_crossed(origin, direction):
    shape, faces = read("cylinder_half_as_bspline")
    hits = sorted(t for f in faces for t, where, grazing in M._FaceRayHits(shape, f, origin, direction, 80.0) if not grazing and where != "outside")
    expected = sorted(t for t, p, kind in cylinder_crossings(origin, direction) if 0.0 < t < 80.0 and on_bspline_half(p))
    assert len(hits) == len(expected) > 0
    size = math.sqrt(sum(c * c for c in direction))
    for t, te in zip(hits, expected):
        assert abs(t - te) * size <= EXACT * HEIGHT


def test_points_in_and_out_of_the_half_cylinder_stored_as_bsplines():
    shape, _ = read("cylinder_half_as_bspline")
    points = [(1, 2, 3), (4.9, 0.5, 5), (5.1, 0.5, 5), (3, 3, 9.9), (3, 3, 10.1), (-4, 1, 2), (2, -4.5, 0.2), (2, -4.5, -0.2)]
    expected = ["inside" if p[0] ** 2 + p[1] ** 2 < RADIUS ** 2 and 0.0 < p[2] < HEIGHT else "outside" for p in points]
    assert M._LocatePoints(shape, points)["ours"] == expected


@pytest.mark.parametrize("lo, hi", [((-3, -4, -5), (4, 15, 6)), ((1, -6, 2), (7, 6, 12))])
def test_box_edges_pierce_the_half_cylinder_s_bspline_side_at_the_cylinder_s_points(lo, hi):
    shape, faces = read("cylinder_half_as_bspline")
    sides = [f for f in faces if M._FaceQueries(shape, f, [], [])["box"][3] > 15.0]
    found = sorted(p for _, f, _, p in M._BSplinePierces(occ.Box(occ.Pnt(*lo), occ.Pnt(*hi)), shape) if f in sides)
    expected = sorted(p for p in box_crossings(lo, hi, lambda a, d: [(t, p) for t, p, kind in cylinder_crossings(a, d) if kind == "side"])
                      if p[0] > 0.0 and 0.0 <= p[2] <= HEIGHT)
    assert len(found) == len(expected) > 0
    assert all(min(math.dist(p, q) for q in expected) <= EXACT * HEIGHT for p in found)
    assert all(min(math.dist(p, q) for p in found) <= EXACT * HEIGHT for q in expected)


# the two B-spline quarters of the side meet at y = 0: just either side of it a point is on the face that holds it; the
# other's surface ends at that border, its nearest point there
@pytest.mark.parametrize("angle", [1e-6, -1e-6])
def test_a_point_by_the_border_of_the_half_cylinder_s_bspline_faces_is_found_on_the_face_that_holds_it(angle):
    shape, faces = read("cylinder_half_as_bspline")
    sides = [f for f in faces if M._FaceQueries(shape, f, [], [])["box"][3] > 15.0]
    p = (RADIUS * math.cos(angle), RADIUS * math.sin(angle), 4.0)
    wheres = []
    for f in sides:
        found = M._FaceQueries(shape, f, [], [p])
        if found["where"] == ["inside"]:
            (back,) = M._FaceQueries(shape, f, found["uvs"], [])["points"]
            assert math.dist(back, p) <= EXACT * HEIGHT
        wheres.append(found["where"][0])
    assert wheres.count("inside") == 1 and len(wheres) == 2


# the files' solids (the half of each a B-spline) against a box and a half-space's box: the three own Booleans valid and
# their volumes those of the analytic twin's to 1e-9 step 3)
TWINS = {"ball_half_as_bspline": lambda: occ.Sphere(occ.Pnt(0, 0, 0), BALL),
         "cylinder_half_as_bspline": lambda: occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=RADIUS, h=HEIGHT),
         "torus_half_as_bspline": lambda: occ.Face(occ.Wire([occ.Circle(occ.Pnt(20, 0, 0), occ.Y, 5)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)}
CUTS = [("ball_half_as_bspline", (-3, -4, -5), (4, 15, 6)), ("ball_half_as_bspline", (-20, -20, 3), (20, 20, 20)),
        ("ball_half_as_bspline", (2, -20, -20), (20, 20, 20)), ("ball_half_as_bspline", (-20, 1, -20), (20, 20, 20)),
        ("cylinder_half_as_bspline", (-3.5, -4, 2), (4, 15, 6)), ("cylinder_half_as_bspline", (-20, -20, 3), (20, 20, 20)),
        ("cylinder_half_as_bspline", (2, -20, -20), (20, 20, 20)), ("cylinder_half_as_bspline", (-20, 1, -20), (20, 20, 20)),
        ("torus_half_as_bspline", (-30, -30, 2), (30, 30, 30)), ("torus_half_as_bspline", (12, -8, -3), (30, 8, 4)),
        # long cuts across the B-spline face's inner knot lines (their ends' derivatives from the piece's own patch)
        ("torus_half_as_bspline", (10, -30, -30), (30, 30, 30)), ("torus_half_as_bspline", (-30, 10, -30), (30, 30, 30)),
        ("ball_half_as_bspline", (-20, -20, -20), (-1, 20, 20)), ("ball_half_as_bspline", (-20, -20, -20), (-2, 20, 20)),
        ("ball_half_as_bspline", (-20, -20, -20), (-3, 20, 20)),
        # the box's vertical edge lies on the cylinder's analytic half, its two faces into the cylinder: a contact line,
        # left out of the cuts
        ("cylinder_half_as_bspline", (-3, -4, 2), (4, 15, 6))]


@pytest.mark.parametrize("name, lo, hi", CUTS)
def test_a_solid_half_of_bsplines_cut_by_a_box_has_its_analytic_twin_s_volumes(name, lo, hi):
    shape, _ = read(name)
    box = occ.Box(occ.Pnt(*lo), occ.Pnt(*hi))
    for op in "+*-":
        ours, twin = M._Boolean3d(shape, box, op)["ours"], M._Boolean3d(TWINS[name](), box, op)["ours"]
        assert ours["refused"] is None and twin["refused"] is None, (op, ours["refused"], twin["refused"])
        assert ours["problems"] == [], (op, ours["problems"])
        assert sum(ours["volumes"]) == pytest.approx(sum(twin["volumes"]), rel=1e-9), op


def bspline_surface_record(path):
    """the first rational B-spline surface of a .brep file: its header, poles with weights and knots with multiplicities"""
    text = open(path).read()
    words = text[text.index("\nSurfaces "):].split()
    k = next(i for i in range(len(words) - 11) if words[i] == "9" and words[i + 1] == "1" and words[i + 2] == "1")
    nu, nv, ku, kv = map(int, words[k + 7:k + 11])
    return words[k:k + 11 + 4 * nu * nv + 2 * (ku + kv)]


def test_the_torus_half_s_bspline_face_round_trips_with_its_surface_kept(tmp_path):
    shape, (face,) = read("torus_half_as_bspline")
    out, told = M._RoundTrip(shape, [0.0, 0.2, 0.5, 0.7, 1.0])
    assert told["exported"]["valid"]
    # the outline is written on the edge's own parameter: OCC's integral of either body is off the closed form by about 1e-10
    assert told["exported"]["volume"] == pytest.approx(told["original"]["volume"], rel=2e-10)
    path = tmp_path / "torus_half_exported.brep"
    out.WriteBrep(str(path))
    assert bspline_surface_record(path) == bspline_surface_record(DATA / "torus_half_as_bspline.brep")
    (*_, problems), again = M._Shape3dOf(out, [0.0, 0.5, 1.0])
    assert problems == []
    back = again["face_maps"].index("B-spline")
    assert M._Integrals(out)["faces"][back][0] == pytest.approx(M._Integrals(shape)["faces"][face][0], rel=EXACT)


# unit (c): a B-spline face moved along its normal is the offset kind (S + d n in the base's own (U, V)); its points,
# normals and area against the closed forms of the moved analytic surface, exported as OCC's Geom_OffsetSurface (evaluated
# at the same (U, V)) and read back
FRACTIONS = [(a / 4 + 0.05, b / 4 + 0.1) for a in range(4) for b in range(4)]
TORUS_R, TORUS_TUBE = 20.0, 5.0
# the B-spline torus's area integral is itself good to 2e-11 (its unmoved face: 1973.9208801782027 of 2 pi^2 R r)
TORUS_AREA = 1e-10


def bspline_faces(name):
    shape, faces = read(name)
    return shape, [shape.faces[f] for f in faces]


def cylinder_sides():
    shape, faces = read("cylinder_half_as_bspline")
    return [shape.faces[f] for f in faces if M._FaceQueries(shape, f, [], [])["box"][3] > 15.0]


def axis_foot(p):
    return (0.0, 0.0, p[2])


def ring_point(p):
    rho = math.hypot(p[0], p[1])
    return (TORUS_R * p[0] / rho, TORUS_R * p[1] / rho, 0.0)


def moved_side(moved, centre_of, radius, size):
    """the moved points at radius + distance s from their centre, the normals along the way out of it times s (+-1, one
    for the face), OCC's offset surface at the same (U, V) on them; returns s"""
    assert moved["refused"] is None and moved["problems"] == []
    sides = set()
    for p, n, o in zip(moved["points"], moved["normals"], moved["occ_points"]):
        e = [a - c for a, c in zip(p, centre_of(p))]
        length = math.sqrt(sum(x * x for x in e))
        s = sum(a * x / length for a, x in zip(n, e))
        assert abs(abs(s) - 1.0) <= EXACT
        assert abs(length - (radius + moved["distance"] * s)) <= EXACT * size
        assert math.dist(p, o) <= EXACT * size
        sides.add(round(s))
    assert len(sides) == 1
    assert moved["occ_kind"] == "Geom_OffsetSurface"
    return sides.pop()


def read_back(moved, size):
    """the exported face read back: the offset kind again, its points at the same (U, V) on ours"""
    assert moved["export_refused"] is None and moved["back_distance"] == moved["distance"]
    assert all(math.dist(p, b) <= EXACT * size for p, b in zip(moved["points"], moved["back_points"]))


@pytest.mark.parametrize("d", [0.5, -0.5, 2.0, -3.0])
def test_the_half_cylinder_s_bspline_sides_moved_lie_on_the_cylinder_of_radius_r_plus_d(d):
    for face in cylinder_sides():
        moved = M._OffsetFace(face, d, FRACTIONS)
        s = moved_side(moved, axis_foot, RADIUS, RADIUS + abs(d))
        read_back(moved, RADIUS + abs(d))
        area = math.pi / 2.0 * (RADIUS + moved["distance"] * s) * HEIGHT
        assert abs(moved["area"] - area) <= EXACT * area
        assert abs(moved["back_area"] - area) <= EXACT * area


@pytest.mark.parametrize("d", [0.5, -0.5, 4.0, 10.0])
def test_the_half_torus_s_bspline_face_moved_lies_on_the_torus_of_tube_r_plus_d(d):
    _, (face,) = bspline_faces("torus_half_as_bspline")
    moved = M._OffsetFace(face, d, FRACTIONS)
    s = moved_side(moved, ring_point, TORUS_TUBE, TORUS_R + TORUS_TUBE + abs(d))
    area = 2.0 * math.pi ** 2 * TORUS_R * (TORUS_TUBE + moved["distance"] * s)
    assert abs(moved["area"] - area) <= TORUS_AREA * area


# the torus's moved face exported as an offset of its periodic B-spline base and read back as the offset kind
def test_the_half_torus_s_moved_face_reads_back_as_the_offset_kind():
    _, (face,) = bspline_faces("torus_half_as_bspline")
    read_back(M._OffsetFace(face, 0.5, FRACTIONS), TORUS_R + TORUS_TUBE)


def growing(face, centre_of):
    """+1 where a positive d moves the face away from its centre (grows its radius or tube), else -1"""
    moved = M._OffsetFace(face, 0.5, FRACTIONS[:1])
    p, n = moved["points"][0], moved["normals"][0]
    return 1 if moved["distance"] * sum(a * (x - c) for a, x, c in zip(n, p, centre_of(p))) > 0.0 else -1


def number_text(d):
    """as the kernel writes a number: the shortest digits that read back, no trailing .0"""
    text = repr(d)
    return text[:-2] if text.endswith(".0") else text


# beyond the radius by 0.01: at the radius exactly a factor is 0 on a whole line, which the proof cannot settle either
# way; 0.5 inside it is proven free (within 0.01 the ranges' boxes run out of budget: refused as not settled)
@pytest.mark.parametrize("name, beyond", [("torus_half_as_bspline", -(TORUS_TUBE + 0.01)), ("torus_half_as_bspline", TORUS_R - TORUS_TUBE + 0.01),
                                          ("cylinder_half_as_bspline", -(RADIUS + 0.01))])
def test_a_move_past_the_curvature_radius_on_the_concave_side_is_refused_naming_the_face_and_the_distance(name, beyond):
    _, faces = bspline_faces(name)
    is_cylinder = name.startswith("cylinder")
    face = cylinder_sides()[0] if is_cylinder else faces[0]
    d = beyond * growing(face, axis_foot if is_cylinder else ring_point)
    refused = M._OffsetFace(face, d, [])["refused"]
    assert refused is not None and f"face 0 moved by {number_text(d)}: " in refused and "(a cusp)" in refused
    inside = d * (abs(beyond) - 0.51) / abs(beyond)
    assert M._OffsetFace(face, inside, FRACTIONS[:1])["refused"] is None


# a pole row (the half ball's top): the normal beside it from the poles over the distance from the row
@pytest.mark.parametrize("d", [0.5, -0.5])
def test_the_half_ball_s_bspline_face_moved_lies_on_the_ball_of_radius_r_plus_d(d):
    _, (face,) = bspline_faces("ball_half_as_bspline")
    moved = M._OffsetFace(face, d, FRACTIONS)
    assert moved["refused"] is None
    radius = BALL + d * growing(face, lambda p: (0.0, 0.0, 0.0))
    assert all(abs(math.dist(p, (0.0, 0.0, 0.0)) - radius) <= EXACT * radius for p in moved["points"])
    read_back(moved, radius)


def test_the_half_ball_s_bspline_face_moved_onto_its_centre_is_refused():
    _, (face,) = bspline_faces("ball_half_as_bspline")
    assert M._OffsetFace(face, -BALL * growing(face, lambda p: (0.0, 0.0, 0.0)), [])["refused"] is not None


def sheet():
    """z = x^2 / 2 over 0 <= x, y <= 4, interpolated: its curvature radius about 1 at x = 0, above 11 from x = 2 on"""
    np = pytest.importorskip("numpy")
    x, y = np.linspace(0, 4, 9), np.linspace(0, 4, 3)
    return occ.SplineSurfaceInterpolation(np.array([[(a, b, 0.5 * a * a) for b in y] for a in x]))


def test_a_trimmed_face_whose_surface_has_a_cusp_outside_it_is_moved():
    whole = sheet()
    part = (whole * occ.Box(occ.Pnt(2, -1, -1), occ.Pnt(5, 5, 10))).faces[0]
    refusals = [M._OffsetFace(whole, d, [])["refused"] for d in (2.0, -2.0)]
    assert sum(r is not None and "(a cusp)" in r for r in refusals) == 1 and refusals.count(None) == 1
    for d in (2.0, -2.0):
        moved = M._OffsetFace(part, d, FRACTIONS)
        assert moved["refused"] is None and moved["export_refused"] is None and moved["problems"] == []
        assert max(math.dist(p, o) for p, o in zip(moved["points"], moved["occ_points"])) <= EXACT * 10.0


# B-spline faces cut against B-spline faces step 6): the files' solids against each other moved,
# their three Booleans' volumes those of the analytic twins' (the B-spline halves meet each other)
TWIN_PAIRS = [("ball_half_as_bspline", "cylinder_half_as_bspline", lambda s: s.Move((6, 0.5, 2))),
              ("ball_half_as_bspline", "ball_half_as_bspline", lambda s: s.Move((3, 2, 4))),
              ("cylinder_half_as_bspline", "cylinder_half_as_bspline", lambda s: s.Rotate(occ.Axis((0, 0, 5), occ.X), 90).Move((1.5, 0, 0)))]


@pytest.mark.parametrize("a, b, move", TWIN_PAIRS)
def test_two_solids_of_bspline_halves_cut_each_other_as_their_analytic_twins(a, b, move):
    sa, sb = read(a)[0], move(read(b)[0])
    for op in "+*-":
        ours, twin = M._Boolean3d(sa, sb, op)["ours"], M._Boolean3d(TWINS[a](), move(TWINS[b]()), op)["ours"]
        assert ours["refused"] is None and twin["refused"] is None, (op, ours["refused"], twin["refused"])
        assert ours["problems"] == [], (op, ours["problems"])
        assert sum(ours["volumes"]) == pytest.approx(sum(twin["volumes"]), rel=1e-9), op


# the file is the whole ball, its lower half a sphere face: each ball's sphere half meets the other's B-spline half on one
# sphere, a contact of a B-spline face with another face, refused by name (the sphere's seam meridian ending tangent on
# the B-spline half's border refuses first, at its pierce)
def test_the_half_ball_against_its_identical_copy_is_refused_by_name():
    for op in "+*-":
        ours = M._Boolean3d(read("ball_half_as_bspline")[0], read("ball_half_as_bspline")[0], op)["ours"]
        # since the touch root for B-spline faces the tangent edges pass and the cut of the two
        # coincident faces refuses (identical B-spline faces coincident by knowing are not built)
        assert ours["refused"] is not None and ("is not built yet" in ours["refused"] or "is not clean" in ours["refused"]), (op, ours["refused"])


def parabola_pad(height, move):
    """the region under y = x (4 - x), 0 <= x <= 4 (the quadratic Bezier (0, 0), (2, 8), (4, 0)), extruded by height"""
    arc = occ.BezierCurve([occ.Pnt(0, 0, 0), occ.Pnt(2, 8, 0), occ.Pnt(4, 0, 0)])
    face = occ.Face(occ.Wire([arc, occ.Segment(occ.Pnt(4, 0, 0), occ.Pnt(0, 0, 0))]))
    return face.Extrude(occ.Vec(0, 0, height)).Move(move)


def parabola_area(a):
    """the integral of x (4 - x) from a to 4"""
    return (2 * 16 - 64 / 3) - (2 * a * a - a ** 3 / 3)


# two such pads, the second moved by (dx, 0, dz): their arcs cross at x = 2 + dx / 2 on a ruling; the intersection is
# (h - dz) times twice the area from there to 4
@pytest.mark.parametrize("dx, dz", [(1.0, 0.5), (0.5, 1.25)])
def test_two_extruded_parabolas_intersect_in_the_hand_volume(dx, dz):
    height = 3.0
    a, b = parabola_pad(height, (0, 0, 0)), parabola_pad(height, (dx, 0, dz))
    assert M._Shape3dOf(a, [0.5])[1]["face_maps"].count("B-spline") == 1
    ours = M._Boolean3d(a, b, "*")["ours"]
    assert ours["refused"] is None and ours["problems"] == [], (ours["refused"], ours["problems"])
    assert sum(ours["volumes"]) == pytest.approx((height - dz) * 2 * parabola_area(2 + dx / 2), rel=EXACT)


# moved along its rulings only, the two arcs' faces lie on one another over 2 of their 3 height (two definitions of one
# surface, their pictures a motion apart): on one surface by the sample check, imprinted with each
# other's outline; the hand volumes (the parabola's area 32 / 3 times the heights)
@pytest.mark.parametrize("op, height", [("+", 4.0), ("*", 2.0), ("-", 1.0)])
def test_an_extruded_parabola_moved_along_its_rulings_meets_its_copy_on_one_surface(op, height):
    ours = M._Boolean3d(parabola_pad(3.0, (0, 0, 0)), parabola_pad(3.0, (0, 0, 1.0)), op)["ours"]
    assert ours["refused"] is None and ours["problems"] == [], (ours["refused"], ours.get("problems"))
    assert sum(ours["volumes"]) == pytest.approx(height * 32.0 / 3.0, rel=EXACT)


# a box resting on the pad's crest y = 4 over part of its height: the box face touches the B-spline face along the crest's
# ruling without crossing it (a touch, left uncut): two solids sharing nothing, the hand volumes (the pad 3 x 32 / 3, the
# box 6 x 2 x 2)
def test_a_box_resting_on_an_extruded_parabolas_crest_touches_it_along_a_line():
    pad, box = parabola_pad(3.0, (0, 0, 0)), occ.Box(occ.Pnt(-1, 4, 0.5), occ.Pnt(5, 6, 2.5))
    for op, volumes in (("+", [32.0, 24.0]), ("*", []), ("-", [32.0])):
        ours = M._Boolean3d(pad, box, op)["ours"]
        assert ours["refused"] is None and ours["problems"] == [], (op, ours["refused"], ours.get("problems"))
        assert sorted(ours["volumes"]) == pytest.approx(sorted(volumes), rel=EXACT), op


GEAR = Path(__file__).parent.parent / "docs" / "cad" / "assemblies" / "gear.step"


def gear_moved(case):
    gear = occ.OCCGeometry(str(GEAR)).shape
    lo, hi = gear.bounding_box
    s = max(hi.x - lo.x, hi.y - lo.y, hi.z - lo.z)
    c = occ.Pnt((lo.x + hi.x) / 2, (lo.y + hi.y) / 2, (lo.z + hi.z) / 2)
    if case == "askew":
        return gear, gear.Move((0.013 * s, 0.007 * s, 0.004 * s))
    return gear, gear.Rotate(occ.Axis(c, occ.X), 30).Move((0.011 * s, 0.017 * s, 0.005 * s))


# the docs gear (36 B-spline faces) against its copy moved askew (united), and turned 30 degrees about x and moved
# (intersected; the other operations take the same cut): right by place
# against OCC's Boolean or refused by name, never wrong. Every vertex of OCC's result lies within 1e-6 of one of ours, or (a
# closed edge's start, placed by OCC's own seam) on our boundary; our volume as OCC's adaptive integration of our result.
# OCC's own volume of its result is no reference: its integrations of the gear's B-spline faces differ by percents
@pytest.mark.skipif(not GEAR.exists(), reason="the docs gear is not here")
@pytest.mark.parametrize("case, op", [("askew", "+"), ("turned", "*")])
def test_the_gear_against_its_moved_copy_is_right_by_place_or_refused_by_name(case, op):
    from planex import px3
    a, b = gear_moved(case)
    sa, sb = M._SolidOf(px3.FromOCC(a)), M._SolidOf(px3.FromOCC(b))
    s = M._OwnBoolean(sa, sb, op)
    if isinstance(s, str):
        assert "is not built yet" in s, (op, s)
        return
    out = M._SolidOut(s, [0.0])
    assert out["problems"] == [], (op, out["problems"])
    shape = M._SolidOcc(s)
    volume = sum(out["volumes"])
    assert volume == pytest.approx(sum(M._Integrals(shape)["occ_volumes"]), rel=1e-9), op
    ours = out["shape"][0]
    theirs = a + b if op == "+" else a * b
    lone = []
    for v in theirs.vertices:
        p = (v.p.x, v.p.y, v.p.z)
        if all(math.dist(p, q) > 1e-6 for q in ours) and p not in lone:
            lone.append(p)
    if lone:
        assert M._LocatePoints(shape, lone)["ours"] == ["boundary"] * len(lone), (op, lone)


# an S sheet z about 0.3 (y^3 - y) across a nearly flat one: three cuts along x, the flat sheet's border ending the middle one first, last or with
# the others; each cut whichever sheet comes first
@pytest.mark.parametrize("tilt", [0.0, 0.005])
@pytest.mark.parametrize("border", [lambda u: 0.8, lambda u: 0.25 * u * u - 0.2, lambda u: 0.25 * (u - 0.3) ** 2 - 0.2, lambda u: 0.8 - 0.25 * u * u],
                         ids=["straight", "notched", "notched off the middle", "tongue"])
def test_three_cuts_of_two_sheets_ending_at_one_border(border, tilt):
    np, occ = pytest.importorskip("numpy"), pytest.importorskip("netgen.occ")
    xs, ys = np.linspace(-3, 3, 4), (-6.0, -2.0, 2.0, 6.0)
    wavy = occ.SplineSurfaceInterpolation(np.array([[(x, y, z) for y, z in zip(ys, (-1.0, -0.01, 0.01, 1.0))] for x in xs]))
    vs, us = np.linspace(0, 1, 4), np.linspace(-1.9, 1.9, 4)
    flat = occ.SplineSurfaceInterpolation(np.array([[(-0.9 + v * (border(u) + 0.9), u, tilt * v) for v in vs] for u in us]))
    found = []
    for a, b in ((wavy, flat), (flat, wavy)):
        r = M._SsiIntersection(a, b)
        assert r["refused"] is None
        lines = np.array([next(v for v in e if isinstance(v, (list, tuple)) and len(v) == 11) for e in r["edges"]])
        cuts = [np.vstack(own) for own in (lines[lines[:, 0, 1] < -0.5], lines[abs(lines[:, 0, 1]) < 0.5], lines[lines[:, 0, 1] > 0.5])]
        ends = [(c[c[:, 0].argmin()], c[c[:, 0].argmax()]) for c in cuts]
        # from the flat sheet's straight border to the other one (drawn through four points) or out at its side
        for start, end in ends:
            assert start[0] == pytest.approx(-0.9, abs=1e-6)
            assert end[0] == pytest.approx(border(end[1]), abs=2e-2) or abs(end[1]) == pytest.approx(1.9, abs=1e-6)
        found.append(ends)
    assert np.allclose(found[0], found[1], atol=1e-7)
