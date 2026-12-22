# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""the own Booleans where a cut runs along a B-spline face's own lines: planes through a revolved spline part's axis (between its lines, on its
knot lines, on its seam, through its poles), square to it at the profile's points; sheets that end across a cut, in both orders; cuts through a
general fillet face"""
import math
import warnings

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401

M = px._planex
OWN = M._px3own
O, X, Z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
REL = 1e-12


def mass(s):
    return OWN._Part(s, "").mass


def turned_about_z(points, *edges):
    return M._RevolvedSolid(px.Face([px.Spline(points), *edges]), O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0)


def ring():
    return turned_about_z([(1, 0), (2.5, 0.5), (3, 1), (2.2, 1.6), (1, 2)], px.Line((1, 2), (1, 0)))


def dome(points=((0, 0), (2, 1), (0, 2))):
    return turned_about_z(list(points), px.Line(points[-1], points[0]))


TALL = ((0, 0), (1.5, 0.4), (2, 1), (1.2, 1.9), (0, 2.4))
HALF = M._BoxSolid((0.0, -10.0, -10.0), Z, X, 20.0, 20.0, 20.0)


def parts(s, tool):
    """what is left and what is common, both sound, together the whole, without a warning of a cut left out"""
    out = []
    for op in "-*":
        r = M._SolidBoolean(s, tool, op)
        assert r["refused"] is None, (op, r["refused"])
        assert M._SolidOut(r["result"])["problems"] == [], op
        out.append(mass(r["result"]))
    assert sum(out) == pytest.approx(mass(s), rel=REL)
    return out


@pytest.mark.parametrize("angle", [0, 20, 37, 45, 50, 90, 135, 180, 270])
@pytest.mark.parametrize("body", [ring, dome, lambda: dome(TALL)], ids=["ring", "dome", "tall dome"])
def test_a_revolved_spline_part_halved_through_its_axis(body, angle):
    s = body()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a, b = parts(s, M._SolidTurned(HALF, O, Z, angle))
    assert a == pytest.approx(b, rel=REL)


@pytest.mark.parametrize("z", [0.5, 0.7, 1.0, 1.6])
def test_a_revolved_spline_ring_cut_square_to_its_axis_at_and_beside_its_points(z):
    parts(ring(), M._BoxSolid((-10.0, -10.0, z), Z, X, 20.0, 20.0, 20.0))


def test_a_coaxial_cylinder_through_a_point_of_the_profile():
    parts(ring(), M._CylinderSolid((0.0, 0.0, -5.0), Z, X, 2.5, 20.0))


def test_a_half_ring_halved_again_and_a_tool_beside_the_face():
    half = M._SolidBoolean(ring(), HALF, "-")["result"]
    a, b = parts(half, M._SolidTurned(HALF, O, Z, 90))
    assert a == pytest.approx(b, rel=REL)
    # the line at 60 degrees lies on the surface but off the 17 degree wedge
    wedge = M._SolidBoolean(M._SolidBoolean(ring(), M._SolidTurned(HALF, O, Z, 20), "-")["result"], M._SolidTurned(HALF, O, Z, 217), "-")["result"]
    assert mass(wedge) == pytest.approx(mass(ring()) * 17 / 360, rel=REL)
    parts(wedge, M._SolidTurned(M._BoxSolid((0.0, 0.5, 0.0), Z, X, 5.0, 3.0, 2.0), O, Z, 60))


@pytest.mark.parametrize("lean", [20, 45, 70])
@pytest.mark.parametrize("angle", [0, 33])
def test_a_slanted_plane_through_a_dome_s_top(lean, angle):
    top = (0.0, 0.0, 2.0)
    tool = M._SolidTurned(M._SolidTurned(M._SolidMoved(HALF, top), top, (0.0, 1.0, 0.0), lean), O, Z, angle)
    a, b = parts(dome(), tool)
    assert 0.0 < a < b


def test_a_spline_outline_cut_at_its_own_points():
    points = [(0, 2), (3, 3), (6, 1.5), (9, 2.5)]
    plate = M._ExtrudedSolid(px.Face([px.Line((0, 0), (9, 0)), px.Line((9, 0), (9, 2.5)), px.Spline(points[::-1]), px.Line((0, 2), (0, 0))]), O, Z, X, 1.0)
    for x in (1.0, 3.0, 4.37, 6.0):
        parts(plate, M._SolidMoved(HALF, (x, 0.0, 0.0)))


def rounded_half_cylinder():
    half = (px.Face([px.Circle((0, 0), 3)]) - px.Move((-4, -4)).Rectangle(8, 4).Face()).faces[0].Copy()
    block = M._SolidMoved(M._ExtrudedSolid(px.Move((0, 0)).Rectangle(20, 20).Face(), O, Z, X, 10), (-10, -10, 6))
    cut = M._SolidBoolean(M._ExtrudedSolid(half, O, Z, X, 10), M._SolidTurned(block, (0, 0, 6), (1, 0, 0), 20), "-")["result"]
    return M._SolidFillet(cut, [e._index for e in OWN._Part(cut, "").edges if e.kind == "bspline"], 0.5)


# the pictures on the round are fitted, within 1e-7
@pytest.mark.parametrize("tool", ["the symmetry plane", "beside it", "turned about z", "tilted about y", "a hole", "a hole farther in"])
def test_a_plane_or_a_hole_through_a_general_fillet_face(tool):
    s = rounded_half_cylinder()
    box = M._BoxSolid((0.0, -10.0, -1.0), Z, X, 20.0, 20.0, 20.0)
    cutter = {"the symmetry plane": lambda: box, "beside it": lambda: M._SolidMoved(box, (1.0, 0.0, 0.0)), "turned about z": lambda: M._SolidTurned(box, O, Z, 30),
              "tilted about y": lambda: M._SolidTurned(box, (0, 0, 7), (0, 1, 0), 25), "a hole": lambda: M._CylinderSolid((0.0, 2.7, -1.0), Z, X, 0.2, 20.0),
              "a hole farther in": lambda: M._CylinderSolid((0.0, 2.6, -1.0), Z, X, 0.2, 20.0)}[tool]()
    out = []
    for op in "-*":
        r = M._SolidBoolean(s, cutter, op)
        assert r["refused"] is None, (op, r["refused"])
        assert M._SolidOut(r["result"])["problems"] == [], op
        out.append(mass(r["result"]))
    assert sum(out) == pytest.approx(mass(s), rel=1e-8)
    if tool == "the symmetry plane":
        assert out[0] == pytest.approx(out[1], rel=1e-8)


# grown = V + d A + d^2 / 2 sum(angle L) + 4 pi / 3 d^3 for a convex body, angle between an edge's outward normals
@pytest.mark.parametrize("points", [[(0, 0), (4, 0), (4, 3), (0, 3)], [(0, 0), (4, 0), (1, 3)], [(0, 0), (4, 0), (5, 3), (1, 3)],
                                    [(2 * math.cos(math.radians(60 * k)), 2 * math.sin(math.radians(60 * k))) for k in range(6)]])
def test_a_prism_grown_with_round_corners_at_any_angle(points):
    n, h, d = len(points), 2.0, 0.25
    s = M._ExtrudedSolid(px.Face([px.Line(points[k], points[(k + 1) % n]) for k in range(n)]), O, Z, X, h)
    lengths = [math.dist(points[k], points[(k + 1) % n]) for k in range(n)]
    base = 0.5 * abs(sum(points[k][0] * points[(k + 1) % n][1] - points[(k + 1) % n][0] * points[k][1] for k in range(n)))
    # the upright edges turn by a full turn together
    grown = base * h + d * (2 * base + sum(lengths) * h) + d * d / 2 * (2 * sum(lengths) * math.pi / 2 + 2 * math.pi * h) + 4 * math.pi / 3 * d ** 3
    # the hollow inside, sharp: the outline moved in by t loses t L less t^2 tan(turn / 2) at each corner
    t = 0.1
    turns = []
    for k in range(n):
        (ax, ay), (bx, by), (cx, cy) = points[k - 1], points[k], points[(k + 1) % n]
        turns.append(math.atan2((bx - ax) * (cy - by) - (by - ay) * (cx - bx), (bx - ax) * (cx - bx) + (by - ay) * (cy - by)))
    hollow = (base - t * sum(lengths) + t * t * sum(math.tan(x / 2) for x in turns)) * (h - 2 * t)
    assert OWN._Shell(OWN._Part(s, ""), [], t, d, None, px.Round, "s").mass == pytest.approx(grown - hollow, rel=1e-8)


def sheet(first, second):
    from planex._partbody import _OwnPart
    p = _OwnPart(id="S")
    p.Spline(first, id="S0")
    p.Spline(second, id="S1")
    p.MultiSections(["S0", "S1"], solid=False)
    return p.shape._shape


# the wavy sheet's sections have a point at x = 5: a knot line there, on which the upright sheet stands; each cut edge once, whichever sheet is given first
@pytest.mark.parametrize("ys", [(-2, 5, 12), (2, 5, 7), (-3, 4, 6)], ids=["all of it", "inside it", "over one end"])
@pytest.mark.parametrize("is_wavy_first", [True, False])
def test_two_spline_sheets_crossing_on_a_knot_line(ys, is_wavy_first):
    wavy = sheet([(0, 0, 0), (5, 0, 1), (10, 0, 0)], [(0, 10, 0), (5, 10, 1), (10, 10, 0)])
    upright = sheet([(5, y, -3) for y in ys], [(5, y, 4) for y in ys])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cut = M._OwnCuts(*((wavy, upright) if is_wavy_first else (upright, wavy)))
    assert cut["refused"] is None
    spans = sorted(sorted((e[0][1], e[-1][1])) for _, _, e in cut["edges"])
    lo, hi = max(ys[0], 0), min(ys[-1], 10)
    assert spans[0][0] == pytest.approx(lo, abs=1e-9) and spans[-1][1] == pytest.approx(hi, abs=1e-9)
    assert all(a[1] == pytest.approx(b[0], abs=1e-9) for a, b in zip(spans, spans[1:]))
    for _, _, e in cut["edges"]:
        for x, _, z in e:
            assert x == pytest.approx(5, abs=1e-9) and z == pytest.approx(1, abs=1e-9)


# a tip four faces meet in: the ball's piece between four great circles
@pytest.mark.parametrize("h", [0.5, 1.0, 3.0])
def test_a_pyramid_grown_with_round_corners(h):
    a, d, t = 2.0, 0.25, 0.1
    s = M._BoxSolid((-a, -a, 0.0), Z, X, 2 * a, 2 * a, 2 * h)
    side = M._SolidMoved(M._SolidTurned(HALF, O, (0.0, 1.0, 0.0), -math.degrees(math.atan2(a, h))), (a, 0.0, 0.0))
    for k in range(4):
        s = M._SolidBoolean(s, M._SolidTurned(side, O, Z, 90 * k), "-")["result"]
    slant = math.hypot(a, h)
    volume, area = 4 * a * a * h / 3, 4 * a * a + 4 * a * slant
    assert mass(s) == pytest.approx(volume, rel=REL)
    # the outward normals' angle at a base edge and at a slanted one
    base, corner = math.pi - math.atan2(h, a), math.acos((a / slant) ** 2)
    grown = volume + d * area + d * d / 2 * (4 * 2 * a * base + 4 * math.sqrt(2 * a * a + h * h) * corner) + 4 * math.pi / 3 * d ** 3
    # the inscribed ball's radius 3 V / A scales the hollow inside
    hollow = volume * (1 - t * area / (3 * volume)) ** 3
    assert OWN._Shell(OWN._Part(s, ""), [], t, d, None, px.Round, "s").mass == pytest.approx(grown - hollow, rel=1e-8)


# a wheel of 24 spline teeth against its copy: where a shared point lies on an edge is asked once per edge, of the points in its faces' boxes (it was asked
# again for every face the edge comes near: 4 times the faces, 30 times the edges)
def test_a_toothed_wheel_against_its_copy_asks_each_edge_once():
    n = 24
    teeth, at = [], lambda k, r: (r * math.cos(2 * math.pi * k / n), r * math.sin(2 * math.pi * k / n))
    for k in range(n):
        teeth.append(px.Spline([at(k, 5.0), at(k + 0.3, 5.9), at(k + 0.6, 5.8), at(k + 1, 5.0)]))
    wheel = M._ExtrudedSolid(px.Face(px.Wire(teeth)), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 2.0)
    M.ResetTimers()
    out = M._OwnBoolean(wheel, wheel, "*")
    asked = {t["name"]: t["counts"] for t in M.Timers()}.get("planex brep course foot", 0)
    assert not isinstance(out, str), out
    assert mass(out) == pytest.approx(mass(wheel), rel=1e-9)
    edges = M._SolidOut(wheel)["counts"][1]
    assert asked < 100 * edges, asked / edges
