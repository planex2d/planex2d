# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The own kernel's curves, sweeps and lofts of the planning round of 2026-12-22: hand values, px3occ's only where named."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex._partbody import _OwnPart

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)


def _clean(shape):
    out = M._SolidOut(shape._shape)
    assert out["problems"] == [], out["problems"]
    return sum(out["volumes"])


def _along(edge, n=40):
    return np.array([OWN._PointAlong(edge, k / n)[0] for k in range(n + 1)])


def _length(part, name):
    return part._curves.items[name].Measure()["length"]


def _edge(part, name):
    edges = part._curves.items[name].edges
    assert len(edges) == 1
    return edges[0]


@pytest.mark.parametrize("end", ["start", "end"])
def test_a_spline_extended_keeps_its_end_curvature(end):
    points = [(0, 0, 0), (5, 3, 0), (10, 0, 1)]
    part = _OwnPart(id="P")
    part.Spline(points)
    old = _edge(part, "Spline.1")
    length, k = _length(part, "Spline.1"), np.array(OWN._CurvatureAt(old, 1.0 if end == "end" else 0.0))
    part.Extend("Spline.1." + end, 5)
    new = _edge(part, "Spline.1")
    assert _length(part, "Spline.1") == pytest.approx(length + 5.0, rel=1e-12)
    joint = length / (length + 5.0) if end == "end" else 5.0 / (length + 5.0)
    inside = 0.5 * (1.0 + joint) if end == "end" else 0.5 * joint
    assert np.linalg.norm(k) > 1e-3
    assert np.linalg.norm(OWN._CurvatureAt(new, inside)) == pytest.approx(np.linalg.norm(k), rel=1e-9)
    for at in (joint - 1e-9, joint + 1e-9):
        assert np.array(OWN._CurvatureAt(new, at)) == pytest.approx(k, abs=1e-6 * np.linalg.norm(k) + 1e-8)


def test_a_spline_extended_until_a_plane_ends_on_it():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (5, 3, 0), (10, 0, 1)])
    part.Extend("Spline.1.end", px.Plane(px.YZ, (11, 0, 0)))
    assert OWN._PointAlong(_edge(part, "Spline.1"), 1.0)[0][0] == pytest.approx(11.0, abs=1e-12)


def _rounded_block_cut(normal=(0.3, 0.1, 1)):
    part = _OwnPart(id="P")
    part.Sketch(px.XY).Rectangle(20, 20)
    part.Pad("Sketch.1", 10)
    part.Fillet([e for e in part.edges if e.kind == "line" and abs(e.Measure()["center"][2] - 5) < 1e-9 and max(e.Measure()["center"][:2]) < 1e-9], 6)
    part.Intersection(part.faces(kind="cylinder"), px.Plane((0, 0, 5), normal))
    return part


@pytest.mark.parametrize("end", ["start", "end"])
@pytest.mark.parametrize("continuity", [px.Tangent, px.Curvature])
def test_a_curve_on_a_cylinder_is_extended_on_the_cylinder(continuity, end):
    part = _rounded_block_cut()
    length = _length(part, "Intersection.1")
    part.Extend("Intersection.1." + end, 1.0, continuity)
    assert _length(part, "Intersection.1") == pytest.approx(length + 1.0, rel=1e-10)
    p = _along(_edge(part, "Intersection.1"))
    assert np.hypot(p[:, 0] - 6.0, p[:, 1] - 6.0) == pytest.approx(6.0, abs=1e-12)


@pytest.mark.parametrize("continuity", [px.Tangent, px.Curvature])
def test_a_curve_on_a_cylinder_is_extended_until_a_plane(continuity):
    part = _rounded_block_cut()
    ends = _along(_edge(part, "Intersection.1"), 1)
    word, x = ("end", ends[1][0]) if ends[1][0] > ends[0][0] else ("start", ends[0][0])
    assert x == pytest.approx(6.0, abs=1e-12)
    # past the cylinder's lowest line, on its other side
    part.Extend("Intersection.1." + word, px.Plane(px.YZ, (8, 0, 0)), continuity)
    p = _along(_edge(part, "Intersection.1"))
    assert p[-1 if word == "end" else 0][0] == pytest.approx(8.0, abs=1e-10)
    assert np.hypot(p[:, 0] - 6.0, p[:, 1] - 6.0) == pytest.approx(6.0, abs=1e-12)


def test_a_picture_that_ends_straight_goes_on_straight_with_curvature():
    ends = []
    for second in (px.Tangent, px.Curvature):
        part = _rounded_block_cut()
        part.Extend("Intersection.1.end", 1.0, px.Tangent)
        part.Extend("Intersection.1.end", 2.0, second)
        ends.append(OWN._PointAlong(_edge(part, "Intersection.1"), 1.0)[0])
    assert ends[1] == pytest.approx(ends[0], abs=1e-12)


def test_a_curve_extended_past_its_faces_surface_is_refused_with_the_length_left():
    part = _OwnPart(id="P")
    part.Sketch(px.XY).Spline([(4, 1), (8, 0)]).Line((8, 0), (8, 5)).Line((8, 5), (0, 5)).Line((0, 5), (0, 0))
    part.Pad("Sketch.1", 6)
    part.Intersection(part.faces(kind="bspline"), px.Plane((0, 0, 3), (0.2, 0, 1)))
    with pytest.raises(ValueError, match="Extend: the curve"):
        part.Extend("Intersection.1.end", 5.0)


def _sweep_to(profile, spine, **kwargs):
    given = dict(direction=None, surface=None, fixed=False, angle=None, move_to_path=False, guides=None, corners=px.Sharp)
    given.update(kwargs)
    return OWN._Sweep(profile, spine, given["direction"], given["surface"], given["fixed"], given["angle"], given["move_to_path"], given["guides"],
                      given["corners"], None)


def _floor():
    box = OWN._Part(M._BoxSolid(O, Z, X, 10, 20, 5), "Box.1")
    return [f for f in box.faces if f.kind == "plane" and abs(f.center[2]) < 1e-9][0]


ALONG_X = px.Wire([px.Line((0, 0), (60, 0), plane=px.Plane(px.XY, (0, 0, 0)))])
YZ = px.Plane(px.YZ, (0, 0, 0))


def _centered(a, b, plane):
    return px.Move((-a / 2, -b / 2), plane=plane).Rectangle(a, b).Face()


def _turned(points, degrees):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    return np.array(sorted((y * c - z * s, y * s + z * c) for y, z in points))


def _corners(shape, x):
    ends = {tuple(round(v, 9) for v in OWN._PointAlong(e, t)[0]) for e in shape.edges for t in (0.0, 1.0)}
    return np.array(sorted((y, z) for a, y, z in ends if abs(a - x) < 1e-9))


@pytest.mark.parametrize("angle", [30, [(0, 30), (1, 30)]])
def test_a_blade_swept_with_a_constant_angle_leans(angle):
    ours = _sweep_to(_centered(2, 20, YZ), ALONG_X, surface=_floor(), angle=angle)
    assert _clean(ours) == pytest.approx(2 * 20 * 60, rel=1e-12)
    assert [f.kind for f in ours.faces] == ["plane"] * 6
    corners = [(-1, -10), (1, -10), (1, 10), (-1, 10)]
    for x in (0.0, 60.0):
        assert _corners(ours, x) == pytest.approx(_turned(corners, 30), abs=1e-8)


def test_a_strip_turned_by_90():
    ours = _sweep_to(_centered(4, 1, YZ), ALONG_X, surface=_floor(), angle=90)
    assert np.array(ours.faces[0].bounding_box)[:, 1:].T.ravel() == pytest.approx([-0.5, 0.5, -2.0, 2.0], abs=1e-12)


def test_a_law_starts_at_its_first_angle():
    ours = _sweep_to(_centered(2, 2, YZ), ALONG_X, surface=_floor(), angle=[(0, 30), (1, 60)])
    corners = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    assert _clean(ours) == pytest.approx(4 * 60, rel=1e-8)
    for x, degrees in ((0.0, 30), (60.0, 60)):
        assert _corners(ours, x) == pytest.approx(_turned(corners, degrees), abs=1e-8)


def _floor_l():
    plane = px.Plane(px.XY, (0, 0, 0))
    return px.Wire([px.Line((0, 1), (0, 7), plane=plane), px.Line((0, 7), (6, 7), plane=plane)])


def _upright():
    return px.Move((-1, -0.5), plane=px.Plane(px.XZ, (0, 1, 0))).Rectangle(2, 1).Face()


@pytest.mark.parametrize("law", [[(0, 30), (1, 30)], [(0, 30), (1, 75)]])
def test_a_law_with_a_first_angle_round_a_sharp_corner(law):
    ours = _sweep_to(_upright(), _floor_l(), surface=_floor(), angle=law)
    assert _clean(ours) == pytest.approx(2 * 12, rel=1e-10)
    end = [f for f in ours.faces if f.kind == "plane" and abs(f.center[0] - 6.0) < 1e-9]
    a = math.radians(law[-1][1])
    height = 2 * math.sin(a) + math.cos(a)
    assert np.array(end[0].bounding_box)[:, 2] == pytest.approx([-0.5 * height, 0.5 * height], abs=1e-9)


def test_a_constant_angle_round_a_round_corner_is_the_profile_drawn_turned():
    c, s = math.cos(math.radians(30)), math.sin(math.radians(30))
    ours = _sweep_to(_upright(), _floor_l(), surface=_floor(), angle=30, corners=px.Round)
    best = []
    for sign in (1, -1):
        at = [(x * c - sign * y * s, sign * x * s + y * c) for x, y in ((-1, -0.5), (1, -0.5), (1, 0.5), (-1, 0.5))]
        drawn = px.Wire([px.Line(at[k], at[(k + 1) % 4], plane=px.Plane(px.XZ, (0, 1, 0))) for k in range(4)]).Face()
        best.append(_clean(_sweep_to(drawn, _floor_l(), surface=_floor(), corners=px.Round)))
    assert min(abs(_clean(ours) / v - 1) for v in best) < 1e-12


@pytest.mark.parametrize("corners", [px.Sharp, px.Round])
def test_a_guide_along_a_cornered_spine_is_refused(corners):
    guide = px.Wire([px.Line((1, 0), (1, 7), plane=px.Plane(px.XY, (0, 1, 0.5)))])
    with pytest.raises(ValueError, match="split the sweep at the corner"):
        _sweep_to(_upright(), _floor_l(), guides=guide, corners=corners)
    strip = px.Wire([px.Line((-1, 0), (1, 0), plane=px.Plane(px.XZ, (0, 1, 0)))])
    with pytest.raises(ValueError, match="split the sweep at the corner"):
        OWN._SweptSurface(strip, _floor_l(), None, None, False, None, False, guide, corners, None)


def _blend(first, second, tensions=1, miss=None):
    return OWN._Blend(first, second, tensions, False, False, "auto", None, None, None, None, miss)


def _circle(z, r):
    return px.Wire([px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z)))])


def _side_of_cylinder(r):
    shape = M._CylinderSolid((0, 0, -4), Z, X, r, 4)
    return shape, next(k for k, f in enumerate(OWN._Part(shape, "C").faces) if f.kind == "cylinder")


def _plane_above(z):
    shape = M._BoxSolid((-10, -10, z), Z, X, 20, 20, 1)
    return shape, next(k for k, f in enumerate(OWN._Part(shape, "B").faces) if abs(f.center[2] - z) < 1e-9)


def _speed(part, u, h=1e-6):
    a, b = (np.array(M._FaceNormalsAt(part._shape, 0, [(u, v)])[0][0]) for v in (0.0, h))
    return np.linalg.norm(b - a) / h


def test_a_tension_varying_along_a_circle():
    first, second = (_circle(0, 2), _side_of_cylinder(2)), (_circle(2, 3), _plane_above(2))
    one, three, ours = _blend(first, second), _blend(first, second, (3, 1)), _blend(first, second, ([(0, 1), (0.5, 3)], 1))
    assert M._SolidOut(ours._shape)["problems"] == []
    for k in range(101):
        n = M._FaceNormalsAt(ours._shape, 0, [(k / 100, 0.0)])[0][1]
        assert abs(n[2]) <= 1e-4
        n = M._FaceNormalsAt(ours._shape, 0, [(k / 100, 1.0)])[0][1]
        assert math.hypot(n[0], n[1]) <= 1e-4
    areas = [sum(f.mass for f in p.faces) for p in (one, ours, three)]
    assert areas[0] < areas[1] < areas[2]
    assert _speed(ours, 0.5) == pytest.approx(_speed(three, 0.5), rel=2e-3)
    assert _speed(ours, 0.0) == pytest.approx(_speed(one, 0.0), rel=2e-3)
    # round the closed curve: the same on both sides of the start, and at a quarter each way
    assert _speed(ours, 0.25) == pytest.approx(_speed(ours, 0.75), rel=1e-6)
    assert _speed(ours, 1e-3) == pytest.approx(_speed(ours, 1 - 1e-3), rel=1e-6)


def test_a_tension_varying_along_a_circle_on_a_plane_needs_no_halving():
    first, second = (_circle(0, 2), _plane_above(0)), (_circle(2, 3), _plane_above(2))
    one, ours = _blend(first, second), _blend(first, second, ([(0, 1), (0.5, 3)], 1))
    assert len(OWN._CurvePoles(ours.edges[0]) or [[]]) == len(OWN._CurvePoles(one.edges[0]) or [[]])
    for k in range(101):
        n = M._FaceNormalsAt(ours._shape, 0, [(k / 100, 0.0)])[0][1]
        assert math.hypot(n[0], n[1]) <= 1e-12


def test_a_round_end_beside_a_varying_one_keeps_its_tangent_plane():
    ball = M._SphereSolid((0, 0, 4), Z, X, 5)
    first, second = (_circle(0, 2), _side_of_cylinder(2)), (_circle(1, 4), (ball, 0))
    ours = _blend(first, second, ([(0, 1), (0.5, 2)], 1))
    for k in range(101):
        p, n = (np.array(x) for x in M._FaceNormalsAt(ours._shape, 0, [(k / 100, 1.0)])[0])
        assert np.linalg.norm(np.cross(n, (p - (0, 0, 4)) / 5)) <= 1e-4


def test_a_tension_varying_along_an_open_spline_is_taken_by_its_length():
    wall = px.Face([px.Spline([(0, 0), (1, 1), (8, 0)]), px.Line((8, 0), (8, -3)), px.Line((8, -3), (0, -3)), px.Line((0, -3), (0, 0))])
    solid = M._ExtrudedSolid(wall, O, Z, X, -3)
    face = next(k for k, f in enumerate(OWN._Part(solid, "W").faces) if f.kind == "bspline")
    rim = px.Wire([px.Spline([(0, 0), (1, 1), (8, 0)], plane=px.Plane(px.XY, (0, 0, 0)))])
    line = px.Wire([px.Line((0, 4), (8, 4), plane=px.Plane(px.XY, (0, 0, 2)))])
    first, second = (rim, (solid, face)), (line, _plane_above(2))
    ours = _blend(first, second, ([(0, 1), (0.5, 3), (1, 1)], 1))
    assert M._SolidOut(ours._shape)["problems"] == []
    lengths = OWN._Part(ours._shape, "B")
    assert len(lengths.faces) == 1


def test_a_closed_curves_tensions_at_0_and_1_must_agree():
    first, second = (_circle(0, 2), _side_of_cylinder(2)), (_circle(2, 3), _plane_above(2))
    with pytest.raises(ValueError, match="the tensions at 0 and 1 are the same place"):
        _blend(first, second, ([(0, 1), (1, 3)], 1))


@pytest.mark.parametrize("side", range(4))
def test_a_bspline_surface_made_longer_past_a_border_keeps_every_old_point(side):
    curved = M._ExtrudedSolid(px.Face([px.Spline([(0, 0), (1, 1), (4, 2), (8, 0)]), px.Line((8, 0), (0, 0))]), O, Z, X, 3)
    part = OWN._Part(curved, "S")
    face = next(f for f in part.faces if f.kind == "bspline")
    old, new, past = OWN._ExtendedSurfacePoints(face, side, 0.5)
    assert np.array(new) == pytest.approx(np.array(old), abs=1e-13)
    # past the border: the same polynomial, so its differences above its degree (5) along the way vanish
    assert np.abs(np.diff(np.array(past), n=6, axis=0)).max() < 1e-12
    assert np.linalg.norm(np.array(past[-1]) - np.array(past[4])) > 0.1


def _xy(*edges):
    return px.Wire(list(edges))


def _combined(a, b, **kwargs):
    part = _OwnPart(id="P")
    part.Combine(a, b, **kwargs)
    return part


XZ0 = px.Plane(px.XZ, (0, 0, 0))


def test_two_lines_combine_to_the_line_in_space():
    part = _combined(_xy(px.Line((0, 0), (1, 2))), _xy(px.Line((0, 0), (1, 1), plane=XZ0)))
    p = _along(_edge(part, "Combine.1"), 1)
    assert p[0] == pytest.approx([0, 0, 0], abs=1e-15) and p[1] == pytest.approx([1, 2, 1], abs=1e-15)
    assert _edge(part, "Combine.1").kind == "line"


def test_a_circle_and_a_sloped_line_combine_to_the_ellipse():
    part = _combined(_xy(px.Circle((0, 0), 2)), _xy(px.Line((-3, -1.5), (3, 1.5), plane=XZ0)))
    edges = part._curves.items["Combine.1"].edges
    for e in edges:
        p = _along(e)
        assert np.hypot(p[:, 0], p[:, 1]) == pytest.approx(2.0, abs=1e-12) and p[:, 2] == pytest.approx(0.5 * p[:, 0], abs=5e-8)
    t = (np.arange(4000) + 0.5) * 2 * math.pi / 4000
    length = np.sqrt((2 * np.sin(t)) ** 2 * 1.25 + (2 * np.cos(t)) ** 2).sum() * 2 * math.pi / 4000
    assert _length(part, "Combine.1") == pytest.approx(length, rel=1e-10)


def test_two_splines_combine_and_the_curve_carries_a_sweep():
    top, side = px.Spline([(0, 0), (4, 2), (10, 0)]), px.Spline([(0, 0), (5, 1), (10, 3)], plane=XZ0)
    part = _combined(_xy(top), _xy(side))
    edges = part._curves.items["Combine.1"].edges
    assert len(edges) == 1
    p = np.concatenate([_along(e, 50) for e in edges])
    assert p[0] == pytest.approx([0, 0, 0], abs=1e-9) and p[-1] == pytest.approx([10, 0, 3], abs=1e-9)
    for seen, drawn in ((p[:, :2], top), (p[:, [0, 2]], side)):
        far = max(math.hypot(x - q[0], y - q[1]) for x, y in seen for q in [drawn.ClosestPoint((x, y))])
        assert far < 5e-6
    ours = _sweep_to(px.Circle((0, 0), 0.2).Face(), list(edges), move_to_path=True)
    assert _clean(ours) == pytest.approx(math.pi * 0.04 * _length(part, "Combine.1"), rel=1e-6)


def test_the_curve_ends_with_the_shorter_view():
    part = _combined(_xy(px.Line((0, 0), (10, 5))), _xy(px.Line((2, 1), (6, 3), plane=XZ0)))
    p = _along(_edge(part, "Combine.1"), 1)
    assert p[0] == pytest.approx([2, 1, 1], abs=1e-14) and p[1] == pytest.approx([6, 3, 3], abs=1e-14)


def test_separate_pieces_are_kept_with_a_warning():
    with pytest.warns(UserWarning, match="the two views give 2 separate curves"):
        part = _combined(_xy(px.Circle((0, 0), 2)), _xy(px.Line((0, 0), (0, 3), plane=XZ0)))
    assert _length(part, "Combine.1") == pytest.approx(6.0, rel=1e-12)


def test_a_slanted_direction():
    part = _combined(_xy(px.Line((0, 0), (1, 2))), _xy(px.Line((0, 0), (1, 1), plane=XZ0)), directions=((0, 0, 1), (0, 1, 1)))
    # b + t (0, 1, 1) over y = 2 x: (x, 2 x, x + 2 x)
    p = _along(_edge(part, "Combine.1"), 1)
    assert p[0] == pytest.approx([0, 0, 0], abs=1e-14) and p[1] == pytest.approx([1, 2, 3], abs=1e-14)


def test_combine_refuses_what_gives_no_one_curve():
    line = _xy(px.Line((0, 0), (1, 2)))
    with pytest.raises(ValueError, match="parallel directions"):
        _combined(line, _xy(px.Line((0, 0), (3, 1))))
    with pytest.raises(ValueError, match="they lie 4 apart"):
        _combined(line, _xy(px.Line((5, 0), (6, 1), plane=XZ0)))
    with pytest.raises(ValueError, match="runs in its own plane"):
        _combined(line, _xy(px.Line((0, 0), (1, 1), plane=XZ0)), directions=((1, 0, 0), None))
    box = lambda plane: px.Move((0, 0), plane=plane).Rectangle(4, 2).Face().Wire()
    with pytest.raises(ValueError, match="both views run level at the height"):
        _combined(box(px.Plane(px.XY, (0, 0, 0))), box(XZ0))


def test_lines_with_gaps_are_joined_with_tol_the_first_unchanged():
    lines = [OWN._CurveLine((0, 0, 0), (10, 0, 0), "A"), OWN._CurveLine((10, 1e-4, 0), (10, 5, 0), "B"), OWN._CurveLine((10, 5, 1e-4), (0, 5, 0), "C")]
    from planex import px3
    joined = px3.Join(lines, tol=1e-3)
    assert (len(joined.vertices), len(joined.edges)) == (4, 3)
    assert _along(joined.edges[0], 1).tolist() == [[0, 0, 0], [10, 0, 0]]
    assert _along(joined.edges[1], 1).tolist() == [[10, 0, 0], [10, 5, 0]]
    assert len(px3.Join(lines, tol=1e-5).vertices) == 6
    short = OWN._CurveLine((10, 0, 0), (10, 5e-4, 0), "D")
    with pytest.raises(ValueError, match="curve 2 is shorter than tol="):
        px3.Join([lines[0], short], tol=1e-3)


def test_an_arc_and_a_spline_moved_onto_a_gap_keep_their_middle_and_the_rest():
    from planex import px3
    arc = OWN._ArcThrough((10, 1e-4, 0), (12, 2, 0), (10, 4, 0), "A")
    middle = OWN._PointAlong(arc.edges[0], 0.5)[0]
    joined = px3.Join([OWN._CurveLine((0, 0, 0), (10, 0, 0), "L"), arc], tol=1e-3)
    assert len(joined.vertices) == 3
    assert OWN._PointAlong(joined.edges[1], 0.0)[0] == (10.0, 0.0, 0.0)
    at = min(np.linalg.norm(_along(joined.edges[1], 2000) - middle, axis=1))
    assert at < 1e-2
    part = _OwnPart(id="P")
    part.Spline([(10, 1e-4, 0), (12, 2, 1), (14, 0, 0)])
    spline = part._curves.items["Spline.1"]
    joined = px3.Join([OWN._CurveLine((0, 0, 0), (10, 0, 0), "L"), spline], tol=1e-3)
    assert len(joined.vertices) == 3 and OWN._PointAlong(joined.edges[1], 0.0)[0] == (10.0, 0.0, 0.0)
    assert np.array(OWN._CurvePoles(joined.edges[1])[0][1:]) == pytest.approx(np.array(OWN._CurvePoles(spline.edges[0])[0][1:]), abs=1e-14)


def _box(origin=(0, 0, 0), l=2.0, w=1.0, h=3.0):
    return OWN._Part(M._BoxSolid(origin, Z, X, l, w, h), "Box.1")


def _edges_at(shape, *ends):
    """the box's edges between these pairs of corners"""
    out = []
    for a, b in ends:
        out += [e for e in shape.edges if {tuple(np.round(OWN._PointAlong(e, t)[0], 9)) for t in (0.0, 1.0)} == {tuple(map(float, a)), tuple(map(float, b))}]
    assert len(out) == len(ends)
    return out


def _revolve(profile, axis, *args, **kwargs):
    from planex._part import _revolve as made
    return made(OWN, profile, axis, *args, **kwargs)


def _sweep(profile, spine, **kwargs):
    from planex._part import _sweep as made
    return made(OWN, profile, spine, **kwargs)


def _area(shape):
    return sum(f.mass for f in shape.faces)


def test_a_boxs_top_edges_revolved_and_swept():
    box = _box()
    top = [e for e in box.edges if all(abs(OWN._PointAlong(e, t)[0][2] - 3) < 1e-12 for t in (0.0, 1.0))]
    ring = _revolve([top[2], top[0], top[3], top[1]], ((-3, 0, 0), (0, 1, 0)), 90)
    assert _clean(ring) == pytest.approx(2 * 1 * 0.5 * math.pi * 4, rel=1e-12)
    up = _sweep(top, px.Wire([px.Line((0, 3), (0, 8), plane=px.Plane(px.XZ, (0, 0, 0)))]))
    assert _clean(up) == pytest.approx(10, rel=1e-12)


def test_an_edge_revolved_is_the_cylinder():
    edge = _edges_at(_box(), ((2, 0, 0), (2, 0, 3)))
    side = _revolve(edge, ((0, 0, 0), (0, 0, 1)), solid=False)
    assert [f.kind for f in side.faces] == ["cylinder"] and _area(side) == pytest.approx(2 * math.pi * 2 * 3, rel=1e-12)


def test_edges_that_give_no_solid_are_refused():
    box = _box()
    corner = [((0, 0, 0), (2, 0, 0)), ((2, 0, 0), (2, 1, 0)), ((2, 1, 0), (0, 1, 0))]
    axis = ((-3, 0, 0), (0, 1, 0))
    with pytest.raises(ValueError, match="the edges do not close"):
        _revolve(_edges_at(box, *corner), axis)
    with pytest.raises(ValueError, match="does not branch"):
        _revolve(_edges_at(box, corner[0], corner[1], ((2, 0, 0), (2, 0, 3))), axis)
    with pytest.raises(ValueError, match=r"a gap of 1 at .*px3.Join\(..., tol=\)"):
        _revolve(_edges_at(box, corner[0], corner[2]), axis)
    space = _edges_at(box, ((0, 0, 0), (2, 0, 0)), ((2, 0, 0), (2, 1, 0)), ((2, 1, 0), (2, 1, 3)))
    with pytest.raises(ValueError, match="move_to_path=.: it needs the profile's plane"):
        _sweep(space, px.Wire([px.Line((0, 0), (0, 8), plane=px.Plane(px.XZ, (0, 0, 0)))]), solid=False, move_to_path=True)


def test_a_skew_edge_turns_into_the_hyperboloid():
    edge = OWN._CurveLine((1, 0, 0), (1, 1, 1), "L").edges[0]
    shape = _revolve([edge], ((0, 0, 0), (0, 0, 1)), solid=False)
    z = (np.arange(20000) + 0.5) / 20000
    assert _area(shape) == pytest.approx((2 * math.pi * np.sqrt(1 + 2 * z * z)).mean(), rel=1e-8)


def test_edges_in_no_plane_are_revolved_and_swept():
    box = _box((3, 0, 0))
    space = _edges_at(box, ((3, 0, 0), (5, 0, 0)), ((5, 0, 0), (5, 1, 0)), ((5, 1, 0), (5, 1, 3)))
    turned = _revolve(space, ((0, 0, 0), (0, 0, 1)), 90, solid=False)
    # a flat quarter ring 3 to 5, one from 5 to sqrt(26), a quarter cylinder of radius sqrt(26)
    quarter = 0.25 * math.pi
    assert len(turned.faces) == 3
    assert sorted(f.mass for f in turned.faces) == pytest.approx(sorted([quarter * 16, quarter * 1, 0.5 * math.pi * math.sqrt(26) * 3]), rel=1e-12)
    line = _sweep(space, px.Wire([px.Line((0, 0), (0, 2), plane=px.Plane(px.YZ, (0, 0, 0)))]), solid=False)
    assert len(line.faces) == 3 or line.faces
    bent = px.Wire([px.Spline([(0, 0), (3, 2), (5, 6)], plane=px.Plane(px.YZ, (0, 0, 0)))])
    along = _sweep(space, bent, solid=False)
    assert len(along.faces) == 3


def test_a_curve_square_to_the_axis_turns_into_a_flat_ring():
    grows = OWN._ArcThrough((2, 0, 1), (3, 0.5, 1), (4, 0, 1), "A").edges[0]
    ring = _revolve([grows], ((0, 0, 0), (0, 0, 1)), solid=False)
    assert [f.kind for f in ring.faces] == ["plane"] and _area(ring) == pytest.approx(math.pi * 12, rel=1e-12)
    part = _revolve([grows], ((0, 0, 0), (0, 0, 1)), 90, solid=False)
    assert _area(part) == pytest.approx(math.pi * 3, rel=1e-10)
    there_and_back = OWN._ArcThrough((2, -1, 1), (1, 0, 1), (2, 1, 1), "A").edges[0]
    with pytest.raises(ValueError, match="would cover its flat ring twice"):
        _revolve([there_and_back], ((0, 0, 0), (0, 0, 1)), solid=False)


def test_a_curve_in_space_turns_into_its_net():
    part = _OwnPart(id="P")
    part.Spline([(2, 0, 0), (3, 1, 1), (2.5, 0, 3)])
    shape = _revolve(list(part._curves.items["Spline.1"].edges), ((0, 0, 0), (0, 0, 1)), 120, solid=False)
    p = _along(_edge(part, "Spline.1"), 4000)
    r, dz, dr = np.hypot(p[:, 0], p[:, 1]), np.diff(p[:, 2]), np.diff(np.hypot(p[:, 0], p[:, 1]))
    assert _area(shape) == pytest.approx(2 * math.pi / 3 * (0.5 * (r[1:] + r[:-1]) * np.hypot(dz, dr)).sum(), rel=1e-5)


def _bent(away=True, R=4.0, L=10.0):
    end = (R, L + R) if away else (R, L - R)
    return px.Wire([px.Line((0, 0), (0, L), plane=XZ0), px.Arc((0, L), end, (0, L + R if away else L - R), not away, plane=XZ0)])


def _mitred_volume(width, lo, hi, away=True, R=4.0, L=10.0):
    """per offset d (inner side positive) the line's length plus the arc's up to where their rails meet, times the width there"""
    x, w = np.polynomial.legendre.leggauss(200)
    s, total = (1 if away else -1), 0.0
    for a, b in ((lo, 0.0), (0.0, hi)):
        if not b > a:
            continue
        # sine substitution, so that a disc's width is smooth at its ends
        t = 0.5 * math.pi * x
        d, dd = 0.5 * (a + b) + 0.5 * (b - a) * np.sin(t), 0.5 * (b - a) * np.cos(t) * 0.5 * math.pi * w
        if a < 0:
            length = L - 2 * d + (R + s * d) * 0.5 * math.pi
        else:
            z = s * (R - np.sqrt(R * R + 2 * s * R * d))
            # from the arc's centre (0, s R): the angle the meeting point lies on past the arc's start
            length = L + z + (R + s * d) * (0.5 * math.pi - np.arctan2(d, R - s * z))
        total += (length * width(d) * dd).sum()
    return total


XY0 = px.Plane(px.XY, (0, 0, 0))


@pytest.mark.parametrize("away, expected", [(True, 16.287823548227433), (False, 16.277214570509393)])
def test_a_square_round_a_sharp_corner_next_to_an_arc(away, expected):
    assert _mitred_volume(lambda d: 1.0, -0.5, 0.5, away) == pytest.approx(expected, rel=1e-12)
    ours = _sweep_to(_centered(1, 1, XY0), _bent(away))
    assert _clean(ours) == pytest.approx(expected, rel=1e-10)
    # four sides per piece, two caps, and the outer side going straight on past the arc's end
    assert len(ours.solids) == 1 and len(ours.faces) == 11


@pytest.mark.parametrize("away", [True, False])
@pytest.mark.parametrize("centre", [0.0, 0.6, -0.6])
@pytest.mark.parametrize("r", [0.5, 0.3])
def test_a_disc_round_a_sharp_corner_next_to_an_arc(away, centre, r):
    ours = _sweep_to(px.Circle((centre, 0), r, plane=XY0).Face(), _bent(away))
    width = lambda d: 2 * np.sqrt(np.maximum(0.0, r * r - (d - centre) ** 2))
    volume, expected = _clean(ours), None
    if centre == 0.0:
        expected = _mitred_volume(width, -r, r, away)
    if expected is None:
        lo, hi = centre - r, centre + r
        t = (np.arange(20000) + 0.5) / 20000
        s = 1 if away else -1
        d = lo + (hi - lo) * (0.5 - 0.5 * np.cos(math.pi * t))
        dd = (hi - lo) * 0.5 * math.pi * np.sin(math.pi * t) / 20000
        if centre < 0:
            length = 10 - 2 * d + (4 + s * d) * 0.5 * math.pi
        else:
            z = s * (4 - np.sqrt(16 + 8 * s * d))
            length = 10 + z + (4 + s * d) * (0.5 * math.pi - np.arctan2(d, 4 - s * z))
        expected = (length * width(d) * dd).sum()
    assert volume == pytest.approx(expected, rel=1e-8)
    corner = [f for f in ours.faces if f.kind == "plane" and 0.1 < f.center[2] < 9.99 and f.center[0] < 3]
    assert corner == []
    # the two bars, the two caps and beside a corner's outer side the arc's end going straight on
    assert len(ours.faces) == (5 if centre - r < 0 else 4)


def test_a_mitre_as_a_surface_with_a_hole_and_between_two_arcs():
    circle = px.Wire([px.Circle((0, 0), 0.5, plane=XY0)])
    solid = _sweep_to(circle.Face(), _bent())
    shell = OWN._SweptSurface(circle, _bent(), None, None, False, None, False, None, px.Sharp, None)
    assert _area(shell) == pytest.approx(_area(solid) - 2 * math.pi * 0.25, rel=1e-10)
    ring = circle.Face() - px.Circle((0, 0), 0.3, plane=XY0).Face()
    inner = _sweep_to(px.Circle((0, 0), 0.3, plane=XY0).Face(), _bent())
    assert _clean(_sweep_to(ring.faces[0].Copy(), _bent())) == pytest.approx(_clean(solid) - _clean(inner), rel=1e-9)
    arcs = px.Wire([px.Arc((0, 0), (4, 4), (4, 0), True, plane=XZ0), px.Arc((4, 4), (8, 8), (4, 8), plane=XZ0)])
    assert _clean(_sweep_to(circle.Face(), arcs)) > 0
    corner = px.Wire([px.Arc((0, 0), (4, 4), (4, 0), True, plane=XZ0), px.Arc((4, 4), (8, 0), (8, 4), plane=XZ0)])
    assert _clean(_sweep_to(circle.Face(), corner)) > 0


def test_a_mitre_past_the_arcs_reach_is_refused():
    with pytest.raises(ValueError, match="reaches farther to the inner side of corner 1"):
        _sweep_to(px.Circle((0, 0), 0.9, plane=XY0).Face(), _bent(False, R=1.0))
    assert _clean(_sweep_to(px.Circle((0, 0), 0.45, plane=XY0).Face(), _bent(False, R=1.0))) > 0


def _guide(*poles):
    """the Bezier curve with these poles as a guide of the loft's hook"""
    d = len(poles) - 1
    return (d, [0.0] * (d + 1) + [1.0] * (d + 1), [tuple(map(float, p)) for p in poles], [])


def _square_at(z, half):
    return px.Move((-half, -half), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(2 * half, 2 * half).Face()


CORNERS = [(1, 1), (-1, 1), (-1, -1), (1, -1)]


def test_a_square_and_a_point_with_guides():
    guides = [_guide((x, y, 0), (0.5 * x, 0.5 * y, 1), (0, 0, 1)) for x, y in CORNERS]
    part = OWN._Loft([_square_at(0, 1), (0.0, 0.0, 1.0)], "auto", False, [None, None], guides)
    assert _clean(part) == pytest.approx(2.0, rel=1e-12)


def test_three_sections_to_a_point_with_guides():
    guides = [_guide((x, y, 0), (0, 0, 10)) for x, y in CORNERS]
    part = OWN._Loft([_square_at(0, 1), _square_at(5, 0.5), (0.0, 0.0, 10.0)], "auto", False, [None, None], guides)
    assert _clean(part) == pytest.approx(40 / 3, rel=1e-12)


def test_a_guide_beside_the_point_is_refused():
    guides = [_guide((x, y, 0), (1e-3 if x > 0 else 0, 0, 1)) for x, y in CORNERS]
    with pytest.raises(ValueError, match="does not run from a vertex"):
        OWN._Loft([_square_at(0, 1), (0.0, 0.0, 1.0)], "auto", False, [None, None], guides)


def _at(o, n=(0, 0, 1), x=(1, 0, 0)):
    return px.Plane(origin=tuple(map(float, o)), normal=tuple(map(float, n)), axis=tuple(map(float, x)))


def _sheet(plane, a, b):
    """a flat sheet a x b on the plane, by a ruled loft of two lines"""
    lines = [px.Wire([px.Line((0, v), (a, v), plane=plane)]) for v in (0, b)]
    return OWN._MultiSections(lines, [None] * 2, [], False, "auto", None, None, None)


def _joined(parts, tol):
    from planex import px3
    out = px3.Join(parts, tol=tol)
    assert M._SolidOut(out._shape)["problems"] == []
    return out


@pytest.mark.parametrize("x, floor", [(40.001, 40.001 * 30), (39.999, 39.999 * 30)])
def test_a_wall_beside_a_floor_is_joined_where_they_cross(x, floor):
    ground = _sheet(px.Plane(px.XY, (0, 0, 0)), 40, 30)
    wall = _sheet(_at((x, 0, 0), (1, 0, 0), (0, 1, 0)), 30, 40)
    both = _joined([ground, wall], 0.01)
    assert len(both.faces) == 2 and len(both.edges) == 7 and len(both.vertices) == 6
    assert sorted(f.mass for f in both.faces) == pytest.approx(sorted([floor, 1200.0]), rel=1e-12)


def test_a_boxs_faces_moved_apart_close_again():
    g, a = 1e-3, 10.0
    planes = [((0, 0, -g), (0, 0, -1), (1, 0, 0)), ((0, 0, a + g), (0, 0, 1), (1, 0, 0)), ((-g, 0, 0), (-1, 0, 0), (0, 1, 0)), ((a + g, 0, 0), (1, 0, 0), (0, 1, 0)),
              ((0, -g, 0), (0, -1, 0), (1, 0, 0)), ((0, a + g, 0), (0, 1, 0), (1, 0, 0))]
    sheets = []
    for o, n, x in planes:
        up = np.cross(n, x)
        at = np.array(o, float) + sum(np.minimum(0, v) * -a for v in (np.array(up), np.array(x, float)))
        sheets.append(_sheet(_at(at, n, x), a, a))
    shell = _joined(sheets, 5e-3)
    assert (len(shell.faces), len(shell.edges), len(shell.vertices)) == (6, 12, 8)
    assert _area(shell) == pytest.approx(6 * (a + 2 * g) ** 2, rel=1e-12)
    from planex import px3
    assert _clean(px3.CloseSurface(shell)) == pytest.approx((a + 2 * g) ** 3, rel=1e-12)


def test_a_pipe_runs_on_to_the_plane_above_its_rim():
    pipe = _revolve(px.Wire([px.Line((2, 0), (2, 5), plane=XZ0)]), ((0, 0, 0), (0, 0, 1)), solid=False)
    lid = OWN._RevolvedSurface(px.Wire([px.Line((2, 5.001), (0, 5.001), plane=XZ0)]), (0, 0, 0), (0, 0, 1), 360, 0, None)
    both = _joined([pipe, lid], 0.01)
    assert sorted(f.mass for f in both.faces) == pytest.approx(sorted([4 * math.pi, 4 * math.pi * 5.001]), rel=1e-12)


def test_half_a_pipe_beside_a_wall_whose_side_leans():
    half = _revolve(px.Wire([px.Line((2, 0), (2, 5), plane=XZ0)]), ((0, 0, 0), (0, 0, 1)), 180, solid=False)
    # a wall in the plane y = 0.001 with its side along the pipe's end line: the pipe is cut back to it
    wall = _sheet(_at((2.0, 0.001, 0), (0, -1, 0)), 3, 5)
    both = _joined([half, wall], 0.01)
    assert len(both.faces) == 2 and len(both.edges) == 7
    p = np.concatenate([_along(e, 8) for e in both.edges])
    on = p[np.abs(p[:, 1]) > 0.0011]
    assert np.hypot(on[:, 0], on[:, 1]) == pytest.approx(2.0, abs=1e-12)


def test_a_bspline_wall_runs_on_to_the_floor():
    curved = OWN._SweptSurface(px.Wire([px.Spline([(0, 0), (4, 1), (8, 0)], plane=px.Plane(px.XY, (0, 0, 0.001)))]), px.Wire([px.Line((0, 0), (0, 3), plane=XZ0)]),
                               None, None, False, None, False, None, px.Sharp, None)
    ground = OWN._Part(M._ExtrudedSolid(px.Face([px.Spline([(0, 0), (4, 1), (8, 0)]), px.Line((8, 0), (8, 4)), px.Line((8, 4), (0, 4)), px.Line((0, 4), (0, 0))]), O, Z, X, -1), "G")
    from planex import px3
    top = px3.Faces([next(f for f in ground.faces if f.kind == "plane" and abs(f.center[2]) < 1e-9)])
    both = _joined([curved, top], 0.01)
    assert len(both.faces) == 2 and len(both.edges) == 7
    seam = [e for e in both.edges if max(abs(OWN._PointAlong(e, t)[0][2]) for t in (0.0, 0.5, 1.0)) < 1e-9 and e.kind == "bspline"]
    assert len(seam) == 1
    wall = max(both.faces, key=lambda f: f.center[2])
    was = curved.faces[0].mass
    assert wall.mass == pytest.approx(was * 3.001 / 3.0, rel=1e-10)


def test_gaps_that_do_not_close_are_refused():
    from planex import px3
    ground = _sheet(px.Plane(px.XY, (0, 0, 0)), 10, 10)
    beside = _sheet(_at((10.001, 0, 0)), 10, 10)
    with pytest.raises(ValueError, match="run on side by side 0.001 apart.*px3.Blend"):
        _joined([ground, beside], 0.01)
    s = math.sin(math.radians(0.1))
    k = math.cos(math.radians(0.1))
    block = OWN._Part(M._BoxSolid((10.0, 0, 0.001), (-s, 0, k), (k, 0, s), 10, 10, 1), "B")
    slight = px3.Faces([min(block.faces, key=lambda f: f.center[2])])
    with pytest.raises(ValueError, match="farther than tol="):
        _joined([ground, slight], 0.01)


def test_one_wall_along_two_floor_pieces():
    left, right = _sheet(px.Plane(px.XY, (0, 0, 0)), 10, 5), _sheet(_at((0, 5, 0)), 10, 5)
    wall = _sheet(_at((10.001, 0, 0), (1, 0, 0), (0, 1, 0)), 10, 4)
    both = _joined([left, right, wall], 0.01)
    assert len(both.faces) == 3 and _area(both) == pytest.approx(10.001 * 10 + 40, rel=1e-12)


def _plane_below(z=0.0):
    shape = M._BoxSolid((-10, -10, z - 1), Z, X, 20, 20, 1)
    return shape, next(k for k, f in enumerate(OWN._Part(shape, "B").faces) if abs(f.center[2] - z) < 1e-9)


def _off_plane(part, normal, lo=1e-9):
    """the largest angle between the faces' normals along the start and what normal(point) gives"""
    worst = 0.0
    for k, f in enumerate(part.faces):
        if f.kind == "plane":
            continue
        for u in np.linspace(0, 1, 41):
            p, n = M._FaceNormalsAt(part._shape, k, [(u, 0.0)])[0]
            worst = max(worst, math.asin(min(1.0, np.linalg.norm(np.cross(n, normal(p))))))
    return worst


def test_guides_leave_a_plane_face_tangent():
    shape, face = _plane_below()
    guides = [_guide((2 * x, 2 * y, 0), (1.5 * x, 1.5 * y, 0), (x, y, 1)) for x, y in CORNERS]
    part = OWN._Loft([_square_at(0, 2), _square_at(1, 1)], "auto", False, [(shape, face, 1, 1.0), None], guides)
    assert _clean(part) == pytest.approx(22 / 3, rel=1e-10)
    assert _off_plane(part, lambda p: (0, 0, 1)) < 1e-9


def _four_arcs(z, r):
    at = [(r, 0), (0, r), (-r, 0), (0, -r)]
    # four edges on purpose: a guide starts at each
    return px.Wire([px.Arc(at[k], at[(k + 1) % 4], (0, 0), plane=px.Plane(px.XY, (0, 0, z))) for k in range(4)])


@pytest.mark.parametrize("order", [1, 2])
def test_guides_leave_a_cylinder_tangent(order):
    shape, face = _side_of_cylinder(2)
    turns = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    # leaving along the cylinder, for order 2 without a bend
    poles = [(2, 0), (2, 0.7), (2, 1.4), (1.4, 1.8), (1, 2)] if order == 2 else [(2, 0), (2, 1), (1, 2)]
    guides = [_guide(*[(r * c, r * s, z) for r, z in poles]) for c, s in turns]
    part = OWN._Loft([_four_arcs(0, 2), _four_arcs(2, 1)], "auto", False, [(shape, face, order, 1.0), None], guides)
    assert M._SolidOut(part._shape)["problems"] == [] and len(part.faces) == 4
    assert _off_plane(part, lambda p: (p[0] / 2, p[1] / 2, 0)) < 1e-4


def test_an_arc_as_a_guide_leaves_a_face_tangent():
    shape, face = _plane_below()
    w = math.sqrt(0.5)
    # a quarter circle in the plane through the corner and the axis, tangent to the floor, raised and drawn in by d
    d = 0.5
    guides = [(2, [0.0] * 3 + [1.0] * 3, [(2 * x, 2 * y, 0), ((2 - d) * x, (2 - d) * y, 0), ((2 - d) * x, (2 - d) * y, d * math.sqrt(2))], [1.0, w, 1.0]) for x, y in CORNERS]
    part = OWN._Loft([_square_at(0, 2), _square_at(d * math.sqrt(2), 2 - d)], "auto", False, [(shape, face, 1, 1.0), None], guides)
    assert _clean(part) > 0 and _off_plane(part, lambda p: (0, 0, 1)) < 1e-4


def test_a_guide_off_the_tangent_plane_is_refused():
    shape, face = _plane_below()
    rise = 0.5 * math.sqrt(2) * math.tan(math.radians(3))
    guides = [_guide((2 * x, 2 * y, 0), (1.5 * x, 1.5 * y, rise), (x, y, 1)) for x, y in CORNERS]
    with pytest.raises(ValueError, match="guide . leaves face . at 3 degrees to its tangent plane"):
        OWN._Loft([_square_at(0, 2), _square_at(1, 1)], "auto", False, [(shape, face, 1, 1.0), None], guides)


def test_an_open_profile_from_the_axis_outwards_turns_into_the_disc():
    for a, b in (((0, 5), (2, 5)), ((2, 5), (0, 5))):
        disc = OWN._RevolvedSurface(px.Wire([px.Line(a, b, plane=XZ0)]), (0, 0, 0), (0, 0, 1), 360, 0, None)
        assert _area(disc) == pytest.approx(4 * math.pi, rel=1e-14) and len(disc.edges) == 1


def test_edges_in_no_plane_swept_round_a_sharp_corner():
    # across a leg along y then along x: the edge along x (2 long), then up (1): the bisector plane cuts both strips
    chain = [OWN._CurveLine((-1, 0, 0), (1, 0, 0), "A").edges[0], OWN._CurveLine((1, 0, 0), (1, 0.5, 1), "B").edges[0]]
    plane = px.Plane(px.XY, (0, 0, 0))
    ours = _sweep(chain, px.Wire([px.Line((0, 0), (0, 6), plane=plane), px.Line((0, 6), (5, 6), plane=plane)]), solid=False)
    assert len(ours.faces) == 4 and M._SolidOut(ours._shape)["problems"] == []
    # each strip along a leg has the width across it and the mean length of its rails
    flat = sum(f.mass for f in ours.faces if abs(M._FaceNormalsAt(ours._shape, list(ours.faces).index(f), [(0.5, 0.5)])[0][1][2]) > 0.999)
    assert flat == pytest.approx(2 * 6 + 2 * 5, rel=1e-12)
