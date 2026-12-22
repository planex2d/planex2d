# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.Face on the own kernel: the plane's face, the four-piece Coons patch, the n-sided fill about a centre."""
import math

import pytest

import planex as px
from planex import _planex as _pl
from planex import px3  # noqa: F401  (attaches the part methods to the own kernel's shapes)

own = _pl._px3own


def curve(a, b):
    return (1, [0.0, 0.0, 1.0, 1.0], [tuple(a), tuple(b)], [])


def polygon(points):
    return [curve(points[k], points[(k + 1) % len(points)]) for k in range(len(points))]


def circle(radius, tilt):
    w = math.sqrt(0.5)
    xy = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0)]
    poles = [(radius * x, radius * y * math.cos(tilt), radius * y * math.sin(tilt)) for x, y in xy]
    return (2, [0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1], poles, [1, w, 1, w, 1, w, 1, w, 1])


def facts(pieces, through=()):
    shape = own._FillShape(pieces, None, list(through), [], None)
    return _pl._SolidOut(shape, [])


def skew_pentagon():
    return [(math.cos(2 * math.pi * k / 5), math.sin(2 * math.pi * k / 5), 0.2 * math.cos(4 * math.pi * k / 5)) for k in range(5)]


def test_four_lines_are_a_bilinear_patch():
    points = [(0, 0, 0), (1, 0, 0), (1, 1, 1), (0, 1, 0)]
    facts_ = facts(polygon(points))
    assert facts_["counts"][:3] == (4, 4, 1)
    assert facts_["problems"] == []
    part = own._Face(polygon(points), None, [], [], None)
    assert part.Measure()["area"] == pytest.approx(1.2807892752734, rel=1e-12)


def test_planar_face_with_a_hole():
    a, r = 2.0, 0.5
    square = px.Wire([px.Line((0, 0), (a, 0)), px.Line((a, 0), (a, a)), px.Line((a, a), (0, a)), px.Line((0, a), (0, 0))])
    hole = px.Wire([px.Circle((1.0, 1.0), r)])
    part = own._Face([square, hole], None, [], [], None)
    assert part.Measure()["area"] == pytest.approx(a * a - math.pi * r * r, rel=1e-13)


def test_regular_pentagon_is_one_planar_face():
    n, side = 5, 1.0
    radius = side / (2 * math.sin(math.pi / n))
    points = [(radius * math.cos(2 * math.pi * k / n), radius * math.sin(2 * math.pi * k / n)) for k in range(n)]
    wire = px.Wire([px.Line(points[k], points[(k + 1) % n]) for k in range(n)])
    shape = own._FillShape([wire], None, [], [], None)
    assert _pl._SolidOut(shape, [])["counts"][:3] == (5, 5, 1)
    assert own._Face([wire], None, [], [], None).Measure()["area"] == pytest.approx(5 * side**2 / (4 * math.tan(math.pi / 5)), rel=1e-13)


def test_skew_pentagon_has_five_faces_about_one_centre():
    out = facts(polygon(skew_pentagon()))
    assert out["counts"][:3] == (6, 10, 5)
    assert out["problems"] == []


def test_skew_pentagon_through_a_point():
    out = facts(polygon(skew_pentagon()), through=[(0.1, 0.05, 0.3)])
    assert out["counts"][:3] == (6, 10, 5)
    assert out["problems"] == []


def test_a_triangle_is_one_planar_face():
    assert facts(polygon(skew_pentagon()[:3]))["counts"][:3] == (3, 3, 1)


def test_boundary_pieces_must_meet():
    pieces = polygon([(0, 0, 0), (1, 0, 0), (1, 1, 1), (0, 1, 0)])
    pieces[1] = curve((1, 0, 1), (1, 1, 1))
    with pytest.raises(ValueError, match="piece 1 ends .* from where piece 2 starts"):
        own._FillShape(pieces, None, [], [], None)


def test_a_one_piece_planar_rim_is_one_planar_face():
    out = facts([circle(1.0, 0.3)])
    assert out["counts"][:3] == (1, 1, 1)
    assert out["problems"] == []
    assert own._Face([circle(1.0, 0.3)], None, [], [], None).Measure()["area"] == pytest.approx(math.pi, rel=1e-13)


def test_a_skew_rim_of_two_pieces_is_cut_into_four_by_arc_length():
    def parabola(p0, p1, p2):
        return (2, [0, 0, 0, 1, 1, 1], [p0, p1, p2], [])

    # two real corners: fewer than three, so the rim is cut into four sides of equal length and filled about a centre (item 23)
    lens = [parabola((0, 0, 0), (1, 1, 0.5), (2, 0, 0)), parabola((2, 0, 0), (1, -1, 0.5), (0, 0, 0))]
    out = facts(lens)
    assert out["counts"][:3] == (5, 8, 4)
    assert out["problems"] == []


def test_a_smooth_planar_rim_in_four_pieces_is_one_planar_face():
    w = math.sqrt(0.5)

    def quarter(k):
        t = k * math.pi / 2
        c, s = math.cos(t), math.sin(t)
        return (2, [0, 0, 0, 1, 1, 1], [(c, s, 0.0), (c - s, s + c, 0.0), (-s, c, 0.0)], [1.0, w, 1.0])

    # coplanar pieces and no faces: the plane's own face, its edges the four pieces
    facts_ = _pl._SolidOut(own._FillShape([quarter(k) for k in range(4)], None, [], [], None), [])
    assert facts_["counts"][:3] == (4, 4, 1)
    assert facts_["problems"] == []
