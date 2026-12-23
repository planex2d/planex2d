# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own kernel: a bar level with a ring, cones joined all the way round, a wall that goes on beside a line a bore touches, two spline outlines turned against each other; volumes by hand or by the parts' own sums."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
assert px3.Shape


def boolean(a, op, b):
    r = M._OwnBoolean(a._shape, b._shape, op)
    assert not isinstance(r, str), r
    assert M._SolidOut(r)["problems"] == []
    return r


def volume(s):
    return sum(M._SolidOut(s)["volumes"])


def ring_and_bar(h, q):
    # the common volume of the ring of 19 and 3 about z and the bar of radius q along x at y = h: over the bar's section the ring's two lengths along x
    total, n = 0.0, 400
    for i in range(n):
        s = q * (0.5 - 0.5 * math.cos(math.pi * (i + 0.5) / n))
        ds = q * 0.5 * math.sin(math.pi * (i + 0.5) / n) * math.pi / n
        for k in range(n):
            t = 2 * math.pi * (k + 0.5) / n
            y, z = h + s * math.cos(t), s * math.sin(t)
            if abs(z) < 3:
                w = math.sqrt(9 - z * z)
                total += 2 * (math.sqrt((19 + w) ** 2 - y * y) - math.sqrt((19 - w) ** 2 - y * y)) * s * ds * 2 * math.pi / n
    return total


@pytest.mark.parametrize("h, q", [(0, 1), (1, 2), (10, 2)])
@pytest.mark.parametrize("is_turned", [False, True])
def test_a_bar_in_a_rings_middle_plane(h, q, is_turned):
    ring, bar = OWN.Torus((0, 0, 0), 19, 3), OWN.Cylinder((-40, h, 0), (40, h, 0), q)
    if is_turned:
        ring, bar = (s.Rotated((0, 0, 0), (0.3, -0.5, 0.8), 37).Translated((1, 2, 3)) for s in (ring, bar))
    common = ring_and_bar(h, q)
    assert volume(boolean(ring, "*", bar)) == pytest.approx(common, rel=1e-5)
    assert volume(boolean(ring, "+", bar)) == pytest.approx(2 * math.pi ** 2 * 19 * 9 + math.pi * q * q * 80 - common, rel=1e-6)


def chamfered_hexagon():
    # read back from OCC: every face of the chamfer's cone with a window of its own
    tip = 8 + 10 * math.cos(math.pi / 6) / math.tan(math.radians(60))
    bottom, top = (tip + 5) * math.tan(math.radians(60)), 0.5 * (tip - 8) * math.tan(math.radians(60))
    corners = [(10 * math.cos(math.pi * k / 3), 10 * math.sin(math.pi * k / 3)) for k in range(6)]
    prism = OWN.Pad(px.Face([px.FromPolyline(corners, closed=True)]), 8)
    cone = OWN.Cone((0, 0, -5), bottom, top, tip - 0.5 * (tip - 8) + 5)
    return M._FromOccShape(M._SolidOcc(OWN._Intersect([prism, cone], True, None)._shape), "nut")


@pytest.mark.parametrize("degrees", [15, 90])
def test_a_chamfered_hexagon_and_its_turned_copy(degrees):
    a = chamfered_hexagon()
    b = a.Rotated((0, 0, 0), (0, 0, 1), degrees)
    one = volume(a._shape)
    assert volume(boolean(a, "+", b)) + volume(boolean(a, "*", b)) == pytest.approx(2 * one, rel=1e-9)


@pytest.mark.parametrize("x", [0, -5])
def test_a_wall_goes_on_beside_a_line_a_bore_touches(x):
    # the bore of 10 touches the block's sides y = -10 and x = 10; the tool's side lies in the plane x = 0 through the first line
    block = OWN._Subtract([OWN.Box((-20, -10, 0), 30, 21, 40), OWN.Cylinder((0, 0, -1), (0, 0, 41), 10)], True, None)
    tool = OWN.Box((x, -30, 5), 5, 60, 10)
    assert volume(boolean(block, "+", tool)) == pytest.approx(15540.240863131, rel=1e-10)


def halves_turned(poles, degrees, shift, height, n=6000):
    """an outline y = +-g(x) of two B-spline halves, extruded by height, and the same turned about x and moved along it: at each x two rectangles, clipped"""
    knots = [0.0] * 3 + [i / (len(poles) - 3) for i in range(len(poles) - 2)] + [1.0] * 3

    def at(t):
        j = max(i for i in range(3, len(poles)) if knots[i] <= t) if t < 1 else len(poles) - 1
        q = [np.array(poles[i], float) for i in range(j - 3, j + 1)]
        for r in range(1, 4):
            for i in range(3, r - 1, -1):
                w = (t - knots[i + j - 3]) / (knots[i + 1 + j - r] - knots[i + j - 3])
                q[i] = (1 - w) * q[i - 1] + w * q[i]
        return q[3]

    curve = np.array([at(t) for t in np.linspace(0, 1, 4001)])[::-1]
    a, total = math.radians(degrees), 0.0
    lo, hi = max(curve[0][0], curve[0][0] + shift), min(curve[-1][0], curve[-1][0] + shift)
    for k in range(n):
        s = math.pi * (k + 0.5) / n
        x = (lo + hi) / 2 - (hi - lo) / 2 * math.cos(s)
        g, h = np.interp([x, x - shift], curve[:, 0], curve[:, 1])
        p = [(-g, 0.0), (g, 0.0), (g, height), (-g, height)]
        for nx, ny, c in ((math.cos(a), math.sin(a), h), (-math.cos(a), -math.sin(a), h), (-math.sin(a), math.cos(a), height), (math.sin(a), -math.cos(a), 0.0)):
            out = []
            for (x0, y0), (x1, y1) in zip(p, p[1:] + p[:1]):
                d0, d1 = nx * x0 + ny * y0 - c, nx * x1 + ny * y1 - c
                if d0 <= 0:
                    out.append((x0, y0))
                if (d0 < 0) != (d1 < 0) and d0 != d1:
                    out.append((x0 + (x1 - x0) * d0 / (d0 - d1), y0 + (y1 - y0) * d0 / (d0 - d1)))
            p = out
        total += abs(sum(u[0] * w[1] - u[1] * w[0] for u, w in zip(p, p[1:] + p[:1]))) / 2 * math.sin(s)
    return total * (hi - lo) / 2 * math.pi / n


@pytest.mark.parametrize("degrees, shift", [(30, 0.5), (45, 1.0)])
def test_two_spline_outlines_turned_against_each_other_about_their_axis(degrees, shift):
    # the cut leaves the flank's border where it turns back: one place, not two
    poles = [(10, 0), (10, 4), (6, 8), (0, 9), (-6, 8), (-10, 4), (-10, 0)]
    body = OWN.Pad(px.Wire([px.BSpline(poles), px.BSpline([(x, -y) for x, y in reversed(poles)])]).Face(), 12)
    other = body.Rotated((0, 0, 0), (1, 0, 0), degrees).Translated((shift, 0, 0))
    common = volume(boolean(body, "*", other))
    assert common == pytest.approx(halves_turned(poles, degrees, shift, 12), rel=1e-6)
    assert volume(boolean(body, "+", other)) == pytest.approx(2 * body.mass - common, rel=1e-9)
    assert volume(boolean(body, "-", other)) == pytest.approx(body.mass - common, rel=1e-9)


@pytest.mark.parametrize("degrees", [1, 15, 45])
def test_a_hexagon_with_a_steep_cone_at_both_ends(degrees):
    # its corners at z = 13.5 lie on a fitted edge (a hyperbola), the flat and the end
    corners = [(13.5 / math.cos(math.pi / 6) * math.cos(math.pi * k / 3), 13.5 / math.cos(math.pi / 6) * math.sin(math.pi * k / 3)) for k in range(6)]
    a = OWN.Pad(px.Face([px.FromPolyline(corners, closed=True)]), 14) * OWN.Cone((0, 0, 0.5), 27, 0, 27) * OWN.Cone((0, 0, -13.5), 0, 27, 27)
    b = a.Rotated((0, 0, 0), (0, 0, 1), degrees)
    assert volume(boolean(a, "+", b)) + volume(boolean(a, "*", b)) == pytest.approx(2 * volume(a._shape), rel=1e-9)


@pytest.mark.parametrize("degrees", [0, 30, 180])
def test_a_shaft_that_stands_on_a_cones_own_circle(degrees):
    # the shaft's rim lies in the cone's wall, its seam beside the cone's
    cone = OWN.Cone((0, 0, 0), 3, 0, 0.3).Rotated((0, 0, 0), (0, 0, 1), degrees)
    shaft = OWN.Cylinder((0, 0, 0.225), (0, 0, 2), 0.75)
    tip = math.pi * 0.75 ** 2 * 0.075 / 3
    assert volume(boolean(cone, "+", shaft)) == pytest.approx(math.pi * 9 * 0.3 / 3 + math.pi * 0.75 ** 2 * 1.775 - tip, rel=1e-10)
    assert volume(boolean(cone, "*", shaft)) == pytest.approx(tip, rel=1e-10)


@pytest.mark.parametrize("angle", [0.1, 0.257, 0.728])
def test_a_line_drawn_on_a_face_whose_hole_touches_its_side(angle):
    # after the union the hole is one circle that begins where it touches; the line runs across the face beside it
    c, s = math.cos(angle), math.sin(angle)

    def at(x, y):
        return (x * c - y * s, x * s + y * c)

    def pad(points, height, *holes):
        wire = px.Wire([px.Line(p, q) for p, q in zip(points, points[1:] + points[:1])])
        return OWN._Part(M._ExtrudedSolid(px.Face([wire, *holes]), (0, 0, 0), (0, 0, 1), (1, 0, 0), height), "")

    plate = pad([at(0, 0), at(14, 0), at(14, 12), at(0, 12)], 3.0, px.Circle(at(7, 2), 2, reverse=True))
    side = pad([at(-3, 5), at(1, 5), at(1, 7), at(-3, 7)], 2.0)
    body = OWN._Unify([plate, side], True, None)
    line = OWN._PolylineCurve([(*at(-1, 9), 3.0), (*at(15, 9), 3.0)], False, {}, "L")
    assert len(body.Imprinted(line).faces) == len(body.faces) + 1
