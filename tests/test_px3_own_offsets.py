# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The own kernel's thick sheets and offsets: thickness against curvature, round corners at uneven angles, faces with a pole."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401  (the views of the own shapes)

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
XZ = px.Plane(px.XZ, O)


def _volume(part):
    out = M._SolidOut(part._shape)
    assert out["problems"] == [], out["problems"]
    return sum(out["volumes"])


def _tube(r0, r1, h):
    """a cone's side between two circles as one smooth loft of three: a closed rational B-spline face"""
    circles = [px.Wire([px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z)))]) for r, z in ((r0, 0.0), (0.5 * (r0 + r1), 0.5 * h), (r1, h))]
    sheet = OWN._MultiSections(circles, [None] * 3, [], False, "auto", None, None, None)
    assert [f.kind for f in sheet.faces] == ["bspline"]
    return sheet


def _thick(sheet, t, t2=0.0):
    return OWN._ThickSurface(sheet, t, t2, px.Sharp, None)


# a cone's side of area A and height h, thickened by t to one side: t A +- pi h t^2 (its one curvature cos / r over the area)
@pytest.mark.parametrize("r1, h, t", [(0.8, 1.0, 0.1), (0.8, 1.0, 0.2), (0.8, 4.0, 0.4), (1.0, 20.0, 0.5), (0.8, 1.0, 0.5)])
def test_a_closed_rational_sheet_is_thickened(r1, h, t):
    sheet = _tube(1.0, r1, h)
    area = math.pi * (1.0 + r1) * math.hypot(h, 1.0 - r1)
    assert _volume(_thick(sheet, t, t)) == pytest.approx(2.0 * t * area, rel=1e-9)
    one, other = sorted((_volume(_thick(sheet, t)), _volume(_thick(sheet, 0.0, t))))
    assert (one, other) == pytest.approx((t * area - math.pi * h * t * t, t * area + math.pi * h * t * t), rel=1e-9)


def test_a_sheet_thicker_than_its_radius_is_refused():
    with pytest.raises(ValueError):
        _thick(_tube(1.0, 1.0, 2.0), 1.05, 1.05)


def test_a_sheet_folded_back_beside_itself():
    fold = px.Wire([px.BSpline([(0, 0), (2, 0), (5, 0), (5, 1.5), (2, 1.5), (0, 1.5)], degree=3, plane=XZ)])
    sheet = OWN._SweptSurface(fold, px.Wire([px.Line((0, 0), (0, 2), plane=px.Plane(px.XY, O))]), None, None, False, None, False, None, px.Sharp, None)
    area = sum(f.mass for f in sheet.faces)
    assert _volume(_thick(sheet, 0.1, 0.1)) == pytest.approx(0.2 * area, rel=1e-9)
    with pytest.raises(ValueError):
        _thick(sheet, 0.8, 0.8)


def _box(corner, dx, dy, dz):
    return OWN._Part(M._BoxSolid(corner, Z, X, dx, dy, dz), "")


def _l_block(angle, tilts):
    """an L of height 3, its notch at an angle, its top turned about X and then Y through the origin's top point"""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    up = (1.5 + 2.5 * c, 1.5 + 2.5 * s)
    pts = [(0, 0), (4, 0), (4, 1.5), (1.5, 1.5), up, (0, up[1])]
    solid = M._ExtrudedSolid(px.Face([px.Line(pts[k], pts[(k + 1) % 6]) for k in range(6)]), O, Z, X, 6)
    tool = M._BoxSolid((-10.0, -10.0, 0.0), Z, X, 20.0, 20.0, 10.0)
    for axis, tilt in zip((X, (0.0, 1.0, 0.0)), tilts):
        if tilt:
            tool = M._SolidTurned(tool, O, axis, tilt)
    return M._SolidBoolean(solid, M._SolidMoved(tool, (0, 0, 3)), "-")["result"]


def _wall(solid, d):
    """a wall 0.1 into the solid and d out of it, round corners: its volume and area"""
    shell = OWN._Shell(OWN._Part(solid, ""), [], 0.1, d, None, px.Round, "s")
    return _volume(shell), sum(f.mass for f in shell.faces)


# a sloped top: the notch's two tubes leave the walls at two heights. The volume grown by r is a cubic in r (the corner keeps
# its shape, every length of it r's multiple) whose derivative is the outer area, so Simpson's rule between two r is exact
@pytest.mark.parametrize("angle, tilts", [(90, (0, 0)), (90, (15, 0)), (90, (0, 15)), (90, (15, 10)), (90, (-15, 10)), (70, (15, 0)), (110, (0, -15))])
def test_round_corners_at_uneven_angles(angle, tilts):
    solid = _l_block(angle, tilts)
    (thin, a), (_, b), (thick, c) = (_wall(solid, d) for d in (0.15, 0.2, 0.25))
    whole = OWN._Part(solid, "")
    cavity = sum(f.mass for f in OWN._Shell(whole, [], 0.1, 0.0, None, px.Round, "s").faces) - sum(f.mass for f in whole.faces)
    assert thick - thin == pytest.approx(0.1 / 6.0 * (a + 4.0 * b + c) - 0.1 * cavity, rel=1e-9)


def _turned(profile):
    """a profile in the plane of X and Z turned once about Z"""
    return M._RevolvedSolid(px.Face(profile), O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0)


EGG = px.BSpline([(0, 0), (2, 0), (2.5, 2), (0, 2)], degree=3)
DOME = px.BSpline([(2, 0), (2, 1.5), (1, 2), (0, 2)], degree=3)


def _egg():
    """one spline face, smooth at both of its poles"""
    return _turned([EGG, px.Line((0, 2), (0, 0))])


def _dome():
    """a spline face upright at its rim and smooth at its pole, over a disc"""
    return _turned([DOME, px.Line((0, 2), (0, 0)), px.Line((0, 0), (2, 0))])


def _turned_measures(curve, d, half_line=0.0):
    """volume and area of the profile moved by d along its outer normal and turned about Z, by Gauss points on its span"""
    x, w = np.polynomial.legendre.leggauss(60)
    P = np.array(curve, float)
    t, w = 0.5 * (x + 1.0), 0.5 * w
    basis = [(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t ** 2 * (1 - t), t ** 3]
    r, z = (sum(b * p for b, p in zip(basis, P[:, k])) for k in (0, 1))
    first = np.diff(P, axis=0) * 3
    low = [(1 - t) ** 2, 2 * t * (1 - t), t ** 2]
    dr, dz = (sum(b * p for b, p in zip(low, first[:, k])) for k in (0, 1))
    second = np.diff(first, axis=0) * 2
    ddr, ddz = (sum(b * p for b, p in zip([1 - t, t], second[:, k])) for k in (0, 1))
    speed = np.hypot(dr, dz)
    curvature = (dr * ddz - dz * ddr) / speed ** 3
    r1, dz1, ds1 = r + d * dz / speed, dz * (1 + d * curvature), speed * (1 + d * curvature)
    return math.pi * np.sum(w * r1 ** 2 * dz1), 2 * math.pi * np.sum(w * r1 * ds1)


# the normal beside a pole from the poles over the distance from the row: the wall between the profile and the moved one
@pytest.mark.parametrize("t, outside", [(0.1, 0.0), (0.05, 0.2), (0.0625, 0.1)])
def test_a_shell_of_a_spline_body_smooth_at_its_poles(t, outside):
    poles = [(0, 0), (2, 0), (2.5, 2), (0, 2)]
    whole = OWN._Part(_egg(), "")
    shell = OWN._Shell(whole, [], t, outside, None, px.Sharp, "s")
    (small, inner), (large, outer) = _turned_measures(poles, -t), _turned_measures(poles, outside)
    assert _volume(shell) == pytest.approx(large - small, rel=1e-10)
    assert sum(f.mass for f in shell.faces) == pytest.approx(inner + outer, rel=1e-10)


def test_a_dome_hollowed_and_opened():
    whole = OWN._Part(_dome(), "")
    shell = OWN._Shell(whole, [f for f in whole.faces if f.kind == "plane"], 0.1, 0.0, None, px.Sharp, "s")
    # the inside runs down to the disc's plane, the profile upright there
    assert whole.mass - _volume(shell) == pytest.approx(_turned_measures([(2, 0), (2, 1.5), (1, 2), (0, 2)], -0.1)[0], rel=1e-10)


def test_an_offset_past_the_curvature_at_the_pole_is_refused():
    with pytest.raises(ValueError):
        OWN._Shell(OWN._Part(_egg(), ""), [], 1.5, 0.0, None, px.Sharp, "s")


def test_the_offset_of_a_pointed_spline_body_is_refused_by_name():
    nose = _turned([px.BSpline([(0, 0), (1, 0.5), (1.5, 1.5), (0, 2)], degree=3), px.Line((0, 2), (0, 0))])
    with pytest.raises(ValueError, match="comes to a point at"):
        OWN._Shell(OWN._Part(nose, ""), [], 0.05, 0.0, None, px.Sharp, "s")


def test_a_shell_of_a_ball_drawn_as_a_rational_spline():
    w = math.sqrt(0.5)
    half = px.BSpline([(0, -1), (1, -1), (1, 0), (1, 1), (0, 1)], [0, 0, 0, 1, 1, 2, 2, 2], 2, weights=[1, w, 1, w, 1])
    whole = OWN._Part(_turned([half, px.Line((0, 1), (0, -1))]), "")
    assert [f.kind for f in whole.faces] == ["bspline"]
    shell = OWN._Shell(whole, [], 0.05, 0.1, None, px.Sharp, "s")
    assert _volume(shell) == pytest.approx(4.0 / 3.0 * math.pi * (1.1 ** 3 - 0.95 ** 3), rel=1e-10)


def _hollow_egg():
    return OWN._Shell(OWN._Part(_egg(), ""), [], 0.1, 0.1, None, px.Sharp, "s")


def test_the_moved_pole_lies_on_the_axis():
    shell = _hollow_egg()
    heights = sorted(v.center[2] for v in shell.vertices if math.hypot(v.center[0], v.center[1]) < 1e-14)
    assert heights == pytest.approx([-0.1, 0.1, 1.9, 2.1], abs=1e-14)


def test_a_dome_filleted_along_its_rim():
    whole = _dome()
    rim = [e._index for e in OWN._Part(whole, "").edges if e.mass > 1.0 and e.kind == "circle"]
    rounded = M._SolidFillet(whole, rim, 0.3)
    assert M._SolidOut(rounded)["problems"] == []
    theirs = M._SolidOcc(whole)
    theirs = theirs.MakeFillet([e for e in theirs.edges if e.mass == pytest.approx(4 * math.pi, rel=1e-6)], 0.3)
    assert OWN._Part(rounded, "").mass == pytest.approx(theirs.mass, rel=1e-6)


def test_a_sheet_smooth_at_its_pole_is_thickened():
    # upright at the rim: the walls between the two moved profiles
    slab = _thick(OWN._RevolvedSurface(DOME, O, (0.0, 1.0, 0.0), 360, 0, None), 0.05, 0.05)
    poles = [(2, 0), (2, 1.5), (1, 2), (0, 2)]
    assert _volume(slab) == pytest.approx(_turned_measures(poles, 0.05)[0] - _turned_measures(poles, -0.05)[0], rel=1e-9)


# a plane that touches the thickened ring's rims and crosses its faces: not told apart yet, refused and never left uncut with a warning
def test_a_cut_of_a_moved_rational_face_not_settled_is_refused_by_name():
    ring = OWN._RevolvedSurface(px.BSpline([(1, 0), (2, 0), (2.5, 2), (1, 2)], degree=3), O, (0.0, 1.0, 0.0), 360, 0, None)
    half = OWN._Part(M._BoxSolid((-5.0, -5.0, 1.0), Z, X, 10.0, 10.0, 20.0), "")
    with pytest.raises(ValueError, match="a cut with a moved B-spline face or a thickened sheet's side is not settled"):
        _thick(ring, 0.1, 0.1) - half
