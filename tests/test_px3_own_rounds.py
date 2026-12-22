# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""Fillets and chamfers of px3's own kernel beyond the plain cases: B-spline faces that are exactly flat or round, closed
chains of several edges."""
import contextlib
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3occ

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)


def edges(shape, wanted):
    return [e._index for e in OWN._Part(shape, "").edges if wanted(e)]


def kinds(shape):
    return sorted(f.kind for f in OWN._Part(shape, "").faces)


def volume(shape):
    out = M._SolidOut(shape)
    assert out["problems"] == [] and all(v is not None and v > 0 for v in out["volumes"]), (out["problems"], out["volumes"])
    return sum(out["volumes"])


def block(is_spline):
    s = px.QuickSketch(px.XY).Move((5, 0))
    s = s.Spline([(10, 0)]) if is_spline else s.Line((10, 0))
    return M._ExtrudedSolid(s.Line((10, 20)).Line((0, 20)).Close().Face(), O, Z, X, 5)


def arched(is_spline, middle=12.0):
    """20 x 10 with the top side an arc through (10, middle), the arc a circle's or the same as a rational B-spline"""
    if not is_spline:
        return px.QuickSketch(px.XY).Line((20, 0)).Line((20, 10)).Arc((0, 10), through=(10, middle)).Line((0, 0)).Close().Face()
    rise = middle - 10.0
    radius = (100.0 + rise * rise) / (2.0 * abs(rise))
    w = (radius - abs(rise)) / radius
    pole = 10.0 + math.copysign(100.0 / (radius - abs(rise)), rise)
    lines = px.FromPolyline([(0.0, 10.0), (0.0, 0.0), (20.0, 0.0), (20.0, 10.0)])
    return px.Face([px.Wire([lines, px.BSpline([(20.0, 10.0), (10.0, pole), (0.0, 10.0)], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, [1.0, w, 1.0])])])


def turned(is_spline):
    """a cone frustum about x, radius 5 at x = 0 to 8 at x = 20"""
    s = px.QuickSketch(px.XY).Line((20, 0)).Line((20, 8))
    s = s.Spline([(0, 5)]) if is_spline else s.Line((0, 5))
    return M._RevolvedSolid(s.Line((0, 0)).Close().Face(), O, Z, X, (0.0, 0.0), (1.0, 0.0), 360.0)


def is_front_top(e):
    return e.start[1] == e.end[1] == 0 and e.start[2] == e.end[2] == 5


def test_a_round_on_a_flat_b_spline_face_is_a_cylinder():
    flat, spline = block(False), block(True)
    assert "bspline" in kinds(spline)
    ours, plain = M._SolidFillet(spline, edges(spline, is_front_top), 2.0), M._SolidFillet(flat, edges(flat, is_front_top), 2.0)
    assert "cylinder" in kinds(ours) and "fillet" not in kinds(ours)
    assert volume(ours) == pytest.approx(volume(plain), rel=1e-12)


@pytest.mark.parametrize("middle", [12.0, 8.0])
def test_rounds_on_a_round_b_spline_face_are_those_of_the_cylinder(middle):
    # the arc bulging out and hollow: the B-spline face's normal and the cylinder's agree on one and are opposite on the other
    made = []
    for is_spline in (False, True):
        shape = M._ExtrudedSolid(arched(is_spline, middle), O, Z, X, 8)
        made.append(M._SolidFillet(shape, edges(shape, lambda e: True), 0.5))
    assert "fillet" not in kinds(made[1])
    assert sorted("cylinder" if k == "bspline" else k for k in kinds(made[1])) == kinds(made[0])
    assert volume(made[1]) == pytest.approx(volume(made[0]), rel=1e-11)


@pytest.mark.parametrize("chamfer", [False, True])
def test_the_rim_of_a_conical_b_spline_face_rounds_as_the_cone_s(chamfer):
    made = []
    for is_spline in (False, True):
        shape = turned(is_spline)
        assert ("bspline" in kinds(shape)) == is_spline
        part = OWN._Part(shape, "Cone")
        rim = [e for e in part.edges if abs(e.center[0] - 20) < 1e-9 and e.start[0] == e.end[0]]
        assert len(rim) == 1
        made.append((part.Chamfered(rim, 1.0) if chamfer else part.Filleted(rim, 1.0))._shape)
    assert "fillet" not in kinds(made[1]) and "cone" in kinds(made[1]) if chamfer else "torus" in kinds(made[1])
    assert volume(made[1]) == pytest.approx(volume(made[0]), rel=1e-11)


def test_a_chamfer_on_a_flat_b_spline_face():
    volumes = []
    for is_spline in (False, True):
        part = OWN._Part(block(is_spline), "Block")
        volumes.append(volume(part.Chamfered([e for e in part.edges if is_front_top(e)], 1.0, d2=2.0)._shape))
    assert volumes[1] == pytest.approx(volumes[0], rel=1e-12)


def test_a_circular_round_ends_on_a_curved_b_spline_face():
    # the arc's round a torus, its one end on a plane, the other on a curved B-spline side; the same round on the arc run on
    # to x = -2, cut to the shape afterwards
    s = px.QuickSketch(px.XY).Line((20, 0)).Line((20, 10)).Arc((0, 10), through=(10, 12))
    shape = M._ExtrudedSolid(s.Spline([(1.5, 5), (0, 0)]).Close().Face(), O, Z, X, 8)
    is_arc = lambda e: e.kind != "line" and abs(e.start[2] - 8) + abs(e.end[2] - 8) < 1e-9 and min(e.start[1], e.end[1]) > 9
    assert len(edges(shape, is_arc)) == 1
    ours = M._SolidFillet(shape, edges(shape, is_arc), 0.5)
    assert "torus" in kinds(ours)
    y = -14 + math.sqrt(26**2 - 12**2)
    longer = px.QuickSketch(px.XY).Move((-2, 0)).Line((20, 0)).Line((20, 10)).Arc((-2, y), through=(10, 12)).Close().Face()
    longer = M._ExtrudedSolid(longer, O, Z, X, 8)
    longer = M._SolidFillet(longer, edges(longer, is_arc), 0.5)
    tool = px.QuickSketch(px.XY).Move((0, 0)).Line((30, 0)).Line((30, 20)).Line((0, 20)).Line((0, 10)).Spline([(1.5, 5), (0, 0)]).Close().Face()
    tool = M._SolidMoved(M._ExtrudedSolid(tool, O, Z, X, 10), (0.0, 0.0, -1.0))
    cut = M._SolidBoolean(longer, tool, "*")
    assert not cut["refused"], cut["refused"]
    assert volume(ours) == pytest.approx(volume(cut["result"]), rel=1e-9)


def tilted_cut(split=()):
    """a cylinder r 5 cut by a plane at 20 degrees through (0, 0, 8): the Boolean leaves its rim in two edges; the first split
    by vertices at the fractions"""
    c, s = math.cos(math.radians(20)), math.sin(math.radians(20))
    x, n = (c, 0.0, -s), (s, 0.0, c)
    tool = M._BoxSolid((-15 * x[0], -15.0, 8 - 15 * x[2]), n, x, 30.0, 30.0, 30.0)
    shape = M._SolidBoolean(M._CylinderSolid(O, Z, X, 5.0, 12.0), tool, "-")["result"]
    rim = edges(shape, is_rim)
    assert len(rim) == 2
    return M._SolidWithVertices(shape, rim[0], list(split)) if split else shape


def is_rim(e):
    return e.bounding_box[0][2] > 1 and e.kind != "line"


def rounded_top(radius, r, rho, phi):
    """how far under its top plane, falling along x at 20 degrees from (0, 0, 0), a cylinder's round of radius r lies at (rho, phi), outside the
    contact line on the plane: the highest of the balls whose centres lie r inside the cylinder and r under the plane"""
    slope, cosine = math.tan(math.radians(20)), math.cos(math.radians(20))
    x, y, theta = rho * np.cos(phi), rho * np.sin(phi), phi.copy()
    for _ in range(12):
        cx, cy = (radius - r) * np.cos(theta), (radius - r) * np.sin(theta)
        root = np.sqrt(r * r - (x - cx) ** 2 - (y - cy) ** 2)
        d1, d2 = 2 * (y * cx - x * cy), -2 * (x * cx + y * cy)
        theta = theta - (cy * slope + d1 / (2 * root)) / (cx * slope + d2 / (2 * root) - d1 * d1 / (4 * root**3))
    cx, cy = (radius - r) * np.cos(theta), (radius - r) * np.sin(theta)
    return -x * slope - (-r / cosine - cx * slope + np.sqrt(r * r - (x - cx) ** 2 - (y - cy) ** 2))


def round_begins(radius, r, phi):
    """the contact line on the plane"""
    sine = math.sin(math.radians(20))
    b = -2 * np.cos(phi) * r * sine
    return (-b + np.sqrt(b * b - 4 * ((r * sine) ** 2 - (radius - r) ** 2))) / 2


def tilted_round_volume(r):
    """tilted_cut's volume with its rim rounded: Gauss-Legendre from the contact line to rho = 5 (5 - rho = s^2, the root there smooth), round
    the axis by the trapezoidal rule"""
    x, w = np.polynomial.legendre.leggauss(40)
    phi = np.repeat(((np.arange(64) + 0.5) * 2 * math.pi / 64)[:, None], 40, 1)
    s1 = np.sqrt(5 - round_begins(5, r, phi))
    s = s1 * (1 + x) / 2
    rho = 5 - s * s
    return math.pi * 25 * 8 - float((rounded_top(5, r, rho, phi) * rho * 2 * s * w * s1 / 2).sum()) * 2 * math.pi / 64


def test_a_closed_chain_of_several_edges_rounds_however_it_is_split():
    whole = tilted_cut()
    one = volume(M._SolidFillet(whole, edges(whole, is_rim), 0.8))
    assert one == pytest.approx(tilted_round_volume(0.8), rel=1e-11)
    for split in ((0.5,), (0.31, 0.72)):
        shape = tilted_cut(split)
        rim = edges(shape, is_rim)
        assert len(rim) == len(split) + 2
        assert volume(M._SolidFillet(shape, rim[:1], 0.8)) == pytest.approx(one, rel=1e-12)
        assert volume(M._SolidFillet(shape, rim, 0.8)) == pytest.approx(one, rel=1e-12)


def extruded(points, h):
    return M._ExtrudedSolid(px.Face([px.Line(points[i], points[(i + 1) % len(points)]) for i in range(len(points))]), O, Z, X, h)


def at_corner(shape, corner):
    """the edges ending at the point, the upright one first"""
    part = OWN._Part(shape, "")
    found = [e for e in part.edges if min(math.dist(e.start, corner), math.dist(e.end, corner)) < 1e-9]
    assert len(found) == 3
    return [e._index for e in sorted(found, key=lambda e: -abs(e.start[2] - e.end[2]))]


R = 0.3
SECTION = (1 - math.pi / 4) * R * R  # between a square corner and its round
CENTROID = R * (10 - 3 * math.pi) / (12 - 3 * math.pi)  # that section's centroid from either wall


def turn(straight):
    """the round along two edges of that length each, joined round a quarter turn of radius R (Pappus)"""
    return SECTION * (2 * (straight - R) + math.pi / 2 * (R + CENTROID))


@pytest.mark.parametrize("order", [(0, 1, 2), (1, 0, 2), (2, 1, 0)])
def test_an_inner_edge_and_the_two_outer_ones_it_meets_in_one_call(order):
    ell = extruded([(0, 0), (4, 0), (4, 2), (2, 2), (2, 4), (0, 4)], 2.0)
    corner = at_corner(ell, (2, 2, 2))
    assert volume(M._SolidFillet(ell, [corner[k] for k in order], R)) == pytest.approx(24 + SECTION * 2 - turn(2), rel=1e-12)


def test_an_outer_edge_and_the_two_inner_ones_it_meets_in_one_call():
    # a block 3 x 3 x 2 on a plate 6 x 6 x 1, its upright edge and its foot
    plate, block_ = M._BoxSolid(O, Z, X, 6.0, 6.0, 1.0), M._BoxSolid((0.0, 0.0, 1.0), Z, X, 3.0, 3.0, 2.0)
    shape = M._SolidBoolean(plate, block_, "+")["result"]
    assert volume(M._SolidFillet(shape, at_corner(shape, (3, 3, 1)), R)) == pytest.approx(54 - SECTION * 2 + turn(3), rel=1e-12)


def test_both_mixed_corners_of_a_t_in_one_call():
    tee = extruded([(0, 0), (6, 0), (6, 2), (4, 2), (4, 4), (2, 4), (2, 2), (0, 2)], 2.0)
    chosen = at_corner(tee, (4, 2, 2)) + at_corner(tee, (2, 2, 2))
    assert volume(M._SolidFillet(tee, chosen, R)) == pytest.approx(32 + 2 * (SECTION * 2 - turn(2)), rel=1e-12)


def test_a_mixed_corner_with_a_cylinder_face_as_in_two_calls():
    s = px.QuickSketch(px.XY).Line((4, 0)).Line((4, 2)).Line((2, 2)).Arc((2, 4), through=(1.8, 3)).Line((0, 4)).Close()
    shape = M._ExtrudedSolid(s.Face(), O, Z, X, 2.0)
    corner = at_corner(shape, (2, 2, 2))
    first = M._SolidFillet(shape, corner[:1], R)
    along = edges(first, lambda e: abs(e.start[1] - 2) + abs(e.end[1] - 2) + abs(e.start[2] - 2) + abs(e.end[2] - 2) < 1e-9)
    assert len(along) == 1
    assert volume(M._SolidFillet(shape, corner, R)) == pytest.approx(volume(M._SolidFillet(first, along, R)), rel=1e-12)


def chamfered(shape, chosen, d, d2=None):
    return M._SolidChamfer(shape, chosen, d, d if d2 is None else d2)


@contextlib.contextmanager
def every_chamfer_by_its_borders():
    M._ChamfersByBorders(True)
    try:
        yield
    finally:
        M._ChamfersByBorders(False)


def tilted_edge(phi):
    """tilted_cut's rim at the angle phi about the axis: its point, unit tangent and curvature vector"""
    slope = math.tan(math.radians(20))
    p = np.array([5 * math.cos(phi), 5 * math.sin(phi), 8 - 5 * math.cos(phi) * slope])
    d1 = np.array([-5 * math.sin(phi), 5 * math.cos(phi), 5 * math.sin(phi) * slope])
    d2 = np.array([-5 * math.cos(phi), -5 * math.sin(phi), 5 * math.cos(phi) * slope])
    speed = np.linalg.norm(d1)
    t = d1 / speed
    return p, t, (d2 - t * (d2 @ t)) / speed**2, speed


def tilted_chamfer_volume(d):
    """the removed section at each point E of the rim: its legs E to d on the plane (straight) and on the cylinder (that
    face's section), closed by the chord; its area and moment about E by Green's rule, turned along the rim (1 - W . k)"""
    c, s = math.cos(math.radians(20)), math.sin(math.radians(20))
    normal, x, w = np.array([s, 0.0, c]), *np.polynomial.legendre.leggauss(16)
    total, n = 0.0, 96
    for phi in (np.arange(n) + 0.5) * 2 * math.pi / n:
        e, t, k, speed = tilted_edge(phi)
        into = np.cross(normal, t)
        into = into if into @ e < 0 else -into

        def on_cylinder(q):
            angle = 0.0
            for _ in range(30):
                h = -(into * math.sin(angle) + normal * math.cos(angle)) * q
                g = h[0] * (2 * e[0] + h[0]) + h[1] * (2 * e[1] + h[1])
                turn = -(into * math.cos(angle) - normal * math.sin(angle)) * q
                angle -= g / (2 * (turn[0] * (e[0] + h[0]) + turn[1] * (e[1] + h[1])))
            return h

        flat = lambda h: np.array([h @ into, h @ normal])
        curvature = flat(k)
        a, b = into * d, on_cylinder(d)
        area, moment = 0.0, np.zeros(2)
        for q, weight in zip((1 + x) / 2, w / 2):
            step = 1e-4
            legs = [(flat(on_cylinder(q * d)), flat(on_cylinder((q + step) * d) - on_cylinder((q - step) * d)) / (2 * step)),
                    (flat(b + (a - b) * q), flat(a - b))]
            for h, dh in legs:
                cross = h[0] * dh[1] - h[1] * dh[0]
                area += weight * cross / 2
                moment = moment + h * weight * cross / 3
        total += (area - moment @ curvature) * math.copysign(1.0, area) * speed * 2 * math.pi / n
    return total


def test_the_rim_of_a_tilted_cut_chamfered():
    for split in ((), (0.5,)):
        shape = tilted_cut(split)
        made = chamfered(shape, edges(shape, is_rim)[:1], 0.3)
        # the chamfer face's borders, exported: points 0.3 from the rim, straight across it
        borders = [e for e in M._SolidOcc(made).edges if min(e.start.z, e.end.z) > 1 and e.mass > 1]
        assert len(borders) >= 2 * (2 + len(split))  # OCC lists an edge once per face
        for border in borders:
            s0, s1 = border.parameter_interval
            for s in np.linspace(s0, s1, 9):
                p = np.array(tuple(border.Value(float(s))))
                phi = math.atan2(p[1], p[0])
                for _ in range(20):
                    e, tangent, k, speed = tilted_edge(phi)
                    phi += (p - e) @ tangent / speed / (1 - (p - e) @ k)
                assert np.linalg.norm(p - tilted_edge(phi)[0]) == pytest.approx(0.3, abs=2e-8)
        assert volume(made) == pytest.approx(math.pi * 25 * 8 - tilted_chamfer_volume(0.3), rel=2e-9)


def test_a_chamfer_by_its_borders_is_the_cone_s():
    rod = M._CylinderSolid(O, Z, X, 5.0, 10.0)
    rim = edges(rod, lambda e: e.kind == "circle" and e.center[2] > 9)
    cone = chamfered(rod, rim, 0.5, 0.8)
    assert "cone" in kinds(cone)
    with every_chamfer_by_its_borders():
        fitted = chamfered(rod, rim, 0.5, 0.8)
    assert "cone" not in kinds(fitted)
    assert volume(fitted) == pytest.approx(volume(cone), abs=5e-8 * 2 * math.pi * 5)


WAVE = [(20.0, 10.0), (14.0, 10.0), (6.0, 13.0), (0.0, 13.0)]  # its two end tangents along x


def wavy():
    side = px.BSpline(WAVE, [0.0] * 4 + [1.0] * 4, 3)
    lines = px.FromPolyline([(0.0, 13.0), (0.0, 0.0), (20.0, 0.0), (20.0, 10.0)])
    return M._ExtrudedSolid(px.Face([px.Wire([lines, side])]), O, Z, X, 8), side.Measure()["length"]


def is_wavy_top(e):
    return e.kind != "line" and abs(e.start[2] - 8) + abs(e.end[2] - 8) < 1e-9


def test_a_curved_edge_of_a_b_spline_face_chamfered_with_two_lengths():
    # the wall square to the top, the turning along the edge 0 in all: the removed volume its length times the triangle; the
    # first length on the first of the edge's two faces, as on any other edge
    shape, length = wavy()
    top = edges(shape, is_wavy_top)
    assert len(top) == 1
    whole = volume(shape)
    made = chamfered(shape, top, 0.3, 0.2)
    assert volume(made) == pytest.approx(whole - length * 0.03, rel=1e-10)
    first = [f.kind for f in OWN._Part(shape, "").faces if top[0] in [e._index for e in f.edges]][0]
    on_top = 0.3 if first == "plane" else 0.2
    assert min(min(e.start[1], e.end[1]) for e in OWN._Part(made, "").edges if is_wavy_top(e)) == pytest.approx(10 - on_top, abs=1e-8)
    hole = M._CylinderSolid((10.0, 11.4, -1.0), Z, X, 0.5, 10.0)
    drilled = M._SolidBoolean(made, hole, "-")
    assert not drilled["refused"], drilled["refused"]
    assert volume(drilled["result"]) == pytest.approx(drilled["occ"]["volume"], rel=1e-6)


def test_a_chamfer_ends_on_a_cylinder():
    # the end wall taken off by a cylinder before the chamfer and after it
    shape, _ = wavy()
    end = M._CylinderSolid((-20.625, 6.5, -1.0), Z, X, 21.625, 10.0)
    after = M._SolidBoolean(chamfered(shape, edges(shape, is_wavy_top), 0.3), end, "-")
    assert not after["refused"], after["refused"]
    before = M._SolidBoolean(shape, end, "-")["result"]
    top = edges(before, lambda e: is_wavy_top(e) and max(e.start[0], e.end[0]) > 19)
    assert len(top) == 1
    assert volume(chamfered(before, top, 0.3)) == pytest.approx(volume(after["result"]), rel=1e-9)


def test_two_chamfers_meeting_at_a_corner_one_of_them_curved():
    shape, _ = wavy()
    curved, straight = edges(shape, is_wavy_top), edges(shape, lambda e: e.start[0] == e.end[0] == 20 and e.start[2] == e.end[2] == 8)
    assert len(curved) == len(straight) == 1
    both = volume(chamfered(shape, curved + straight, 0.3))
    # the solid under both chamfer faces, whichever is made first
    assert volume(chamfered(shape, straight + curved, 0.3)) == pytest.approx(both, rel=1e-9)
    alone = [volume(shape) - volume(chamfered(shape, x, 0.3)) for x in (curved, straight)]
    # at the corner square in x and y the two wedges share the part under both planes: 0.3^3 / 3 but for the wall's curvature
    assert volume(shape) - both == pytest.approx(sum(alone) - 0.3**3 / 3, abs=1e-4)


def test_a_chamfer_past_the_edge_s_centre_of_curvature_is_refused():
    side = px.BSpline([(20.0, 10.0), (10.2, 10.0), (10.0, 20.0), (9.8, 10.0), (0.0, 10.0)], [0.0] * 4 + [0.5] + [1.0] * 4, 3)
    lines = px.FromPolyline([(0.0, 10.0), (0.0, 0.0), (20.0, 0.0), (20.0, 10.0)])
    shape = M._ExtrudedSolid(px.Face([px.Wire([lines, side])]), O, Z, X, 8)
    with pytest.raises(ValueError, match=r"^Chamfer: length 1\.5 at edge \d+ near .* reaches past the edge's centre of curvature"):
        chamfered(shape, edges(shape, is_wavy_top), 1.5)


def test_an_angle_that_changes_along_the_edge_is_refused():
    part = OWN._Part(tilted_cut(), "Cut")
    with pytest.raises(ValueError, match=r"^Chamfer: angle = 30: the faces of edge \S+ meet at a changing angle"):
        part.Chamfered([e for e in part.edges if is_rim(e)][:1], 0.3, angle=30)


def thickened(sheet, t):
    return OWN._ThickSurface(OWN._Part(sheet, "T"), t, 0.0, px.Sharp, None)._shape


def flat_section(r):
    return (1 - math.pi / 4) * r * r


def test_the_rim_of_a_flat_b_spline_sheet_thickened_and_rounded():
    # the side faces of a flat sheet are planes: the round a cylinder
    from planex._partbody import _OwnPart
    part = _OwnPart(id="Sheet")
    part.Spline([(0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (10.0, 0.0, 0.0)], id="S0")
    part.Spline([(0.0, 7.0, 0.0), (5.0, 7.0, 0.0), (10.0, 7.0, 0.0)], id="S1")
    part.MultiSections(["S0", "S1"], solid=False)
    slab = OWN._ThickSurface(part.shape, 2.0, 0.0, px.Sharp, None)._shape
    assert "side" in " ".join(kinds(slab)) or "bspline" in kinds(slab), kinds(slab)
    height = max(abs(z) for corner in OWN._Part(slab, "").bounding_box for z in corner[2:]) * (1 if OWN._Part(slab, "").bounding_box[1][2] > 1 else -1)
    rim = edges(slab, lambda e: abs(e.start[1]) + abs(e.end[1]) < 1e-9 and abs(e.start[2] - height) + abs(e.end[2] - height) < 1e-9)
    assert len(rim) == 1
    made = M._SolidFillet(slab, rim, 0.5)
    assert "cylinder" in kinds(made)
    assert volume(made) == pytest.approx(140 - flat_section(0.5) * 10, rel=1e-11)


def test_the_curved_rim_of_a_flat_sheet_thickened():
    # a flat sheet with one curved border, its end tangents along x: the side face there a wall no plain kind, rolled on by its copy; the round's
    # volume the section's area along the wall, its bends in all 0
    from planex._partbody import _OwnPart
    part = _OwnPart(id="Sheet")
    part.Spline([(0.0, 0.0, 0.0), (5.0, 1.0, 0.0), (10.0, 0.5, 0.0)], tangents={0: (1, 0, 0), 2: (1, 0, 0)}, id="S0")
    part.Line((0.0, 7.0, 0.0), (10.0, 7.0, 0.0), id="S1")
    part.MultiSections(["S0", "S1"], solid=False)
    slab = OWN._ThickSurface(part.shape, 1.0, 0.0, px.Sharp, None)._shape
    whole = volume(slab)
    for level in {round(e.start[2], 9) for e in OWN._Part(slab, "").edges}:
        rim = edges(slab, lambda e: e.kind != "line" and abs(e.start[2] - level) + abs(e.end[2] - level) < 1e-9 and max(e.start[1], e.end[1]) < 2)
        assert len(rim) == 1
        length = [e.mass for e in OWN._Part(slab, "").edges if e._index == rim[0]][0]
        made = M._SolidFillet(slab, rim, 0.4)
        assert "fillet" in kinds(made)
        assert volume(made) == pytest.approx(whole - flat_section(0.4) * length, rel=1e-8)


def curved_slab(t=1.0):
    """a doubly curved loft 1 thick, its corners square: both sections leave their ends along x"""
    from planex._partbody import _OwnPart
    part = _OwnPart(id="Side")
    flat = {0: (1, 0, 0), 2: (1, 0, 0)}
    part.Spline([(0.0, 0.0, 0.0), (5.0, 0.0, 0.9), (10.0, 0.0, 0.0)], tangents=flat, id="S0")
    part.Spline([(0.0, 7.0, 0.8), (5.0, 7.0, 0.3), (10.0, 7.0, 0.8)], tangents=flat, id="S1")
    part.MultiSections(["S0", "S1"], solid=False)
    return OWN._ThickSurface(part.shape, t, 0.0, px.Sharp, None)._shape


def is_side_rim(e):
    """the curved edges of the side the second section makes (along x, y about 7)"""
    return abs(e.start[0] - e.end[0]) > 8 and min(e.start[1], e.end[1]) > 6


def test_the_rims_of_a_thickened_loft_s_side_rounded():
    slab = curved_slab()
    rim = edges(slab, is_side_rim)
    assert len(rim) == 2
    made = M._SolidFillet(slab, rim, 0.3)
    assert kinds(made).count("fillet") == 2
    theirs = px3occ.FromOCC(M._SolidOcc(slab))
    theirs = theirs.Filleted([e for e in theirs.edges if is_side_rim(e)], 0.3)
    print("rims rounded", volume(slab), volume(made), theirs.mass)
    assert volume(made) == pytest.approx(theirs.mass, rel=1e-5)


def test_rounds_of_half_the_thickness_meet_on_the_side_face_and_are_refused():
    slab = curved_slab()
    with pytest.raises(ValueError, match=r"^Fillet: "):
        M._SolidFillet(slab, edges(slab, is_side_rim), 0.55)


def along_y(points, length):
    """the (x, z) polygon from y = length down to 0"""
    face = px.Face([px.Line(points[i], points[(i + 1) % len(points)]) for i in range(len(points))])
    return M._ExtrudedSolid(face, (0.0, length, 0.0), (0.0, -1.0, 0.0), X, length)


def at_xz(*points):
    """the edges along y through the (x, z) points"""
    return lambda e: any(math.dist((e.start[0], e.start[2]), p) + math.dist((e.end[0], e.end[2]), p) < 1e-9 for p in points)


BEVELLED = [(0, 0), (4.2, 0), (4.2, 3.8), (4, 4), (0, 4)]


def test_a_round_covers_a_narrow_face_with_another_edge_in_the_call():
    # the bevel 0.2 lies under the round r 1 of the top and the side it joins: the square corner's section less the bevel's
    shape = along_y(BEVELLED, 6.0)
    covered = flat_section(1.0) - 0.02
    alone = M._SolidFillet(shape, edges(shape, at_xz((4, 4))), 1.0)
    assert volume(alone) == pytest.approx(volume(shape) - covered * 6, rel=1e-12)
    both = M._SolidFillet(shape, edges(shape, at_xz((4, 4), (0, 0))), 1.0)
    assert volume(both) == pytest.approx(volume(shape) - (covered + flat_section(1.0)) * 6, rel=1e-12)


def test_the_round_of_an_inner_edge_covers_a_narrow_face():
    room = along_y([(-1, 0), (5, 0), (5, 1), (0.2, 1), (0, 1.2), (0, 5), (-1, 5)], 6.0)
    made = M._SolidFillet(room, edges(room, at_xz((0.2, 1))), 1.0)
    assert volume(made) == pytest.approx(volume(room) + (flat_section(1.0) - 0.02) * 6, rel=1e-12)


def test_a_covering_round_ends_with_the_part_on_two_faces():
    # the end at y = 6 a roof of two upright planes with its ridge at x = 4, where the edge ends: y up to 6 - |x - 4|
    roof = extruded([(-1, -1), (6, -1), (6, 4), (4, 6), (-1, 1)], 6.0)
    shape = M._SolidBoolean(along_y(BEVELLED, 7.0), M._SolidMoved(roof, (0.0, 0.0, -1.0)), "*")["result"]
    g, w = np.polynomial.legendre.leggauss(40)
    removed = 0.0
    for lo, hi in ((0.0, math.asin(0.8)), (math.asin(0.8), math.pi / 2)):  # x = 3.2 + sin a
        a = lo + (hi - lo) * (1 + g) / 2
        x = 3.2 + np.sin(a)
        height = 4 - np.maximum(0, x - 4) - (3 + np.cos(a))
        removed += float(np.sum(w * height * (6 - np.abs(x - 4)) * np.cos(a))) * (hi - lo) / 2
    made = M._SolidFillet(shape, edges(shape, at_xz((4, 4))), 1.0)
    assert volume(made) == pytest.approx(volume(shape) - removed, rel=1e-11)


TAIL = math.radians(10)  # half the trailing edge's angle


def on_a_plate(profile, lean):
    """the profile upright on a plate leaning sideways (about x), the tip at (0, 0, 0): the body, the edges of its foot, the plate's normal"""
    upright = M._SolidMoved(M._ExtrudedSolid(profile, O, Z, X, 10.0), (0.0, 0.0, -5.0))
    n = (0.0, -math.sin(math.radians(lean)), math.cos(math.radians(lean)))
    y = (0.0, n[2], -n[1])
    corner = [-9 * c - 5 * b - 4 * a for a, b, c in zip(n, y, X)]
    plate = M._BoxSolid(tuple(corner), n, X, 18.0, 10.0, 4.0)
    shape = M._SolidBoolean(upright, plate, "+")["result"]
    return shape, edges(shape, lambda e: all(abs(p[1] * n[1] + p[2] * n[2]) < 1e-9 and abs(p[1]) < 2 and -8 < p[0] < 1 for p in (e.start, e.end))), n


def drop():
    """a drop shape, tip at (0, 0): two planes at 20 degrees and an arc about (-6, 0)"""
    r = 6 * math.sin(TAIL)
    on = (-6 + r * math.sin(TAIL), r * math.cos(TAIL))
    return px.QuickSketch(px.XY).Move((0, 0)).Line(on).Arc((on[0], -on[1]), through=(-6 - r, 0)).Close().Face()


def test_the_two_rounds_at_a_wing_s_trailing_edge_meet_in_a_mitre():
    # one tangent chain round the drop, its two ends at the trailing edge: the section along the straight sides, round the arc (Pappus), and
    # past the tip up to the plane halving the angle, a point y off the side's plane reaching y / tan(10 degrees)
    shape, foot, _ = on_a_plate(drop(), 0)
    r, nose = 0.4, 6 * math.sin(TAIL)
    centroid = r * (10 - 3 * math.pi) / (12 - 3 * math.pi)
    added = flat_section(r) * (2 * 6 * math.cos(TAIL) + (nose + centroid) * (math.pi + 2 * TAIL) + 2 * centroid / math.tan(TAIL))
    made = M._SolidFillet(shape, foot[:1], r)
    assert volume(made) == pytest.approx(volume(shape) + added, rel=1e-10)


def test_a_leaning_wing_s_trailing_edge():
    # the plate leaning 15 degrees sideways: the two contact lines reach the edge at two heights, the higher round is cut by the wing beyond
    # the lower one's; the tail x > -3 against the heights of both rounds over a grid, the lower of them outside the wing
    y = 6 * math.tan(TAIL)
    shape, foot, n = on_a_plate(px.Face([px.Line((0, 0), (-6, y)), px.Line((-6, y), (-6, -y)), px.Line((-6, -y), (0, 0))]), 15)
    sides = [k for k in foot if any(e._index == k and min(abs(e.start[0]), abs(e.end[0])) < 1e-9 for e in OWN._Part(shape, "").edges)]
    assert len(sides) == 2
    r = 0.4
    M._MitresSingleChains(True)
    try:
        made = M._SolidFillet(shape, sides, r)
    finally:
        M._MitresSingleChains(False)
    box = M._BoxSolid((-3.0, -4.0, -3.0), Z, X, 11.0, 8.0, 9.0)
    parts = [M._SolidBoolean(x, box, "*") for x in (made, shape)]
    assert not parts[0]["refused"] and not parts[1]["refused"], (parts[0]["refused"], parts[1]["refused"])
    added = volume(parts[0]["result"]) - volume(parts[1]["result"])
    x, y = np.meshgrid(-3 + (np.arange(3000) + 0.5) * 9 / 3000, -1.5 + (np.arange(3000) + 0.5) * 3 / 3000, indexing="ij")
    floor = -y * n[1] / n[2]
    fill, inside = np.full(x.shape, np.inf), np.ones(x.shape, bool)
    for sign in (1, -1):
        out = np.array([math.sin(TAIL), sign * math.cos(TAIL), 0.0])  # the side's outward normal
        off = x * out[0] + y * out[1]
        inside &= off < 0
        line = np.cross(out, n)
        line /= np.linalg.norm(line)
        # the ball's centre line through c: r off the side's plane and off the plate
        c = np.linalg.solve(np.array([out, n, line]), np.array([r, r, 0.0]))
        # |p - c - ((p - c) . line) line| = r solved for z, the ball's lower side
        px_, py_ = x - c[0], y - c[1]
        along = px_ * line[0] + py_ * line[1]
        a, b = 1 - line[2] ** 2, -along * line[2]
        q = px_**2 + py_**2 - along**2 - r * r
        root = np.sqrt(np.maximum(0, b * b - a * q))
        low = (-b - root) / a + c[2]
        touch = c - np.array(n) * r
        across = np.cross(line, n)
        across = across if across @ out > 0 else -across
        height = np.where((np.stack([x, y, floor], -1) - touch) @ across < 0, low, floor)
        fill = np.minimum(fill, np.where(off < 0, np.inf, height))
    grid = float(np.where(inside, 0.0, np.maximum(0, fill - floor)).sum()) * 9 / 3000 * 3 / 3000
    print("leaning tail, added", added, "grid", grid)
    assert added == pytest.approx(grid, rel=2e-3)


def quarter(r_top, r_foot, height=8.0):
    """a quarter turn about z of the trapezium 0 to r_foot at z = 0 and 0 to r_top at z = height"""
    face = px.Face([px.Line((0, 0), (r_foot, 0)), px.Line((r_foot, 0), (r_top, height)), px.Line((r_top, height), (0, height)), px.Line((0, height), (0, 0))])
    return M._RevolvedSolid(face, O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 90.0)


def with_setback(shape, corner, r, d):
    """the corner's three edges rounded r, stopping d before the corner"""
    chosen = at_corner(shape, corner)
    vertex = min(range(len(M._SolidOut(shape)["shape"][0])), key=lambda k: math.dist(M._SolidOut(shape)["shape"][0][k], corner))
    return M._SolidFillet(shape, chosen, r), M._SolidSetback(shape, chosen, r, {vertex: {e: d for e in chosen}})


@pytest.mark.parametrize("name, make, corner", [
    ("cylinder", lambda: quarter(6.0, 6.0), (6, 0, 8)),
    ("arch", lambda: M._ExtrudedSolid(arched(False), O, Z, X, 8), (20, 10, 8)),
    ("hollow", lambda: M._ExtrudedSolid(arched(False, 8.0), O, Z, X, 8), (20, 10, 8)),
    pytest.param("cone", lambda: quarter(5.0, 7.0), (5, 0, 8),
                 marks=pytest.mark.xfail(strict=True, raises=ValueError, reason="the patch meets its neighbours at 1.2e-4 rad, 1e-4 is allowed")),
])
def test_a_setback_corner_with_a_curved_face(name, make, corner):
    # the patch takes more off than the corner's ball does and less than the three planes through the edges' setback points; its angles to
    # its neighbours are held within 1e-4 rad where it is made
    shape = make()
    ball, set_back = with_setback(shape, corner, 1.0, 2.5)
    assert kinds(set_back).count("bspline") == 6
    whole = volume(shape)
    print(name, whole, volume(ball), volume(set_back))
    assert whole - 2.5**3 / 2 - (whole - volume(ball)) < volume(set_back) < volume(ball)


def test_an_upright_edge_of_a_thickened_loft_rounds_onto_its_skins():
    # its two ends on the skins, one of them an offset face; the angle at the edge square, the skins 1 apart along their normals
    slab = curved_slab()
    upright = edges(slab, lambda e: abs(e.start[0]) + abs(e.end[0]) < 1e-9 and min(e.start[1], e.end[1]) > 6 and e.mass < 1.5)
    assert len(upright) == 1
    made = M._SolidFillet(slab, upright, 0.3)
    assert volume(slab) - volume(made) == pytest.approx(flat_section(0.3), rel=5e-2)


@pytest.mark.parametrize("chamfer", [False, True])
def test_the_edge_between_two_crossing_cylinders_past_a_seam(chamfer):
    # a pin through a rod, higher than its top: the edge between them runs from the top round under the pin to the top. The pin's seam at its side,
    # on the edge, and on top, off it: the same solid
    rod, volumes = M._CylinderSolid(O, Z, X, 5.0, 10.0), []
    for seam in (X, Z):
        shape = M._SolidBoolean(rod, M._CylinderSolid((0.0, -10.0, 9.0), (0.0, 1.0, 0.0), seam, 2.0, 20.0), "+")["result"]
        crossing = edges(shape, lambda e: sorted(f.kind for f in e.faces) == ["cylinder", "cylinder"] and max(e.start[1], e.end[1]) > 4)
        assert len(crossing) == (2 if seam == X else 1)
        whole = volume(shape)
        volumes.append(volume(chamfered(shape, crossing[:1], 0.5) if chamfer else M._SolidFillet(shape, crossing[:1], 0.5)))
        assert volumes[-1] > whole
    assert volumes[0] == pytest.approx(volumes[1], rel=1e-8)


def tilted_segment(back=1.0):
    """an upright cylinder r 3 from y = -back on, its top the plane through (0, 0, 6) at 20 degrees about x: the rim's fillet face is of no plain kind"""
    disc = M._CylinderSolid(O, Z, X, 3.0, 10.0)
    c, s = math.cos(math.radians(20)), math.sin(math.radians(20))
    top = M._BoxSolid((-10.0, -10 * c, 6 - 10 * s), (0.0, -s, c), X, 20.0, 20.0, 20.0)
    for tool in (top, M._BoxSolid((-10.0, -10.0, -1.0), Z, X, 20.0, 10.0 - back, 20.0)):
        disc = M._SolidBoolean(disc, tool, "-")["result"]
    return disc


def is_tilted_rim(e):
    return e.kind == "bspline" and min(e.start[2], e.end[2]) > 4


def in_yz(points):
    """the (y, z) polygon from x = -10 to 10"""
    face = px.Face([px.Line(points[i], points[(i + 1) % len(points)]) for i in range(len(points))])
    return M._ExtrudedSolid(face, (-10.0, 0.0, 0.0), X, (0.0, 1.0, 0.0), 20.0)


@pytest.mark.parametrize("name, end", [
    ("plane", lambda: M._BoxSolid((-10.0, -10.0, -1.0), Z, X, 20.0, 10.0, 20.0)),
    ("cylinder", lambda: M._CylinderSolid((0.0, -10.0, -1.0), Z, X, 10.0, 20.0)),
])
def test_a_general_fillet_face_ends_on(name, end):
    # the end wall made before the round, and after it by a cut through the fillet face
    longer = tilted_segment()
    before = M._SolidBoolean(longer, end(), "-")["result"]
    rim = edges(before, lambda e: is_tilted_rim(e) and e.center[1] > 0)
    rounded = M._SolidFillet(before, rim[:1], 0.5)
    assert "fillet" in kinds(rounded)
    after = M._SolidBoolean(M._SolidFillet(longer, edges(longer, is_tilted_rim), 0.5), end(), "-")
    assert not after["refused"], after["refused"]
    assert volume(rounded) == pytest.approx(volume(after["result"]), rel=1e-9)


def test_a_general_fillet_face_ends_on_two_planes():
    # the end wall upright down to z = 5.8, then sloping out: the wall's height over the ground 5.8 + 3.4 y where y < 0. The volume by columns,
    # y >= 0 as in tilted_round_volume, y < 0 the lower of the round and the wall over a fine grid
    shape = M._SolidBoolean(tilted_segment(), in_yz([(-10, -1), (-2, -1), (0, 5.8), (0, 15), (-10, 15)]), "-")["result"]
    made = M._SolidFillet(shape, edges(shape, is_tilted_rim), 0.5)
    slope, n = math.tan(math.radians(20)), 1500
    x, w = np.polynomial.legendre.leggauss(40)
    g, v = np.polynomial.legendre.leggauss(60)
    phi = np.repeat((math.pi / 2 + math.pi / 2 * (1 + g))[:, None], 40, 1)  # y = -rho cos(phi) >= 0
    s1 = np.sqrt(3 - round_begins(3, 0.5, phi))
    s = s1 * (1 + x) / 2
    rho = 3 - s * s
    front = math.pi * 9 / 2 * 6 + slope * 2 * 27 / 3 - float((rounded_top(3, 0.5, rho, phi) * rho * 2 * s * w * s1 / 2 * (v * math.pi / 2)[:, None]).sum())
    y = -(np.arange(n) + 0.5) / n  # the segment ends at y = -1
    y, share = np.meshgrid(y, -1 + 2 * (np.arange(n) + 0.5) / n, indexing="ij")
    half = np.sqrt(9 - y * y)
    x = share * half
    rho, phi = np.hypot(x, y), np.arctan2(x, -y)
    top = 6 + y * slope
    out = rho > round_begins(3, 0.5, phi)
    top[out] -= rounded_top(3, 0.5, rho[out], phi[out])
    back = float((np.minimum(top, 5.8 + 3.4 * y) * half).sum()) * 2 / n / n
    print("two planes", volume(made), front + back)
    assert volume(made) == pytest.approx(front + back, rel=1e-6)


@pytest.mark.parametrize("r", [0.05, 0.1, 0.2, 0.3, 0.4, 0.5])
def test_a_round_ends_on_a_general_fillet_face(r):
    # the segment's rim and the edge of its top at the end wall, which meets it at two corners, in one call
    shape = tilted_segment()
    rim = edges(shape, lambda e: is_tilted_rim(e) and e.kind != "line" and e.center[1] > 0)[:1]
    back = edges(shape, lambda e: abs(e.start[1] + 1) + abs(e.end[1] + 1) < 1e-9 and min(e.start[2], e.end[2]) > 4)
    assert len(rim) == len(back) == 1
    both = volume(M._SolidFillet(shape, rim + back, r))
    alone = [volume(shape) - volume(M._SolidFillet(shape, x, r)) for x in (rim, back)]
    assert max(alone) < volume(shape) - both < sum(alone)


@pytest.mark.parametrize("is_kept", [False, True])
def test_a_round_on_a_fillet_face_against_pappus(is_kept):
    # a box with one straight B-spline face, that face's top edge rounded r 2, then the chain line, arc, line round its end x = 10 r 0.5. Kept a
    # B-spline face the first round is a fillet face, no cylinder: its fitted copy carries the second
    M._RecognisesPlainKinds(not is_kept)
    try:
        box = M._ExtrudedSolid(px.QuickSketch(px.XY).Spline([(5, 0), (10, 0)]).Line((10, 20)).Line((0, 20)).Close().Face(), O, Z, X, 5)
        box = M._SolidFillet(box, edges(box, is_front_top), 2.0)
        assert ("fillet" in kinds(box)) == is_kept
        chain = edges(box, lambda e: abs(e.start[0] - 10) + abs(e.end[0] - 10) < 1e-9 and max(e.start[2], e.end[2]) > 1e-9 and min(e.start[1], e.end[1]) < 19.999)
        made = M._SolidFillet(box, chain, 0.5)
    finally:
        M._RecognisesPlainKinds(True)
    r = 0.5
    added = r * (10 - 3 * math.pi) / (12 - 3 * math.pi)
    second = flat_section(r) * (21 + math.pi / 2 * (2 - added))
    assert volume(made) == pytest.approx(1000 - 10 * flat_section(2) - second, rel=1e-8)


@pytest.mark.xfail(strict=True, raises=ValueError, reason="the covering tool, whose fillet face touches the two faces, is not subtracted: the cut of two faces is not clean")
@pytest.mark.parametrize("r", [1.0, 1.2])
def test_a_general_fillet_face_covers_a_chamfer(r):
    # the tilted rim chamfered 0.2, then the chamfer's edge on the top rounded: the ball rolls on the top and the cylinder, as on the rim itself
    shape = tilted_segment()
    rim = edges(shape, lambda e: is_tilted_rim(e) and e.kind != "line" and e.center[1] > 0)[:1]
    cut = M._SolidChamfer(shape, rim, 0.2, 0.2)
    upper = max((e for e in OWN._Part(cut, "").edges if e.kind != "line" and sorted(f.kind for f in e.faces) == ["bspline", "plane"] and e.mass > 5), key=lambda e: e.center[2])
    covered = M._SolidFillet(cut, [upper._index], r)
    assert "bspline" not in kinds(covered)
    assert volume(covered) == pytest.approx(volume(M._SolidFillet(shape, rim, r)), rel=1e-9)


WING = [(0.0, 0.0), (-2.0, 0.5), (-6.0, 1.4), (-6.0, 0.0)]  # the upper wall, from the trailing edge to the nose, where it stands square to the chord


@pytest.mark.parametrize("r", [0.1, 0.15, 0.2, 0.25])
def test_a_wing_of_two_b_spline_walls_round_its_foot(r):
    # an upright wing on a plate: one tangent chain round the nose, its two general fillet faces mitred at the trailing edge. Every wall upright:
    # the round's height at y off a wall h(y) = r - sqrt(r^2 - (r - y)^2), over the wall's strip (1 + the bend's share), past the trailing edge the
    # wall's own polynomial, up to the plane of symmetry
    upper = px.BSpline(WING, [0.0] * 4 + [1.0] * 4, 3)
    lower = px.BSpline([(x, -y) for x, y in WING[::-1]], [0.0] * 4 + [1.0] * 4, 3)
    shape, foot, _ = on_a_plate(px.Face([px.Wire([upper, lower])]), 0)
    assert len(foot) == 2
    made = M._SolidFillet(shape, foot[:1], r)
    assert kinds(made).count("fillet") == 2
    p = np.array(WING)
    g, w = np.polynomial.legendre.leggauss(24)
    added = 0.0
    for a, share in zip((1 + g) * math.pi / 4, w * math.pi / 4):  # y = r (1 - cos(a)): the root smooth
        y = r * (1 - math.cos(a))
        height = r - r * math.sin(math.acos(1 - y / r))
        dy = r * math.sin(a) * share

        def at(t):
            b = np.array([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3])
            d = np.array([-3 * (1 - t) ** 2, 3 * (1 - t) ** 2 - 6 * t * (1 - t), 6 * t * (1 - t) - 3 * t * t, 3 * t * t])
            e = np.array([6 * (1 - t), 6 * t - 12 * (1 - t), 6 * (1 - t) - 12 * t, 6 * t])
            c, c1, c2 = b @ p, d @ p, e @ p
            speed = math.hypot(*c1)
            normal = np.array([c1[1], -c1[0]]) / speed  # out of the wing
            return c + normal * y, speed - y * (c1[0] * c2[1] - c1[1] * c2[0]) / speed**2 * -1

        lo, hi = -1.0, 0.5  # where the parallel at y meets the plane of symmetry
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if at(mid)[0][1] < 0 else (lo, mid)
        ts = lo + (1 - lo) * (1 + g) / 2
        added += 2 * height * dy * (1 - lo) / 2 * sum(k * at(t)[1] for k, t in zip(w, ts))
    print("wing's foot", volume(made) - volume(shape), added)
    assert volume(made) - volume(shape) == pytest.approx(added, rel=1e-7)


def test_a_tilted_rim_of_a_cone_as_of_its_b_spline():
    # a cone frustum about x cut by a plane at 20 degrees: the contact line on the cone is no circle. The same cone a B-spline face, kept one in the
    # ball
    volumes = []
    for is_spline in (False, True):
        M._RecognisesPlainKinds(not is_spline)
        try:
            c, s = math.cos(math.radians(20)), math.sin(math.radians(20))
            tool = M._BoxSolid((12 + 15 * s, -15 * c, -15.0), (c, s, 0.0), (-s, c, 0.0), 30.0, 30.0, 30.0)
            shape = M._SolidBoolean(turned(is_spline), tool, "-")["result"]
            rim = edges(shape, lambda e: e.kind == "bspline" and min(e.start[0], e.end[0]) > 5)
            volumes.append((volume(shape), volume(M._SolidFillet(shape, rim, 0.6))))
        finally:
            M._RecognisesPlainKinds(True)
    assert volumes[0][0] == pytest.approx(volumes[1][0], rel=1e-9)
    assert volumes[0][1] == pytest.approx(volumes[1][1], rel=1e-9)


@pytest.mark.parametrize("r", [0.1, 0.2, 0.3])
def test_a_lofted_tapering_wing_on_a_cylinder(r):
    # the walls lofted between two sections, the fuselage a cylinder: every fillet face general, mitred at the slanting trailing edge. Its validity and
    # the plane of symmetry only: the two mirror-image fillet faces have one area
    sections = []
    for scale, z in ((1.0, -1.0), (0.7, 6.0)):
        poles, plane = [(0.0, 0.0), (-2.0, scale), (-6.0, 1.8 * scale), (-6.0, 0.0)], px.Plane(px.XY, (0, 0, z))
        walls = [px.BSpline(p, [0.0] * 4 + [1.0] * 4, 3, [1.0] * 4, False, plane) for p in (poles, [(x, -y) for x, y in poles[::-1]])]
        sections.append(px.Face(px.Wire(walls)))
    wing = OWN._MultiSections(sections, [None] * 2, [], True, "ratio", None, None, None)._shape
    shape = M._SolidBoolean(M._CylinderSolid((-12.0, 0.0, -4.0), (1.0, 0.0, 0.0), (0.0, 0.0, -1.0), 4.0, 18.0), wing, "+")["result"]
    foot = edges(shape, lambda e: sorted(f.kind for f in e.faces) == ["bspline", "cylinder"])
    assert len(foot) == 2
    made = M._SolidFillet(shape, foot[:1], r)
    areas = [f.mass for f in OWN._Part(made, "").faces if f.kind == "fillet"]
    assert len(areas) == 2 and areas[0] == pytest.approx(areas[1], rel=1e-8)
    assert volume(made) > volume(shape)


def slab_rims(r):
    slab = curved_slab()
    return M._SolidFillet(slab, edges(slab, is_side_rim), r)


def corner_of_two(r):
    shape = tilted_segment()
    rim = edges(shape, lambda e: is_tilted_rim(e) and e.kind != "line" and e.center[1] > 0)[:1]
    back = edges(shape, lambda e: abs(e.start[1] + 1) + abs(e.end[1] + 1) < 1e-9 and min(e.start[2], e.end[2]) > 4)
    return M._SolidFillet(shape, rim + back, r)


def wing_root(r):
    upper = px.BSpline(WING, [0.0] * 4 + [1.0] * 4, 3)
    lower = px.BSpline([(x, -y) for x, y in WING[::-1]], [0.0] * 4 + [1.0] * 4, 3)
    shape, foot, _ = on_a_plate(px.Face([px.Wire([upper, lower])]), 0)
    return M._SolidFillet(shape, foot[:1], r)


def cone_rim(r):
    c, s = math.cos(math.radians(20)), math.sin(math.radians(20))
    tool = M._BoxSolid((12 + 15 * s, -15 * c, -15.0), (c, s, 0.0), (-s, c, 0.0), 30.0, 30.0, 30.0)
    shape = M._SolidBoolean(turned(False), tool, "-")["result"]
    return M._SolidFillet(shape, edges(shape, lambda e: e.kind == "bspline" and min(e.start[0], e.end[0]) > 5), r)


def closed_rim(split, first):
    shape = tilted_cut(split) if split else tilted_cut()
    rim = edges(shape, is_rim)
    return M._SolidFillet(shape, rim[first:first + 1], 0.8)


GENERAL = {
    "thick loft 0.2": lambda: slab_rims(0.2),
    "thick loft 0.3": lambda: slab_rims(0.3),
    "thick loft 0.4": lambda: slab_rims(0.4),
    "wing root": lambda: wing_root(0.2),
    "closed rim": lambda: closed_rim(None, 0),
    "end on a fillet face": lambda: corner_of_two(0.3),
    "tilted rim of a cone": lambda: cone_rim(0.6),
    "closed rim over the start": lambda: closed_rim((0.31, 0.72), 1),
}
SLOW_TO_READ = ("end on a fillet face", "tilted rim of a cone", "closed rim over the start")


def fit_bound(made):
    """each fillet face goes out as a copy within 5e-8 of it: that times the fillet faces' area bounds what the copies move the volume by, and 1e-9 of
    the volume what the integrals leave (the round trip tests' own bar)"""
    fillets = [f.mass for f in OWN._Part(made, "").faces if f.kind == "fillet"]
    assert fillets
    return 5e-8 * sum(fillets) + 1e-9 * volume(made)


@pytest.mark.parametrize("name", GENERAL)
def test_general_fillet_faces_go_out_to_occ(name):
    made = GENERAL[name]()
    out = M._SolidOcc(made)
    told = M.CheckShape(out)
    assert told["valid"] and told["closed"] and told["free_edges"] == 0
    assert px3occ.FromOCC(out).mass == pytest.approx(volume(made), abs=fit_bound(made))


@pytest.mark.parametrize("name", [pytest.param(k, marks=pytest.mark.skip(reason="our own reader gives no answer within 60 s")) if k in SLOW_TO_READ else k for k in GENERAL])
def test_general_fillet_faces_come_back_from_occ(name):
    made = GENERAL[name]()
    assert sum(M._Integrals(M._SolidOcc(made))["volumes"]) == pytest.approx(volume(made), abs=fit_bound(made))
