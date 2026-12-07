# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math
import warnings
from contextlib import contextmanager

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


@contextmanager
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error", px.PlanexWarning)
        yield


def saddle(a=10.0, lift=None):
    h = a / 2
    corners = [(-a, -a, h), (a, -a, -h), (a, a, h), (-a, a, -h)]
    return [occ.Segment(occ.Pnt(*corners[i]), occ.Pnt(*corners[(i + 1) % 4])) for i in range(4)]


def cap_skin():
    ball = px3.Sphere((0, 0, 0), 5) - px3.Box((-10, -10, 3), 20, 20, 10)
    return px3.Faces(ball.faces(kind="sphere"))


def rim(skin):
    return [e for e in skin.edges if abs(e.center[2] - 3) < 1e-9 and abs(e.start[2] - 3) < 1e-9]


def test_a_planar_boundary_gives_the_planar_face_with_its_holes():
    square = px.Move((0, 0), plane=px.XZ).Rectangle(10, 10)
    face = px3.Face(square)
    assert isinstance(face, px3.Shape) and face.kind == "face" and face.mass == pytest.approx(100, rel=1e-12)
    hole = px.Circle((5, 5), 1, plane=px.XZ)
    holed = px3.Face([square, hole])
    assert isinstance(holed, px3.Shape) and holed.mass == pytest.approx(100 - math.pi, rel=1e-9)


def test_a_boundary_on_a_surface_gives_that_piece_of_it():
    r = 2.0
    pipe = px3.Cylinder((0, 0, -5), r, 20)
    pipe.faces(kind="cylinder")[0].name = "skin"
    side = pipe.faces(kind="cylinder")[0]
    outline = px.FromPolyline([(0, 0), (1, 0), (1, 2), (0, 2)], closed=True, plane=px.Plane(px.YZ, (r, 0, 0)))
    piece = px3.Face(px3.Develop(outline, side), surface=side)
    assert isinstance(piece, px3.Shape) and piece.mass == pytest.approx(2, rel=1e-9)
    assert [f.name for f in piece.faces] == ["skin"]
    with pytest.raises(ValueError, match=r"^Face\(surface=\): the boundary lies on the surface; leave out its supports"):
        px3.Face(px3.Develop(outline, side), surface=side, through=(0, 0, 0))


def test_a_fill_spans_a_3d_boundary():
    with no_warnings():
        fill = px3.Face(saddle())
    assert isinstance(fill, px3.Shape) and len(fill.faces) == 1 and len(fill.edges) == 4
    (_, _, z0), (_, _, z1) = fill.bounding_box
    assert (z0, z1) == pytest.approx((-5, 5), abs=1e-6)
    with no_warnings():
        lifted = px3.Face(saddle(), through=(0, 0, 2))
    assert lifted.mass > fill.mass
    with pytest.raises(ValueError, match=r"^Face\(boundary\): the boundary does not close, its ends are 1 apart"):
        px3.Face(saddle()[:3] + [occ.Segment(occ.Pnt(-10, 10, -5), occ.Pnt(-10, -9, 5))])
    with pytest.raises(ValueError, match=r"^Face\(boundary\): a gap of 1 after piece 3"):
        px3.Face([saddle()[0], occ.Segment(occ.Pnt(10, -9, -5), occ.Pnt(10, 11, 5))] + saddle()[2:])


def test_a_fill_of_a_curved_boundary_meets_it_within_the_default_tol():
    halves = [occ.ArcOfCircle(occ.Pnt(2, 0, 0), occ.Pnt(0, 2, 0), occ.Pnt(-2, 0, 0)), occ.Segment(occ.Pnt(-2, 0, 0), occ.Pnt(-1, 0, 5)),
              occ.ArcOfCircle(occ.Pnt(-1, 0, 5), occ.Pnt(0, 1, 5), occ.Pnt(1, 0, 5)), occ.Segment(occ.Pnt(1, 0, 5), occ.Pnt(2, 0, 0))]
    with no_warnings():
        half_cone = px3.Face(halves)
    assert isinstance(half_cone, px3.Shape) and len(half_cone.faces) == 1 and len(half_cone.edges) == 4
    with pytest.warns(px.PlanexWarning, match=r"^Face: the surface misses piece 1 by"):
        px3.Face(halves, tol=1e-9)


def test_a_piece_given_with_coincident_only_meets_its_face_and_warns_of_no_tangency():
    pipe = px3.Faces(px3.Cylinder((0, 0, 0), 20, 60).faces(kind="cylinder"))
    rim_edge = pipe.edges.Max(px.z)
    with no_warnings():
        cap = px3.Face([(rim_edge, pipe.faces[0], px.Coincident)], through=(0, 0, 75))
    assert cap.mass > math.pi * 400
    with pytest.warns(px.PlanexWarning, match=r"^Face: the surface is not tangent to the face of piece 1"):
        px3.Face([(rim_edge, pipe.faces[0], px.Tangent)], through=(0, 0, 75))


def test_a_fill_over_a_drilled_rim_keeps_to_it_however_the_rim_is_cut():
    pipe = px3.Faces(px3.Cylinder((0, 0, -30), 30, 60, plane=px.YZ).faces(kind="cylinder"))
    drill = px3.Cylinder((0, 0, 0), 12, 50)
    holed = pipe - drill
    hole = holed.edges[(px.z > 20) & (px.x > -15) & (px.x < 15)]
    pieces = [holed]
    for plane in (px.Plane(px.YZ), px.Plane(px.XZ)):
        pieces = [q for p in pieces for q in p.Split(plane)]
    quarters = [e for p in pieces for e in p.edges if e.center[2] > 20 and math.hypot(e.center[0], e.center[1]) < 13]
    assert len(hole) == 1 and len(quarters) == 4
    for rim in (list(hole), quarters):
        patch = px3.Face(rim)
        assert patch.mass == pytest.approx((pipe * drill).mass, rel=0.02)
        assert occ.OCCGeometry(patch.ToOCCShape()).GenerateMesh(maxh=3).Elements2D()
        low, high = patch.bounding_box
        assert min(low[0], low[1]) > -12.1 and max(high[0], high[1]) < 12.1 and low[2] > 27.4


def test_a_fill_is_tangent_to_the_faces_given():
    skin = cap_skin()
    with no_warnings():
        cap = px3.Face([(e, px.Tangent) for e in rim(skin)])
    disc = math.pi * 16
    assert disc < cap.mass < 2 * disc
    flat = px3.Face(rim(skin))
    assert flat.mass == pytest.approx(disc, rel=1e-9)
    with pytest.raises(ValueError, match=r"^Face: curvature continuity is not available for a fill"):
        px3.Face([(e, px.Curvature) for e in rim(skin)])
    with pytest.raises(TypeError, match=r"^Face\(boundary\): the continuity is px\.Coincident, px\.Tangent or px\.Curvature"):
        px3.Face([(e, skin.faces[0], px.Equal) for e in rim(skin)])


def test_a_fill_that_cannot_be_tangent_warns():
    line = px.QuickSketch()
    line.Move((1, 0)).Line((1, 5))
    tube = px3.Revolve(line, px.V, solid=False)
    top = [e for e in tube.edges if abs(e.center[1] - 5) < 1e-9 and e.kind == "circle"]
    with pytest.warns(px.PlanexWarning, match=r"Face: the surface is not tangent to the face of piece 1"):
        px3.Face([(e, px.Tangent) for e in top])


def test_join_sews_surfaces_and_curves():
    a = px3.Faces(px3.Box((0, 0, 0), 10, 10, 10).faces.Max(px.z))
    b = px3.Faces(px3.Box((0, 0, 0), 10, 10, 10).faces.Max(px.x))
    a.faces[0].name = "top"
    joined = px3.Join([a, b])
    assert len(joined.faces) == 2 and len(joined.edges) == 7
    assert sorted(f.name or "" for f in joined.faces) == ["", "top"]
    apart = b.Translated((1e-4, 0, 0))
    assert len(px3.Join([a, apart]).edges) == 8
    assert len(px3.Join([a, apart], tol=1e-3).edges) == 7
    top, side = px3.Box((0, 0, 0), 10, 10, 10).faces.Max(px.z)[0], px3.Box((0, 0, 0), 10, 10, 10).faces.Max(px.x)[0]
    assert len(px3.Faces([top, side]).edges) == 8
    assert len(px3.Faces([top, side], tol=1e-9).edges) == 7
    assert len(px3.Faces([a, b], tol=1e-9).edges) == 7
    wire = px3.Join([occ.Segment(occ.Pnt(0, 0, 0), occ.Pnt(1, 0, 0)), occ.Segment(occ.Pnt(1, 0, 0), occ.Pnt(1, 1, 1))])
    assert len(wire.edges) == 2 and len(wire.vertices) == 3
    with pytest.raises(ValueError, match=r"^px3\.Join: joins surfaces and curves; a part is a solid"):
        px3.Join([px3.Box((0, 0, 0), 1, 1, 1), a])
    with pytest.raises(ValueError, match=r"^px3\.Join: surfaces and curves at once"):
        px3.Join([a, occ.Segment(occ.Pnt(0, 0, 0), occ.Pnt(1, 0, 0))])


def test_close_surface_makes_a_solid():
    ball = px3.Faces(px3.Sphere((0, 0, 0), 2).faces)
    assert px3.CloseSurface(ball).mass == pytest.approx(4 / 3 * math.pi * 8, rel=1e-6)
    line = px.QuickSketch()
    line.Move((1, 0)).Line((1, 5))
    can = px3.CloseSurface(px3.Revolve(line, px.V, solid=False))
    assert can.kind == "solid" and can.mass == pytest.approx(5 * math.pi, rel=1e-9) and len(can.faces) == 3
    with pytest.raises(ValueError, match=r"^CloseSurface: the opening around \(.*\) is not planar"):
        px3.CloseSurface(px3.Face(saddle()))
    with pytest.raises(ValueError, match=r"^CloseSurface: the part is a solid already"):
        px3.CloseSurface(px3.Box((0, 0, 0), 1, 1, 1))


def test_thick_surface_thickens_either_side():
    line = px.QuickSketch()
    line.Move((2, 0)).Line((2, 5))
    skin = px3.Revolve(line, px.V, solid=False)
    skin.faces[0].name = "skin"
    one, other = px3.ThickSurface(skin, 1), px3.ThickSurface(skin, 0, 1)
    assert sorted([one.mass, other.mass]) == pytest.approx([15 * math.pi, 25 * math.pi], rel=1e-6)
    both = px3.ThickSurface(skin, 1, 1)
    assert both.kind == "solid" and both.mass == pytest.approx(40 * math.pi, rel=1e-6)
    assert sum(f.name == "skin" for f in one.faces) == 2
    with pytest.raises(ValueError, match=r"^ThickSurface: t = 0, t2 = 0; each is at least 0, not both 0"):
        px3.ThickSurface(skin, 0)
    with pytest.raises(ValueError, match=r"^ThickSurface: the part is a solid"):
        px3.ThickSurface(px3.Box((0, 0, 0), 1, 1, 1), 1)


def test_a_blend_joins_two_curves():
    a = occ.Segment(occ.Pnt(0, 0, 0), occ.Pnt(10, 0, 0))
    b = occ.Segment(occ.Pnt(0, 5, 3), occ.Pnt(10, 5, 3))
    with no_warnings():
        strip = px3.Blend(a, b)
    assert strip.mass == pytest.approx(10 * math.sqrt(34), rel=1e-6)
    low = px3.Box((0, 0, 0), 10, 10, 2)
    high = px3.Box((15, 0, -5), 10, 10, 2)
    e1 = [e for e in low.edges if abs(e.center[0] - 10) < 1e-9 and abs(e.center[2] - 2) < 1e-9][0]
    e2 = [e for e in high.edges if abs(e.center[0] - 15) < 1e-9 and abs(e.center[2] + 3) < 1e-9][0]
    top1, top2 = low.faces.Max(px.z)[0], high.faces.Max(px.z)[0]
    with no_warnings():
        s = px3.Blend((e1, top1), (e2, top2))
        stretched = px3.Blend((e1, top1), (e2, top2), tensions=2)
    assert isinstance(s, px3.Shape) and len(s.faces) == 1
    assert stretched.mass > s.mass > math.hypot(5, 5) * 10
    joined = px3.Blend((e1, top1), (e2, top2), trim=True)
    assert len(joined.faces) == 3
    with pytest.raises(ValueError, match=r"^Blend: curvature continuity is not available for a blend"):
        px3.Blend((e1, top1, px.Curvature), (e2, top2))


def test_a_tension_that_changes_along_a_closed_rim_stays_between_its_values():
    def pipe(x, y, z):
        return px3.Faces(px3.Cylinder((x, y, z), 20, 60).faces(kind="cylinder"))
    lower, upper = pipe(0, 0, 0), pipe(0, 50, 120)
    rims = (lower.edges.Max(px.z), lower), (upper.edges.Min(px.z), upper)
    low, high = (px3.Blend(*rims, tensions=(t, 1)).mass for t in (1, 3))
    with no_warnings():
        varying = px3.Blend(*rims, tensions=([(0, 1), (0.5, 3)], 1))
    assert low < varying.mass < high


def test_a_blend_with_borders_stays_within_its_side_edges():
    floor_sketch = px.QuickSketch(px.Plane(px.XY, -1)).Move((-30, 0)).Line((30, 0)).Line((50, -40)).Line((-50, -40)).Close()
    floor = px3.Faces(px3.Pad(floor_sketch, 1).faces(kind="plane").Max(px.z))
    wall_plane = px.Plane(origin=(0, 40, 0), normal=(0, -1, 0), axis=(1, 0, 0))
    wall_sketch = px.QuickSketch(wall_plane).Move((-30, 30)).Line((30, 30)).Line((50, 70)).Line((-50, 70)).Close()
    wall = px3.Faces(px3.Pad(wall_sketch, 1).faces(kind="plane").Max(px.y))
    cove = px3.Blend((floor.edges.Max(px.y), floor), (wall.edges.Min(px.z), wall))
    (x0, _, _), (x1, _, _) = cove.bounding_box
    assert (x0, x1) == pytest.approx((-30, 30), abs=1e-6)
    assert cove.Distance((23.17, 26.47, 7.82)) < 0.01 and cove.Distance((31, 26.92, 7.28)) > 7


def square_rims():
    def tube(z):
        return px3.Faces(px3.Box((-15, -15, z), 30, 30, 60).faces(kind="plane")[(px.z > z + 1) & (px.z < z + 59)])
    lower, upper = tube(0), tube(120)
    return lower, upper, lower.edges[px.z > 59], upper.edges[px.z < 121]


def test_a_blend_of_two_squares_runs_them_alike_and_splits_at_their_corners():
    _, _, r1, r2 = square_rims()
    with no_warnings():
        tube = px3.Blend(r1, r2)
    assert len(tube.faces) == 4 and tube.mass == pytest.approx(4 * 30 * 60, rel=1e-6)
    (x0, y0, _), (x1, y1, _) = tube.bounding_box
    assert (x0, y0, x1, y1) == pytest.approx((-15, -15, 15, 15), abs=1e-6)
    assert px3.Blend(r1, r2, reverse=(False, True)).mass == pytest.approx(tube.mass, rel=1e-6)
    assert px3.Blend(r1, r2, reverse=False).mass < 0.9 * tube.mass
    with no_warnings():
        twisted = px3.Blend(r1, r2, starts=[None, (15, 15, 120)])
    lower_half = min(twisted.Split(px.Plane(px.XY, (0, 0, 90))), key=lambda p: p.bounding_box[0][2])
    middle = sum(e.mass for e in lower_half.edges if abs(e.center[2] - 90) < 1e-6)
    assert len(twisted.faces) == 4 and middle == pytest.approx(4 * 15 * math.sqrt(2), rel=1e-4)
    with pytest.raises(TypeError, match=r"^Blend\(reverse=\): True or False"):
        px3.Blend(r1, r2, reverse=(False, 1))


def test_a_square_blends_to_a_circle_and_vertices_need_as_many_corners():
    _, _, r1, _ = square_rims()
    circle = px.Circle((0, 0), 15, plane=px.Plane(px.XY, (0, 0, 120)))
    with no_warnings():
        duct = px3.Blend(r1, circle, coupling=px3.Ratio)
    assert len(duct.faces) == 4
    with pytest.raises(ValueError, match=r"^Blend\(coupling=px3\.Vertices\)"):
        px3.Blend(r1, circle, coupling=px3.Vertices)


def test_closed_curves_count_all_their_vertices_for_the_coupling():
    square = px.QuickSketch().RectangleC(40, 40)
    triangle = px.FromPolyline([(-20, -15), (20, -15), (0, 20)], closed=True, plane=px.Plane(px.XY, (0, 0, 30)))
    with pytest.raises(ValueError, match=r"^Blend\(coupling=px3\.Vertices\): the second curve has 3 vertices, the first 4$"):
        px3.Blend(square, triangle, coupling=px3.Vertices)
    by_length = px3.Blend(square, triangle, coupling=px3.Ratio)
    assert px3.Blend(square, triangle).mass == pytest.approx(by_length.mass, rel=1e-9) and len(by_length.faces) == 6
    _, _, r1, _ = square_rims()
    hexagon = px.FromPolyline([(15 * math.cos(k * math.pi / 3), 15 * math.sin(k * math.pi / 3)) for k in range(6)], closed=True,
                              plane=px.Plane(px.XY, (0, 0, 120)))
    with pytest.raises(ValueError, match=r"the second curve has 6 vertices, the first 4$"):
        px3.Blend(r1, hexagon, coupling=px3.Vertices)
    circle = px.Circle((0, 0), 15, plane=px.Plane(px.XY, (0, 0, 120)))
    with pytest.raises(ValueError, match=r"the second curve has 1 vertex, the first 4$"):
        px3.Blend(r1, circle, coupling=px3.Vertices)
    _, _, r1, r2 = square_rims()
    assert px3.Blend(r1, r2, coupling=px3.Vertices).mass == pytest.approx(4 * 30 * 60, rel=1e-6)


def test_a_curve_on_several_faces_leaves_each_tangentially():
    lower, upper, r1, _ = square_rims()
    pipe = px3.Faces(px3.Cylinder((0, 0, 120), 15, 60).faces(kind="cylinder"))
    rim = pipe.edges.Min(px.z)
    with no_warnings():
        duct = px3.Blend((r1, lower.faces), (rim, pipe))
    assert len(duct.faces) == 4
    assert len(px3.Blend((r1, px.Tangent), (rim, pipe)).faces) == 4
    with pytest.raises(ValueError, match=r"^Blend: a face given with the first curve is bounded by none of its edges"):
        px3.Blend((r1, list(lower.faces) + list(pipe.faces)), (rim, pipe))
    with pytest.raises(ValueError, match=r"^Blend\(trim=\): the first curve bounds several faces"):
        px3.Blend((r1, lower.faces), (rim, pipe), trim=(True, False))


def test_a_blend_between_closed_curves():
    lower = px.Circle((0, 0), 2, plane=px.XY)
    upper = px.Circle((0, 0), 1, plane=px.Plane(px.XY, (0, 0, 5)))
    with no_warnings():
        funnel = px3.Blend(lower, upper)
    assert len(funnel.faces) == 1
    (x0, _, z0), (x1, _, z1) = funnel.bounding_box
    assert (x0, x1, z0, z1) == pytest.approx((-2, 2, 0, 5), abs=1e-6)
    assert funnel.mass == pytest.approx(math.pi * (2 + 1) * math.hypot(1, 5), rel=1e-7)
    with pytest.raises(ValueError, match=r"^Blend: the curves are both open or both closed"):
        px3.Blend(lower, occ.Segment(occ.Pnt(0, 0, 5), occ.Pnt(1, 0, 5)))
    with pytest.raises(ValueError, match=r"^Blend\(starts=\): the point \(9, 9, 9\) is not on the first curve"):
        px3.Blend(lower, upper, starts=[(9, 9, 9), None])


def _airfoil_skin(code, y, span, z=0):
    profile = px.FromNACA(code, chord=100, plane=px.Plane(origin=(0, y, z), normal=(0, 1, 0), axis=(1, 0, 0)))
    solid = px3.Pad(profile, span)
    return px3.Faces(solid.faces - solid.faces(kind="plane"))


def test_blends_between_mirror_image_gaps_are_mirror_images():
    left, right = _airfoil_skin("6412", -300, 180), _airfoil_skin("6412", 120, 180)
    middle = _airfoil_skin("6415", -50, 100, 12)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        gap1 = px3.Blend((left.edges[px.y > -121], left), (middle.edges[px.y < -49], middle))
        gap2 = px3.Blend((middle.edges[px.y > 49], middle), (right.edges[px.y < 121], right))
    assert len(gap1.faces) == len(gap2.faces) == 1
    assert gap1.mass == pytest.approx(gap2.mass, rel=1e-9) and gap1.mass < 15000


def test_a_blend_between_airfoil_skins_keeps_to_their_rims_and_tangent():
    def skin(y, trailing_edge=px.Sharp):
        profile = px.FromNACA("2412", chord=100, trailing_edge=trailing_edge,
                              plane=px.Plane(origin=(0, y, 0), normal=(0, -1, 0), axis=(1, 0, 0)))
        solid = px3.Pad(profile, 100)
        return px3.Faces(solid.faces - solid.faces(kind="plane")), profile

    left, profile = skin(0)
    right, _ = skin(170)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        gap = px3.Blend((left.edges[px.y > -1], left), (right.edges[px.y < 71], right))
    assert gap.mass == pytest.approx(sum(w.mass for w in profile.wires) * 70, rel=1e-5)
    flat, _ = skin(0, px.Flat)
    flat2, _ = skin(170, px.Flat)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert len(px3.Blend((flat.edges[px.y > -1], flat), (flat2.edges[px.y < 71], flat2)).faces) >= 1
