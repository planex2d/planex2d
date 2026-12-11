# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import inspect
import math
import re

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ

TOL = 1e-9


def box():
    return px3.Box((0, 0, 0), 10, 20, 5)


@pytest.mark.parametrize("shape, volume, rel", [
    (lambda: px3.Box((0, 0, 0), 10, 20, 5), 1000.0, TOL),
    (lambda: px3.Cylinder((0, 0, 0), 2, 5), math.pi * 4 * 5, TOL),
    (lambda: px3.Cylinder((0, 0, 0), 2, 5, angle=90), math.pi * 4 * 5 / 4, TOL),
    (lambda: px3.Cone((0, 0, 0), 3, 1, 5), math.pi * 5 / 3 * (9 + 3 + 1), TOL),
    (lambda: px3.Sphere((0, 0, 0), 2), 4 / 3 * math.pi * 8, TOL),
    (lambda: px3.Torus((0, 0, 0), 10, 2), 2 * math.pi ** 2 * 10 * 4, TOL),
    (lambda: px3.Wedge((0, 0, 0), 10, 4, 3, 0), 10 * 4 * 3 / 2, TOL),
    (lambda: px3.Wedge((0, 0, 0), 10, 4, 3, 4), (10 + 4) / 2 * 3 * 4, TOL),
    (lambda: px3.Ellipsoid((0, 0, 0), 3, 2, 1), 4 / 3 * math.pi * 6, 1e-3),
])
def test_a_primitive_has_its_exact_volume(shape, volume, rel):
    s = shape()
    assert isinstance(s, px3.Shape) and s.kind == "solid"
    assert s.mass == pytest.approx(volume, rel=rel)


def test_a_primitive_sits_on_its_point_in_the_planes_frame():
    assert box().bounding_box == ((0, 0, 0), (10, 20, 5))
    assert px3.Box((1, 2, 3), 1, 1, 1).bounding_box == ((1, 2, 3), (2, 3, 4))
    (x0, y0, z0), (x1, y1, z1) = px3.Box((0, 0, 0), 1, 2, 3, plane=px.XZ).bounding_box
    assert (x0, y0, z0, x1, y1, z1) == pytest.approx((0, -3, 0, 1, 0, 2), abs=TOL)
    assert px3.Wedge((0, 0, 0), 10, 4, 3, 0).bounding_box == ((0, 0, 0), (10, 4, 3))
    assert px3.Sphere((0, 0, 5), 3).center == pytest.approx((0, 0, 5), abs=TOL)
    (x0, y0, z0), (x1, y1, z1) = px3.Cylinder((0, 0, 0), 2, 10, plane=px.YZ).bounding_box
    assert x1 - x0 == pytest.approx(10, rel=TOL) and z1 - z0 == pytest.approx(4, rel=TOL)


@pytest.mark.parametrize("call, message", [
    (lambda: px3.Box((0, 0, 0), 0, 1, 1), r"^Box: l = 0, a size is positive"),
    (lambda: px3.Box((0, 0), 1, 1, 1), r"^Box\(corner\): expected a 3d point"),
    (lambda: px3.Sphere((0, 0), 1), r"^Sphere\(center\): expected a 3d point"),
    (lambda: px3.Cylinder((0, 0), 1, 1), r"^Cylinder\(base\): expected a 3d point"),
    (lambda: px3.Wedge((0, 0, 0), 1, 1, 1, -1), r"^Wedge: l_top = -1, the length at the top is at least 0"),
    (lambda: px3.Cylinder((0, 0, 0), 1, 1, angle=400), r"^Cylinder: angle = 400, the angle is in \(0, 360\]"),
    (lambda: px3.Torus((0, 0, 0), 1, 2), r"^Torus: r2 = 2 is not below r1 = 1"),
    (lambda: px3.Cone((0, 0, 0), 0, 0, 1), r"^Cone: r1 = 0, r2 = 0"),
    (lambda: px3.Cylinder((1, 1, 1), (1, 1, 1), 2), r"^Cylinder: a and b are the same point"),
    (lambda: px3.Box((0, 0, 0), (5, 0, 3)), r"^Box: the corners a and b lie level"),
    (lambda: px3.Cylinder((0, 0, 0), (1, 0, 0)), r"^Cylinder\(\) missing the argument 'r'"),
    (lambda: px3.Cylinder((0, 0, 0), (1, 0, 0), 1, h=2), r"^Cylinder\(\) got an unexpected keyword argument 'h'"),
])
def test_a_primitive_with_a_wrong_size_raises(call, message):
    with pytest.raises((ValueError, TypeError), match=message):
        call()


def test_the_primitives_name_their_reference_point():
    assert px3.Box(corner=(1, 2, 3), l=1, w=1, h=1).bounding_box == ((1, 2, 3), (2, 3, 4))
    assert px3.Wedge(corner=(0, 0, 0), l=10, w=4, h=3, l_top=4).mass == pytest.approx((10 + 4) / 2 * 3 * 4, rel=TOL)
    assert px3.Cylinder(base=(0, 0, 1), r=2, h=5).bounding_box[0][2] == pytest.approx(1, abs=TOL)
    assert px3.Cone(base=(0, 0, 1), r1=3, r2=1, h=5).bounding_box[0][2] == pytest.approx(1, abs=TOL)
    for part, tol in ((px3.Sphere(center=(0, 0, 5), r=3), 1e-6), (px3.Torus(center=(0, 0, 5), r1=10, r2=2), 1e-6),
                      (px3.Ellipsoid(center=(0, 0, 5), r1=3, r2=2, r3=1), 1e-3)):
        assert part.center == pytest.approx((0, 0, 5), abs=tol)


def test_cylinder_cone_and_box_go_from_one_point_to_another():
    rod = px3.Cylinder((0, 0, 0), (40, 0, 0), 5)
    assert rod.mass == pytest.approx(math.pi * 25 * 40, rel=TOL)
    assert rod.bounding_box[0][0] == pytest.approx(0, abs=1e-6) and rod.bounding_box[1][0] == pytest.approx(40, abs=1e-6)
    assert px3.Cylinder((1, 2, 3), (4, 6, 3), 1).mass == pytest.approx(math.pi * 5, rel=TOL)
    assert px3.Cylinder(a=(0, 0, 0), b=(0, 0, 7), r=2).mass == pytest.approx(math.pi * 4 * 7, rel=TOL)
    half = px3.Cylinder((0, 0, 0), (0, 0, 10), 2, angle=180).bounding_box
    assert sum(half, ()) == pytest.approx(sum(px3.Cylinder((0, 0, 0), 2, 10, angle=180).bounding_box, ()), abs=1e-9)
    (x0, y0, z0), (x1, y1, z1) = px3.Cylinder((0, 0, 0), (10, 0, 0), 2, angle=90).bounding_box
    assert (y0, z0, y1, z1) == pytest.approx((0, 0, 2, 2), abs=1e-6)
    cone = px3.Cone((0, 0, 0), (0, 0, 6), 3, 0)
    assert cone.mass == pytest.approx(math.pi * 9 * 6 / 3, rel=TOL) and cone.bounding_box[1][2] == pytest.approx(6, abs=1e-6)
    assert px3.Box((40, 20, 5), (0, 0, 0)).bounding_box == ((0, 0, 0), (40, 20, 5))
    on_xz = px3.Box((0, 0, 0), (2, 3, 4), plane=px.XZ)
    assert on_xz.mass == pytest.approx(24, rel=TOL) and on_xz.bounding_box == px3.Box((0, 0, 0), 2, 3, 4, plane=px.XZ).bounding_box


def test_faces_edges_and_vertices_are_listed_once():
    b = box()
    assert (len(b.faces), len(b.edges), len(b.vertices)) == (6, 12, 8)
    scope = b.faces[0].id[len(b.id) + 1:].rsplit(".Face.", 1)[0]
    assert b.id.startswith("Shape.") and scope.startswith("Box.")
    assert [f.id for f in b.faces] == ["%s.%s.Face.%d" % (b.id, scope, k) for k in range(1, 7)]
    assert {f.kind for f in b.faces} == {"plane"}
    assert {e.kind for e in b.edges} == {"line"}
    c = px3.Cylinder((0, 0, 0), 1, 2)
    assert sorted(f.kind for f in c.faces) == ["cylinder", "plane", "plane"]
    assert {e.kind for e in c.edges} == {"circle", "line"}
    assert sum(f.mass for f in b.faces) == pytest.approx(2 * (200 + 50 + 100), rel=TOL)


def test_a_name_set_on_a_view_is_the_parts_and_reaches_netgen():
    b = box()
    b.faces.Max(px.z).name = "top"
    b.name = "steel"
    assert [f.name for f in b.faces if f.name] == ["top"]
    assert b.name == "steel"
    netgen = b.ToOCCShape()
    assert [f.name for f in netgen.faces if f.name] == ["top"]
    assert netgen.solids[0].name == "steel"
    assert b.faces(name="top")[0].center == pytest.approx((5, 10, 5), abs=TOL)


def test_a_copy_keeps_its_own_names():
    b = box()
    c = b.Copy()
    c.faces.Max(px.z).name = "lid"
    assert [f.name for f in b.faces if f.name] == []
    assert [f.name for f in c.faces if f.name] == ["lid"]


def test_a_part_without_solids_has_no_name():
    shell = px3.Faces(box().faces)
    assert shell.kind == "shell" and shell.name is None
    with pytest.raises(ValueError, match=r"^name: the part has no solid; set it on its faces"):
        shell.name = "x"


def test_booleans_keep_the_names_of_the_parts():
    b = box()
    b.faces.Max(px.z).name = "top"
    cut = b - px3.Cylinder((5, 10, 0), 2, 5)
    assert isinstance(cut, px3.Shape)
    assert cut.mass == pytest.approx(1000 - math.pi * 4 * 5, rel=TOL)
    assert [f.name for f in cut.faces if f.name] == ["top"]
    assert (b + px3.Box((10, 0, 0), 1, 1, 1)).mass == pytest.approx(1001, rel=TOL)
    assert (b * px3.Box((5, 5, 0), 10, 10, 10)).mass == pytest.approx(5 * 10 * 5, rel=TOL)
    assert (b - occ.Box((0, 0, 0), (1, 1, 1))).mass == pytest.approx(999, rel=TOL)


def test_a_move_keeps_the_views_and_a_copy_moves_apart():
    b = box()
    top = b.faces.Max(px.z)[0]
    assert b.Translate((0, 0, 1)) is b
    assert top.center == pytest.approx((5, 10, 6), abs=TOL)
    assert b.Translate(1, 0, 0).bounding_box == ((1, 0, 1), (11, 20, 6))
    turned = b.Rotated((0, 0, 0), (0, 0, 1), 90)
    (x0, y0, _), (x1, y1, _) = turned.bounding_box
    assert (x0, y0, x1, y1) == pytest.approx((-20, 1, 0, 11), abs=1e-9)
    assert b.bounding_box == ((1, 0, 1), (11, 20, 6))
    assert b.Mirrored((0, 0, 0), (1, 0, 0)).bounding_box[1][0] == pytest.approx(-1, abs=TOL)
    assert b.Scaled((0, 0, 0), 2).mass == pytest.approx(8000, rel=TOL)


def test_a_scale_scales_the_mesh_sizes_when_asked():
    b = box()
    top = b.faces.Max(px.z)[0]
    top.maxh, top.minh = 2.0, 0.5
    assert b.Scaled((0, 0, 0), 0.5).faces.Max(px.z)[0].maxh == 2.0
    half = b.Scaled((0, 0, 0), 0.5, scale_maxh=True, scale_minh=True).faces.Max(px.z)[0]
    assert (half.maxh, half.minh) == (1.0, 0.25)
    assert (top.maxh, top.minh) == (2.0, 0.5)
    assert b.Scale((0, 0, 0), 2, scale_maxh=True) is b
    assert (top.maxh, top.minh) == (4.0, 0.5)
    assert b.bounding_box == ((0, 0, 0), (20, 40, 10))
    b.Translate((1, 0, 0))
    assert (top.maxh, top.minh) == (4.0, 0.5)
    assert b.Rotated((0, 0, 0), (0, 0, 1), 90).faces.Max(px.z)[0].minh == 0.5


def test_layer_and_quad_dominated_survive_a_boolean():
    b = box()
    top = b.faces.Max(px.z)[0]
    top.layer, top.quad_dominated = 3, True
    cut = b - px3.Cylinder((5, 10, 0), 2, 1)
    assert (cut.faces.Max(px.z)[0].layer, cut.faces.Max(px.z)[0].quad_dominated) == (3, True)
    assert (cut.faces.Min(px.z)[0].layer, cut.faces.Min(px.z)[0].quad_dominated) == (None, None)


def test_views_have_a_bounding_box():
    b = box()
    assert b.faces.Max(px.z)[0].bounding_box == ((0, 0, 5), (10, 20, 5))
    assert b.solids[0].bounding_box == b.bounding_box
    for e in b.edges:
        assert e.bounding_box == (tuple(map(min, e.start, e.end)), tuple(map(max, e.start, e.end)))


def test_the_booleans_run_on_several_threads_by_default_as_in_2d():
    for call in (px3.Unify, px3.Intersect, px3.Subtract, px3.Glue):
        assert inspect.signature(call).parameters["multithreaded"].default is True
    assert px3.Unify([box(), px3.Box((10, 0, 0), 1, 1, 1)], multithreaded=False).mass == pytest.approx(1001, rel=TOL)


def test_pad_and_pocket_give_a_px3_part_with_the_profiles_names():
    f = px.Face([px.Circle((0, 0), 1)])
    f.name = "rod"
    pad = px3.Pad(f, 2)
    assert isinstance(pad, px3.Shape)
    assert pad.mass == pytest.approx(2 * math.pi, rel=TOL)
    assert pad.name == "rod"
    b = box()
    b.faces.Max(px.z).name = "top"
    hole = px.Face([px.Circle((5, 10), 1, plane=px.Plane(origin=(0, 0, 5)))])
    pocket = px3.Pocket(b, hole, 2)
    assert pocket.mass == pytest.approx(1000 - 2 * math.pi, rel=TOL)
    assert [f.name for f in pocket.faces if f.name] == ["top"]
    assert px3.Pocket(b, hole, until=b.faces.Min(px.z)).mass == pytest.approx(1000 - 5 * math.pi, rel=TOL)
    assert not hasattr(px, "Pad") and not hasattr(px, "Pocket")


def test_propagation_runs_across_the_faces_as_in_2d():
    b = box()
    top = b.faces.Max(px.z)
    assert len(b.faces(top, propagate=px.Coincident)) == 6
    assert len(b.edges(b.edges[0], propagate=px.Coincident)) == 1
    netgen_box = occ.Box((0, 0, 0), (10, 20, 5))
    rounded = px3.FromOCC(netgen_box.MakeFillet(netgen_box.faces.Max(occ.Z).edges, 1))
    top = rounded.faces.Max(px.z)
    tangent = rounded.faces(top, propagate=px.Tangent)
    rest = rounded.faces - tangent
    assert len(rest) == 1 and rest[0].center[2] == pytest.approx(0, abs=TOL)
    assert {f.kind for f in tangent} == {"plane", "cylinder"}
    assert len(rounded.faces(top, propagate=px.Curvature)) == 1


def test_edges_propagate_along_a_tangent_loop():
    sk = px.QuickSketch().Move((0, 0)).Line((4, 0)).Arc(1, 180).Line((0, 2)).Arc(1, 180)
    slot = px3.Pad(sk.Face(), 1)
    top = slot.faces.Max(px.z)[0]
    line = top.edges(kind="line")[0]
    assert len(slot.edges(line, propagate=px.Tangent)) == 4


def test_the_difference_of_selections():
    b = box()
    top = b.faces.Max(px.z)
    assert len(b.faces - top) == 5
    assert top[0] not in list(b.faces - top)
    shape = px.Glue([px.Move((0, 0)).Rectangle(2, 1).Face(), px.Move((2, 0)).Rectangle(1, 1).Face()])
    assert len(shape.edges - shape.edges(kind="line")[0:2]) == len(shape.edges) - 2


def test_joined_faces_and_edges_stay_px3_parts_when_flat():
    b = box()
    top = b.faces.Max(px.z)
    flat = px3.Faces(top)
    assert isinstance(flat, px3.Shape) and flat.kind == "face" and flat.mass == pytest.approx(200, rel=TOL)
    assert px.Plane(flat.ToPX()).origin[2] == pytest.approx(5, abs=TOL)
    shell = px3.Faces(b.faces)
    assert isinstance(shell, px3.Shape) and shell.kind == "shell"
    two = px3.Faces([b.faces.Max(px.z)[0], b.faces.Min(px.z)[0]])
    assert isinstance(two, px3.Shape) and two.kind == "compound"
    outline = px3.Wires(top[0].edges)
    assert isinstance(outline, px3.Shape) and outline.kind == "wire" and outline.mass == pytest.approx(60, rel=TOL)
    c = px3.Cylinder((0, 0, 0), 1, 2)
    circles = px3.Wires(c.edges(kind="circle"))
    assert isinstance(circles, px3.Shape) and circles.kind == "compound"
    with pytest.raises(TypeError, match=r"^px3.Faces: .* is no face"):
        px3.Faces(b.edges)



def test_a_flat_px3_face_shape_or_selection_is_a_profile_read_exactly():
    b = box()
    top = b.faces.Max(px.z)
    for profile in (top, top[0], px3.Faces(top)):
        assert px3.Pad(profile, 2).mass == pytest.approx(400, rel=TOL)
    # Pappus: the 10 x 20 top turned about its edge along y: 200 * 2 pi * 5
    assert px3.Revolve(top, ((0, 0, 5), (0, 1, 0))).mass == pytest.approx(200 * 2 * math.pi * 5, rel=TOL)
    with pytest.raises(ValueError, match=r"Pad\(profile\): the shape does not lie in one plane"):
        px3.Pad(b, 2)


def test_a_condition_at_the_value_a_px3_face_s_centre_lies_on_counts_it_on_the_bound():
    base = px.QuickSketch().RectangleC(120, 80)
    base.Fillet(base.Wire().vertices, 10)
    base.Move((0, 0)).Circle(20)
    for x in (-45, 45):
        for y in (-25, 25):
            base.Move((x, y)).Circle(4.5)
    housing = px3.Pad(base, 12)
    housing += px3.Pad(px.QuickSketch(housing.faces.Max(px.z)).Circle(30).Circle(20), 25)
    housing.Fillet(housing.edges(kind="circle")[px.z < 13].Max("length"), 5)
    housing.Chamfer(housing.edges(kind="circle")[px.z > 36].Max("length"), 2)
    cylinders = housing(kind="cylinder")
    # the boss's outside and the bore are centred on the axis, x = 0, which OCC's integration reads within 1e-14
    assert len(cylinders[px.x > 0]) == len(cylinders[px.x < 0]) == 4
    assert len(cylinders[px.x >= 0]) == len(cylinders[px.x <= 0]) == len(cylinders) - 4



def test_check_shape_calls_a_solid_closed_and_a_lone_face_not():
    b = box()
    assert px.debug.CheckShape(b)["closed"] and px.debug.CheckShape(px3.Cylinder((0, 0, 0), 5, 10))["closed"]
    assert not px.debug.CheckShape(px3.Faces(b.faces.Max(px.z)))["closed"]

def test_a_flat_view_copies_as_a_px3_part():
    b = box()
    b.faces.Max(px.z).name = "top"
    face = b.faces.Max(px.z)[0].Copy()
    assert isinstance(face, px3.Shape) and face.kind == "face"
    assert face.faces[0].name == "top" and face.mass == pytest.approx(200, rel=TOL)
    assert face.ToPX().faces[0].name == "top"
    side = px3.Cylinder((0, 0, 0), 1, 2).faces(kind="cylinder")[0].Copy()
    assert isinstance(side, px3.Shape) and side.kind == "face"


def test_fromocc_reads_flat_shapes_as_before_and_solids_as_px3(tmp_path):
    flat = px.FromOCC(occ.WorkPlane().Rectangle(2, 1).Face())
    assert isinstance(flat, px.Shape) and flat.mass == pytest.approx(2, rel=TOL)
    solid = px.FromOCC(occ.Box((0, 0, 0), (1, 2, 3)))
    assert isinstance(solid, px3.Shape) and solid.mass == pytest.approx(6, rel=TOL)
    assert px3.FromOCC is px.FromOCC
    b = box()
    b.faces.Max(px.z).name = "top"
    path = tmp_path / "box.step"
    b.WriteStep(path)
    back = px3.FromStep(path)
    assert isinstance(back, px3.Shape) and back.mass == pytest.approx(1000, rel=1e-6)
    assert [f.name for f in back.faces if f.name] == ["top"]


def test_calls_that_take_netgen_shapes_take_px3_ones():
    b = box()
    top = b.faces.Max(px.z)[0]
    assert px.Intersect3d(px.Plane(origin=(0, 0, 2.5)), b).mass == pytest.approx(200, rel=TOL)
    assert sum(w.mass for w in px.Project(b, px.XY)) == pytest.approx(60, rel=TOL)
    assert px.Plane(px.QuickSketch(top)).origin[2] == pytest.approx(5, abs=TOL)
    assert px.debug.CheckShape(b)["valid"]
    assert b.Distance((20, 0, 0)) == pytest.approx(10, rel=TOL)
    assert top.Distance(px3.Box((0, 0, 7), 1, 1, 1)) == pytest.approx(2, rel=TOL)
    geometry = px.OCCGeometry(b)
    assert geometry.GenerateMesh(maxh=5).ne > 0


def test_a_part_shows_as_an_isometric_drawing():
    pytest.importorskip("matplotlib")
    svg = box()._repr_svg_()
    assert svg.startswith("<svg") or "<svg" in svg[:300]
    width, height = (float(re.search(rf'{k}="([0-9.]+)pt"', svg).group(1)) for k in ("width", "height"))
    assert width < 595.27 * 0.9 and height < 841.89 * 0.9
    assert px3.Wires(px3.Cylinder((0, 0, 0), 1, 2).edges(kind="circle"))._repr_svg_() is None


def test_the_n_ary_operations_keep_the_names_of_the_parts():
    b = box()
    b.faces.Max(px.z).name = "top"
    other = px3.Box((10, 0, 0), 5, 20, 5)
    other.faces.Max(px.x).name = "end"
    one = px3.Unify([b, other])
    assert isinstance(one, px3.Shape) and one.mass == pytest.approx(1500, rel=TOL)
    assert sorted(f.name for f in one.faces if f.name) == ["end", "top"]
    glued = px3.Glue([b, px3.Box((5, 0, 0), 10, 20, 5)])
    assert len(glued.ToOCCShape().solids) == 3 and glued.mass == pytest.approx(1500, rel=TOL)
    assert px3.Intersect([b, px3.Box((5, 0, 0), 10, 20, 5), px3.Box((0, 0, 0), 7, 20, 5)]).mass == pytest.approx(200, rel=TOL)
    cut = px3.Subtract([b, px3.Cylinder((5, 10, 0), 2, 5), px3.Cylinder((2, 2, 0), 1, 5)])
    assert cut.mass == pytest.approx(1000 - 25 * math.pi, rel=TOL)
    both = px3.Compound([b, px3.Box((20, 0, 0), 1, 1, 1)])
    assert both.kind == "compound" and both.mass == pytest.approx(1001, rel=TOL)
    assert px3.Unify([b]).mass == pytest.approx(1000, rel=TOL)
    flat = px3.Unify([b.faces.Max(px.z)[0], px3.Box((0, 0, 0), 10, 30, 5).faces.Max(px.z)[0]])
    assert isinstance(flat, px3.Shape) and flat.mass == pytest.approx(300, rel=TOL)
    with pytest.raises(ValueError, match=r"^px3.Unify: the list is empty"):
        px3.Unify([])


def test_a_big_part_shows_as_text(monkeypatch):
    pytest.importorskip("matplotlib")
    assert px.config.max_preview_edges_3d == 200
    assert box()._repr_svg_() is not None
    monkeypatch.setattr(px.config, "max_preview_edges_3d", 11)
    assert box()._repr_svg_() is None


def test_solids_are_views_that_name_the_parts_materials():
    glued = px3.Glue([box(), px3.Box((5, 0, 0), 10, 20, 5)])
    assert len(glued.solids) == 3 and {s.kind for s in glued.solids} == {"solid"}
    assert sum(s.mass for s in glued.solids) == pytest.approx(1500, rel=TOL)
    glued.solids.Max(px.x).name = "right"
    assert [s.name for s in glued.solids if s.name] == ["right"]
    assert sorted(s.name for s in glued.ToOCCShape().solids if s.name) == ["right"]
    right = glued.solids(name="right")[0]
    assert len(right.faces) == 6 and right.center[0] == pytest.approx(12.5, abs=TOL)
    assert glued.name is None
    glued.name = "steel"
    assert {s.name for s in glued.solids} == {"steel"}


def test_a_board_stackup_names_its_solids():
    import os
    board = px.FromKiCad(os.path.join(os.path.dirname(__file__), "data", "kicad", "small_board.kicad_pcb"), [1.6])
    assert isinstance(board, px3.Shape)
    assert [s.name for s in board.solids] == ["dielectric_1"]


def section(z, size=10.0):
    return px.Move((0, 0)).Rectangle(size, size).Face().Translated((0, 0, z))


def test_a_fillet_occ_cannot_take_names_the_edges():
    stack = px3.StackedPrisms([section(0), section(1), section(3)], names=["a", "b"])
    corner = [e for e in stack.edges if e.kind == "line" and abs(e.center[0]) < 1e-9 and abs(e.center[1]) < 1e-9][:1]
    with pytest.raises(ValueError, match=r"^Fillet: OCC cannot take the edges \(.*\): "):
        stack.Filleted(corner, 0.5)


def test_stacked_prisms_fill_between_placed_sections():
    stack = px3.StackedPrisms([section(0), section(1), section(3)], names=["a", "b"])
    assert isinstance(stack, px3.Shape) and len(stack.solids) == 2
    assert sorted((s.name, round(s.mass, 9)) for s in stack.solids) == [("a", 100.0), ("b", 200.0)]
    down = px3.StackedPrisms([section(3), section(1), section(0)], names=["b", "a"])
    assert sorted((s.name, round(s.mass, 9)) for s in down.solids) == [("a", 100.0), ("b", 200.0)]
    lifted = px3.StackedPrisms([section(0), section(0)], heights=[0, 2])
    assert lifted.mass == pytest.approx(200, rel=TOL) and lifted.solids[0].name is None
    copper = px.Move((2, 2)).Rectangle(3, 3).Face()
    copper.name = "pad"
    inside = px3.StackedPrisms([copper, copper.Translated((0, 0, 1))], region=section(0), names=["core"])
    assert inside.mass == pytest.approx(100, rel=TOL)
    assert "pad" in {f.name for f in inside.faces}
    turned = px.Move((0, 0)).Rectangle(10, 10).Face().Rotated((0, 0, 0), (1, 0, 0), 90)
    with pytest.raises(ValueError, match=r"^StackedPrisms: the sections and the region lie on parallel planes"):
        px3.StackedPrisms([section(0), turned])
    with pytest.raises(ValueError, match=r"^StackedPrisms: the sections are not in order"):
        px3.StackedPrisms([section(0), section(2), section(1)])
    with pytest.raises(ValueError, match=r"^StackedPrisms: give two sections or more"):
        px3.StackedPrisms([section(0)])


def test_a_boolean_that_leaves_one_solid_is_a_solid():
    b = px3.Box((0, 0, 0), 10, 10, 10)
    c = px3.Cylinder((5, 5, 0), 2, 10)
    assert (b - c).kind == px3.Subtract([b, c]).kind == px3.Unify([b, c.Translated((0, 0, 5))]).kind == "solid"
    assert px3.Compound([b, px3.Box((20, 0, 0), 1, 1, 1)]).kind == "compound"


def test_a_selection_of_one_face_is_a_plane_for_sketches_planes_and_draft():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    top = box.faces.Max(px.z)
    for make in (px.QuickSketch, px.Sketch, px.Plane):
        assert px.Plane(make(top)).origin[2] == pytest.approx(10)
    with pytest.raises(ValueError, match="the selection chooses 6 elements; a plane is one face"):
        px.QuickSketch(box.faces)
    sides = box.faces - box.faces.Max(px.z) - box.faces.Min(px.z)
    drafted = px3.Draft(box, sides, 1.5, box.faces.Min(px.z))
    assert drafted.mass == pytest.approx(px3.Draft(box, sides, 1.5, box.faces.Min(px.z)[0]).mass)
    part = px3.Part()
    part.Pad(part.Sketch(px.XY).Move((0, 0)).Rectangle(10, 10), 5)
    lid = part.Sketch(part.faces.Max(px.z))
    part.Update({"Pad.1.length": 8})
    assert px.Plane(lid).origin[2] == pytest.approx(8)


def test_a_sweep_moved_to_its_path_runs_along_the_profile_s_origin_and_a_flat_one_raises():
    disc = px.Circle((0, 0), 5).Face()
    arc = px.QuickSketch(px.XZ).Arc(15, -90)
    bent = px3.Sweep(disc, arc, move_to_path=True)
    assert bent.mass == pytest.approx(25 * math.pi * 15 * math.pi / 2, rel=1e-6)
    u = px.QuickSketch(px.XZ).Line((0, 15)).Arc(15, -90).Line(70).Arc(15, -90).Line(15)
    assert px3.Sweep(disc, u, move_to_path=True).mass == pytest.approx(25 * math.pi * (100 + 15 * math.pi), rel=1e-6)
    with pytest.raises(ValueError, match="its plane holds the spine's direction at the spine's start"):
        px3.Sweep(disc, arc)


def test_px3_selections_add_for_one_call():
    block = px3.Box((0, 0, 0), 10, 10, 10)
    feet = block.edges(near=(5, 0, 0)) + block.edges(near=(5, 10, 0))
    assert len(feet) == 2 and block.Filleted(feet, 1).mass < block.mass


def test_a_px3_selection_s_outline_and_its_2d_only_measures():
    cut = px3.Box((0, 0, 0), 40, 30, 10) - px3.Cylinder((20, 15, 0), 5, 10)
    top = cut.faces.Max(px.z)
    outline = top.outline
    assert len(outline) == 4 and all(e.kind == "line" for e in outline)
    with pytest.raises(TypeError, match=r"^Measure\(at=\) of several edges measures along a 2D object's edges"):
        top.edges.Measure(at=0.5)
    with pytest.raises(TypeError, match=r"^Hausdorff measures along a 2D object's edges"):
        cut.faces.Max(px.z).Hausdorff(cut.faces.Min(px.z))


def test_a_px3_selection_of_edges_gives_the_faces_they_bound():
    block = px3.Box((0, 0, 0), 40, 30, 10) - px3.Cylinder((20, 15, 0), 5, 10)
    rim = block.faces.Max(px.z).edges(kind="circle")
    assert sorted(f.id for f in rim.faces) == sorted(f.id for f in rim[0].faces)
    assert {f.kind for f in rim.faces} == {"plane", "cylinder"}
    assert [e.id for e in rim.edges] == [rim[0].id]


def test_coincident_chains_px3_edges_among_the_chosen_ones():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    assert len(box.faces.Max(px.z).edges(near=(5, 0, 10), propagate=px.Coincident)) == 4
    assert len(box.edges(near=(5, 0, 10), propagate=px.Coincident)) == 1
    plate = px3.Box((0, 0, 0), 40, 30, 5)
    plate = plate.Filleted(plate.edges(kind="line")[(px.z > 1) & (px.z < 4)], 5)
    assert len(plate.faces.Max(px.z).edges(near=(20, 0, 5), propagate=px.Tangent)) == 8


def test_topx_of_a_curved_face_names_topx():
    with pytest.raises(ValueError, match=r"^ToPX: the shape does not lie in one plane; px\.Intersect3d"):
        px3.Cylinder((0, 0, 0), 5, 10).faces(kind="cylinder")[0].ToPX()


def test_measure_type_of_a_boolean_s_one_solid_is_solid():
    bushing = px3.Cylinder((0, 0, 0), 20, 30) - px3.Cylinder((0, 0, 0), 12, 30)
    m = bushing.Measure()
    assert bushing.kind == m["type"] == "solid" and m["solids"] == 1
    assert px3.Compound([bushing, px3.Box((50, 0, 0), 1, 1, 1)]).Measure()["type"] == "compound"


def test_sketch_only_keys_on_a_px3_part_say_so():
    b = px3.Box((0, 0, 0), 60, 40, 20)
    edge = b.edges[0]._local
    with pytest.raises(ValueError, match=r"a point an id names \(.start, .end, .mid, .center\) is a sketch's"):
        b(edge + ".end")
    with pytest.raises(ValueError, match=r"^h is a coordinate on a sketch's plane"):
        b.faces[px.h > 1]
    assert len(b.faces[px.z > 1]) == 5


def test_px3_elements_read_their_radius_and_select_by_their_measures():
    part = px3.Box((0, 0, 0), 40, 40, 10) - px3.Cylinder((20, 20, -1), 6, 12)
    assert len(part.edges[px.radius == 6]) == 2 and all(e.radius == pytest.approx(6, rel=1e-12) for e in part.edges[px.radius == 6])
    with pytest.raises(ValueError, match="radius: a line edge has no radius; arcs and circles have one"):
        part.edges(kind="line")[0].radius
    bore = part.faces[px.radius == 6]
    assert len(bore) == 1 and bore[0].kind == "cylinder"
    assert part.edges.Max(px.length)[0].mass == pytest.approx(40, rel=1e-12)
    assert part.faces.Max(px.area)[0].mass == pytest.approx(40 * 40 - math.pi * 36, rel=1e-9)
    assert part.solids.Max(px.volume)[0].mass == pytest.approx(part.mass, rel=1e-12)
    assert len(part.edges[px.angle == 360]) == 2 and len(part.faces[px.volume > 0]) == 0
    assert len(px3.Sphere((0, 0, 0), 3).faces[px.radius == 3]) == 1
    side = px3.Cone((0, 0, 0), 3, 1, 5).faces[px.half_angle > 0]
    assert len(side) == 1 and px.half_angle.of(side[0]) == pytest.approx(math.degrees(math.atan(2 / 5)), rel=1e-9)
    with pytest.raises(AttributeError, match=r"its size \(length, area or volume\) is \.mass"):
        part.volume
    with pytest.raises(AttributeError, match=r"is \.mass"):
        part.faces[0].area


def test_px3_faces_and_edges_select_by_how_they_point():
    part = px3.Box((0, 0, 0), 40, 40, 10) - px3.Cylinder((20, 20, -1), 6, 12)
    up = part.faces[px.normal == px.Z]
    assert len(up) == 1 and up[0].center[2] == pytest.approx(10, abs=1e-9)
    assert len(part.faces[px.normal == (0, 0, -1)]) == 1 and len(part.faces[px.normal != px.Z]) == 5
    assert len(part.edges[px.direction == px.X]) == 4 and len(part.edges[px.direction == (-1, 0, 0)]) == 4
    assert len(part.faces[px.axis == px.Z]) == 1 and len(part.edges[px.axis == px.Z]) == 2
    assert px.normal.of(up[0]) == pytest.approx((0, 0, 1), abs=1e-12)
    with pytest.raises(ValueError, match="normal: the cylinder"):
        px.normal.of(part.faces[px.axis == px.Z][0])


def test_parts_that_do_not_overlap_have_an_empty_common_part():
    a = px3.Box((0, 0, 0), 10, 10, 10)
    pin = px3.Cylinder((5, 5, -1), 2, 12)
    for b in (px3.Box((10, 0, 0), 10, 10, 10), px3.Box((11, 0, 0), 10, 10, 10), pin * px3.Box((-50, -50, 20), 100, 100, 5)):
        common = a * b
        assert common.mass == 0 and len(common.faces) == 0 and common.center == (0, 0, 0)
        assert common.bounding_box == ((0, 0, 0), (0, 0, 0)) and common.Measure()["faces"] == 0
    assert ((a - px3.Cylinder((5, 5, -1), 3, 12)) * pin).mass == 0
    assert (a * px3.Box((9, 0, 0), 10, 10, 10)).mass == pytest.approx(100, rel=1e-12)
    empty = a * px3.Box((20, 0, 0), 1, 1, 1)
    assert (a * empty).mass == 0 and (empty * a).mass == 0 and (empty - a).mass == 0
    assert (a - empty).mass == pytest.approx(1000, rel=1e-12) and (a + empty).mass == pytest.approx(1000, rel=1e-12)
    assert px3.Glue([a, empty]).mass == pytest.approx(1000, rel=1e-12)


def test_the_union_of_empty_parts_is_empty():
    empty = px3.Box((0, 0, 0), 10, 10, 10) * px3.Box((20, 0, 0), 1, 1, 1)
    for united in (px3.Unify([empty, empty]), empty + empty, px3.Unify([empty])):
        assert united.mass == 0 and len(united.faces) == 0


def test_a_second_boss_padded_up_to_a_cavity_wall_split_by_the_first_unites():
    """the engine piston's pin bosses: OCC's splitter gives the second boss's end an arc 1e-12 inside the cavity's circle,
    which the plane pre-split must leave to OCC; its pieces made OCC's fuse come back empty"""
    xz = px.Plane(origin=(0, 0, 0), normal=(0, -1, 0), axis=(1, 0, 0))
    part = px3.Part(id="cup")
    part.Revolve(part.QuickSketch(xz).Rectangle((0, -30), (39.8, 32)), px.V, id="body")
    part.RevolvedCut(part.QuickSketch(xz).Rectangle((0, -31), (33.5, 24)), px.V, id="cavity")
    for x, reverse in ((12, False), (-12, True)):
        wall = [f for f in part.faces(kind="cylinder") if abs(f.Measure()["radius"] - 33.5) < 1e-9][0]
        plane = px.Plane(origin=(x, 0, 0), normal=(1, 0, 0), axis=(0, 1, 0))
        sketch = part.QuickSketch(plane).Move((-14, 24)).Line((-14, 0)).Arc(center=(0, 0), sweep=180).Line((14, 24))
        part.Pad(sketch.Close(), until=wall, reverse=reverse)
    assert len(part.shape.solids) == 1
    assert part.shape.mass == pytest.approx(158478.783218, rel=1e-9)


def hull_web(r1=45.0, r2=35.0, d=250.0, h=24.0):
    """the hull of two circles padded h: a link's web, its small end a cylinder of r2 around (d, 0)"""
    s, c = (r1 - r2) / d, math.sqrt(1 - ((r1 - r2) / d) ** 2)
    quad = px3.Pad(px.Face([px.FromPolyline([(r1 * s, r1 * c), (d + r2 * s, r2 * c), (d + r2 * s, -r2 * c),
                                             (r1 * s, -r1 * c)], closed=True, plane=px.XY)]), h)
    return quad + px3.Cylinder((0, 0, 0), r1, h) + px3.Cylinder((d, 0, 0), r2, h)


def test_a_boss_through_a_hull_end_on_its_own_cylinder_adds_its_whole_volume():
    web, r2 = hull_web(), 35.0
    linked = web + px3.Cylinder((250, 0, -6), r2, 42, id="boss")
    assert linked.mass == pytest.approx(web.mass + math.pi * r2**2 * 18, rel=1e-12)
    assert len(linked.faces) == 8 and min(f.mass for f in linked.faces) > 0
    boss = sorted(str(f.id).split(".boss.")[1] for f in linked.faces if ".boss." in str(f.id))
    assert boss == ["Face.1", "Face.2.1", "Face.3"]
    assert px.debug.CheckShape(linked)["valid"] and px.debug.CheckShape(linked)["free_edges"] == 0


def test_a_union_leaves_its_parts_as_they_were():
    web, boss = hull_web(), px3.Cylinder((250, 0, -6), 35, 42)
    common = (web * boss).mass
    assert common == pytest.approx(math.pi * 35**2 * 24, rel=1e-12)
    assert (web * boss).mass == pytest.approx(common, rel=1e-12)
    linked = web + boss
    assert (web * boss).mass == pytest.approx(common, rel=1e-12)
    assert (web + boss).mass == pytest.approx(linked.mass, rel=1e-12) == web.mass + boss.mass - common
