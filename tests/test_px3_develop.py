# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ

TOL = 1e-6
R = 2.0
TANGENT = px.Plane(px.YZ, (R, 0, 0))


def pipe():
    return px3.Cylinder((0, 0, -5), R, 20)


def side(part):
    return part.faces(kind="cylinder|cone|sphere|torus")[0]


def occ_edges(out):
    """the result's edges through netgen's shape: a result in one plane is a planex object"""
    return list(out.ToOCCShape().edges)


def length(out):
    return sum(e.mass for e in occ_edges(out))


def ends(out):
    edges = occ_edges(out)
    a, b = edges[0].start, edges[-1].end
    return (a.x, a.y, a.z), (b.x, b.y, b.z)


def midpoints(out):
    for e in occ_edges(out):
        t0, t1 = e.parameter_interval
        p = e.Value(0.5 * (t0 + t1))
        yield p.x, p.y, p.z


@pytest.mark.parametrize("end, size", [((math.pi * R, 0), math.pi * R), ((0, 3), 3.0),
                                       ((2 * math.pi * R, 5), math.hypot(2 * math.pi * R, 5)),
                                       ((3 * 2 * math.pi * R, 9), math.hypot(6 * math.pi * R, 9))])
def test_a_cylinder_develops_exactly(end, size):
    line = px.Line((0, 0), end, plane=TANGENT)
    out = px3.Develop(line, side(pipe()))
    assert isinstance(out, px3.Shape)
    assert length(out) == pytest.approx(size, rel=TOL)
    (x, y, z) = ends(out)[1]
    angle = end[0] / R
    assert (x, y, z) == pytest.approx((R * math.cos(angle), R * math.sin(angle), end[1]), abs=1e-6)
    assert all(abs(math.hypot(x, y) - R) < 1e-6 for x, y, _ in midpoints(out))


def test_a_circle_on_a_cylinder_keeps_its_length_and_names():
    circle = px.Circle((1, 2), 0.5, plane=TANGENT)
    circle.edges.name = "mark"
    out = px3.Develop(circle, side(pipe()))
    assert length(out) == pytest.approx(math.pi, rel=TOL)
    assert {e.name for e in occ_edges(out)} == {"mark"}


def test_a_cone_develops_exactly():
    cone = px3.Cone((0, 0, 0), 4, 1, 6)
    face = side(cone)
    plane = px.Plane(px.YZ, (3, 0, 2))
    for end in [(1.0, 0.0), (0.0, 1.0), (0.8, 0.6), (-0.5, 1.2)]:
        out = px3.Develop(px.Line((0, 0), end, plane=plane), face)
        assert length(out) == pytest.approx(math.hypot(*end), rel=1e-5), end


def test_a_sphere_develops_along_its_circle_and_profile():
    ball = px3.Sphere((0, 0, 0), R)
    face = side(ball)
    out = px3.Develop(px.Line((0, 0), (1.5, 0), plane=TANGENT), face)
    assert length(out) == pytest.approx(1.5, rel=TOL)
    up = px3.Develop(px.Line((0, 0), (0, 1.5), plane=TANGENT), face)
    assert length(up) == pytest.approx(1.5, rel=TOL)
    assert ends(up)[1] == pytest.approx((R * math.cos(1.5 / R), 0, R * math.sin(1.5 / R)), abs=1e-6)
    h, v = 1.0, 1.2
    hv = ends(px3.Develop(px.Line((0, 0), (h, v), plane=TANGENT), face, px3.DevelopHV))[1]
    vh = ends(px3.Develop(px.Line((0, 0), (h, v), plane=TANGENT), face, px3.DevelopVH))[1]
    assert math.atan2(hv[1], hv[0]) == pytest.approx(h / R, abs=1e-6)
    assert math.atan2(vh[1], vh[0]) == pytest.approx(h / (R * math.cos(v / R)), abs=1e-6)
    assert hv[2] == pytest.approx(R * math.sin(v / R), abs=1e-6) and vh[2] == pytest.approx(hv[2], abs=1e-6)
    hz = ends(px3.Develop(px.Line((0, 0), (0, 1.2), plane=TANGENT), face, px3.DevelopH))[1]
    assert hz[2] == pytest.approx(1.2, abs=1e-6)
    with pytest.raises(ValueError, match=r"^Develop: the object runs past a pole of the sphere"):
        px3.Develop(px.Line((0, 0), (0, 4), plane=TANGENT), face)


# on a cylinder a line along the axis or around it is a line or an arc of a circle in 3D, exactly
def test_lines_along_and_around_a_cylinder_develop_into_lines_and_circles():
    face = side(pipe())
    around = px3.Develop(px.Line((0, 0), (math.pi * R / 2, 0), plane=TANGENT), face)
    along = px3.Develop(px.Line((0, 0), (0, 3), plane=TANGENT), face)
    assert [e.kind for e in around.edges] == ["arc"] and around.edges[0].radius == pytest.approx(R, rel=1e-12)
    assert around.edges[0].mass == pytest.approx(math.pi * R / 2, rel=1e-12)
    assert [e.kind for e in along.edges] == ["line"] and along.edges[0].mass == pytest.approx(3.0, rel=1e-12)


# where the map is not affine the developed curve is fitted within 1e-9 of the size: a slanted line on a sphere in
# mode H (h along the equator, v along the axis) keeps z * 6 = 4 * 10 * angle at every point
def test_a_fitted_developed_curve_keeps_to_its_exact_form():
    ball = px3.Sphere((0, 0, 0), 10)
    out = px3.Develop(px.Line((0, 0), (6, 4), plane=px.Plane(px.YZ, (10, 0, 0))), side(ball), px3.DevelopH)
    worst = 0.0
    for e in occ_edges(out):
        t0, t1 = e.parameter_interval
        for k in range(41):
            p = e.Value(t0 + (t1 - t0) * k / 40)
            worst = max(worst, abs(p.z * 6 - 40 * math.atan2(p.y, p.x)))
    assert worst <= 7 * 2e-7


def test_develop_raises_for_faces_wrong_supports_and_an_origin_on_the_axis():
    face = side(pipe())
    with pytest.raises(TypeError, match=r"^Develop: faces are not developed"):
        px3.Develop(px.Face([px.Circle((0, 0), 1, plane=TANGENT)]), face)
    with pytest.raises(ValueError, match=r"^Develop: the face is no surface of revolution"):
        px3.Develop(px.Line((0, 0), (1, 0), plane=TANGENT), px3.Box((0, 0, 0), 1, 1, 1).faces[0])
    with pytest.raises(ValueError, match=r"^Develop: the origin lies on the surface's axis"):
        px3.Develop(px.Line((0, 0), (1, 0)), face)
    out = px3.Develop(px.Line((0, 0), (1, 0)), face, origin=(0, R, 0))
    assert length(out) == pytest.approx(1, rel=TOL)
    with pytest.raises(TypeError, match=r"^Develop: one flag"):
        px3.Develop(px.Line((0, 0), (1, 0), plane=TANGENT), face, px3.DevelopH, px3.DevelopV)


def test_a_projection_onto_a_cylinder_keeps_the_nearest_side():
    face = side(pipe())
    front = px.Plane(px.YZ, (5, 0, 0))
    circle = px.Circle((0, 0), 0.5, plane=front)
    near = px3.Projection(circle, face)
    assert isinstance(near, px3.Shape)
    assert all(x > 0 and abs(math.hypot(x, y) - R) < 1e-6 for x, y, _ in midpoints(near))
    both = px3.Projection(circle, face, nearest=False)
    xs = [x for x, _, _ in midpoints(both)]
    assert min(xs) < 0 < max(xs)
    along = px3.Projection(circle, face, direction=px3.Normal)
    assert all(x > 0 and abs(math.hypot(x, y) - R) < 1e-6 for x, y, _ in midpoints(along))


def test_a_projection_onto_a_flat_face_stays_a_px3_part():
    box = px3.Box((-5, -5, -5), 10, 10, 5)
    top = box.faces.Max(px.z)
    above = px.Plane(px.XY, (0, 0, 3))
    wire = px.FromPolyline([(-1, -0.5), (1, -0.5), (1, 0.5), (-1, 0.5)], closed=True, plane=above)
    flat = px3.Projection(wire, top)
    assert isinstance(flat, px3.Shape)
    assert flat.mass == pytest.approx(6, rel=TOL)
    slanted = px3.Projection(wire, top, direction=(0, 1, -1))
    assert slanted.mass == pytest.approx(6, rel=TOL)
    with pytest.raises(ValueError, match=r"^Projection: the direction lies in the object's plane"):
        px3.Projection(wire, top, direction=(1, 0, 0))
    with pytest.raises(TypeError, match=r"^Projection: faces are not projected"):
        px3.Projection(px.Face([wire]), top)


def test_a_sketchs_vertices_come_along_when_asked():
    sk = px.QuickSketch(TANGENT)
    sk.Move((0, 0)).Line((1, 0))
    sk.Vertex("hole", (0.5, 0.5))
    sk("hole").name = "hole"
    face = side(pipe())
    plain = px3.Develop(sk, face)
    assert "hole" not in {v.name for v in occ_vertices(plain)}
    out = px3.Develop(sk, face, vertices=True)
    holes = [v for v in occ_vertices(out) if v.name == "hole"]
    assert len(holes) == 1
    p = holes[0].p
    assert (p.x, p.y, p.z) == pytest.approx((R * math.cos(0.5 / R), R * math.sin(0.5 / R), 0.5), abs=1e-6)
    front = px.QuickSketch(px.Plane(px.YZ, (5, 0, 0)))
    front.Move((0, 0)).Line((0.5, 0))
    front.Vertex("mark", (0.2, 0.3))
    front("mark").name = "mark"
    marks = [v for v in occ_vertices(px3.Projection(front, face, vertices=True)) if v.name == "mark"]
    assert len(marks) == 1 and marks[0].p.x > 0
    with pytest.raises(TypeError, match=r"^Develop\(vertices=True\): a sketch's vertices"):
        px3.Develop(px.Line((0, 0), (1, 0), plane=TANGENT), face, vertices=True)


def occ_vertices(out):
    return list(out.ToOCCShape().vertices)
