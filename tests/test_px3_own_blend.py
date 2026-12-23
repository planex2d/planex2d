"""px3.Blend on px3's own kernel): a loft of two planar curves with the 2D Connect's speeds."""
import math
import warnings

import pytest

import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
Z, X = (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
LENGTH, GAP, HEIGHT = 4.0, 3.0, 2.0


def area(part):
    return sum(f.mass for f in part.faces)


def box_face(origin, normal, side):
    """a box about the plane through origin with the given normal; its face on that plane: (shape, face index)"""
    shape = M._BoxSolid(origin, normal, X if normal != X else (0.0, 1.0, 0.0), 20.0, 20.0, 1.0)
    part = OWN._Part(shape, "Support")
    axis = max(range(3), key=lambda k: abs(normal[k]))
    faces = range(len(part.faces))
    pick = (min if side < 0 else max)
    return shape, pick(faces, key=lambda k: M._FaceNormalsAt(shape, k, [(0.5, 0.5)])[0][0][axis])


def plane_face(z):
    return box_face((-10.0, -10.0, z - 1.0), Z, 1)


def blend(first, second, tensions=1, kind="auto", starts=None, reverse=None, miss=None):
    return OWN._Blend(first, second, tensions, False, False, kind, starts, reverse, None, None, miss)


def line(y, z):
    return px.Wire([px.Line((0, y), (LENGTH, y), plane=px.Plane(px.XY, (0, 0, z)))])


def circle(z, r):
    return px.Wire([px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z)))])


def rectangle(z, a):
    plane = px.Plane(px.XY, (0, 0, z))
    return px.Wire([px.Line((-a, -a), (a, -a), plane=plane), px.Line((a, -a), (a, a), plane=plane), px.Line((a, a), (-a, a), plane=plane),
                    px.Line((-a, a), (-a, -a), plane=plane)])


def connect_length(p0, p1, order):
    """the 2D core's Connect curve between p0 and p1 leaving and arriving along x (or -x): its length"""
    s = 1.0 if p1[0] >= p0[0] else -1.0
    sk = px.Sketch()
    sk.Line((p0[0] - s, p0[1]), p0)
    sk.Line(p1, (p1[0] + s, p1[1]))
    sk.Connect("Line.1.end", "Line.2.start", order)
    return sk.Wires()[0].edges[1].mass


def problems(part):
    return M._SolidOut(part._shape)["problems"]


@pytest.mark.parametrize("order", [px.Tangent, px.Curvature])
def test_blend_of_two_lines_is_the_extruded_connect_curve(order):
    part = blend((line(0, 0), plane_face(0.0), order), (line(GAP, HEIGHT), plane_face(HEIGHT), order))
    assert area(part) == pytest.approx(LENGTH * connect_length((0.0, 0.0), (GAP, HEIGHT), order), rel=1e-13)
    assert problems(part) == []
    normals = [M._FaceNormalsAt(part._shape, 0, [(k / 4.0, v)])[0][1] for v in (0.0, 1.0) for k in range(5)]
    assert all(abs(abs(n[2]) - 1.0) < 1e-13 for n in normals)


@pytest.mark.parametrize("radii", [(1.0, 2.0), (2.0, 1.0)])
def test_blend_of_coaxial_circles_is_the_revolved_connect_curve(radii):
    r0, r1 = radii
    part = blend((circle(0, r0), plane_face(0.0)), (circle(HEIGHT, r1), plane_face(HEIGHT)))
    profile = px.Sketch()
    s = 1.0 if r1 > r0 else -1.0
    profile.Line((r0 - s, 0.0), (r0, 0.0))
    profile.Line((r1, HEIGHT), (r1 + s, HEIGHT))
    profile.Connect("Line.1.end", "Line.2.start")
    revolved = px3.Revolve(px.Wire([profile.Wires()[0].edges[1].edge]), px.V, solid=False)
    assert area(part) == pytest.approx(area(revolved), rel=1e-12)
    assert problems(part) == []


def test_blend_of_square_rims_with_vertices_has_a_face_per_side():
    part = blend((rectangle(0.0, 2.0), plane_face(0.0)), (rectangle(HEIGHT, 3.0), plane_face(HEIGHT)), kind="vertices")
    assert len(part.faces) == 4
    assert problems(part) == []


def test_blend_with_vertices_of_unequal_counts_names_them():
    plane = px.Plane(px.XY, (0, 0, HEIGHT))
    triangle = px.Wire([px.Line((-2, -2), (2, -2), plane=plane), px.Line((2, -2), (0, 2), plane=plane), px.Line((0, 2), (-2, -2), plane=plane)])
    with pytest.raises(ValueError, match="section 2 has 3 vertices, an earlier section 4"):
        blend((rectangle(0.0, 2.0), plane_face(0.0)), (triangle, plane_face(HEIGHT)), kind="vertices")


def test_blend_reverse_runs_a_curve_the_other_way():
    first, second = (rectangle(0.0, 2.0), plane_face(0.0)), (rectangle(HEIGHT, 3.0), plane_face(HEIGHT))
    default = blend(first, second)
    assert area(blend(first, second, reverse=True)) == pytest.approx(area(default), rel=1e-12)
    one, other = blend(first, second, reverse=(True, False)), blend(first, second, reverse=(False, True))
    assert area(one) == pytest.approx(area(other), rel=1e-12)
    assert area(one) > area(default) * 1.01
    assert problems(one) == []


def test_blend_starts_moves_the_start_of_a_closed_curve():
    first, second = (rectangle(0.0, 2.0), plane_face(0.0)), (rectangle(HEIGHT, 3.0), plane_face(HEIGHT))
    moved = blend(first, second, starts=(None, (0.0, 3.0, HEIGHT)))
    assert len(moved.faces) == 8
    assert problems(moved) == []
    with pytest.raises(ValueError, match=r"Blend\(starts=\): the point .* is not on the second curve"):
        blend(first, second, starts=(None, (0.0, 3.5, HEIGHT)))


def test_blend_refuses_an_open_and_a_closed_curve():
    with pytest.raises(ValueError, match="both open or both closed"):
        blend((line(0, 0), plane_face(0.0)), (rectangle(HEIGHT, 3.0), plane_face(HEIGHT)))


def test_blend_refuses_curves_that_meet():
    with pytest.raises(ValueError, match="the curves meet at|no side to leave it to"):
        blend((circle(0, 1.0), plane_face(0.0)), (circle(0, 1.0), plane_face(0.0)))


def test_blend_tension_scales_the_speed_at_each_end():
    first, second = (line(0, 0), plane_face(0.0)), (line(GAP, HEIGHT), plane_face(HEIGHT))
    base = area(blend(first, second))
    assert area(blend(first, second, tensions=(2, 2))) > base
    law = [(0.0, 1.0), (1.0, 2.0)]
    assert problems(blend(first, second, tensions=(law, law))) == []


def test_blend_of_a_tilted_circle_on_a_sphere_is_tangent_to_it_within_the_bound():
    radius, y0, y1 = 3.0, 1.0, 3.0
    ball = M._SphereSolid((0.0, 0.0, 0.0), Z, X, radius)
    on_ball = px.Wire([px.Circle((0, 0), math.sqrt(radius * radius - y0 * y0), plane=px.Plane(px.XZ, (0, y0, 0)))])
    on_wall = px.Wire([px.Circle((0, 0), 1.5, plane=px.Plane(px.XZ, (0, y1, 0)))])
    wall = box_face((-10.0, y1, -10.0), (0.0, 1.0, 0.0), -1)
    part = blend((on_ball, (ball, 0)), (on_wall, wall))
    assert problems(part) == []
    for k in range(41):
        point, normal = M._FaceNormalsAt(part._shape, 0, [(k / 40.0, 0.0)])[0]
        cosine = abs(sum(a * b for a, b in zip(normal, point))) / math.sqrt(sum(a * a for a in point))
        assert math.acos(min(1.0, cosine)) <= 1e-4
    with pytest.raises(ValueError, match="the tangent plane of face 0 is met within"):
        blend((on_ball, (ball, 0)), (on_wall, wall), miss=0.0)


def test_blend_of_a_tilted_circle_on_a_sphere_reaches_its_curvature_and_the_planes():
    radius, y0, y1 = 3.0, 1.0, 3.0
    ball = M._SphereSolid((0.0, 0.0, 0.0), Z, X, radius)
    on_ball = px.Wire([px.Circle((0, 0), math.sqrt(radius * radius - y0 * y0), plane=px.Plane(px.XZ, (0, y0, 0)))])
    on_wall = px.Wire([px.Circle((0, 0), 1.5, plane=px.Plane(px.XZ, (0, y1, 0)))])
    wall = box_face((-10.0, y1, -10.0), (0.0, 1.0, 0.0), -1)
    part = blend((on_ball, (ball, 0), px.Curvature), (on_wall, wall, px.Curvature))
    assert problems(part) == []

    def curvature(u, v, h=1e-5):
        (p0, n0), (p1, n1) = [M._FaceNormalsAt(part._shape, 0, [(u, w)])[0] for w in (v, v + h)]
        dp = [b - a for a, b in zip(p0, p1)]
        dn = [b - a for a, b in zip(n0, n1)]
        return -sum(a * b for a, b in zip(dn, dp)) / sum(a * a for a in dp)

    for u in (0.1, 0.35, 0.8):
        assert curvature(u, 0.0) == pytest.approx(1.0 / radius, rel=1e-3)
        assert abs(curvature(u, 1.0 - 1e-5)) < 1e-3


def test_blend_of_a_lofted_faces_border_row_is_tangent_to_it_to_the_last_bits():
    lofted = OWN._Loft([circle(0, 1.0), circle(1, 2.0), circle(2, 1.2)], "auto", False, [None, None], [])
    wall = box_face((-10.0, -10.0, -2.0), Z, 1)
    part = blend((circle(0, 1.0), (lofted._shape, 0)), (circle(-1, 2.0), wall))
    assert problems(part) == []
    for k in range(41):
        point, normal = M._FaceNormalsAt(part._shape, 0, [(k / 40.0, 0.0)])[0]
        other, tangent = M._FaceNormalsAt(lofted._shape, 0, [(k / 40.0, 0.0)])[0]
        assert math.dist(point, other) < 1e-12
        assert abs(sum(a * b for a, b in zip(normal, tangent))) >= 1.0 - 4e-16


def test_blend_of_a_circle_inside_a_lofted_face_is_tangent_to_it_within_the_proven_bound():
    lofted = OWN._Loft([circle(0, 1.0), circle(1, 2.0), circle(2, 1.2)], "auto", False, [None, None], [])
    wall = box_face((-10.0, -10.0, -2.0), Z, 1)
    part = blend((circle(1, 2.0), (lofted._shape, 0)), (circle(-1, 2.5), wall))
    assert problems(part) == []
    for k in range(41):
        point, normal = M._FaceNormalsAt(part._shape, 0, [(k / 40.0, 0.0)])[0]
        low, high = 0.0, 1.0
        for _ in range(60):
            middle = 0.5 * (low + high)
            low, high = (middle, high) if M._FaceNormalsAt(lofted._shape, 0, [(k / 40.0, middle)])[0][0][2] < 1.0 else (low, middle)
        other, tangent = M._FaceNormalsAt(lofted._shape, 0, [(k / 40.0, low)])[0]
        assert math.dist(point, other) < 1e-7
        assert abs(sum(a * b for a, b in zip(normal, tangent))) >= math.cos(1e-4)


def test_blend_of_a_circle_off_a_lofted_face_refuses_naming_the_face():
    lofted = OWN._Loft([circle(0, 1.0), circle(1, 2.0), circle(2, 1.2)], "auto", False, [None, None], [])
    wall = box_face((-10.0, -10.0, -2.0), Z, 1)
    with pytest.raises(ValueError, match="does not lie on"):
        blend((circle(1, 2.001), (lofted._shape, 0)), (circle(-1, 2.5), wall))


def test_multi_sections_takes_starts_and_reverse_on_the_own_kernel():
    sections = [rectangle(0.0, 2.0), rectangle(HEIGHT, 3.0)]
    plain = OWN._MultiSections(sections, [None, None], [], False, "auto", None, None, None)
    both = OWN._MultiSections(sections, [None, None], [True, True], False, "auto", None, None, None)
    assert area(both) == pytest.approx(area(plain), rel=1e-12)
    moved = OWN._MultiSections(sections, [None, (0.0, -3.0, HEIGHT)], [False, False], False, "auto", None, None, None)
    assert problems(moved) == []
    with pytest.raises(ValueError, match="cross each other"):
        OWN._MultiSections(sections, [None, (0.0, 3.0, HEIGHT)], [False, False], False, "auto", None, None, None)
    with pytest.raises(ValueError, match="starts"):
        OWN._MultiSections(sections, [None, (0.0, 3.5, HEIGHT)], [], False, "auto", None, None, None)


def space_spline(points):
    return OWN._SplineCurve(points, False, 1e-6, {}, None, None, None, "Curve").edges[0]


def test_blend_between_two_curves_in_space_is_tangent_to_the_plane_the_first_lies_in():
    lower = space_spline([(0, 0, 0), (1, 0.02, 0), (2, -0.01, 0), (3, 0.005, 0)])
    upper = space_spline([(0, 3, 3), (1, 3.1, 3.3), (2, 2.9, 3.1), (3, 3.05, 3.4)])
    part = blend((lower, plane_face(0.0), px.Tangent), (upper,))
    assert problems(part) == []
    for k in range(11):
        assert abs(M._FaceNormalsAt(part._shape, 0, [(k / 10.0, 0.0)])[0][1][2]) >= 1.0 - 4e-16


def test_blend_of_two_curves_in_space_without_faces_meets_both():
    lower = space_spline([(0, 0, 0), (1, 0.4, 0.3), (2, -0.2, 0.6), (3, 0.1, 0.2)])
    upper = space_spline([(0, 3.5, 3), (1, 3.1, 3.4), (2, 3.6, 2.8), (3, 3.0, 3.3)])
    assert problems(blend((lower,), (upper,))) == []


def test_blend_of_a_curve_in_space_refuses_a_start_by_name():
    lower = space_spline([(0, 0, 0), (1, 0.4, 0.3), (2, -0.2, 0.6), (3, 0.1, 0.2)])
    upper = space_spline([(0, 3.5, 3), (1, 3.1, 3.4), (2, 3.6, 2.8), (3, 3.0, 3.3)])
    with pytest.raises(ValueError, match="starts"):
        blend((lower,), (upper,), starts=((0.0, 0.0, 0.0), None))


def test_blend_tension_given_as_a_bare_pair_of_pairs_raises_a_type_error_naming_the_forms():
    with pytest.raises(TypeError, match="fraction, tension"):
        blend((line(0, 0), plane_face(0.0)), (line(3, HEIGHT), plane_face(HEIGHT)), tensions=((0, 1), (1, 2)))
    part = blend((line(0, 0), plane_face(0.0)), (line(3, HEIGHT), plane_face(HEIGHT)), tensions=(((0, 1), (1, 2)), 1))
    assert problems(part) == []


def normal_curvature(part, u, v, h=1e-7):
    (p0, n0), (p1, n1) = [M._FaceNormalsAt(part._shape, 0, [(u, w)])[0] for w in (v, v + h)]
    dp = [b - a for a, b in zip(p0, p1)]
    dn = [b - a for a, b in zip(n0, n1)]
    return -sum(a * b for a, b in zip(dn, dp)) / sum(a * a for a in dp)


def test_blend_curvature_on_a_sphere_is_within_the_proven_bound_of_its_largest_curvature():
    radius, y0, y1 = 3.0, 1.0, 3.0
    ball = M._SphereSolid((0.0, 0.0, 0.0), Z, X, radius)
    on_ball = px.Wire([px.Circle((0, 0), math.sqrt(radius * radius - y0 * y0), plane=px.Plane(px.XZ, (0, y0, 0)))])
    on_wall = px.Wire([px.Circle((0, 0), 1.5, plane=px.Plane(px.XZ, (0, y1, 0)))])
    wall = box_face((-10.0, y1, -10.0), (0.0, 1.0, 0.0), -1)
    part = blend((on_ball, (ball, 0), px.Curvature), (on_wall, wall, px.Curvature))
    assert problems(part) == []
    for u in (0.1, 0.35, 0.8):
        assert abs(normal_curvature(part, u, 0.0) - 1.0 / radius) <= 1e-4 / radius
        assert abs(normal_curvature(part, u, 1.0 - 1e-7)) <= 1e-4 / radius


def test_blend_curvature_on_a_torus_is_within_the_proven_bound_of_its_largest_curvature():
    shape = M._RevolvedSolid(px.Circle((3.0, 0.0), 1.0).Face(), (0.0, 0.0, 0.0), (0.0, 1.0, 0.0), X, (0.0, 0.0), (0.0, -1.0), 360.0)
    face = [k for k, f in enumerate(OWN._Part(shape, "Torus").faces) if f.kind == "torus"][0]
    on_torus = px.Wire([px.Circle((3.0, 0.0), 1.0, plane=px.Plane(px.XZ, (0, 0, 0)))])
    on_wall = px.Wire([px.Circle((3.0, 0.0), 0.8, plane=px.Plane(px.XZ, (0, 3.0, 0)))])
    wall = box_face((-10.0, 3.0, -10.0), (0.0, 1.0, 0.0), -1)
    part = blend((on_torus, (shape, face), px.Curvature), (on_wall, wall, px.Curvature))
    assert problems(part) == []
    for u in (0.1, 0.35, 0.8):
        point = M._FaceNormalsAt(part._shape, 0, [(u, 0.0)])[0][0]
        rho = math.hypot(point[0], point[1])
        largest = 1.0 / 3.0
        assert abs(abs(normal_curvature(part, u, 0.0)) - abs(rho - 3.0) / rho) <= 1e-4 * largest


def test_blend_curvature_on_a_lofted_face_is_proven_since_item_37():
    # G2 to a B-spline face proven per cell (the earlier refusal lifted)
    lofted = OWN._Loft([circle(0, 1.0), circle(1, 2.0), circle(2, 1.2)], "auto", False, [None, None], [])
    wall = box_face((-10.0, -10.0, -2.0), Z, 1)
    assert problems(blend((circle(1, 2.0), (lofted._shape, 0), px.Curvature), (circle(-1, 2.5), wall))) == []


def half_disc_pad():
    return OWN.Pad(px.Wire([px.Arc((2, 0), (-2, 0), (0, 0)), px.Line((-2, 0), (2, 0))]).Face(), 1.0)


def test_blend_between_a_part_arc_and_a_part_spline_is_tangent_to_the_plane_under_the_arc_and_keeps_the_arc_exact():
    arc = [e for e in half_disc_pad().edges if e.kind == "arc"][0]
    spline = space_spline([(-2, 4, 3), (-1, 4.1, 3.2), (1, 3.9, 3.1), (2, 4, 3)])
    part = blend((arc, plane_face(0.0), px.Tangent), (spline,))
    assert problems(part) == []
    points = [M._FaceNormalsAt(part._shape, 0, [(k / 10.0, 0.0)])[0] for k in range(11)]
    assert max(abs(math.hypot(p[0][0], p[0][1]) - 2.0) for p in points) < 1e-15
    assert max(1.0 - abs(p[1][2]) for p in points) < 4e-16


def test_a_part_arc_is_a_guide_of_multi_sections():
    quarter = OWN.Pad(px.Wire([px.Arc((2, 0), (0, 2), (0, 0)), px.Line((0, 2), (0, 0)), px.Line((0, 0), (2, 0))]).Face(), 1.0)
    guides = [e for e in quarter.edges if e.kind == "arc"]

    def section(plane):
        a, b, c, d = (2, 0), (1.5, 0), (1.5, 1), (2, 1)
        return px.Wire([px.Line(a, b, plane=plane), px.Line(b, c, plane=plane), px.Line(c, d, plane=plane), px.Line(d, a, plane=plane)])

    part = OWN._MultiSections([section(px.Plane(px.XZ, (0, 0, 0))), section(px.Plane(px.YZ, (0, 0, 0)))], [None, None], [], False, "auto", None, guides, None)
    assert problems(part) == []
    assert max(f.mass for f in part.faces) == pytest.approx(math.pi, rel=1e-13)


def across_line(y, z):
    return px.Wire([px.Line((-10, y), (10, y), plane=px.Plane(px.XY, (0, 0, z)))])


def trimmed_box_blend(y0, y1, trim):
    return OWN._Blend((across_line(y0, 0.0), plane_face(0.0), px.Tangent), (across_line(y1, HEIGHT), plane_face(HEIGHT), px.Tangent), (1, 2), trim, False, "auto", None, None, None)


def test_blend_with_trim_cuts_both_supports_along_the_curves_and_joins_them_to_the_blend():
    part = trimmed_box_blend(0.0, GAP, True)
    assert problems(part) == []
    assert sorted(round(f.mass, 9) for f in part.faces if f.kind == "plane") == [140.0, 200.0]
    assert [f.mass for f in part.faces if f.kind != "plane"] == [pytest.approx(area(trimmed_box_blend(0.0, GAP, False)), rel=1e-13)]
    shared = [e for e in part.edges if len(e.faces) == 2]
    assert len(shared) == 2


def test_blend_with_trim_keeps_the_support_behind_the_curve_whichever_piece_is_larger():
    part = trimmed_box_blend(8.0, 9.5, True)
    assert problems(part) == []
    assert sorted(round(f.mass, 9) for f in part.faces if f.kind == "plane") == [10.0, 360.0]


# px3.Blend between an own part's curves takes the own kernel by its pieces, as px3.Face does
def test_px3_blend_of_own_part_curves_is_the_own_blend():
    lower = space_spline([(0, 0, 0), (1, 0.02, 0), (2, -0.01, 0), (3, 0.005, 0)])
    upper = space_spline([(0, 3, 3), (1, 3.1, 3.3), (2, 2.9, 3.1), (3, 3.05, 3.4)])
    ours = px3.Blend((lower, plane_face(0.0), px.Tangent), (upper,), borders=False)
    assert area(ours) == pytest.approx(area(blend((lower, plane_face(0.0), px.Tangent), (upper,))), rel=1e-15)


# a blend's first curve of two pieces, each on the top face of a box of its own (two shapes): each piece takes the face it
# lies on (the face's surface and its bounds: both tops lie in z = 0); a face list the pieces do not lie on is refused
def two_box_tops():
    return box_face((-16.0, -10.0, -1.0), Z, 1), box_face((4.0, -10.0, -1.0), Z, 1)


def two_pieces():
    return list(OWN._PolylineCurve([(0, 0, 0), (4, 0, 0), (8, 0, 0)], False, {}, "Lower").edges)


def two_upper_pieces():
    return list(OWN._PolylineCurve([(0, 3, 2), (4, 3.2, 2.3), (8, 3, 2)], False, {}, "Upper").edges)


def test_blend_from_a_curve_over_two_faces_of_two_shapes_takes_each_piece_s_face():
    part = blend((two_pieces(), list(two_box_tops()), px.Tangent), (two_upper_pieces(),))
    assert problems(part) == []


def test_blend_with_faces_the_curve_does_not_lie_on_is_refused():
    with pytest.raises(ValueError, match="lies on none of the faces given"):
        blend((two_pieces(), [plane_face(5.0), plane_face(7.0)], px.Tangent), (two_upper_pieces(),))


# borders=True on the own kernel: a floor in z = 0 whose free edge runs from (-30, 0, 0) to (30, 0, 0),
# its side borders back to (+-50, -40, 0); a wall in y = 40, its free edge (+-30, 40, 30), its sides up to (+-50, 40, 70). The
# side edges leave the floor along its borders continued past the corners, (-+20, 40, 0) / |.|, and the surface stays within
# x = +-30 (no fold past its side edges)
def plate(points, origin, normal, axis):
    face = px.Face(px.FromPolyline(points, closed=True))
    shape = M._ExtrudedSolid(face, origin, normal, axis, 1.0)
    part = OWN._Part(shape, "Plate")
    on = max(range(len(part.faces)), key=lambda k: -abs(M._FaceNormalsAt(shape, k, [(0.5, 0.5)])[0][0][1 if normal[1] else 2] - origin[1 if normal[1] else 2]))
    return shape, part, on


def free_edge(part, y, z):
    return [e for e in part.edges if all(abs(p[1] - y) < 1e-12 and abs(p[2] - z) < 1e-12 for p in (OWN._PointAlong(e, 0.0)[0], OWN._PointAlong(e, 1.0)[0]))][0]


def test_blend_with_borders_leaves_each_face_along_its_borders_and_stays_within_them():
    floor, floor_part, floor_face = plate([(-30, 0), (30, 0), (50, -40), (-50, -40)], (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0))
    wall, wall_part, wall_face = plate([(-30, 30), (30, 30), (50, 70), (-50, 70)], (0.0, 40.0, 0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0))
    part = OWN._Blend((free_edge(floor_part, 0.0, 0.0), (floor, floor_face), px.Tangent), (free_edge(wall_part, 40.0, 30.0), (wall, wall_face), px.Tangent),
                      1, False, True, "auto", None, None, None, None, None)
    assert problems(part) == []
    shape = part._shape
    grid = M._FaceNormalsAt(shape, 0, [(i / 20.0, j / 20.0) for i in range(21) for j in range(21)])
    assert max(abs(p[0]) for p, _ in grid) <= 30.0 + 1e-9
    for u in (0.0, 1.0):
        (a, _), (b, _) = M._FaceNormalsAt(shape, 0, [(u, 0.0), (u, 1e-7)])
        d = [b[k] - a[k] for k in range(3)]
        n = math.sqrt(sum(c * c for c in d))
        expect = (-20.0 if a[0] > 0 else 20.0, 40.0, 0.0)
        assert [c / n for c in d] == pytest.approx([c / math.hypot(20.0, 40.0) for c in expect], abs=1e-5)


def test_blend_turns_part_curves_that_run_against_each_other():
    # two curves from one point to another both (a wing section's sides drawn leading to trailing edge)
    from planex._partbody import _OwnPart
    part = _OwnPart(id="S")
    part.Spline([(0.0, 0.0, 0.0), (5.0, 0.0, 1.0), (10.0, 0.0, 0.0)], id="up")
    part.Spline([(0.0, 0.0, 0.0), (5.0, 0.0, -1.0), (10.0, 0.0, 0.0)], id="low")
    part.Spline([(0.0, 50.0, 0.0), (5.0, 50.0, 1.0), (10.0, 50.0, 0.0)], id="up2")
    part.Spline([(10.0, 50.0, 0.0), (5.0, 50.0, -1.0), (0.0, 50.0, 0.0)], id="low2")
    part.Spline([(10.0, 0.0, 0.0), (5.0, 0.0, -1.0), (0.0, 0.0, 0.0)], id="turned")
    made = px3.Blend([*part("up"), *part("low")], [*part("up2"), *part("low2")])
    wanted = px3.Blend([*part("up"), *part("turned")], [*part("up2"), *part("low2")])
    assert len(made.faces) == 2 and made.mass == pytest.approx(wanted.mass, rel=1e-12)
    with pytest.raises(ValueError, match=r"^Blend\(first\): \S*up2 does not start where \S*up ends; the curves make no single chain end to end"):
        px3.Blend([*part("up"), *part("up2")], [*part("low"), *part("low2")])


def test_blend_of_two_closed_chains_of_part_curves():
    # each a closed chain of two splines, end to end; the ends meet at their end poles
    from planex._partbody import _OwnPart
    part = _OwnPart(id="C")
    for z, w in ((0.0, 10.0), (40.0, 6.0)):
        part.Spline([(-w, 0.0, z), (0.0, 0.7 * w, z), (w, 0.0, z)], id=f"u{int(z)}")
        part.Spline([(w, 0.0, z), (0.0, -0.4 * w, z), (-w, 0.0, z)], id=f"l{int(z)}")
    blend = px3.Blend([*part("u0"), *part("l0")], [*part("u40"), *part("l40")])
    assert len(blend.faces) == 2


def test_blend_from_two_faces_meeting_in_a_crease_warns_the_miss_next_to_it():
    # the chain at z = 0 bounds a lofted lens of two skins (tapered and leaning, so
    # their directions across differ at the joints) meeting in a crease at x = +-10; the blend leaves each skin tangent
    # away from the crease, its miss next to it measured and warned
    from planex._partbody import _OwnPart
    part = _OwnPart(id="C")
    for name, z, w, y in (("a", -20.0, 14.0, 3.0), ("b", 0.0, 10.0, 0.0), ("c", 40.0, 6.0, 0.0)):
        part.Spline([(-w, y, z), (0.0, y + 0.7 * w, z), (w, y, z)], id="u" + name)
        part.Spline([(w, y, z), (0.0, y - 0.4 * w, z), (-w, y, z)], id="l" + name)
    part.MultiSections(["ua", "ub"], solid=False)
    part.MultiSections(["la", "lb"], solid=False)
    skins = list(part.faces)
    with pytest.warns(px.PlanexWarning, match=r"^Blend: the faces given meet in a crease at"):
        blend = px3.Blend(([*part("ub"), *part("lb")], skins), [*part("uc"), *part("lc")])
    assert len(blend.faces) == 2
