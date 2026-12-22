import math

import numpy as np
import pytest

from planex import _planex as _pl
from planex import px3  # noqa: F401 (px3 adds the own shapes' Python members: Measure)

own = _pl._px3own


def line(a, b):
    return (1, [0.0, 0.0, 1.0, 1.0], [tuple(a), tuple(b)], [])


def lines(points):
    return [line(points[i], points[(i + 1) % len(points)]) for i in range(len(points))]


def arc(a0, a1, radius, height):
    mid, half = 0.5 * (a0 + a1), 0.5 * (a1 - a0)
    at = lambda angle, d: (d * math.cos(angle), d * math.sin(angle), height)
    return (2, [0, 0, 0, 1, 1, 1], [at(a0, radius), at(mid, radius / math.cos(half)), at(a1, radius)], [1, math.cos(half), 1])


def counts(shape):
    return _pl._SolidOut(shape, [])["counts"]


def problems(shape):
    return _pl._SolidOut(shape, [])["problems"]


def test_four_skew_lines_are_one_coons_patch():
    shape = own._FillShape(lines([(0, 0, 0), (1, 0, 0), (1, 1, 1), (0, 1, 0)]), None, [], [], None)
    assert counts(shape) == (4, 4, 1, 1, 0)
    assert problems(shape) == []
    part = own._Face(lines([(0, 0, 0), (1, 0, 0), (1, 1, 1), (0, 1, 0)]), None, [], [], None)
    assert part.Measure()["area"] == pytest.approx(1.2807892752734, abs=1e-12)


def test_skew_pentagon_is_five_faces_about_a_centre_of_valence_five():
    pentagon = [(math.cos(2 * math.pi * k / 5), math.sin(2 * math.pi * k / 5), 0.2 * math.cos(4 * math.pi * k / 5)) for k in range(5)]
    shape = own._FillShape(lines(pentagon), None, [], [], None)
    assert counts(shape) == (6, 10, 5, 1, 0)
    assert problems(shape) == []


def test_planar_rim_with_straight_joints_is_one_planar_face():
    quarters = [arc(k * math.pi / 2, (k + 1) * math.pi / 2, 1.0, 0.0) for k in range(4)]
    shape = own._FillShape(quarters, None, [], [], None)
    assert counts(shape) == (4, 4, 1, 1, 0)
    assert problems(shape) == []


def test_one_closed_planar_rim_is_one_planar_face():
    circle = (2, [0, 0, 0, .25, .25, .5, .5, .75, .75, 1, 1, 1],
              [(1, 0, 0), (1, 1, 0), (0, 1, 0), (-1, 1, 0), (-1, 0, 0), (-1, -1, 0), (0, -1, 0), (1, -1, 0), (1, 0, 0)],
              [1, math.sqrt(.5), 1, math.sqrt(.5), 1, math.sqrt(.5), 1, math.sqrt(.5), 1])
    shape = own._FillShape([circle], None, [], [], None)
    assert counts(shape) == (1, 1, 1, 1, 0)


def test_pieces_that_do_not_meet_are_refused_naming_the_pieces():
    gap = [line((0, 0, 0), (1, 0, 0)), line((1.1, 0, 0), (1, 1, 0)), line((1, 1, 0), (0, 0, 0))]
    with pytest.raises(ValueError, match="piece 1 ends"):
        own._FillShape(gap, None, [], [], None)


def test_sphere_opening_at_latitude_30_is_tangent_to_the_sphere():
    radius, latitude = 1.0, math.radians(30)
    sphere = _pl._SphereSolid((0, 0, 0), (0, 0, 1), (1, 0, 0), radius)
    quarters = [arc(k * math.pi / 2, (k + 1) * math.pi / 2, radius * math.cos(latitude), radius * math.sin(latitude)) for k in range(4)]
    shape = own._FillShape([(q, sphere, 0, 1) for q in quarters], None, [], [], None)
    assert counts(shape) == (5, 8, 4, 1, 0)
    assert problems(shape) == []
    for face in range(4):
        for point, normal in _pl._FaceNormalsAt(shape, face, [(k / 199.0, 0.0) for k in range(200)]):
            p = np.array(point)
            assert abs(np.dot(normal, p / np.linalg.norm(p))) >= math.cos(1e-4)


def test_tangent_to_some_pieces_only_builds():
    # since the fills for the car: any subset of the pieces may carry a face
    sphere = _pl._SphereSolid((0, 0, 0), (0, 0, 1), (1, 0, 0), 1.0)
    quarters = [arc(k * math.pi / 2, (k + 1) * math.pi / 2, 0.8, 0.6) for k in range(4)]
    assert problems(own._FillShape([(quarters[0], sphere, 0, 1)] + quarters[1:], None, [], [], None)) == []


def test_sphere_opening_centre_is_the_pole_and_area_near_the_spherical_cap():
    radius, latitude = 1.0, math.radians(30)
    sphere = _pl._SphereSolid((0, 0, 0), (0, 0, 1), (1, 0, 0), radius)
    quarters = [arc(k * math.pi / 2, (k + 1) * math.pi / 2, radius * math.cos(latitude), radius * math.sin(latitude)) for k in range(4)]
    pieces = [(q, sphere, 0, 1) for q in quarters]
    centre = _pl._FaceNormalsAt(own._FillShape(pieces, None, [], [], None), 0, [(0.5, 1.0)])[0][0]
    assert centre[2] == pytest.approx(radius, abs=1e-15)
    cap = 2 * math.pi * radius ** 2 * (1 - math.sin(latitude))
    assert own._Face(pieces, None, [], [], None).Measure()["area"] == pytest.approx(cap, rel=0.02)


def circle(radius, height, centre=(0.0, 0.0)):
    w = math.sqrt(0.5)
    points = [(radius, 0), (radius, radius), (0, radius), (-radius, radius), (-radius, 0), (-radius, -radius), (0, -radius), (radius, -radius), (radius, 0)]
    knots = [0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1]
    return (2, knots, [(centre[0] + x, centre[1] + y, height) for x, y in points], [1, w, 1, w, 1, w, 1, w, 1])


def test_passing_curve_across_four_pieces_gives_two_fills_sharing_it():
    square = [(0, 0, 0), (2, 0, 0), (2, 2, 1), (0, 2, 0)]
    curve = (2, [0, 0, 0, 1, 1, 1], [(0, 0, 0), (1.2, 0.8, 0.9), (2, 2, 1)], [])
    shape = own._FillShape(lines(square), None, [], [curve], None)
    assert counts(shape) == (6, 11, 6, 1, 0)
    assert problems(shape) == []


def test_passing_curve_not_from_corner_to_corner_is_refused():
    square = [(0, 0, 0), (2, 0, 0), (2, 2, 1), (0, 2, 0)]
    with pytest.raises(ValueError, match="not a corner"):
        own._FillShape(lines(square), None, [], [line((1, 0, 0), (2, 2, 1))], None)
    with pytest.raises(ValueError, match="next to one another"):
        own._FillShape(lines(square), None, [], [line(square[0], square[1])], None)


def test_circle_on_a_cylinder_side_gives_the_piece_below_it():
    cylinder = _pl._CylinderSolid((0, 0, 0), (0, 0, 1), (1, 0, 0), 1.0, 2.0)
    part = own._Face([circle(1.0, 0.5)], (cylinder, 1), [], [], None)
    assert part.Measure()["area"] == pytest.approx(2 * math.pi * 1.0 * 0.5, abs=1e-8)
    with pytest.raises(ValueError, match="does not lie on the surface"):
        own._Face([circle(1.1, 0.5)], (cylinder, 1), [], [], None)


def test_circle_on_a_plane_face_gives_its_disc():
    square = own._FillShape(lines([(-2, -2, 0), (2, -2, 0), (2, 2, 0), (-2, 2, 0)]), None, [], [], None)
    part = own._Face([circle(1.0, 0.0, (0.3, 0.2))], square, [], [], None)
    assert part.Measure()["area"] == pytest.approx(math.pi, abs=1e-8)


# two real corners with a face on some piece: one face lofted from side to side, closing to a point at each corner. The top
# the great circle over the pole (120 degrees: control (0, 0, 2), weight cos 60), so at the corners it leaves along the sphere's
# tangent plane (the corners compatible). Hand value: along the half circle at latitude 30 the fill is tangent to the sphere,
# its normal radial within item 19's 1e-4 (away from the corners, where the proof leaves the last span out, told)
def lens_on_sphere():
    radius, latitude = 1.0, math.radians(30)
    r, h = radius * math.cos(latitude), radius * math.sin(latitude)
    sphere = _pl._SphereSolid((0, 0, 0), (0, 0, 1), (1, 0, 0), radius)
    bottom = [(arc(k * math.pi / 2, (k + 1) * math.pi / 2, r, h), sphere, 0, 1) for k in range(2)]
    top = (2, [0, 0, 0, 1, 1, 1], [(-r, 0.0, h), (0.0, 0.0, 2.0), (r, 0.0, h)], [1, 0.5, 1])
    return bottom + [top]


def test_lens_of_a_half_circle_on_a_sphere_and_an_arch_is_one_face_tangent_to_the_sphere():
    with pytest.warns(Warning, match="closes to a point at each of its two corners") as told:
        shape = own._FillShape(lens_on_sphere(), None, [], [], None)
    assert not [w for w in told if "is tangent to" in str(w.message)]
    assert counts(shape) == (3, 3, 1, 1, 0)
    assert problems(shape) == []
    for point, normal in _pl._FaceNormalsAt(shape, 0, [(0.05 + 0.9 * k / 99.0, 0.0) for k in range(100)]):
        p = np.array(point)
        assert abs(np.dot(normal, p / np.linalg.norm(p))) >= math.cos(1e-4)


def test_lens_with_a_passing_point_is_refused():
    with pytest.raises(ValueError, match="lofted from one side to the other"):
        own._FillShape(lens_on_sphere(), None, [(0.0, 0.3, 0.9)], [], None)
