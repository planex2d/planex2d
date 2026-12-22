import pytest

import planex
from planex import _planex as px
from planex._partbody import _OwnPart

OWN = px._px3own


def _length(edge):
    return OWN._Measure(edge, None)["length"]


def _edges(part, curve):
    return list(part._curves.items[curve].edges)


def _spline_part():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (40, 10, 8), (100, 0, 5), (150, 20, 3), (200, 0, 0)], id="S")
    return part


def test_split_at_a_through_point_shares_one_vertex():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (50, 0, 8), (100, 0, 5)], id="C")
    whole = _length(_edges(part, "C")[0])
    part.Split("C", "C.p1")
    pieces = _edges(part, "C")
    assert [e._local for e in pieces] == ["C.1", "C.2"]
    assert OWN._PointAlong(pieces[0], 1.0)[0] == (50, 0, 8) == OWN._PointAlong(pieces[1], 0.0)[0]
    assert len(part._curves.items["C"].vertices) == 3
    assert sum(_length(e) for e in pieces) == pytest.approx(whole, rel=1e-14)


def test_split_by_a_plane_cuts_exactly_on_it():
    part = _spline_part()
    part.Split("S", px.Plane((70, 0, 0), (1, 0, 0)))
    cut = part._curves.items["S"].vertices[1]
    assert cut.p[0] == pytest.approx(70.0, rel=0, abs=1e-14)
    part.Split("S.2", px.Plane((120, 0, 0), (1, 0, 0)))
    assert [e._local for e in _edges(part, "S")] == ["S.1", "S.2.1", "S.2.2"]


def test_trim_at_two_planes_then_loft_between_sections():
    part = _OwnPart(id="Car")
    part.Spline([(900, 0, 600), (1300, 0, 850), (1700, 0, 900), (2100, 0, 800), (2500, 0, 650)], id="C")
    part.Spline([(900, 400, 500), (1300, 500, 700), (1700, 520, 760), (2100, 480, 700), (2500, 400, 560)], id="G")
    for guide in ("C", "G"):
        part.Trim((guide, (1000, 0, 700)), px.Plane((1300, 0, 0), (1, 0, 0)))
        part.Trim((guide, (2400, 0, 700)), px.Plane((2100, 0, 0), (1, 0, 0)))
    part.Spline([(1300, 0, 850), (1300, 300, 800), (1300, 500, 700)], id="X1")
    part.Spline([(2100, 0, 800), (2100, 300, 780), (2100, 480, 700)], id="X2")
    part.MultiSections(["X1", "X2"], solid=False, guides=["C", "G"])
    assert len(part.faces) == 1


def test_split_by_a_curve_shares_the_crossing():
    part = _OwnPart(id="P")
    part.Line((0, 0, 0), (100, 100, 100), id="L1").Line((0, 100, 0), (100, 0, 100), id="L2")
    part.Split("L1", "L2")
    pieces = _edges(part, "L1")
    assert OWN._PointAlong(pieces[0], 1.0)[0] == pytest.approx((50.0, 50.0, 50.0), abs=1e-13)
    assert OWN._PointAlong(pieces[0], 1.0)[0] == OWN._PointAlong(pieces[1], 0.0)[0]


def test_split_by_a_face_cuts_on_it():
    part = _OwnPart(id="P")
    part.Pad(part.Sketch(planex.XY).Move((0, 0)).Rectangle(20, 20), 20)
    part.Line((10, 10, -5), (10, 10, 30), id="L")
    part.Split("L", part.faces.Max(planex.z))
    cut = part._curves.items["L"].vertices[1]
    assert cut.p[2] == pytest.approx(20.0, rel=0, abs=1e-13)


def test_split_by_the_body_cuts_at_every_face():
    part = _OwnPart(id="P")
    part.Pad(part.Sketch(planex.XY).Move((0, 0)).Circle(10), 20)
    part.Line((-20, 3, 5), (20, 3, 5), id="W")
    part.Split("W", part)
    assert len(_edges(part, "W")) == 3


def test_trim_removes_the_piece_nearest_the_point():
    part = _spline_part()
    part.Trim(("S", (10, 0, 0)), px.Plane((60, 0, 0), (1, 0, 0)))
    assert [e._local for e in _edges(part, "S")] == ["S"]
    assert OWN._PointAlong(_edges(part, "S")[0], 0.0)[0][0] == pytest.approx(60.0, abs=1e-13)
    other = _spline_part()
    other.Trim(("S", (10, 0, 0)), px.Plane((60, 0, 0), (1, 0, 0)), reverse=True)
    assert OWN._PointAlong(_edges(other, "S")[0], 1.0)[0][0] == pytest.approx(60.0, abs=1e-13)


def test_cut_errors():
    part = _spline_part()
    with pytest.raises(ValueError, match="Split: the cutter does not meet the curve"):
        part.Split("S", (50, 30, 8))
    with pytest.raises(ValueError, match="Split: the cutter does not meet the curve"):
        part.Split("S", px.Plane((500, 0, 0), (1, 0, 0)))
    with pytest.raises(ValueError, match="Trim: the cutter does not meet the curve"):
        part.Trim(("S", (10, 0, 0)), px.Plane((500, 0, 0), (1, 0, 0)))
    with pytest.raises(TypeError, match="reverse= goes with a curve's trim"):
        part.Trim(px.Plane((60, 0, 0), (1, 0, 0)), reverse=True)


# px3.Part.Projection on the own kernel along a direction: a curve above a lofted sheet straight down onto it keeps its x and y,
# its ends on the face (the docs' repro: headlights and openings drawn flat, put on the body's lofted faces)
def _sheet_and_curve():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (50, 0, 8), (100, 0, 5)], id="A")
    part.Spline([(0, 40, 0), (50, 40, 12), (100, 40, 5)], id="B")
    part.MultiSections(["A", "B"], solid=False)
    part.Spline([(30, 10, 40), (50, 25, 40), (70, 10, 40)], id="H")
    return part


def test_projection_of_a_curve_straight_down_onto_a_lofted_face_keeps_its_x_and_y():
    part = _sheet_and_curve()
    part.Projection("H", part.faces[0], direction=(0, 0, -1), id="Proj")
    edges = _edges(part, "Proj")
    ends = [OWN._PointAlong(e, f)[0] for e in edges for f in (0.0, 1.0)]
    for x, y in ((30, 10), (70, 10)):
        assert any(p[0] == pytest.approx(x, abs=1e-9) and p[1] == pytest.approx(y, abs=1e-9) for p in ends)
    assert all(0.0 < p[2] < 12.0 for p in ends)
    assert sum(_length(e) for e in edges) > 40.0


def test_projection_missing_the_face_is_refused():
    part = _sheet_and_curve()
    part.Spline([(300, 10, 40), (320, 25, 40), (340, 10, 40)], id="Far")
    with pytest.raises(ValueError, match="misses the face"):
        part.Projection("Far", part.faces[0], direction=(0, 0, -1), id="Proj")


# no direction: the normal of the curve's plane (H lies in z = 40, so straight down as with (0, 0, -1)); a curve in no plane
# is refused
def test_projection_without_a_direction_takes_the_normal_of_the_curve_s_plane():
    part = _sheet_and_curve()
    part.Projection("H", part.faces[0], id="Down")
    part.Projection("H", part.faces[0], direction=(0, 0, -1), id="Given")
    assert sum(_length(e) for e in _edges(part, "Down")) == pytest.approx(sum(_length(e) for e in _edges(part, "Given")), rel=1e-12)
    part.Spline([(30, 10, 40), (50, 25, 45), (70, 10, 40), (80, 30, 50)], id="Bent")
    with pytest.raises(ValueError, match="lies in no plane"):
        part.Projection("Bent", part.faces[0], id="NoPlane")
