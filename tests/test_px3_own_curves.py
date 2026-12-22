# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.Part's curves in space on planex's own kernel: each call against the same call through px3occ (points, lengths,
ids), a spline's poles and knots against px3occ's curve (both come from one InterpolatedCurve), the shared ends of a
wireframe the same point, and the errors with px3occ's texts. OCC measures a spline's length and arc-length points
by quadrature of its own (about 1e-6 of the length for a curve with tangents); the own length is exact."""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3occ
from planex._partbody import _OwnPart

M = px._planex
OCC, OWN = M._px3, M._px3own
FRACTIONS = (0.0, 0.1, 0.25, 0.5, 0.8, 1.0)
SPLINE = [(0, 0, 0), (20, 10, 5), (40, 0, 20)]


def both(build):
    return build(px3occ.Part(id="O")), build(_OwnPart(id="W"))


def edges_of(part):
    return [e for shape in part._curves.items.values() for e in shape.edges]


def poles_of(part, curve_id):
    """poles, knots and degree of the curve's one edge, an OCC curve read back into the own model"""
    edge = part._curves.items[curve_id].edges[0]
    if isinstance(edge, OWN.EdgeView):
        return OWN._CurvePoles(edge)
    return OWN._CurvePoles(OWN._Part(M._SolidOf(part._curves.items[curve_id]), "S").edges[0])


def assert_same_curves(a, b, rel=1e-12, length_rel=1e-12):
    ea, eb = edges_of(a), edges_of(b)
    assert [e._local for e in ea] == [e._local for e in eb]
    for x, y in zip(ea, eb):
        la, lb = OCC._Measure(x, None)["length"], OWN._Measure(y, None)["length"]
        assert lb == pytest.approx(la, rel=length_rel)
        for f in FRACTIONS:
            pa, pb = OCC._PointAlong(x, f), OWN._PointAlong(y, f)
            assert pb[0] == pytest.approx(pa[0], rel=rel, abs=rel)
            assert pb[1] == pytest.approx(pa[1], abs=1e-9)


def test_spline_passes_its_points_and_has_the_poles_of_px3occ():
    a, b = both(lambda p: p.Spline(SPLINE))
    # OCC measures a spline's length and its points along the length by its own adaptive integration (1e-12 is not
    # reached on OCC 8): the poles decide
    assert [e._local for e in edges_of(b)] == [e._local for e in edges_of(a)]
    edge = edges_of(b)[0]
    for q in SPLINE:
        assert math.dist(OWN._NearestOn(edge, q)[0], q) < 1e-12
    assert OWN._PointAlong(edge, 0.0)[0] == (0.0, 0.0, 0.0)
    assert OWN._PointAlong(edge, 1.0)[0] == (40.0, 0.0, 20.0)
    assert poles_of(b, "Spline.1") == poles_of(a, "Spline.1")


@pytest.mark.parametrize("style", ["clamped", "averaged", "quintic"])
def test_spline_styles_have_the_poles_of_px3occ(style):
    a, b = both(lambda p: p.Spline([(0, 0, 0), (20, 10, 5), (40, 0, 20), (50, 5, 0)], style=style, tangents={0: (1, 0, 0)}))
    assert poles_of(b, "Spline.1") == poles_of(a, "Spline.1")


def test_spline_with_a_line_tangent_tensions_and_radii():
    a, b = both(lambda p: p.Line((40, 0, 20), (60, 0, 20)).Spline([(0, 0, 20), (20, 10, 25), "Line.1.start"], tangents={2: "Line.1"}))
    assert poles_of(b, "Spline.1") == poles_of(a, "Spline.1")
    pts = [(0, 0, 0), (20, 10, 5), (40, 0, 20)]
    a, b = both(lambda p: p.Spline(pts, tangents={0: (1, 0, 0), 2: (1, 0, 1)}, tensions={0: 2.0, 2: 0.5}))
    assert poles_of(b, "Spline.1") == poles_of(a, "Spline.1")
    a, b = both(lambda p: p.Spline(pts, tangents={0: (1, 0, 0)}, curvature_radii={0: 30.0}, style="quintic"))
    assert poles_of(b, "Spline.1") == poles_of(a, "Spline.1")


def test_periodic_spline_closes_smoothly_at_its_start():
    pts = [(0, 0, 0), (20, 10, 5), (40, 0, 20), (20, -10, 8)]
    part = _OwnPart(id="W").Spline(pts, periodic=True)
    edge = part.curves[0]
    first, last = OWN._PointAlong(edge, 0.0), OWN._PointAlong(edge, 1.0)
    assert first[0] == last[0] == (0.0, 0.0, 0.0)
    assert last[1] == pytest.approx(first[1], abs=1e-12)
    assert OWN._CurvatureAt(edge, 1.0) == pytest.approx(OWN._CurvatureAt(edge, 0.0), abs=1e-9)
    for q in pts:
        assert math.dist(OWN._NearestOn(edge, q)[0], q) < 1e-12


def test_connect_against_px3occ():
    def build(p):
        return p.Line((0, 0, 20), (10, 0, 20)).Spline([(30, 10, 25), (50, 0, 30)]).Connect("Line.1", "Spline.1")

    a, b = both(build)
    assert [e._local for e in edges_of(a)] == [e._local for e in edges_of(b)]
    poles_a, poles_b = poles_of(a, "Connect.1"), poles_of(b, "Connect.1")
    assert poles_b[1:] == poles_a[1:]
    for x, y in zip(poles_a[0], poles_b[0]):
        assert y == pytest.approx(x, abs=1e-14 * 50)
    a, b = both(lambda p: build(p).Connect("Spline.1.start", "Connect.1.start", px.Curvature, tensions=(1, 2)))
    assert math.dist(OWN._PointAlong(edges_of(b)[-1], 0.0)[0], OCC._PointAlong(edges_of(a)[-1], 0.0)[0]) < 1e-12


LINES = {
    "points": lambda p: p.Line((0, 0, 0), (10, 5, 2)),
    "offset": lambda p: p.Line((0, 0, 0), 10, 5, 2),
    "dir": lambda p: p.Line((0, 0, 0), 12, dir=(1, 1, 0)),
    "through": lambda p: p.Line((0, 0, 0), 12, through=(3, 4, 0)),
    "parallel": lambda p: p.Line((0, 0, 0), (10, 5, 2)).Line((1, 1, 1), 7, parallel="Line.1"),
    "perpendicular": lambda p: p.Line((0, 0, 0), (10, 0, 0)).Line((1, 1, 1), 7, perpendicular=px.Plane(px.XY)),
    "tangent": lambda p: p.Arc((0, 0, 0), (20, 0, 0), through=(10, 5, 5)).Line((10, 5, 5), 7, tangent="Arc.1"),
    "both sides": lambda p: p.Line((0, 0, 0), 12, dir=(1, 0, 0), length2=3, reverse=True),
}

ARCS = {
    "through": lambda p: p.Arc((0, 0, 0), (20, 0, 0), through=(10, 5, 5)),
    "center": lambda p: p.Arc((10, 0, 0), (0, 10, 0), center=(0, 0, 0)),
    "center long way": lambda p: p.Arc((10, 0, 0), (0, 10, 0), center=(0, 0, 0), reverse=True),
    "tangent": lambda p: p.Arc((0, 0, 0), (10, 5, 4), tangent=(1, 0, 0)),
    "tangent of a line": lambda p: p.Line((0, 0, 20), (0, 0, 30)).Arc("Line.1.end", (10, 0, 40), tangent="Line.1"),
    "radius": lambda p: p.Arc((0, 0, 0), (20, 0, 0), 15, normal=(0, 0, 1)),
    "negative radius": lambda p: p.Arc((0, 0, 0), (20, 0, 0), -15, normal=(0, 0, 1)),
    "radius long way": lambda p: p.Arc((0, 0, 0), (20, 0, 0), 15, normal=(0, 0, 1), reverse=True),
}

POLYLINES = {
    "radii": lambda p: p.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 30)], radii=8),
    "closed one radius": lambda p: p.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 0), (0, 40, 0)], closed=True, radii={1: 5}),
    "closed all": lambda p: p.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 0), (0, 40, 0)], closed=True, radii=4),
    "plain": lambda p: p.Polyline([(0, 0, 0), (50, 0, 0)]),
}

VERTICES = {
    "point": lambda p: p.Vertex((1, 2, 3)),
    "at a fraction": lambda p: p.Line((0, 0, 20), (40, 0, 20)).Vertex("Line.1", at=0.25),
    "at a point": lambda p: p.Line((0, 0, 20), (40, 0, 20)).Vertex("Line.1", at=(10, 3, 0)),
}


@pytest.mark.parametrize("build", [*LINES.values(), *ARCS.values(), *POLYLINES.values(), *VERTICES.values()],
                         ids=[*LINES, *ARCS, *POLYLINES, *VERTICES])
def test_curve_forms_against_px3occ(build):
    a, b = both(build)
    assert_same_curves(a, b, rel=1e-14, length_rel=1e-14)
    assert [v._local for s in a._curves.items.values() for v in s.vertices] == [v._local for s in b._curves.items.values() for v in s.vertices]


def test_lines_until_a_face_a_plane_and_arcs_of_a_face_normal():
    def build(p):
        sk = p.Sketch(px.XY).Move((0, 0)).Rectangle(40, 30)
        p.Pad(sk, 8)
        return (p.Line((5, 5, 2), (10, 5, 20)).Arc((5, 5, 2), (15, 5, 2), 8, normal=px3occ.Normal(p.faces.Max(px.z)))
                .Line((5, 5, 20), 10, perpendicular=p.faces.Max(px.z)).Line((5, 5, 20), until=p.faces.Max(px.z), dir=(0, 0, -1))
                .Line((5, 5, 20), until=px.Plane(px.XY, (0, 0, 3)), dir=(0, 0, -1)))

    a, b = both(build)
    assert_same_curves(a, b, rel=1e-14, length_rel=1e-14)
    assert OWN._Measure(edges_of(b)[-1], None)["length"] == pytest.approx(17.0, rel=1e-14)


def test_a_wireframe_shares_its_ends_by_knowing():
    def build(p):
        p.Spline([(0, 0, 0), (20, 10, 5), (40, 12, 8), (60, 8, 6)])
        p.Spline(["Spline.1.p3", (80, 4, 4), (100, 0, 0)])
        p.Spline([(0, 0, 0), (-5, 10, 20), (5, 20, 40)])
        p.Spline(["Spline.3.p2", (30, 18, 42), (60, 16, 40)])
        p.Spline(["Spline.4.p2", (80, 10, 30), "Spline.2.p2"])
        p.Spline([(0, 0, 0), (-5, -10, 20), (5, -20, 40)])
        p.Spline(["Spline.6.p2", (30, -18, 42), (60, -16, 40)])
        p.Spline(["Spline.7.p2", (80, -10, 30), "Spline.2.p2"])
        p.Spline(["Spline.4.p2", (45, 0, 52), "Spline.7.p0"])
        p.Spline(["Spline.1.p1", (22, 0, 25), "Spline.4.p1"])
        p.Polyline(["Spline.2.p2", (110, 0, 0), (110, 0, 20), (100, 0, 30)], radii={1: 4, 2: 4})
        p.Arc("Spline.4.p2", "Spline.7.p0", through=(50, 0, 60))
        p.Connect("Spline.5.start", "Spline.8.end", px.Curvature)
        return p.Join(["Spline.1", "Spline.2"])

    a, b = both(build)
    assert len(b.curves) == len(a.curves) == 17
    assert [e._local for e in b.curves] == [e._local for e in a.curves]
    assert [e._local for e in b("Join.1")] == [e._local for e in a("Join.1")] == ["Spline.1", "Spline.2"]
    ends = {}
    for e in b.curves:
        for f in (0.0, 1.0):
            ends.setdefault(OWN._PointAlong(e, f)[0], []).append(e._local)
    assert ends[(0.0, 0.0, 0.0)] == ["Spline.1", "Spline.3", "Spline.6"]
    assert sorted(ends[(100.0, 0.0, 0.0)]) == ["Connect.1", "Polyline.1.Edge.1", "Spline.2", "Spline.5", "Spline.8"]
    for e in a.curves:
        assert OCC._Measure(e, None)["length"] > 0.0


ERRORS = {
    "spline one place": lambda p: p.Spline([(0, 0, 0), (0, 0, 0), (1, 1, 1)]),
    "spline radius on a straight run": lambda p: p.Spline([(0, 0, 0), (10, 0, 0), (20, 0, 0)], tangents={0: (1, 0, 0)},
                                                          curvature_radii={0: 5.0}, style="quintic"),
    "spline one point": lambda p: p.Spline([(0, 0, 0)]),
    "connect one curve": lambda p: p.Line((0, 0, 0), (10, 0, 0)).Connect("Line.1", "Line.1"),
    "connect meeting ends": lambda p: p.Line((0, 0, 0), (10, 0, 0)).Line("Line.1.end", 5, 0, 0).Connect("Line.1.end", "Line.2.start"),
    "join gap": lambda p: p.Line((0, 0, 0), (10, 0, 0)).Line((12, 0, 0), (20, 0, 0)).Join(["Line.1", "Line.2"]),
    "line of no length": lambda p: p.Line((0, 0, 0), (0, 0, 0)),
    "arc on a line": lambda p: p.Arc((0, 0, 0), (20, 0, 0), through=(10, 0, 0)),
    "arc radius too small": lambda p: p.Arc((0, 0, 0), (20, 0, 0), 5, normal=(0, 0, 1)),
    "arc centre on a line": lambda p: p.Arc((10, 0, 0), (-10, 0, 0), center=(0, 0, 0)),
    "arc tangent along": lambda p: p.Arc((0, 0, 0), (20, 0, 0), tangent=(1, 0, 0)),
    "polyline radii do not fit": lambda p: p.Polyline([(0, 0, 0), (10, 0, 0), (10, 2, 0)], radii=5),
    "polyline radius at an end": lambda p: p.Polyline([(0, 0, 0), (10, 0, 0), (10, 10, 0)], radii={0: 1}),
}


@pytest.mark.parametrize("build", ERRORS.values(), ids=ERRORS)
def test_errors_as_px3occ(build):
    with pytest.raises(Exception) as occ:
        build(px3occ.Part(id="O"))
    with pytest.raises(type(occ.value)) as own:
        build(_OwnPart(id="W"))
    assert str(own.value) == str(occ.value)


@pytest.mark.parametrize("build", [
    lambda p: p.Line((0, 0, 0), (10, 0, 0)).Intersection("Line.1", px.Plane(px.YZ, (5, 0, 0))),
], ids=["intersection"])
def test_the_other_curve_steps_are_not_on_the_own_kernel_yet(build):
    with pytest.raises(NotImplementedError, match="is not on px3's own kernel yet"):
        build(_OwnPart(id="W"))
