# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def block():
    part = px3.Part()
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(40, 30)
    return part.Pad(sk, 8)


def point(part, key):
    (v,) = part(key)
    return v.p


def edge(part, key):
    (e,) = part(key)
    return e


def close(a, b, tol=1e-9):
    return all(abs(x - y) <= tol for x, y in zip(a, b))


def test_a_vertex_at_a_point_offset_between_and_on_a_curve():
    part = px3.Part()
    part.Vertex((0, 0, 50)).Vertex("Vertex.1", 0, 0, 10).Vertex((10, 0, 0), id="a")
    assert point(part, "Vertex.1") == (0, 0, 50) and point(part, "Vertex.2") == (0, 0, 60)
    part.Vertex("Vertex.1", "a").Vertex("Vertex.1", "a", 0.25)
    assert close(point(part, "Vertex.3"), (5, 0, 25)) and close(point(part, "Vertex.4"), (2.5, 0, 37.5))
    part.Line((0, 0, 0), (40, 0, 0)).Vertex("Line.1", at=0.25).Vertex("Line.1", at=(30, 5, 5))
    assert close(point(part, "Vertex.5"), (10, 0, 0)) and close(point(part, "Vertex.6"), (30, 0, 0))
    with pytest.raises(TypeError, match="Vertex"):
        part.Vertex("Vertex.1", 0.5)


def test_a_line_between_points_by_an_offset_and_along_a_direction():
    part = px3.Part()
    part.Line((0, 0, 0), (10, 0, 0)).Line("Line.1.end", 0, 0, 20).Line("Line.2.end", 5, dir=(0, 1, 0))
    assert abs(edge(part, "Line.2").Measure()["length"] - 20) < 1e-9
    assert close(point(part.Vertex("Line.3.end"), "Vertex.1"), (10, 5, 20))
    part.Line((0, 0, 0), 4, parallel="Line.2", length2=1).Line((0, 0, 0), 3, through=(0, 10, 0), reverse=True)
    assert close(part.Vertex("Line.4.start")("Vertex.2")[0].p, (0, 0, -1))
    assert close(part.Vertex("Line.5.end")("Vertex.3")[0].p, (0, -3, 0))
    part.Update({"Line.3.length": 8})
    assert close(point(part, "Vertex.1"), (10, 8, 20))
    with pytest.raises(ValueError, match="needs a direction"):
        part.Line((0, 0, 0), 5)
    with pytest.raises(TypeError, match="one direction"):
        part.Line((0, 0, 0), 5, dir=(1, 0, 0), through=(0, 1, 0))


def test_a_line_takes_a_faces_normal_a_curves_tangent_and_ends_at_a_face():
    part = block()
    top = max(part.faces, key=lambda f: f.center[2]).id[len(part.id) + 1:]
    part.Line((10, 10, 8), 5, perpendicular=top)
    assert close(part.Vertex("Line.1.end")("Vertex.1")[0].p, (10, 10, 13))
    part.Line((10, 10, 30), dir=(0, 0, -1), until=top)
    assert close(part.Vertex("Line.2.end")("Vertex.2")[0].p, (10, 10, 8))
    part.Arc((50, 0, 0), (50, 20, 0), through=(60, 10, 0)).Line((60, 10, 0), 2, tangent="Arc.1")
    d = part.Vertex("Line.3.end")("Vertex.3")[0].p
    assert close(d, (60, 12, 0), 1e-7) or close(d, (60, 8, 0), 1e-7)
    with pytest.raises(ValueError, match="no line or straight edge"):
        part.Line((0, 0, 0), 1, parallel="Arc.1")


def test_arcs_through_a_point_around_a_center_leaving_along_a_tangent_and_of_a_radius():
    part = px3.Part()
    part.Arc((0, 0, 0), (20, 0, 0), through=(10, 10, 0))
    m = edge(part, "Arc.1").Measure()
    assert close(m["axis"][0], (10, 0, 0), 1e-9) and abs(m["radius"] - 10) < 1e-9
    part.Arc((10, 0, 0), (0, 10, 0), center=(0, 0, 0)).Arc((10, 0, 0), (0, 10, 0), center=(0, 0, 0), reverse=True)
    assert abs(edge(part, "Arc.2").Measure()["length"] - 5 * math.pi) < 1e-9
    assert abs(edge(part, "Arc.3").Measure()["length"] - 15 * math.pi) < 1e-9
    part.Line((0, 0, 0), (0, 0, 10)).Arc("Line.1.end", (10, 0, 20), tangent="Line.1")
    assert abs(edge(part, "Arc.4").Measure()["radius"] - 10) < 1e-9
    part.Arc((0, 0, 0), (20, 0, 0), 10, normal=(0, 0, 1)).Arc((0, 0, 0), (20, 0, 0), 15, normal=(0, 0, 1))
    assert close(edge(part, "Arc.5").Measure()["axis"][0], (10, 0, 0), 1e-9)
    c = edge(part, "Arc.6").Measure()["axis"][0]
    assert abs(c[1] - math.sqrt(15 ** 2 - 10 ** 2)) < 1e-9
    part.Arc((0, 0, 0), (20, 0, 0), -15, normal=(0, 0, 1))
    assert abs(edge(part, "Arc.7").Measure()["axis"][0][1] + math.sqrt(125)) < 1e-9
    with pytest.raises(ValueError, match="one line"):
        part.Arc((0, 0, 0), (20, 0, 0), through=(10, 0, 0))
    with pytest.raises(ValueError, match="right angles"):
        part.Arc((0, 0, 0), (20, 0, 0), 15, normal=(1, 0, 1))
    with pytest.raises(TypeError, match="one of"):
        part.Arc((0, 0, 0), (20, 0, 0))


def test_a_polyline_rounds_its_corners_and_names_its_edges_along_it():
    part = px3.Part()
    part.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 30)], radii=8)
    edges = part("Polyline.1")
    assert [e.id[len(part.id) + 1:] for e in edges] == ["Polyline.1.Edge.1", "Polyline.1.Edge.2", "Polyline.1.Edge.3"]
    assert abs(edges[1].Measure()["radius"] - 8) < 1e-9
    assert close(part.Vertex("Polyline.1.end")("Vertex.1")[0].p, (50, 40, 30))
    part.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 0), (0, 40, 0)], closed=True, radii={1: 5})
    assert len(part("Polyline.2")) == 5
    with pytest.raises(ValueError, match="points 1 and 2 do not fit"):
        part.Polyline([(0, 0, 0), (10, 0, 0), (10, 10, 0), (20, 10, 0)], radii=8)
    with pytest.raises(ValueError, match="is an end"):
        part.Polyline([(0, 0, 0), (10, 0, 0), (10, 10, 0)], radii={0: 1})


def test_point_words_on_curves_and_on_the_bodys_edges():
    part = block()
    part.Arc((0, 0, 20), (20, 0, 20), through=(10, 10, 20))
    assert close(part.Vertex("Arc.1.center")("Vertex.1")[0].p, (10, 0, 20), 1e-9)
    top = [e for e in part.edges if abs(e.center[2] - 8) < 1e-9 and e.Measure()["length"] > 35][0].id[len(part.id) + 1:]
    mid = part.Vertex(top + ".mid")("Vertex.2")[0].p
    assert abs(mid[2] - 8) < 1e-9 and abs(mid[0] - 20) < 1e-9
    with pytest.raises(ValueError, match="not round"):
        part.Vertex(top + ".center")


def test_a_curve_follows_a_body_vertex_when_the_part_rebuilds():
    part = block()
    corner = max(part.vertices, key=lambda v: (v.z, v.x, v.y)).id[len(part.id) + 1:]
    part.Line(corner, 0, 0, 5)
    assert abs(part.Vertex("Line.1.start")("Vertex.1")[0].p[2] - 8) < 1e-9
    part.Update({"Pad.1.length": 20})
    assert abs(point(part, "Vertex.1")[2] - 20) < 1e-9


def test_a_part_of_curves_only_and_its_selections():
    part = px3.Part()
    part.Line((0, 0, 0), (10, 0, 0)).Arc("Line.1.end", (20, 10, 0), tangent="Line.1")
    assert len(part.curves) == 2 and isinstance(part("Arc.1")[0], px3.EdgeView)
    assert part("Line.1")[0].id == part.id + ".Line.1"
    with pytest.raises(ValueError, match="no body yet"):
        part.faces
    with pytest.raises(ValueError, match="Line.2 use Line.1"):
        part.Line("Line.1.end", 0, 0, 5).Delete("Line.1")


def test_px3_normal_of_a_face_gives_an_arcs_plane():
    part = block()
    top = max(part.faces, key=lambda f: f.center[2]).id[len(part.id) + 1:]
    part.Arc((0, 0, 8), (20, 0, 8), 10, normal=px3.Normal(top))
    assert close(edge(part, "Arc.1").Measure()["axis"][0], (10, 0, 8), 1e-9)
    assert repr(px3.Normal) == "px3.Normal"


def tangent_at(part, start, curve):
    part.Line(start, 1, tangent=curve)
    line = part.features[-1].id[len(part.id) + 1:]
    part.Vertex(line + ".start").Vertex(line + ".end")
    n = sum(1 for f in part.features if f.kind == "Vertex")
    a, b = point(part, f"Vertex.{n - 1}"), point(part, f"Vertex.{n}")
    return tuple(b[k] - a[k] for k in range(3))


def curvature(part, key, fraction):
    from planex import _planex

    return math.sqrt(sum(c * c for c in _planex._px3._CurvatureAt(edge(part, key), fraction)))


def test_a_spline_runs_through_its_points_in_space():
    part = px3.Part()
    pts = [(0, 0, 0), (20, 10, 5), (40, 0, 20), (60, -10, 10)]
    part.Spline(pts)
    for k, p in enumerate(pts):
        assert close(part.Vertex(f"Spline.1.p{k}")(f"Vertex.{k + 1}")[0].p, p, 1e-12)
        assert part("Spline.1")[0].Measure(to=p)["distance"] < 1e-9
    with pytest.raises(ValueError, match="has 4 points"):
        part.Vertex("Spline.1.p4")


def test_a_splines_tangents_by_tuple_line_and_its_sense_along_the_run():
    part = px3.Part()
    part.Line((0, 0, 0), (0, 0, -10))
    part.Spline([(0, 0, 0), (20, 0, 10), (40, 0, 0)], tangents={0: (1, 0, 0), 2: "Line.1"})
    assert close(tangent_at(part, "Spline.1.p0", "Spline.1"), (1, 0, 0), 1e-9) or close(tangent_at(part, "Spline.1.p0", "Spline.1"), (-1, 0, 0), 1e-9)
    from planex import _planex

    t = _planex._px3._PointAlong(edge(part, "Spline.1"), 1.0)[1]
    assert close(t, (0, 0, -1), 1e-9)


def test_a_curvature_radius_in_space_bends_in_the_splines_own_plane():
    part = px3.Part()
    part.Spline([(0, 0, 0), (20, 10, 5), (40, 0, 20)], tangents={0: (1, 0.5, 0)}, curvature_radii={0: 25}, style="quintic")
    assert abs(curvature(part, "Spline.1", 0.0) - 1 / 25) < 1e-9
    with pytest.raises(ValueError, match="runs straight"):
        part.Spline([(0, 0, 0), (10, 0, 0), (20, 0, 0)], tangents={1: (1, 0, 0)}, curvature_radii={1: 25}, style="quintic")


def test_connect_bridges_two_curves_with_tangent_or_curvature_continuity():
    part = px3.Part()
    part.Line((0, 0, 0), (10, 0, 0)).Line((30, 10, 5), (30, 30, 5))
    part.Connect("Line.1", "Line.2")
    from planex import _planex

    m = _planex._px3
    p0, t0 = m._PointAlong(edge(part, "Connect.1"), 0.0)
    p1, t1 = m._PointAlong(edge(part, "Connect.1"), 1.0)
    assert close(p0, (10, 0, 0), 1e-12) and close(p1, (30, 10, 5), 1e-12)
    assert close(t0, (1, 0, 0), 1e-9) and close(t1, (0, 1, 0), 1e-9)
    part.Arc((0, 0, 50), (20, 0, 50), through=(10, 10, 50)).Arc((40, 20, 60), (60, 20, 60), through=(50, 30, 60))
    part.Connect("Arc.1.end", "Arc.2.start", px.Curvature)
    assert abs(curvature(part, "Connect.2", 0.0) - 0.1) < 1e-9 and abs(curvature(part, "Connect.2", 1.0) - 0.1) < 1e-9
    part.Connect("Line.1", "Line.2", px.Coincident).Connect("Line.1", "Line.2", tensions=(1, 2))
    assert edge(part, "Connect.3").kind == "line"
    assert edge(part, "Connect.4").Measure()["length"] > edge(part, "Connect.1").Measure()["length"]
    with pytest.raises(ValueError, match="one curve"):
        part.Connect("Line.1", "Line.1")


def test_join_keeps_a_chain_and_raises_at_a_gap_or_branch():
    part = px3.Part()
    part.Line((0, 0, 0), (10, 0, 0)).Arc("Line.1.end", (20, 10, 0), tangent="Line.1").Line("Arc.1.end", 0, 10, 10)
    part.Join(["Line.1", "Arc.1", "Line.2"])
    assert [e.id[len(part.id) + 1:] for e in part("Join.1")] == ["Line.1", "Arc.1", "Line.2"]
    part.Line((50, 0, 0), (60, 0, 0))
    with pytest.raises(ValueError, match="a gap"):
        part.Join(["Line.1", "Line.3"])
    part.Line("Line.1.end", 0, 0, 5)
    with pytest.raises(ValueError, match="does not branch"):
        part.Join(["Line.1", "Arc.1", "Line.4"])


def test_split_and_trim_cut_a_curve_in_place():
    part = block()
    part.Line((10, 10, -5), (10, 10, 20)).Split("Line.1", max(part.faces, key=lambda f: f.center[2]))
    assert [e.id[len(part.id) + 1:] for e in part("Line.1")] == ["Line.1.1", "Line.1.2"]
    assert abs(part("Line.1.1")[0].Measure()["length"] - 13) < 1e-9
    part.Line((0, 0, 30), (40, 0, 30)).Trim(("Line.2", (35, 0, 30)), px.Plane(px.YZ, (20, 0, 0)))
    assert abs(edge(part, "Line.2").Measure()["length"] - 20) < 1e-9
    part.Line((0, 0, 40), (40, 0, 40)).Trim(("Line.3", (35, 0, 40)), px.Plane(px.YZ, (20, 0, 0)), reverse=True)
    assert close(part.Vertex("Line.3.start")("Vertex.1")[0].p, (20, 0, 40), 1e-9)
    with pytest.raises(ValueError, match="does not meet"):
        part.Split("Line.3", px.Plane(px.YZ, (100, 0, 0)))


def test_intersection_of_a_plane_and_the_body_and_of_a_curve_and_a_face():
    part = block()
    part.Intersection(part, px.Plane(px.XZ, (0, 15, 0)))
    assert abs(sum(e.Measure()["length"] for e in part("Intersection.1")) - 2 * (40 + 8)) < 1e-9
    top = max(part.faces, key=lambda f: f.center[2])
    part.Line((5, 5, -5), (5, 5, 20)).Intersection("Line.1", top)
    assert close(point(part, "Intersection.2"), (5, 5, 8), 1e-9)


def test_fillet_rounds_a_corner_between_curves_and_extend_lengthens_a_curve():
    part = px3.Part()
    part.Line((0, 0, 0), (20, 0, 0)).Line("Line.1.end", 0, 20, 10).Fillet("Line.1.end", 5)
    m = edge(part, "Fillet.1").Measure()
    assert abs(m["radius"] - 5) < 1e-9
    assert close(part.Vertex("Line.1.end")("Vertex.1")[0].p, _m_point(part, "Fillet.1", 0.0), 1e-9)
    part.Line((0, 0, 50), (10, 0, 50)).Extend("Line.3.end", 5)
    assert abs(edge(part, "Line.3").Measure()["length"] - 15) < 1e-9
    part.Arc((0, 0, 60), (10, 10, 60), center=(0, 10, 60)).Extend("Arc.1.end", 5 * math.pi)
    assert abs(edge(part, "Arc.1").Measure()["length"] - 10 * math.pi) < 1e-9
    with pytest.raises(ValueError, match="needs the end"):
        part.Extend("Line.3", 5)


def _m_point(part, key, fraction):
    from planex import _planex

    return tuple(_planex._px3._PointAlong(edge(part, key), fraction)[0])


def test_exports_hold_the_curves_only_with_the_config_option():
    part = block()
    part.Line((0, 0, 20), (10, 0, 20)).Vertex((0, 0, 30))
    try:
        px.config.export_curves = True
        with_curves = part.ToOCCShape()
    finally:
        px.config.export_curves = False
    assert len(with_curves.edges) == len(part.ToOCCShape().edges) + 1
    assert len(with_curves.vertices) == len(part.ToOCCShape().vertices) + 3
    only = px3.Part().Line((0, 0, 0), (1, 0, 0))
    with pytest.raises(ValueError, match="export_curves"):
        only.ToOCCShape()
    try:
        px.config.export_curves = True
        assert len(only.ToOCCShape().edges) == 1
    finally:
        px.config.export_curves = False


def test_a_sweep_runs_along_a_chain_of_the_parts_curves():
    part = px3.Part()
    part.Line((0, 0, 0), (40, 0, 0)).Arc("Line.1.end", (60, 20, 0), tangent="Line.1")
    sk = part.Sketch(px.YZ)
    sk.Circle(2)
    part.Sweep(sk, ["Line.1", "Arc.1"])
    assert len(part.solids) == 1
    length = 40 + 10 * math.pi
    assert abs(part.Measure()["volume"] - math.pi * 4 * length) < 1e-3
    part.Line((100, 0, 0), (110, 0, 0))
    sk2 = part.Sketch(px.YZ)
    sk2.Circle(1)
    with pytest.raises(ValueError, match="a gap"):
        part.Sweep(sk2, ["Line.1", "Line.2"])


def test_blend_takes_chains_of_the_parts_curves():
    part = px3.Part()
    part.Line((0, 0, 0), (10, 0, 0)).Line("Line.1.end", 10, 0, 0)
    part.Line((0, 0, 10), (10, 0, 10)).Line("Line.3.end", 10, 0, 0)
    skin = px3.Blend(part("Line.1", "Line.2"), part("Line.3", "Line.4"))
    assert abs(skin.Measure()["area"] - 200) < 1e-6


def test_an_assembly_exports_a_parts_curves_with_the_config_option():
    part = block()
    part.Line((0, 0, 20), (10, 0, 20))
    try:
        px.config.export_curves = True
        asm = px3.Assembly().Add(part, id="block")
        assert len(asm.ToOCCShape().edges) == len(part.shape.ToOCCShape().edges) + 1
    finally:
        px.config.export_curves = False
