# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ

TOL = 1e-9


def box():
    return px3.Box((0, 0, 0), 10, 20, 5, id="b")


def test_a_part_measures_its_volume_area_length_center_and_inertia():
    m = box().Measure()
    assert m["type"] == "solid" and (m["solids"], m["faces"], m["edges"]) == (1, 6, 12)
    assert m["volume"] == pytest.approx(1000, rel=TOL) and m["area"] == pytest.approx(700, rel=TOL)
    assert m["length"] == pytest.approx(140, rel=TOL)
    assert m["center"] == pytest.approx((5, 10, 2.5), abs=1e-9)
    inertia = m["inertia"]
    assert [inertia[k][k] for k in range(3)] == pytest.approx([1000 * 425 / 12, 1000 * 125 / 12, 1000 * 500 / 12], rel=1e-9)
    assert m["bounding_box"][1] == pytest.approx((10, 20, 5), abs=1e-6)


def test_a_planar_face_has_its_normal_and_section_values_in_its_sketch_axes():
    top = box().faces[5].Measure()
    assert top["type"] == "plane" and top["area"] == pytest.approx(200, rel=TOL)
    assert top["normal"] == pytest.approx((0, 0, 1), abs=1e-12)
    assert top["center"] == pytest.approx((5, 10, 5), abs=1e-9)
    assert top["Ih"] == pytest.approx(10 * 20 ** 3 / 12, rel=1e-9) and top["Iv"] == pytest.approx(20 * 10 ** 3 / 12, rel=1e-9)
    assert top["Ihv"] == pytest.approx(0, abs=1e-6) and top["I1"] >= top["I2"]
    assert "volume" not in top


def test_lines_circles_cylinders_and_points_bring_their_geometry():
    b = box()
    line = b.edges[0].Measure()
    assert line["type"] == "line" and sum(c * c for c in line["direction"]) == pytest.approx(1)
    pin = px3.Cylinder((3, 4, 0), 2, 10)
    side = pin.faces[1].Measure()
    assert side["type"] == "cylinder" and side["radius"] == pytest.approx(2)
    (point, direction) = side["axis"]
    assert abs(direction[2]) == pytest.approx(1) and point[:2] == pytest.approx((3, 4))
    rim = [e for e in pin.edges if e.kind == "circle"][0].Measure()
    assert rim["radius"] == pytest.approx(2) and rim["angle"] == pytest.approx(360) and rim["center"][:2] == pytest.approx((3, 4))
    corner = b.vertices[0].Measure()
    assert corner["type"] == "point" and corner["center"] == pytest.approx(b.vertices[0].p)


def test_a_lines_angle_to_a_plane_is_to_the_plane_itself():
    b = px3.Box((0, 0, 0), 10, 10, 10)
    top = b.faces.Max(px.z)[0]
    upright = [e for e in b.edges if abs(e.start[2] - e.end[2]) > 1][0]
    level = [e for e in b.edges if abs(e.start[2] - e.end[2]) < 1e-9][0]
    assert upright.Measure(to=top)["angle"] == pytest.approx(90, abs=1e-9)
    assert top.Measure(to=level)["angle"] == pytest.approx(0, abs=1e-9)
    shaft = px3.Cylinder((0, 0, 0), 1, 5).faces(kind="cylinder")[0]
    assert shaft.Measure(to=top)["angle"] == pytest.approx(90, abs=1e-9)


def test_between_two_items_the_distance_points_angle_and_axis_distance():
    b = box()
    gap = b.faces[0].Measure(to=b.faces[5])
    assert gap["type"] == "between" and gap["distance"] == pytest.approx(5)
    assert gap["angle"] == pytest.approx(0, abs=1e-9) and gap["dz"] == pytest.approx(5)
    assert b.faces[0].Measure(to=b.faces[1])["angle"] == pytest.approx(90)
    plate = px3.Subtract([px3.Box((0, 0, 0), 30, 10, 2), px3.Cylinder((5, 5, -1), 1, 4), px3.Cylinder((20, 5, -1), 2, 4)])
    walls = [f for f in plate.faces if f.kind == "cylinder"]
    spacing = walls[0].Measure(to=walls[1])
    assert spacing["axis_distance"] == pytest.approx(15) and spacing["distance"] == pytest.approx(12)
    assert b.Measure(to=(5, 10, 8))["distance"] == pytest.approx(3)


def test_a_part_measures_what_its_name_chooses():
    b = box()
    b.faces[5].name = "top"
    assert b.Measure("b.Face.6")["area"] == pytest.approx(200, rel=TOL)
    assert b.Measure("top")["area"] == pytest.approx(200, rel=TOL)
    assert b.Measure(b.faces[0:2])["area"] == pytest.approx(200 + 50, rel=TOL)
    assert b.Measure("b.Face.1", to="b.Face.6")["distance"] == pytest.approx(5)


def test_measurements_attach_to_a_part_as_in_2d():
    b = box()
    principal = b.Measure(px3.measurements.PrincipalMoments())
    assert [principal["I1"], principal["I2"], principal["I3"]] == pytest.approx([1000 * 500 / 12, 1000 * 425 / 12,
                                                                                1000 * 125 / 12], rel=1e-9)
    assert abs(principal["axes"][0][2]) == pytest.approx(1)
    b.Measure(px3.measurements.PrincipalMoments(), id="principal")
    assert b.measures["principal"]["I3"] == pytest.approx(1000 * 125 / 12, rel=1e-9) and b.measures["volume"] == pytest.approx(1000)
    b.RemoveMeasure("principal")
    assert "principal" not in b.measures
    with pytest.raises(TypeError, match="id stores a measurement"):
        b.Measure(id="x")


def test_a_spline_surface_is_integrated_to_its_exact_area_and_volume():
    egg = px3.Ellipsoid((0, 0, 0), 3, 2, 1)
    assert egg.faces[0].kind == "bspline"
    assert egg.mass == pytest.approx(4 / 3 * math.pi * 3 * 2 * 1, rel=1e-7)
    sphere = px3.Ellipsoid((0, 0, 0), 2, 2, 2)
    assert sphere.Measure()["area"] == pytest.approx(4 * math.pi * 4, rel=1e-7)


def test_a_measure_to_several_elements_measures_to_them_together():
    box = px3.Box((0, 0, 0), 10, 10, 10)
    near = box.Measure(box.faces.Min(px.z)[0], to=[box.faces.Max(px.z)[0], box.faces.Max(px.x)[0]])
    assert near["distance"] == pytest.approx(0, abs=1e-9)


def test_a_wall_trimmed_by_a_cross_hole_measures_exactly():
    import math

    hub = px3.Cylinder((0, 0, 10), 26, 24) - px3.Cylinder((0, 0, 9), 15, 26)
    hub = hub - px3.Cylinder((0, -30, 22), (0, 30, 22), 2.5)
    n = 200000
    h = 5.0 / n
    hole = sum(4 * (math.sqrt(676 - x * x) - math.sqrt(225 - x * x)) * math.sqrt(max(6.25 - x * x, 0.0)) * h
               for x in (-2.5 + (i + 0.5) * h for i in range(n)))
    assert hub.mass == pytest.approx(math.pi * (26 ** 2 - 15 ** 2) * 24 - hole, rel=1e-9)
    chamfered = hub.Chamfered(hub.edges(kind="circle")[(px.z > 33.9) & (px.radius == 26)], 2)
    assert hub.mass - chamfered.mass == pytest.approx(2 * 2 * math.pi * (26 - 2 / 3), rel=1e-9)


@pytest.mark.parametrize("name", ["elliptic_prism", "elliptic_prism_nurbs", "elliptic_prism_halves"])
def test_an_extruded_ellipse_measures_its_area_exactly(name):
    from pathlib import Path

    prism = px3.FromBrep(Path(__file__).parent / "data" / "measure" / f"{name}.brep")
    n = 4000
    perimeter = sum(math.sqrt(100 * math.sin(t) ** 2 + 25 * math.cos(t) ** 2) for t in (2 * math.pi * k / n for k in range(n))) * 2 * math.pi / n
    m = prism.Measure()
    assert m["area"] == pytest.approx(2 * math.pi * 50 + 20 * perimeter, rel=1e-9)
    # OCC's volume rule on these faces stays up to 1e-8 off
    assert m["volume"] == pytest.approx(math.pi * 50 * 20, rel=1e-7)
    side = [f for f in prism.faces if f.bounding_box[1][2] - f.bounding_box[0][2] > 10]
    assert sum(f.mass for f in side) == pytest.approx(20 * perimeter, rel=1e-9)
