# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ


def square_at(z, size):
    return px.Move((-size / 2, -size / 2), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(size, size).Face()


def circle_at(z, r):
    return px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z)))


def corner_edges():
    ruled = px3.MultiSections([square_at(0, 10), square_at(10, 6)], ruled=True)
    return [e for e in ruled.edges if abs(e.start[2] - e.end[2]) > 1]


def cone_lines():
    return [px.Line((2, 0), (1, 5), plane=px.XZ), px.Line((-2, 0), (-1, 5), plane=px.XZ)]


def bulging_arcs():
    return [px.Arc((1, 0), (1, 10), (-11, 5), plane=px.XZ), px.Arc((-1, 0), (-1, 10), (11, 5), reverse=True, plane=px.XZ)]


def has_occ8():
    try:
        px3.MultiSections([circle_at(0, 2), circle_at(5, 1)], guides=cone_lines())
    except ValueError as e:
        if "need OpenCASCADE 8" in str(e):
            return False
        raise
    return True


OCC8 = has_occ8()
needs_occ8 = pytest.mark.skipif(not OCC8, reason="guides need OpenCASCADE 8")


@pytest.mark.skipif(OCC8, reason="OpenCASCADE 7 only")
def test_guides_on_occ7_raise_naming_the_version():
    with pytest.raises(ValueError, match=r"^MultiSections\(guides=\): guides need OpenCASCADE 8; this build has OpenCASCADE 7"):
        px3.MultiSections([circle_at(0, 2), circle_at(5, 1)], guides=cone_lines())


@needs_occ8
def test_squares_with_their_corner_edges_as_guides_give_the_frustum():
    frustum = px3.MultiSections([square_at(0, 10), square_at(10, 6)], guides=corner_edges())
    assert frustum.kind == "solid" and len(frustum.faces) == 6
    assert frustum.mass == pytest.approx(10 / 3 * (100 + 36 + 60), rel=1e-9)


@needs_occ8
def test_circles_with_straight_guides_give_the_cone():
    skin = px3.MultiSections([circle_at(0, 2), circle_at(5, 1)], guides=cone_lines())
    assert skin.kind != "solid" and len(skin.faces) == 1
    on_cone = [(1.5, 0, 2.5), (0, 1.5, 2.5), (-1.5 / math.sqrt(2), -1.5 / math.sqrt(2), 2.5), (0, -1.8, 1)]
    assert max(skin.Distance(p) for p in on_cone) < 1e-7
    assert skin.mass == pytest.approx(3 * math.pi * math.sqrt(26), rel=1e-3)
    cone = px3.MultiSections([circle_at(0, 2).Face(), circle_at(5, 1).Face()], guides=cone_lines())
    assert cone.kind == "solid" and len(cone.faces) == 3 and max(cone.Distance(p) for p in on_cone) < 1e-7
    assert cone.mass == pytest.approx(math.pi * 5 / 3 * (4 + 2 + 1), rel=1e-2)


@needs_occ8
def test_circles_with_arc_guides_run_through_both():
    barrel = px3.MultiSections([circle_at(0, 1).Face(), circle_at(10, 1).Face()], guides=bulging_arcs())
    (x0, _, z0), (x1, _, z1) = barrel.bounding_box
    assert len(barrel.faces) == 3 and (x0, x1, z0, z1) == pytest.approx((-2, 2, 0, 10), abs=1e-6)
    assert math.pi * 10 < barrel.mass < math.pi * 4 * 10


@needs_occ8
def test_a_section_edge_names_the_faces_through_it():
    bottom = square_at(0, 10)
    bottom.edges.name = "side"
    frustum = px3.MultiSections([bottom, square_at(10, 6)], guides=corner_edges())
    assert sum(f.name == "side" for f in frustum.faces) == 4


def test_one_guide_raises():
    with pytest.raises(ValueError, match=r"^MultiSections\(guides=\): give two guides or more"):
        px3.MultiSections([circle_at(0, 2), circle_at(5, 1)], guides=cone_lines()[0])


@pytest.mark.parametrize("options, message", [
    (dict(ruled=True), r"^MultiSections\(ruled=\): a ruled loft joins the sections with straight lines; leave guides= out"),
    (dict(spine=px.Line((0, 0), (0, 5), plane=px.YZ)), r"^MultiSections\(spine=\): the guides lead the loft between the sections"),
    (dict(coupling=px3.Ratio), r"^MultiSections\(guides=\): the guides couple the sections; leave coupling=, starts= and reverse= out"),
])
def test_guides_with_other_controls_raise(options, message):
    with pytest.raises(ValueError, match=message):
        px3.MultiSections([circle_at(0, 2), circle_at(5, 1)], guides=cone_lines(), **options)


def test_guides_need_curves_as_sections():
    with pytest.raises(ValueError, match=r"^MultiSections\(guides=\): section 2 is a point; the guides cross curves"):
        px3.MultiSections([circle_at(0, 2), (0, 0, 5)], guides=cone_lines())


@needs_occ8
def test_a_guide_that_misses_a_section_raises():
    short = [px.Line((2, 0), (1.5, 2.5), plane=px.XZ), px.Line((-2, 0), (-1.5, 2.5), plane=px.XZ)]
    with pytest.raises(ValueError, match=r"^MultiSections\(guides=\): every guide must cross every section"):
        px3.MultiSections([circle_at(0, 2), circle_at(5, 1)], guides=short)


def test_a_sweep_with_two_guides_points_to_multisections():
    with pytest.raises(ValueError, match=r"^Sweep\(guides=\): a sweep follows one guide; for two or more, loft sections between them"):
        px3.Sweep(px.Circle((0, 0), 1, plane=px.YZ).Face(), px.Line((0, 0), (10, 0)), guides=cone_lines())
