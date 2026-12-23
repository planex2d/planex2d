# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own kernel: operations that exchange faces of a solid with a cavity, or of parts glued together, keep the solids; volumes by hand."""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
assert px3.Shape
O, X, Y, Z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
CAVITY = 1.0


def box(corner, *size):
    return OWN.Box(corner, *size)


def cut(part, *tools):
    return OWN._Subtract([part, *tools], True, None)


def glue(*parts):
    return OWN._Glue(list(parts), True)


def cavity():
    return box((0.5, 0.5, 0.5), 1, 1, 1)


def hollow(part=None):
    return cut(part or box(O, 2, 2, 2), cavity())


def edge_at(part, *at):
    return min(part.edges, key=lambda e: math.dist(tuple(e.center), at))


def face_at(part, *at):
    return min(part.faces, key=lambda f: math.dist(tuple(f.center), at))


def step():
    return OWN._Unify([box(O, 2, 2, 2), box((2, 0, 0), 1, 2, 1)], True, None)


def drum():
    return OWN.Cylinder((1, 1, 0), 1.8, 2)


def rim(part):
    return [e for e in part.edges if e.kind == "circle" and abs(e.center[2] - 2) < 1e-6]


def checked(part, solids=1):
    assert M._SolidOut(part._shape)["problems"] == []
    assert M.CheckShape(M._SolidOcc(part._shape))["valid"]
    assert len(part.solids) == solids
    return part


SLIVER = 1.0 - math.pi / 4.0

OPERATIONS = {
    "fillet, an outer edge": (lambda: box(O, 2, 2, 2), lambda p: p.Filleted([edge_at(p, 0, 1, 2)], 0.2)),
    "fillet, an inner edge": (step, lambda p: p.Filleted([edge_at(p, 2, 1, 1)], 0.2)),
    "fillet, two edges at a corner": (lambda: box(O, 2, 2, 2), lambda p: p.Filleted([edge_at(p, 0, 1, 2), edge_at(p, 1, 0, 2)], 0.2)),
    "fillet, all outer edges": (lambda: box(O, 2, 2, 2), lambda p: p.Filleted([e for e in p.edges if min((*e.start, *e.end)) < 0.1 or max((*e.start, *e.end)) > 1.9], 0.2)),
    "fillet, a closed edge": (drum, lambda p: p.Filleted(rim(p), 0.2)),
    "chamfer, an edge": (lambda: box(O, 2, 2, 2), lambda p: p.Chamfered([edge_at(p, 0, 1, 2)], 0.2)),
    "chamfer, two lengths": (lambda: box(O, 2, 2, 2), lambda p: p.Chamfered([edge_at(p, 0, 1, 2)], 0.2, 0.1)),
    "chamfer, a closed edge": (drum, lambda p: p.Chamfered(rim(p), 0.2)),
    "merge": (step, lambda p: OWN._MergeFaces(p, None, None)),
    "remove a hole": (lambda: cut(step(), OWN.Cylinder((2.5, 1, -1), 0.2, 3)), lambda p: OWN._RemoveFaces(p, [f for f in p.faces if f.kind == "cylinder"], [], None)),
}


@pytest.mark.parametrize("name", OPERATIONS)
def test_a_cavity_stays_a_cavity(name):
    make, operation = OPERATIONS[name]
    solid = checked(operation(make()))
    ours = checked(operation(hollow(make())))
    assert ours.mass == pytest.approx(solid.mass - CAVITY, rel=1e-12)
    assert M._SolidOut(ours._shape)["counts"][3] == 2


def test_an_offset_takes_a_pin_off_a_hollow_part():
    part = cut(OWN._Unify([box(O, 4, 4, 4), OWN.Cylinder((2, 2, 3.5), 0.1, 1.5)], True, None), box((1, 1, 1), 2, 2, 2))
    ours = checked(OWN._OffsetFaces(part, list(part.faces), -0.15, px.Sharp, None))
    assert ours.mass == pytest.approx(3.7**3 - 2.3**3, rel=1e-12)


@pytest.mark.parametrize("operation, taken", [(lambda p: p.Filleted([edge_at(p, 0, 1, 2)], 0.2), 0.04 * SLIVER * 2), (lambda p: p.Chamfered([edge_at(p, 0, 1, 2)], 0.2), 0.04),
                                              (lambda p: OWN._MergeFaces(p, None, None), 0.0)], ids=["fillet", "chamfer", "merge"])
@pytest.mark.parametrize("make, masses", [(lambda: glue(box(O, 2, 2, 2), box((2, 0, 0), 2, 2, 2)), (8.0, 8.0)), (lambda: glue(hollow(), box((2, 0, 0), 2, 2, 2)), (7.0, 8.0)),
                                          (lambda: glue(hollow(), cavity()), (7.0, 1.0))], ids=["side by side", "hollow beside a box", "a core in its cavity"])
def test_glued_parts_stay_two_solids(make, masses, operation, taken):
    ours = checked(operation(make()), 2)
    assert [s.mass for s in ours.solids] == pytest.approx([masses[0] - taken, masses[1]], rel=1e-12)


@pytest.mark.parametrize("degrees, shells", [(360.0, 2), (180.0, 1)])
def test_a_ring_with_a_tunnel(degrees, shells):
    square = lambda x, y, a: px.Move((x, y)).Rectangle(a, a).Face()
    ring = checked(OWN._Revolve((square(3, 0, 2) - square(3.5, 0.5, 1)).faces[0], O, Y, degrees, 0.0, None))
    assert M._SolidOut(ring._shape)["counts"][3] == shells
    assert ring.mass == pytest.approx(3 * 4 * math.radians(degrees), rel=1e-12)


@pytest.mark.parametrize("x", [-0.3, 0.0, 0.17, -0.55])
def test_two_parts_cut_by_one_cone_unite(x):
    a, b, c = box((x, -4, -4), 4.3, 8, 4.9), box((-4, -4, -0.5), 8, 8, 4.5), OWN.Cone((0, 0, -2), 1, 0.2, 4)
    ours = checked(OWN._Unify([cut(a, c), cut(b, c)], True, None))
    assert ours.mass == pytest.approx(cut(OWN._Unify([a, b], True, None), c).mass, rel=1e-12)


@pytest.mark.parametrize("degrees", [10.0, 25.0, 30.0, 50.0, 60.0])
def test_a_chamfered_nut_and_its_turned_copy(degrees):
    s = 19 / math.sqrt(3)
    flats = px.Face([px.FromPolyline([(s * math.cos(math.radians(60 * k)), s * math.sin(math.radians(60 * k))) for k in range(6)], closed=True)])
    nut = OWN._Intersect([OWN.Pad(flats, 8.0), OWN.Cone(O, 9.2, 9.2 + 8 * math.sqrt(3), 8.0)], True, None)
    parts = [nut, nut.Rotated(O, Z, degrees)]
    both, common = OWN._Unify(parts, True, None), OWN._Intersect(parts, True, None)
    assert both.mass + common.mass == pytest.approx(2 * nut.mass, rel=1e-10)


def test_a_rounding_does_not_depend_on_how_the_body_lies():
    body = OWN._Unify([box(O, 4, 4, 0.5), box((1.5, 1.5, 0), 1, 1, 1.5)], True, None)
    turned = body.Rotated(O, X, 15)
    for k in range(len(body.edges)):
        assert checked(turned.Filleted([turned.edges[k]], 0.1)).mass == pytest.approx(checked(body.Filleted([body.edges[k]], 0.1)).mass, rel=1e-12)


@pytest.mark.parametrize("size", [0.3, 0.8])
def test_a_rounding_beside_a_hole_or_a_cavity_that_does_reach_in(size):
    block = box(O, 4, 4, 4)
    drill, pocket = OWN.Cylinder((0.12 * size, -1, 4 - 0.12 * size), (0.12 * size, 5, 4 - 0.12 * size), 0.05 * size), box((0.05 * size, 1, 4 - 0.1 * size), 0.03 * size, 1, 0.03 * size)
    for tool in (drill, pocket):
        part = cut(block, tool)
        ours = checked(part.Filleted([edge_at(part, 0, 2, 4)], size))
        assert ours.mass == pytest.approx(cut(block.Filleted([edge_at(block, 0, 2, 4)], size), tool).mass, rel=1e-12)


@pytest.mark.parametrize("tool", [lambda: OWN.Cylinder((3, 0, 2.7), (6, 0, 2.7), 0.1), lambda: OWN.Cylinder((4.75, -4, 2.85), (4.75, 4, 2.85), 0.03), lambda: box((4.8, -0.05, 2.8), 0.1, 0.1, 0.1)],
                         ids=["a radial hole", "a cross hole", "a cavity"])
@pytest.mark.parametrize("name", ["Filleted", "Chamfered"])
def test_a_feature_in_the_band_of_a_closed_rim_is_told(tool, name):
    part = cut(OWN.Cylinder(O, 5, 3), tool())
    with pytest.raises(ValueError, match="feature in the band of closed edge"):
        getattr(part, name)([edge_at(part, 0, 0, 3)], 1.0)


def test_a_cavity_under_a_closed_rim_s_rounding_stays():
    disc, tool = OWN.Cylinder(O, 5, 3), box((4, -0.05, 2.2), 0.1, 0.1, 0.1)
    part = cut(disc, tool)
    assert checked(part.Filleted([edge_at(part, 0, 0, 3)], 1.0)).mass == pytest.approx(checked(disc.Filleted([edge_at(disc, 0, 0, 3)], 1.0)).mass - 1e-3, rel=1e-12)


def test_a_cavity_where_a_corner_s_ball_takes_the_material_off_is_never_left_behind():
    block, tool, corner = box(O, 10, 6, 4), box((0.3, 0.3, 3.6), 0.1, 0.1, 0.1), [(5, 0, 4), (0, 3, 4), (0, 0, 2)]
    part = cut(block, tool)
    with pytest.raises(ValueError, match="feature"):
        part.Filleted([edge_at(part, *at) for at in corner], 1.0)


@pytest.mark.parametrize("line", [((1, 2 + 1e-6), (11, 2)), ((11, 2), (11 + 1e-6, 12))], ids=["nearly flat", "nearly a cylinder"])
def test_a_cone_nearly_flat_or_nearly_a_cylinder_is_refused(line):
    a, b = line
    points = [(1, 0), (11, 0), b, a] if a[0] < b[0] - 1 else [(1, 2), a, b, (1, 12)]
    face = px.Face([px.Line(p, q) for p, q in zip(points, points[1:] + points[:1])])
    with pytest.raises(ValueError, match="cannot be held yet"):
        M._RevolvedSolid(face, O, (0, -1, 0), X, (0, 0), (0, 1), 360.0)


@pytest.mark.parametrize("r", [5.0, 6.0, 7.0, 9.0, 11.0])
def test_a_rounding_of_any_size_up_to_the_disc_s_radius(r):
    disc = OWN.Cylinder(O, 12, 20)
    ours = checked(disc.Filleted([e for e in disc.edges if e.kind == "circle" and abs(e.center[2]) < 1e-9], r))
    # the square at the rim less the quarter disc in it, each turned about the axis
    corner = 2 * math.pi * r * r * ((12 - r / 2) - (math.pi / 4) * (12 - r + 4 * r / (3 * math.pi)))
    assert ours.mass == pytest.approx(math.pi * 144 * 20 - corner, rel=1e-12)
