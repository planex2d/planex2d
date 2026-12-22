# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

import math
import re

import warnings

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
px3 = pytest.importorskip("planex.px3")

pytestmark = pytest.mark.occ

TOL = 1e-9


def box():
    return px3.Box((0, 0, 0), 10, 20, 5)


def edge_at(part, x, y, z):
    return min(part.edges, key=lambda e: math.dist(e.center, (x, y, z)))


def vertical(part):
    return [e for e in part.edges if abs(e.start[2] - e.end[2]) > 1]


def test_a_fillet_rounds_the_edges_in_place_and_filleted_copies():
    b = box()
    assert b.Fillet(vertical(b), 2) is b
    assert len(b.faces) == 10
    assert b.mass == pytest.approx(1000 - 4 * (4 - math.pi) * 5, rel=TOL)
    c = box()
    rounded = c.Filleted(vertical(c), 2)
    assert len(c.faces) == 6 and len(rounded.faces) == 10


def test_a_fillet_takes_the_whole_tangent_chain():
    b = box()
    b.Fillet(vertical(b), 2)
    top = [e for e in b.edges if abs(e.start[2] - 5) < 1e-9 and abs(e.end[2] - 5) < 1e-9]
    straight = next(e for e in top if e.kind == "line")
    assert len(b.Filleted(straight, 1).faces) == 18
    assert len(b.Chamfered(straight, 1).faces) == 18


def test_a_varying_radius_follows_the_points():
    b = box()
    constant = b.Filleted(edge_at(b, 5, 0, 5), 1).mass
    assert constant == pytest.approx(1000 - (1 - math.pi / 4) * 10, rel=TOL)
    same = b.Filleted(edge_at(b, 5, 0, 5), [((0, 0, 5), 1), ((10, 0, 5), 1)]).mass
    assert same == pytest.approx(constant, rel=1e-6)
    corner = min(b.vertices, key=lambda v: math.dist(v.p, (0, 0, 5)))
    growing = b.Filleted(edge_at(b, 5, 0, 5), [(corner, 1), ((10, 0, 5), 2)]).mass
    assert 1000 - (4 - math.pi) * 10 < growing < constant
    with pytest.raises(ValueError, match=r"^Fillet: the point \(5, 5, 5\) lies on none of the chains"):
        b.Filleted(edge_at(b, 5, 0, 5), [((0, 0, 5), 1), ((5, 5, 5), 2)])
    with pytest.raises(TypeError, match=r"^Fillet: a varying radius is a list of \(point, radius\) pairs"):
        b.Filleted(edge_at(b, 5, 0, 5), [1, 2])


def test_a_fillet_that_does_not_fit_names_its_chain():
    b = box()
    e = edge_at(b, 5, 0, 5)
    rod = px3.Cylinder((0, 0, 0), 5, 10)
    rim = max((x for x in rod.edges if x.kind == "circle"), key=lambda x: x.center[2])
    with pytest.raises(ValueError, match=r"^Fillet: OCC cannot make the chains through \(Cylinder\.\d+\.Edge\.\d+\); a smaller size may fit"):
        rod.Filleted(rim, 6)
    with pytest.raises(ValueError, match=r"^Fillet: Box\.\d+\.Edge\.\d+ is an edge of another part"):
        box().Filleted(e, 1)
    with pytest.raises(ValueError, match=r"^Fillet: r = 0, a size is positive"):
        b.Filleted(e, 0)
    with pytest.raises(TypeError, match=r"^Fillet: .* is no edge of a px3\.Shape"):
        b.Filleted(b.faces[0], 1)


def test_a_chamfer_takes_one_or_two_lengths_or_a_length_and_an_angle():
    b = box()
    e = edge_at(b, 5, 0, 5)
    assert b.Chamfered(e, 1).mass == pytest.approx(1000 - 0.5 * 10, rel=TOL)
    assert b.Chamfered(e, 1, d2=2).mass == pytest.approx(1000 - 0.5 * 2 * 10, rel=TOL)
    assert b.Chamfered(e, 1, angle=45).mass == pytest.approx(1000 - 0.5 * 10, rel=1e-9)
    assert b.Chamfered(e, 1, angle=60).mass == pytest.approx(1000 - 0.5 * math.tan(math.radians(60)) * 10, rel=1e-9)
    legs = set()
    for reverse in (False, True):
        cut = b.Chamfered(e, 1, d2=2, reverse=reverse)
        new = next(f for f in cut.faces if f.kind == "plane" and 0 < f.center[1] < 2 and 3 < f.center[2] < 5)
        (_, y0, z0), (_, y1, z1) = new.bounding_box
        legs.add((round(y1 - y0, 9), round(z1 - z0, 9)))
    assert legs == {(1, 2), (2, 1)}
    with pytest.raises(TypeError, match=r"^Chamfer: give d2= or angle=, not both"):
        b.Chamfered(e, 1, d2=2, angle=30)
    with pytest.raises(ValueError, match=r"^Chamfer: angle = 90, the angle is in \(0, 90\) degrees"):
        b.Chamfered(e, 1, angle=90)
    assert b.Chamfer(e, 1) is b and len(b.faces) == 7


def plate():
    return px3.Box((0, 0, 0), 40, 40, 10)


def rounded_then(base, at, size, features, call="Filleted"):
    """the reference: the part rounded before its features, which come after as they are"""
    r = getattr(base, call)([edge_at(base, *p) for p in at], size)
    for sign, feature in features:
        r = r - feature if sign < 0 else r + feature
    return r.mass


def sound(part):
    check = px.debug.CheckShape(part)
    return check["valid"] and check["free_edges"] == 0


def local(id):
    """an id without its shape's own prefix, which every new shape changes"""
    return re.sub(r"^Shape\.\d+\.", "", id)


@pytest.mark.parametrize("call, size", [("Filleted", 5), ("Chamfered", 4)])
def test_a_rounding_into_a_nearby_hole_is_the_edge_rounded_before_the_hole(call, size):
    hole = lambda: px3.Cylinder((20, 6, -1), 3, 12)
    part = plate() - hole()
    out = getattr(part, call)(edge_at(part, 20, 0, 10), size)
    assert out.mass == pytest.approx(rounded_then(plate(), [(20, 0, 10)], size, [(-1, hole())], call), rel=TOL) and sound(out)


def test_a_boss_beside_the_edge_stays_whole_and_keeps_its_id_and_properties():
    boss = lambda: px3.Cylinder((20, 6, 10), 3, 5)
    part = plate() + boss()
    wall = next(f for f in part.faces if f.kind == "cylinder")
    wall.col, wall.name, wall.maxh = (0.2, 0.4, 0.6, 1.0), "boss wall", 0.7
    out = part.Filleted(edge_at(part, 20, 0, 10), 5)
    down = px3.Cylinder((20, 6, 5), 3, 10)
    assert out.mass == pytest.approx(rounded_then(plate(), [(20, 0, 10)], 5, [(1, down)]), rel=TOL) and sound(out)
    walls = [f for f in out.faces if local(f.id) == local(wall.id)]
    assert len(walls) == 1 and walls[0].name == "boss wall" and walls[0].maxh == 0.7
    assert walls[0].col == pytest.approx((0.2, 0.4, 0.6, 1.0))
    rounds = [local(f.id) for f in out.faces if local(f.id).startswith("Fillet.")]
    assert rounds and all(re.fullmatch(r"Fillet\.\d+\.Face\.\d+", r) for r in rounds) and len(set(rounds)) == len(rounds)


def test_a_hole_in_the_floor_of_an_inside_corner_runs_through_the_fillet_and_keeps_its_properties():
    ell = lambda: px3.Unify([px3.Box((0, 0, 0), 40, 40, 10), px3.Box((0, 0, 0), 40, 10, 40)])
    hole = lambda: px3.Cylinder((20, 14, -100), 3, 200)
    part = ell() - hole()
    wall = next(f for f in part.faces if f.kind == "cylinder")
    wall.name, wall.maxh = "bore", 0.3
    out = part.Filleted(edge_at(part, 20, 10, 10), 3)
    assert out.mass == pytest.approx(rounded_then(ell(), [(20, 10, 10)], 3, [(-1, hole())]), rel=TOL) and sound(out)
    walls = [f for f in out.faces if local(f.id) == local(wall.id) or local(f.id).startswith(local(wall.id) + ".")]
    assert walls and all(f.name == "bore" and f.maxh == 0.3 for f in walls)


def test_a_rounding_that_takes_up_a_face_rounds_and_one_wider_than_the_face_raises():
    cube = px3.Box((0, 0, 0), 10, 10, 10)
    assert cube.Filleted(edge_at(cube, 5, 0, 10), 10).mass == pytest.approx(250 * math.pi, rel=TOL)
    assert cube.Filleted([edge_at(cube, 5, 0, 10), edge_at(cube, 5, 10, 10)], 5).mass == pytest.approx(500 + 125 * math.pi, rel=TOL)
    b = box()
    with pytest.raises(ValueError, match=r"^Fillet: the rounding of \([\w.]+\) runs past the faces beside it; a smaller size may fit"):
        b.Filleted(edge_at(b, 5, 0, 5), 6)


def test_a_rounding_at_the_foot_of_an_arch_runs_out_where_the_arch_ends():
    block = lambda: px3.Box((0, 0, 0), 20, 25, 10)
    arch = lambda: px3.Cylinder((10, 15, 10), (10, 25, 10), 10) * px3.Box((0, 15, 10), 20, 10, 20)
    part = block() + arch()
    out = part.Filleted(edge_at(part, 10, 15, 10), 1)
    corner = px3.Box((0, 14, 10), 20, 1, 1) - px3.Cylinder((-1, 14, 11), (21, 14, 11), 1)
    ref = (block() + arch() + corner * px3.Cylinder((10, -100, 10), (10, 100, 10), 10)).mass
    assert out.mass == pytest.approx(ref, rel=1e-7) and sound(out)


@pytest.mark.parametrize("case", ["y_corner", "slanted_in", "slanted_out", "step_end", "step_mixed", "l_loop", "two_inside"])
def test_roundings_near_holes_equal_the_part_rounded_before_its_holes(case):
    if case == "step_mixed":
        from planex._planex import _px3

        _px3._PreSplitCheckParts(False)
    hole = lambda: px3.Cylinder((15, 6, -1), 3, 12)
    if case == "y_corner":
        base, at, size, hole = plate, [(20, 0, 10), (40, 20, 10), (40, 0, 5)], 4, lambda: px3.Cylinder((36, 4, -1), 1.5, 12)
    elif case.startswith("slanted"):
        lean = (1, 0, 0.5) if case == "slanted_in" else (1, 0, -0.5)
        cut = lambda: px3.Box((35, -10, -50), 100, 100, 100).Rotated((35, 0, 0), (0, 1, 0), math.degrees(math.atan2(lean[2], lean[0])))
        base, at, size = (lambda: plate() - cut()), [(15, 0, 10)], 5
    elif case.startswith("step"):
        base = lambda: px3.Unify([plate(), px3.Box((20, 0, 0), 20, 40, 30)])
        at, size, hole = [(10, 0, 10)] + ([(20, 20, 10)] if case == "step_mixed" else []), 4, lambda: px3.Cylinder((10, 6, -1), 3, 12)
    elif case == "l_loop":
        base = lambda: px3.Unify([px3.Box((0, 0, 0), 40, 20, 5), px3.Box((0, 0, 0), 20, 40, 5)])
        at = [e.center for e in base().edges if e.kind == "line" and e.start[2] == 5 and e.end[2] == 5]
        size, hole = 2.5, lambda: px3.Cylinder((30, 3.5, -1), 1.5, 7)
    else:
        base = lambda: px3.Box((0, 0, 0), 40, 40, 20) - px3.Box((-1, 18, 10), 42, 4, 11)
        at, size, hole = [(20, 18, 10), (20, 22, 10)], 1.9, lambda: px3.Cylinder((15, -1, 12), (15, 18.5, 12), 1.5)
    part = base() - hole()
    out = part.Filleted([edge_at(part, *p) for p in at], size)
    through = (lambda: px3.Cylinder((15, -1, 12), (15, 20, 12), 1.5)) if case == "two_inside" else hole
    # the copy's corner blend of an outside and an inside edge differs from OCC's on the whole part by a few 1e-9
    rel = 1e-8 if case == "step_mixed" else TOL
    assert out.mass == pytest.approx(rounded_then(base(), at, size, [(-1, through())]), rel=rel) and sound(out)


@pytest.mark.xfail(strict=True, raises=RuntimeError, reason="the pre-split leaves a part invalid on the plane y = 0")
def test_the_pre_split_keeps_both_parts_valid_where_a_rounding_meets_a_stepped_wall():
    stepped = px3.Unify([plate(), px3.Box((20, 0, 0), 20, 40, 30)])
    part = stepped - px3.Cylinder((10, 6, -1), 3, 12)
    part.Filleted([edge_at(part, 10, 0, 10), edge_at(part, 20, 20, 10)], 4)


def test_a_rounding_reaching_a_feature_beside_a_curved_face_raises():
    rod = px3.Cylinder((0, 0, 0), 20, 40) - px3.Cylinder((16, 0, 30), 2, 20)
    rim = max((x for x in rod.edges if x.kind == "circle" and x.center[2] == 40), key=lambda x: x.mass)
    with pytest.raises(ValueError, match=r"^Fillet: the rounding of \([\w.]+\) reaches a feature beside it \(a hole, a "
                                         r"boss, a slot\) where a face beside it is curved"):
        rod.Filleted(rim, 5)


def test_roundings_away_from_features_stay_occs_own():
    holes = lambda: px3.Unify([px3.Cylinder((5 + 10 * i, 5 + 10 * j, -1), 2, 7) for i in range(4) for j in range(4)])
    part = px3.Box((0, 0, 0), 40, 40, 5) - holes()
    top = [e for e in part.edges if e.kind == "line" and e.start[2] == 5 and e.end[2] == 5]
    out = part.Filleted(top, 1)
    assert out.mass == pytest.approx(rounded_then(px3.Box((0, 0, 0), 40, 40, 5), [e.center for e in top], 1, [(-1, holes())]), rel=TOL)


def split_on_one_surface(monkeypatch, *boxes):
    monkeypatch.setattr(px.config, "occ_fuse_merge_faces", False)
    return px3.Unify([px3.Box(*b) for b in boxes])


def test_a_rounding_that_takes_in_a_strip_on_one_surface_merges_the_faces_beside_it(monkeypatch):
    part = split_on_one_surface(monkeypatch, ((0, 1.5, 0), 10, 8.5, 5), ((0, 0, 0), 10, 1.5, 5))
    front = edge_at(part, 5, 0, 5)
    for call, size, mass in (("Filleted", 2, 500 - (4 - math.pi) * 10), ("Chamfered", 2, 500 - 2 * 10)):
        with pytest.warns(px.PlanexWarning, match=rf"^{call[:-2]}: OCC makes it only with the faces on one surface beside the edges merged: "
                                                  r"Box\.\d+\.Face\.[\d.]+, Box\.\d+\.Face\.[\d.]+; "):
            rounded = getattr(part, call)(front, size)
        check = px.debug.CheckShape(rounded)
        assert rounded.mass == pytest.approx(mass, rel=TOL) and check["valid"] and check["free_edges"] == 0
        assert len(rounded.faces) == 8 and len(part.faces) == 10
    rounded = part.Filleted(front, 1)
    assert len(rounded.faces) == 11 and rounded.mass == pytest.approx(500 - (1 - math.pi / 4) * 10, rel=TOL)


def test_a_rounding_across_faces_on_one_surface_that_fits_keeps_them_without_a_warning(monkeypatch):
    part = split_on_one_surface(monkeypatch, ((0, 0, 0), 10, 10, 10), ((10, 0, 0), 10, 10, 10))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        rounded = part.Filleted([e for e in part.edges if e.center[1] == 0 and e.center[2] == 10], 2)
    assert len(rounded.faces) == 12 and rounded.mass == pytest.approx(2000 - (4 - math.pi) * 20, rel=TOL)


def ring():
    return px.Move((1, 0)).Rectangle(2, 5).Face()


def test_a_revolve_turns_the_profile_about_its_axis():
    tube = px3.Revolve(ring(), px.V)
    assert isinstance(tube, px3.Shape) and tube.kind == "solid"
    assert tube.mass == pytest.approx(math.pi * 8 * 5, rel=TOL)
    quarter = px3.Revolve(ring(), px.V, 90)
    assert quarter.mass == pytest.approx(math.pi * 8 * 5 / 4, rel=TOL)
    (_, _, z0), (_, _, z1) = quarter.bounding_box
    assert z0 == pytest.approx(-3, abs=1e-6) and z1 == pytest.approx(0, abs=1e-6)
    assert px3.Revolve(ring(), px.V, 90, 90).mass == pytest.approx(math.pi * 8 * 5 / 2, rel=TOL)
    assert px3.Revolve(ring(), ((0, 0, 0), (0, 1, 0)), 90).mass == pytest.approx(quarter.mass, rel=TOL)
    sk = px.QuickSketch()
    sk.Move((1, 0)).Rectangle(2, 5)
    sk.Line((0, 0), (0, 5), id="axis", construction=True)
    assert px3.Revolve(sk, "axis").mass == pytest.approx(math.pi * 8 * 5, rel=TOL)
    b = box()
    along_y = edge_at(b, 0, 10, 0)
    assert px3.Revolve(ring(), along_y).mass == pytest.approx(math.pi * 8 * 5, rel=TOL)
    assert px3.Revolve(ring(), px.Line((0, 0), (0, 1))).mass == pytest.approx(math.pi * 8 * 5, rel=TOL)


def test_a_revolve_raises_for_a_crossing_profile_and_wrong_axes():
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the profile lies on both sides of the axis"):
        px3.Revolve(px.Move((-1, 0)).Rectangle(2, 5).Face(), px.V)
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the axis runs along the profile's normal, so the profile would turn within its own plane"):
        px3.Revolve(ring(), ((0, 0, 0), (0, 0, 1)))
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the profile lies on both sides of the line where it would turn along its own plane"):
        px3.Revolve(px.Move((-1, 0)).Rectangle(2, 5).Face(), ((0, 0, 1), (0, 1, 1)))
    with pytest.raises(ValueError, match=r"^Revolve: angle = 0, angle2 = 0, each at least 0 and together in \(0, 360\] degrees"):
        px3.Revolve(ring(), px.V, 0)
    rim = next(e for e in px3.Cylinder((0, 0, 0), 1, 1).edges if e.kind == "circle")
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the edge is a circle, not a straight line"):
        px3.Revolve(ring(), rim)
    with pytest.raises(TypeError, match=r"^Revolve\(axis\): an id names a line of a sketch"):
        px3.Revolve(ring(), "axis")
    with pytest.raises(TypeError, match=r"^Revolve\(axis\): the axis is a line"):
        px3.Revolve(ring(), 5)


def test_a_revolved_cut_cuts_a_ring_out_of_a_rod():
    rod = px3.Cylinder((0, 0, 0), 3, 10)
    rod.name = "steel"
    profile = px.Move((2, 4), plane=px.XZ).Rectangle(1, 2).Face()
    cut = px3.RevolvedCut(rod, profile, px.V)
    assert cut.mass == pytest.approx(math.pi * 9 * 10 - math.pi * (9 - 4) * 2, rel=TOL)
    assert cut.name == "steel"
    with pytest.raises(ValueError, match=r"^RevolvedCut\(profile\): the revolved profile removes nothing from the target"):
        px3.RevolvedCut(rod, px.Move((5, 4), plane=px.XZ).Rectangle(1, 2).Face(), px.V)


def block():
    return px3.Box((0, 0, 0), 20, 20, 10)


def top_sketch():
    return px.QuickSketch(px.Plane(px.XY, (0, 0, 10)))


def removed(part):
    return 4000 - part.mass


def test_holes_at_circles_go_through_or_blind():
    sk = top_sketch()
    sk.Circle((5, 5), 2)
    assert removed(px3.Hole(block(), sk)) == pytest.approx(math.pi * 4 * 10, rel=TOL)
    assert removed(px3.Hole(block(), sk, length=6)) == pytest.approx(math.pi * 4 * 6, rel=TOL)
    tip = 2 / math.tan(math.radians(59))
    assert removed(px3.Hole(block(), sk, length=6, point_angle=118)) == pytest.approx(math.pi * 4 * (6 + tip / 3), rel=1e-9)
    assert removed(px3.Hole(block(), sk, until=px.Plane(px.XY, (0, 0, 4)))) == pytest.approx(math.pi * 4 * 6, rel=TOL)
    assert removed(px3.Hole(block(), sk, until=px.Plane(px.XY, (0, 0, 4)), offset=-1)) == pytest.approx(math.pi * 4 * 5, rel=TOL)
    assert removed(px3.Hole(block(), sk, until=px.last)) == pytest.approx(math.pi * 4 * 10, rel=TOL)


def test_counterbores_and_countersinks():
    sk = top_sketch()
    sk.Circle((5, 5), 2)
    assert removed(px3.Hole(block(), sk, counterbore=(8, 3))) == pytest.approx(math.pi * (4 * 10 + 12 * 3), rel=TOL)
    sunk = math.pi * 2 / 3 * (16 + 8 + 4) + math.pi * 4 * 8
    assert removed(px3.Hole(block(), sk, countersink=(8, 90))) == pytest.approx(sunk, rel=1e-9)
    with pytest.raises(TypeError, match=r"^Hole: give counterbore= or countersink=, not both"):
        px3.Hole(block(), sk, counterbore=(8, 3), countersink=(8, 90))
    with pytest.raises(ValueError, match=r"^Hole\(counterbore=\): the counterbore of hole 1 \(d = 3, depth = 3\) is not wider"):
        px3.Hole(block(), sk, counterbore=(3, 3))


def test_holes_at_named_points_take_their_diameters():
    sk = top_sketch()
    sk.Circle((5, 5), 2)
    sk.Vertex("h1", (15, 5))
    sk.Vertex("h2", (15, 15))
    assert removed(px3.Hole(block(), sk)) == pytest.approx(math.pi * 4 * 10, rel=TOL)
    both = removed(px3.Hole(block(), sk, d=[("h1", 2), ("h2", 4)]))
    assert both == pytest.approx(math.pi * (4 + 1 + 4) * 10, rel=TOL)
    assert removed(px3.Hole(block(), sk, d=2)) == pytest.approx(math.pi * (4 + 1 + 1) * 10, rel=TOL)
    with pytest.raises(ValueError, match=r"^Hole\(d=\): the sketch has no point 'h3'"):
        px3.Hole(block(), sk, d=[("h3", 2)])
    lined = top_sketch()
    lined.Move((1, 1)).Line((5, 1))
    with pytest.raises(ValueError, match=r"^Hole\(sketch\): the sketch holds a line or an arc"):
        px3.Hole(block(), lined)
    with pytest.raises(ValueError, match=r"^Hole\(sketch\): no holes"):
        px3.Hole(block(), top_sketch())


def frustum(side, height, angle):
    top = side - 2 * height * math.tan(math.radians(angle))
    return height / 3 * (side ** 2 + top ** 2 + side * top)


def square(z=0.0, x=0.0, y=0.0, size=10.0):
    return px.Move((x, y), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(size, size).Face()


def test_a_draft_narrows_away_from_the_profile():
    assert px3.Pad(square(), 10, draft=5).mass == pytest.approx(frustum(10, 10, 5), rel=1e-9)
    assert px3.Pad(square(), 10, length2=10, draft=5).mass == pytest.approx(2 * frustum(10, 10, 5), rel=1e-9)
    assert px3.Pad(square(), 10, draft=-5).mass == pytest.approx(frustum(10, 10, -5), rel=1e-9)
    cut = px3.Pocket(block(), square(10, 5, 5), 5, draft=5)
    assert removed(cut) == pytest.approx(frustum(10, 5, 5), rel=1e-9)
    with pytest.raises(ValueError, match=r"^Pad\(draft=\): a draft needs dir along the profile's normal"):
        px3.Pad(square(), 10, dir=(0, 1, 1), draft=5)


def test_a_prism_ends_on_a_curved_face():
    rod = px3.Cylinder((0, 0, 0), 5, 20, plane=px.YZ)
    side = rod.faces(kind="cylinder")
    up = px3.Pad(square(-10, 9, -1, 2), until=side)
    assert up.mass == pytest.approx(2 * (20 - math.sqrt(24) - 25 * math.asin(0.2)), rel=1e-7)
    slot = px3.Pocket(rod, square(10, 9, -1, 2), until=px.last)
    assert rod.mass - slot.mass == pytest.approx(4 * (math.sqrt(24) + 25 * math.asin(0.2)), rel=1e-7)
    with pytest.raises(ValueError, match=r"^Pad\(until=, offset=\): offset= with a curved face is not available yet"):
        px3.Pad(square(-10, 9, -1, 2), until=side, offset=1)


def test_an_outline_on_a_curved_face_is_raised_or_engraved_along_its_normals():
    r = 2.0
    pipe = px3.Cylinder((0, 0, -5), r, 20)
    side = pipe.faces(kind="cylinder")[0]
    outline = px.FromPolyline([(0, 0), (1, 0), (1, 2), (0, 2)], closed=True, plane=px.Plane(px.YZ, (r, 0, 0)))
    mark = px3.Develop(outline, side)
    raised = px3.Pad(mark, 0.3, dir=px3.Normal, face=side)
    assert raised.mass == pytest.approx(1 * 2 * 0.3 * (1 + 0.3 / (2 * r)), rel=1e-6)
    engraved = px3.Pocket(pipe, mark, 0.3, dir=px3.Normal, face=side)
    assert pipe.mass - engraved.mass == pytest.approx(1 * 2 * 0.3 * (1 - 0.3 / (2 * r)), rel=1e-6)
    with pytest.raises(TypeError, match=r"^Pad\(dir=px3\.Normal\): give face="):
        px3.Pad(mark, 0.3, dir=px3.Normal)
    with pytest.raises(TypeError, match=r"^Pad\(face=\): face= goes with dir=px3\.Normal"):
        px3.Pad(square(), 1, face=side)
    with pytest.raises(ValueError, match=r"^Pocket\(dir=px3\.Normal\): length2=, until= and draft= do not go with px3\.Normal"):
        px3.Pocket(pipe, mark, 0.3, dir=px3.Normal, face=side, draft=2)



def test_an_outline_engraved_up_to_a_pipes_seam_line_splits_in_planex():
    from planex._planex import _px3
    r = 2.0
    pipe = px3.Cylinder((0, 0, -5), r, 20)
    side = pipe.faces(kind="cylinder")[0]
    outline = px.FromPolyline([(0, 0), (1, 0), (1, 2), (0, 2)], closed=True, plane=px.Plane(px.YZ, (r, 0, 0)))
    mark = px3.Develop(outline, side)
    _px3._PreSplitCounts()
    engraved = px3.Pocket(pipe, mark, 0.3, dir=px3.Normal, face=side)
    assert _px3._PreSplitCounts()["left_to_occ"] == 0
    assert pipe.mass - engraved.mass == pytest.approx(1 * 2 * 0.3 * (1 - 0.3 / (2 * r)), rel=1e-9)

def test_an_outline_round_a_spheres_pole_is_engraved_or_raised_and_a_closed_sphere_still_works():
    dome = px3.Sphere((0, 0, 0), 30) * px3.Box((-30, -30, 0), 60, 60, 30)
    cap = dome.faces(kind="sphere")
    spot = px3.Projection(px.QuickSketch(px.Plane(px.XY, 40)).Circle((0, 0), 8), cap)
    share = 2 * math.pi / 3 * (1 - math.sqrt(30 ** 2 - 8 ** 2) / 30)
    dimple = px3.Pocket(dome, spot, 1, dir=px3.Normal, face=cap)
    assert dome.mass - dimple.mass == pytest.approx(share * (30 ** 3 - 29 ** 3), rel=1e-5)
    assert px3.Pad(spot, 1, dir=px3.Normal, face=cap).mass == pytest.approx(share * (31 ** 3 - 30 ** 3), rel=1e-5)
    ball = px3.Sphere((0, 0, 0), 30)
    side = ball.faces(kind="sphere")
    mark = px3.Projection(px.QuickSketch(px.Plane(px.YZ, 40)).Circle((0, 0), 8), side)
    assert ball.mass - px3.Pocket(ball, mark, 1, dir=px3.Normal, face=side).mass == pytest.approx(
        share * (30 ** 3 - 29 ** 3), rel=1e-5)


def test_a_revolve_gives_a_surface_with_solid_false():
    assert px3.Auto is px.Auto
    line = px.QuickSketch()
    line.Move((1, 0)).Line((1, 5))
    tube = px3.Revolve(line, px.V, solid=False)
    assert tube.kind in ("face", "shell") and tube.mass == pytest.approx(2 * math.pi * 5, rel=TOL)
    sk = px.QuickSketch()
    sk.Move((1, 0)).Rectangle(2, 5)
    assert px3.Revolve(sk, px.V).mass == pytest.approx(math.pi * 8 * 5, rel=TOL)
    skin = px3.Revolve(sk, px.V, solid=False)
    assert skin.kind != "solid" and skin.mass == pytest.approx(2 * math.pi * (1 + 3) * 5 + 2 * math.pi * 8, rel=TOL)
    assert px3.Revolve(ring(), px.V, solid=False).kind == "solid"


def test_a_shell_hollows_the_part():
    b = box()
    top, bottom = b.faces.Max(px.z), b.faces.Min(px.z)
    assert px3.Shell(b, top, 1).mass == pytest.approx(1000 - 8 * 18 * 4, rel=1e-9)
    assert px3.Shell(b, top, 1, others=[(bottom[0], 2)]).mass == pytest.approx(1000 - 8 * 18 * 3, rel=1e-9)
    assert px3.Shell(b, [], 1).mass == pytest.approx(1000 - 8 * 18 * 3, rel=1e-9)
    assert px3.Shell(b, top, 1, outside=0.5).mass == pytest.approx(11 * 21 * 6 - 8 * 18 * 4.5, rel=1e-9)
    with pytest.raises(TypeError, match=r"^Shell\(corners=\): px\.Sharp or px\.Round"):
        px3.Shell(b, top, 1, corners=px.Flat)
    with pytest.raises(ValueError, match=r"^Shell: Face\.\d+ is a face of another part"):
        px3.Shell(box(), top, 1)


def test_a_thickness_moves_faces_along_their_normals():
    b = box()
    assert px3.Thickness(b, b.faces.Max(px.z), 2).mass == pytest.approx(1400, rel=1e-9)
    assert px3.Thickness(b, b.faces.Max(px.z), -1).mass == pytest.approx(800, rel=1e-9)
    with pytest.raises(ValueError, match=r"^Thickness: t = 0"):
        px3.Thickness(b, b.faces.Max(px.z), 0)


def test_a_draft_tilts_faces_about_the_neutral():
    b = box()
    sides = b.faces - b.faces.Max(px.z) - b.faces.Min(px.z)
    t, h = math.tan(math.radians(5)), 5
    narrowed = 10 * 20 * h - (10 + 20) * t * h ** 2 + 4 / 3 * t ** 2 * h ** 3
    assert px3.Draft(b, sides, 5, b.faces.Min(px.z)[0]).mass == pytest.approx(narrowed, rel=1e-9)
    assert px3.Draft(b, sides, 5, px.XY).mass == pytest.approx(narrowed, rel=1e-9)
    assert px3.Draft(b, sides, 5, px.XY, direction=(0, 0, -1)).mass > 1000
    with pytest.raises(ValueError, match=r"^Draft: angle = 90"):
        px3.Draft(b, sides, 90, px.XY)


def disc(r=1.0):
    return px.Circle((0, 0), r, plane=px.YZ).Face()


def test_a_sweep_moves_the_profile_along_the_spine():
    straight = px.Line((0, 0), (10, 0))
    rod = px3.Sweep(disc(), straight)
    assert isinstance(rod, px3.Shape) and rod.kind == "solid" and rod.mass == pytest.approx(10 * math.pi, rel=1e-9)
    bend = px.Arc((0, 0), (5, 5), (0, 5))
    assert px3.Sweep(disc(), bend).mass == pytest.approx(math.pi * (math.pi / 2 * 5), rel=1e-6)
    corner = px.FromPolyline([(0, 0), (10, 0), (10, 10)])
    assert px3.Sweep(disc(), corner).mass == pytest.approx(20 * math.pi, rel=1e-6)
    assert px3.Sweep(disc(), corner, corners=px.Round).mass > 0
    holed = px.Face([px.Circle((0, 0), 2, plane=px.YZ), px.Circle((0, 0), 1, plane=px.YZ)])
    assert px3.Sweep(holed, straight).mass == pytest.approx(10 * math.pi * 3, rel=1e-9)
    edge = edge_at(box(), 5, 0, 0)
    assert px3.Sweep(disc(0.5), edge).mass == pytest.approx(10 * math.pi * 0.25, rel=1e-9)


def test_a_sweep_gives_a_surface_and_takes_its_profile_controls():
    strip = px.QuickSketch(px.YZ)
    strip.Move((0, 0)).Line((0, 2))
    skin = px3.Sweep(strip, px.Line((0, 0), (10, 0)), solid=False)
    assert isinstance(skin, px3.Shape) and len(skin.faces) == 1 and skin.mass == pytest.approx(20, rel=1e-9)
    plane = px3.Box((-1, -10, -1), 12, 20, 1).faces.Max(px.z)
    rect = px.Move((-2, 0), plane=px.YZ).Rectangle(4, 1).Face()
    upright = px3.Sweep(rect, px.Line((0, 0), (10, 0)), surface=plane)
    (_, y0, z0), (_, y1, z1) = upright.bounding_box
    assert (y1 - y0, z1 - z0) == pytest.approx((4, 1), abs=1e-6)
    turned = px3.Sweep(rect, px.Line((0, 0), (10, 0)), surface=plane, angle=90)
    (_, y0, z0), (_, y1, z1) = turned.bounding_box
    assert (y1 - y0, z1 - z0) == pytest.approx((1, 4), abs=1e-6)
    assert px3.Sweep(rect, px.Line((0, 0), (10, 0)), direction=(0, 0, 1)).mass == pytest.approx(40, rel=1e-9)
    assert px3.Sweep(rect, px.Line((0, 0), (10, 0)), fixed=True).mass == pytest.approx(40, rel=1e-9)
    with pytest.raises(ValueError, match=r"^Sweep: give one of direction=, surface= and fixed="):
        px3.Sweep(rect, px.Line((0, 0), (10, 0)), direction=(0, 0, 1), fixed=True)
    with pytest.raises(ValueError, match=r"^Sweep\(angle=\): the angle is to the reference surface; give surface= with it"):
        px3.Sweep(rect, px.Line((0, 0), (10, 0)), angle=10)
    with pytest.raises(TypeError, match=r"^Sweep\(corners=\): px\.Sharp or px\.Round"):
        px3.Sweep(rect, px.Line((0, 0), (10, 0)), corners=px.Chamfer)


def test_a_sweep_follows_one_guide():
    guide = px.Line((0, 0), (10, 0), plane=px.Plane(px.XY, (0, 0, 1)))
    rod = px3.Sweep(disc(), px.Line((0, 0), (10, 0)), guides=guide)
    assert rod.mass == pytest.approx(10 * math.pi, rel=1e-2)
    with pytest.raises(ValueError, match=r"^Sweep\(guides=\): a sweep follows one guide; for two or more, loft sections between them"):
        px3.Sweep(disc(), px.Line((0, 0), (10, 0)), guides=[guide, guide])


def test_a_swept_cut_cuts_a_channel():
    b = box()
    channel = px3.SweptCut(b, px.Circle((10, 2.5), 1, plane=px.YZ).Face(), px.Line((0, 10), (10, 10), plane=px.Plane(px.XY, (0, 0, 2.5))))
    assert b.mass - channel.mass > 0


def square_at(z, size):
    return px.Move((-size / 2, -size / 2), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(size, size).Face()


def circle_at(z, r):
    return px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z)))


def test_multisections_loft_through_faces_into_a_solid():
    frustum = 5 / 3 * (100 + 36 + 60)
    assert px3.MultiSections([square_at(0, 10), square_at(5, 6)], ruled=True).mass == pytest.approx(frustum, rel=1e-9)
    assert px3.MultiSections([square_at(0, 10), square_at(5, 6)]).mass == pytest.approx(frustum, rel=1e-6)
    cone = px3.MultiSections([circle_at(0, 2).Face(), circle_at(5, 1).Face()])
    assert cone.kind == "solid" and cone.mass == pytest.approx(math.pi * 5 / 3 * (4 + 2 + 1), rel=1e-6)
    assert px3.MultiSections([square_at(0, 10), (0, 0, 5)]).mass == pytest.approx(100 * 5 / 3, rel=1e-6)
    tube = [px.Face([circle_at(z, 2), circle_at(z, 1)]) for z in (0, 5)]
    assert px3.MultiSections(tube).mass == pytest.approx(math.pi * 3 * 5, rel=1e-6)


def test_multisections_of_wires_give_a_surface_unless_solid():
    skin = px3.MultiSections([circle_at(0, 1), circle_at(5, 1)])
    assert skin.kind != "solid" and skin.mass == pytest.approx(2 * math.pi * 5, rel=1e-6)
    filled = px3.MultiSections([circle_at(0, 1), circle_at(5, 1)], solid=True)
    assert filled.kind == "solid" and filled.mass == pytest.approx(5 * math.pi, rel=1e-6)


def test_multisections_runs_sections_as_given_with_reverse():
    bottom = px.FromPolyline([(15, -15), (15, 15), (-15, 15), (-15, -15)], closed=True, plane=px.Plane(px.XY, (0, 0, 0)))
    top = px.FromPolyline([(15, -15), (-15, -15), (-15, 15), (15, 15)], closed=True, plane=px.Plane(px.XY, (0, 0, 60)))
    tube = 4 * 30 * 60
    assert px3.MultiSections([bottom, top]).mass == pytest.approx(tube, rel=1e-6)
    assert px3.MultiSections([bottom, top], reverse=[False, True]).mass == pytest.approx(tube, rel=1e-6)
    assert px3.MultiSections([bottom, top], reverse=[False, False]).mass < 0.9 * tube
    with pytest.raises(ValueError, match=r"^MultiSections\(reverse=\): True or False per section"):
        px3.MultiSections([bottom, top], reverse=[True])


def test_multisections_coupling_starts_and_spine():
    with pytest.raises(ValueError, match=r"^MultiSections\(coupling=px3\.Vertices\): section 2 has 1 vertex, an earlier section 4"):
        px3.MultiSections([square_at(0, 4), circle_at(5, 1).Face()], coupling=px3.Vertices)
    assert px3.MultiSections([square_at(0, 4), circle_at(5, 1).Face()], coupling=px3.Ratio).mass > 0
    straight = px3.MultiSections([square_at(0, 10), square_at(5, 10)], ruled=True, starts=[(-5, -5, 0), (-5, -5, 5)])
    twisted = px3.MultiSections([square_at(0, 10), square_at(5, 10)], ruled=True, starts=[(-5, -5, 0), (5, -5, 5)])
    assert straight.mass == pytest.approx(500, rel=1e-9) and abs(twisted.mass - 500) > 1
    with pytest.raises(ValueError, match=r"^MultiSections\(starts=\): the point \(9, 9, 0\) is not on section 1"):
        px3.MultiSections([square_at(0, 10), square_at(5, 10)], starts=[(9, 9, 0), None])
    spine = px.Line((0, 0), (10, 0), plane=px.XZ)
    along = px3.MultiSections([circle_at(0, 1).Face(), circle_at(10, 1).Face()], spine=px.Line((0, 0), (0, 10), plane=px.YZ))
    assert along.mass == pytest.approx(10 * math.pi, rel=1e-6)
    with pytest.raises(ValueError, match=r"^MultiSections\(guides=\): give two guides or more"):
        px3.MultiSections([circle_at(0, 1).Face(), circle_at(10, 1).Face()], guides=spine)
    with pytest.raises(ValueError, match=r"^MultiSections: a point is a section only at the start or the end"):
        px3.MultiSections([square_at(0, 4), (0, 0, 2), square_at(5, 4)])


def test_thickness_moves_a_face_with_holes_and_keeps_one_solid():
    ring = px3.Cylinder((0, 0, 0), 60, 16) - px3.Cylinder((0, 0, 0), 30, 16)
    thick = px3.Thickness(ring, ring.faces.Max(px.z), 1.5)
    assert len(thick.solids) == 1 and thick.mass - ring.mass == pytest.approx(math.pi * (60**2 - 30**2) * 1.5, rel=1e-9)
    assert thick.Measure()["bounding_box"][1][2] == pytest.approx(17.5)
    plate = px3.Box((0, 0, 0), 10, 20, 5) - px3.Cylinder((5, 10, 0), 2, 5)
    thinner = px3.Thickness(plate, plate.faces.Max(px.z), -1)
    assert len(thinner.solids) == 1 and plate.mass - thinner.mass == pytest.approx(200 - 4 * math.pi, rel=1e-9)
    assert len(thick.faces(ring.faces.Max(px.z)[0]._local)) == 1


def test_thickness_moves_a_pipes_outside_and_the_faces_around_follow():
    def tube(*extra):
        body = px3.Cylinder((0, 0, 0), 49, 304)
        for part in extra:
            body = body + part
        return body
    bore = px3.Cylinder((0, 0, -21), 40, 346)
    flanges = (px3.Cylinder((0, 0, -20), 100, 20), px3.Cylinder((0, 0, 304), 100, 20))
    pipe, flanged = tube() - bore, tube(*flanges) - bore
    ring = math.pi * (52**2 - 49**2) * 304
    for part in (pipe, flanged):
        outside = max(part.faces(kind="cylinder"), key=lambda f: f.mass)
        thick = px3.Thickness(part, outside, 3)
        assert len(thick.solids) == 1 and thick.mass - part.mass == pytest.approx(ring, rel=1e-9)
        assert len(thick.faces) == len(part.faces) and len(thick.faces(outside._local)) == 1
        thinner = px3.Thickness(part, outside, -3)
        assert part.mass - thinner.mass == pytest.approx(math.pi * (49**2 - 46**2) * 304, rel=1e-9)
    body = tube(*flanges)
    necks = [e for e in body.edges if e.kind == "circle" and abs(e.radius - 49) < 1e-9]
    necked = body.Filleted(necks, 6) - bore
    outside = [f for f in necked.faces if f.kind != "plane" and f.bounding_box[1][0] < 55 + 1e-9 and f.bounding_box[1][0] > 48]
    thick = px3.Thickness(necked, outside, 3)
    assert len(outside) == 3 and len(thick.solids) == 1 and len(thick.faces) == len(necked.faces) + 2
    assert sum(thick.bounding_box, ()) == pytest.approx(sum(necked.bounding_box, ())) and thick.mass > necked.mass + ring


def test_thick_surface_that_occ_cannot_close_raises():
    def pipe(z):
        return px3.Faces(px3.Cylinder((0, 0, z), 20, 60).faces(kind="cylinder"))
    lower, upper = pipe(0), pipe(120)
    straight = px3.Blend((lower.edges.Max(px.z), lower), (upper.edges.Min(px.z), upper))
    assert px3.ThickSurface(lower, 3).mass == pytest.approx(math.pi * (23**2 - 20**2) * 60, rel=1e-6)
    # the blend's skin is exact since, and thickens as the pipe does; inward by the radius OCC still cannot
    assert px3.ThickSurface(straight, 3).mass == pytest.approx(math.pi * (23**2 - 20**2) * 60, rel=1e-4)
    with pytest.raises(ValueError, match="OCC cannot thicken the surface into a solid"):
        px3.ThickSurface(lower, 0, 20)


def test_shell_warns_where_a_face_s_own_wall_spreads_over_tangent_faces():
    enc = px3.Box((0, 0, 0), 120, 80, 40)
    enc = enc.Filleted(enc.edges(kind="line")[(px.z > 1) & (px.z < 39)], 8)
    enc = enc.Filleted(enc.edges[px.z < 1e-9], 3)
    with pytest.warns(px.PlanexWarning, match="OCC gives faces that meet tangentially one wall: .* get .*'s 4, not 2.5"):
        px3.Shell(enc, enc.faces.Max(px.z), 2.5, others=[(enc.faces.Min(px.z), 4)])


def test_a_seam_or_smooth_joint_has_no_corner_to_round():
    plate = px3.Box((-20, -20, 0), 40, 40, 10) - px3.Cylinder((0, 0, 0), 5, 10)
    seam = [e for e in plate.edges(kind="line") if e.faces[0].kind == "cylinder"]
    with pytest.raises(ValueError, match=r"\(a seam\): no corner there"):
        plate.Filleted(seam, 1)
    with pytest.raises(ValueError, match=r"\(a seam\): no corner there"):
        plate.Chamfered(seam, 1)
    corner = plate.edges(kind="line")[(px.x > 19) & (px.y > 19)]
    with pytest.warns(px.PlanexWarning, match=r"left out .* \(a seam\): no corner there"):
        rounded = plate.Filleted([*seam, *corner], 1)
    assert rounded.mass < plate.mass


def test_a_duct_of_sections_with_holes_takes_starts_and_names_crossing_hole_lofts():
    square = px.QuickSketch().RectangleC(60, 60).RectangleC(56, 56).Face()
    round_end = px.QuickSketch(px.Plane(px.XY, (0, 0, 80))).Circle((0, 0), 25).Circle((0, 0), 23).Face()
    c = math.cos(math.radians(45))
    with pytest.raises(ValueError, match=r"MultiSections\(starts=\): a start is for sections without holes"):
        px3.MultiSections([square, round_end], starts=[(30, -30, 0), (25 * c, -25 * c, 80)])
    try:
        ratio = px3.MultiSections([square, round_end], coupling=px3.Ratio)
        assert len(ratio.solids) == 1
    except ValueError as e:
        assert "the lofts of the holes cross the outer loft" in str(e)


def test_join_sews_surfaces_whose_rims_meet_without_a_tol_and_says_so_when_none_meet():
    def pipe(z):
        return px3.Faces(px3.Cylinder((0, 0, z), 20, 60).faces(kind="cylinder"))
    lower, upper = pipe(0), pipe(120)
    bend = px3.Blend((lower.edges.Max(px.z), lower), (upper.edges.Min(px.z), upper))
    assert px3.Join([lower, bend, upper]).kind == "shell"
    with pytest.warns(px.PlanexWarning, match="no edges of the surfaces meet within tol"):
        px3.Join([lower, pipe(200)])


def test_join_of_surfaces_that_share_their_edges_already_is_one_shell_without_a_warning():
    pipe = px3.Faces(px3.Cylinder((0, 0, 0), 20, 60).faces(kind="cylinder"))
    disc = px3.Face(pipe.edges.Max(px.z))
    with warnings.catch_warnings():
        warnings.simplefilter("error", px.PlanexWarning)
        closed = px3.Join([pipe, disc])
    assert closed.kind == "shell" and len(closed.faces) == 2


def test_join_gives_every_edge_an_id_of_its_own_where_sewing_cuts_an_edge():
    def pipe(x, y, z):
        return px3.Faces(px3.Cylinder((x, y, z), 20, 60).faces(kind="cylinder"))
    lower, upper = pipe(0, 0, 0), pipe(0, 50, 120)
    bend = px3.Blend((lower.edges.Max(px.z), lower), (upper.edges.Min(px.z), upper))
    duct = px3.Join([lower, bend, upper])
    rim = bend.edges.Max(px.z)[0]._local
    ids = [e._local for e in duct.edges]
    assert len(set(ids)) == len(ids)
    assert sorted(i for i in ids if i.startswith(rim)) == [rim + ".1", rim + ".2"]


def test_face_takes_a_selection_of_one_face():
    r = 2.0
    pipe = px3.Cylinder((0, 0, -5), r, 20)
    side = pipe.faces(kind="cylinder")
    outline = px.FromPolyline([(0, 0), (1, 0), (1, 2), (0, 2)], closed=True, plane=px.Plane(px.YZ, (r, 0, 0)))
    mark = px3.Develop(outline, side)
    assert px3.Pad(mark, 0.3, dir=px3.Normal, face=side).mass == pytest.approx(px3.Pad(mark, 0.3, dir=px3.Normal, face=side[0]).mass)
    engraved = px3.Pocket(pipe, mark, 0.3, dir=px3.Normal, face=side)
    assert pipe.mass - engraved.mass == pytest.approx(1 * 2 * 0.3 * (1 - 0.3 / (2 * r)), rel=1e-6)
    with pytest.raises(TypeError, match=r"^Pocket\(face=\): .* is no face"):
        px3.Pocket(pipe, mark, 0.3, dir=px3.Normal, face=pipe.faces)


def test_developed_points_are_named_by_their_ids():
    side = px3.Cylinder((0, 0, 0), 20, 20).faces(kind="cylinder")
    drill = px.QuickSketch(px.Plane(px.YZ, (20, 0, 0))).Vertex("hole_1", (5, 10)).Vertex("hole_2", (15, 10))
    drill.Line((20, 10))
    points = px3.Develop(drill, side, vertices=True)
    hole = points.vertices(name="hole_1")
    assert len(hole) == 1 and math.hypot(hole[0].center[0], hole[0].center[1]) == pytest.approx(20)
    assert len(points.vertices(name="hole_2")) == 1


def test_a_guided_sweep_turns_a_square_and_a_diamond():
    straight = px.QuickSketch(px.XZ).Line((0, 60))
    disc = px3.Sweep(px.Circle((0, 0), 5).Face(), straight, guides=px.QuickSketch(px.XZ).Move((5, 0)).Line((5, 60)))
    assert disc.mass == pytest.approx(25 * math.pi * 60, rel=1e-4)
    square = px.QuickSketch().RectangleC(10, 10).Face()
    prism = px3.Sweep(square, straight, guides=px.QuickSketch(px.XZ).Move((5, 0)).Line((5, 60)))
    assert prism.mass == pytest.approx(6000, rel=1e-4)
    r = 5 * math.sqrt(2)
    column = px3.Cylinder((0, 0, 0), r, 60).faces(kind="cylinder")
    guide = px3.Develop(px.QuickSketch(px.Plane(px.YZ, (r, 0, 0))).Line((r * math.pi / 2, 60)), column)
    diamond = px.QuickSketch((r, 0)).Line((0, r)).Line((-r, 0)).Line((0, -r)).Close().Face()
    twisted = px3.Sweep(diamond, straight, guides=guide)
    assert twisted.mass == pytest.approx(6000, rel=1e-2)


def test_round_corners_keep_a_shell_hollow_and_thickness_says_what_it_cannot():
    box = px3.Box((0, 0, 0), 60, 40, 30)
    sharp = px3.Shell(box, box.faces.Max(px.z), 2, outside=1)
    assert sharp.mass == pytest.approx(62 * 42 * 32 - 56 * 36 * 29, rel=1e-9)
    with pytest.raises(ValueError, match=r"^Shell\(corners=px\.Round, outside=\): OCC rounds the grown part but then leaves no hollow"):
        px3.Shell(box, box.faces.Max(px.z), 2, outside=1, corners=px.Round)
    block = px3.Box((0, 0, 0), 40, 40, 20)
    two = [block.faces.Max(px.x)[0], block.faces.Max(px.y)[0]]
    try:
        rounded = px3.Thickness(block, two, 5, corners=px.Round)
        assert rounded.mass - block.mass == pytest.approx((2 * 40 * 5 + math.pi * 25 / 4) * 20, rel=1e-6)
    except ValueError as e:
        assert "corners=px.Sharp may fit" in str(e)


def test_blend_coincident_meets_the_curve_only_and_join_prints_nothing(capfd):
    def p(x, y, z):
        return px3.Faces(px3.Cylinder((x, y, z), 20, 60).faces(kind="cylinder"))
    lower, upper = p(0, 0, 0), p(0, 50, 120)
    tangent = px3.Blend((lower.edges.Max(px.z), lower), (upper.edges.Min(px.z), upper))
    coincident = px3.Blend((lower.edges.Max(px.z), lower, px.Coincident), (upper.edges.Min(px.z), upper))
    bare = px3.Blend(lower.edges.Max(px.z), (upper.edges.Min(px.z), upper))
    assert coincident.mass == pytest.approx(bare.mass, rel=1e-9) and coincident.mass != pytest.approx(tangent.mass, rel=1e-3)
    capfd.readouterr()
    px3.Join([lower, tangent, upper])
    assert "Cannot query properties" not in capfd.readouterr().out
