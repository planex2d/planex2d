# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's part and views on planex's own kernel (the move's M2): parts built through the own solids' hooks, each against
the same part through px3occ (ids, names, kinds, counts, mass and center), and test_px3.py's view and selection checks.
OCC's degenerated edges (a sphere's poles) have no own entity; for now a cone face's radius is at its first circle, as px3occ's at the base."""
import math
import re
import subprocess
import sys
import warnings

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3occ

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
REL = 1e-9
# OCC's boxes grow by its edges' and vertices' tolerance (Precision::Confusion), compared within twice it for rounding
OCC_GAP = 1e-7


def own(shape, scope):
    return OWN._Part(shape, scope)


def box():
    return own(M._BoxSolid(O, Z, X, 10, 20, 5), "Box.1")


def holed():
    profile = (px.Move((0, 0)).Rectangle(40, 40).Face() - px.Face([px.Circle((20, 20), 6)])).faces[0].Copy()
    return own(M._ExtrudedSolid(profile, O, Z, X, 10), "Pad.1"), px3occ.Pad(profile, 10)


def torus():
    profile = px.Face([px.Circle((5, 0), 1)])
    return own(M._RevolvedSolid(profile, O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0), "Torus.1")


PAIRS = {
    "box": lambda: (box(), px3occ.Box(O, 10, 20, 5)),
    "cylinder": lambda: (own(M._CylinderSolid(O, Z, X, 1, 2), "Cylinder.1"), px3occ.Cylinder(O, 1, 2)),
    "cone": lambda: (own(M._ConeSolid(O, Z, X, 3, 1, 5), "Cone.1"), px3occ.Cone(O, 3, 1, 5)),
    "sphere": lambda: (own(M._SphereSolid(O, Z, X, 3), "Sphere.1"), px3occ.Sphere(O, 3)),
    "torus": lambda: (torus(), px3occ.Torus(O, 5, 1)),
}


def flat(x):
    return [y for z in x for y in flat(z)] if isinstance(x, (tuple, list)) else [x]


def close(a, b, scale):
    return flat(a) == pytest.approx(flat(b), rel=REL, abs=REL * scale)


def ordered(values):
    return sorted(values, key=lambda v: tuple(round(c, 6) for c in flat(v)))


def local(view):
    return view._local.split(".", 2)[2]


def same(ours, theirs, by_place=True):
    """ours reads as px3occ's part: mass, center, boxes, kinds, ids, counts; elements by place, else (a part whose calls
    number apart, a fillet's faces) as sets"""
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    assert flat(ours.bounding_box) == pytest.approx(flat(theirs.bounding_box), abs=2 * OCC_GAP + REL * scale)
    assert close(ours.mass, theirs.mass, scale**3) and close(ours.center, theirs.center, scale)
    assert (ours.kind, len(ours.solids)) == (theirs.kind, len(theirs.solids))
    edges = [e for e in theirs.edges if e.kind != "other"]
    assert (len(ours.faces), len(ours.edges), len(ours.vertices)) == (len(theirs.faces), len(edges), len(theirs.vertices))
    if by_place:
        assert [f.kind for f in ours.faces] == [f.kind for f in theirs.faces]
        assert [local(f) for f in ours.faces] == [local(f) for f in theirs.faces]
        for a, b in zip(ours.faces, theirs.faces):
            assert close(a.mass, b.mass, scale**2) and close(a.center, b.center, scale)
        assert [f.name for f in ours.faces] == [f.name for f in theirs.faces]
    else:
        assert sorted(f.kind for f in ours.faces) == sorted(f.kind for f in theirs.faces)
        assert close(ordered((f.mass, f.center) for f in ours.faces), ordered((f.mass, f.center) for f in theirs.faces), scale)
    assert sorted(e.kind for e in ours.edges) == sorted(e.kind for e in edges)
    assert close(ordered((e.mass, e.center) for e in ours.edges), ordered((e.mass, e.center) for e in edges), scale)
    assert close(ordered(v.p for v in ours.vertices), ordered(v.p for v in theirs.vertices), scale)
    assert close(ours.solids[0].mass, ours.mass, scale**3)
    assert ours.name == theirs.name


@pytest.mark.parametrize("name", sorted(PAIRS))
def test_the_own_part_reads_as_px3occ_reads_the_same_part(name):
    same(*PAIRS[name]())


@pytest.mark.parametrize("name", sorted(PAIRS))
def test_the_own_measures_are_px3occ_s(name):
    ours, theirs = PAIRS[name]()
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    for a, b in [(ours, theirs), *zip(ours.faces, theirs.faces)]:
        ma, mb = a.Measure(), b.Measure()
        assert ma["type"] == mb["type"]
        for key, power in (("volume", 3), ("area", 2), ("length", 1)):
            if key in mb:
                assert close(ma[key], mb[key], scale**power), key
        assert close(ma["center"], mb["center"], scale)
        assert close(ma["inertia"], mb["inertia"], scale**5)
        assert flat(ma["bounding_box"]) == pytest.approx(flat(mb["bounding_box"]), abs=2 * OCC_GAP)
        for key in ("normal", "radius", "radius2", "half_angle"):
            assert (key in ma) == (key in mb), key
            if key in mb:
                assert close(ma[key], mb[key], scale), key
        if "axis" in mb:
            assert close(abs(sum(p * q for p, q in zip(ma["axis"][1], mb["axis"][1]))), 1.0, 1.0)


def test_faces_edges_and_vertices_are_listed_once():
    b = box()
    assert (len(b.faces), len(b.edges), len(b.vertices)) == (6, 12, 8)
    assert [f.id for f in b.faces] == ["%s.Box.1.Face.%d" % (b.id, k) for k in range(1, 7)]
    assert {f.kind for f in b.faces} == {"plane"} and {e.kind for e in b.edges} == {"line"}
    c = PAIRS["cylinder"]()[0]
    assert sorted(f.kind for f in c.faces) == ["cylinder", "plane", "plane"]
    assert {e.kind for e in c.edges} == {"circle", "line"}
    assert sum(f.mass for f in b.faces) == pytest.approx(2 * (200 + 50 + 100), rel=1e-12)


def test_a_name_set_on_a_view_is_the_parts_and_reaches_netgen():
    ours, theirs = PAIRS["box"]()
    for b in (ours, theirs):
        b.faces.Max(px.z).name = "top"
        b.name = "steel"
    assert [f.name for f in ours.faces if f.name] == ["top"] and ours.name == "steel"
    netgen, reference = ours.ToOCCShape(), theirs.ToOCCShape()
    assert [f.name for f in netgen.faces] == [f.name for f in reference.faces]
    assert netgen.solids[0].name == "steel"
    assert ours.faces(name="top")[0].center == pytest.approx((5, 10, 5), abs=1e-12)
    assert ours.faces(name="top")[0].ToOCCFace().name == "top"


def test_an_id_set_on_a_view_is_checked_and_copies_keep_their_own_names():
    b = box()
    b.faces.Max(px.z)[0].id = "lid"
    assert b.faces.Max(px.z)[0].id == b.id + ".lid" and len(b("lid")) == 1
    with pytest.raises(ValueError, match="taken"):
        b.faces.Min(px.z)[0].id = "lid"
    c = b.Copy()
    c.faces.Min(px.z).name = "floor"
    assert [f.name for f in b.faces if f.name] == [] and c.id != b.id


def test_views_have_a_bounding_box():
    b = box()
    assert b.faces.Max(px.z)[0].bounding_box == ((0, 0, 5), (10, 20, 5))
    assert b.solids[0].bounding_box == b.bounding_box
    for e in b.edges:
        assert e.bounding_box == (tuple(map(min, e.start, e.end)), tuple(map(max, e.start, e.end)))


def test_px3_elements_read_their_radius_and_select_by_their_measures():
    part, _ = holed()
    assert len(part.edges[px.radius == 6]) == 2 and all(e.radius == pytest.approx(6, rel=1e-12) for e in part.edges[px.radius == 6])
    with pytest.raises(ValueError, match="radius: a line edge has no radius; arcs and circles have one"):
        part.edges(kind="line")[0].radius
    bore = part.faces[px.radius == 6]
    assert len(bore) == 1 and bore[0].kind == "cylinder"
    assert part.edges.Max(px.length)[0].mass == pytest.approx(40, rel=1e-12)
    assert part.faces.Max(px.area)[0].mass == pytest.approx(40 * 40 - math.pi * 36, rel=1e-9)
    assert part.solids.Max(px.volume)[0].mass == pytest.approx(part.mass, rel=1e-12)
    assert len(part.edges[px.angle == 360]) == 2 and len(part.faces[px.volume > 0]) == 0
    assert len(PAIRS["sphere"]()[0].faces[px.radius == 3]) == 1
    side = PAIRS["cone"]()[0].faces[px.half_angle > 0]
    assert len(side) == 1 and px.half_angle.of(side[0]) == pytest.approx(math.degrees(math.atan(2 / 5)), rel=1e-9)
    with pytest.raises(AttributeError, match=r"its size \(length, area or volume\) is \.mass"):
        part.volume


def test_px3_faces_and_edges_select_by_how_they_point():
    part, reference = holed()
    up = part.faces[px.normal == px.Z]
    assert len(up) == 1 and up[0].center[2] == pytest.approx(10, abs=1e-9)
    assert len(part.faces[px.normal == (0, 0, -1)]) == 1 and len(part.faces[px.normal != px.Z]) == 5
    assert len(part.edges[px.direction == px.X]) == len(reference.edges[px.direction == px.X])
    assert len(part.edges[px.direction == (-1, 0, 0)]) == len(reference.edges[px.direction == (-1, 0, 0)])
    assert len(part.faces[px.axis == px.Z]) == 1 and len(part.edges[px.axis == px.Z]) == 2
    assert px.normal.of(up[0]) == pytest.approx((0, 0, 1), abs=1e-12)
    with pytest.raises(ValueError, match="normal: the cylinder"):
        px.normal.of(part.faces[px.axis == px.Z][0])


def test_propagation_runs_across_the_faces_and_along_a_tangent_loop():
    b = box()
    assert len(b.faces(b.faces.Max(px.z), propagate=px.Coincident)) == 6
    assert len(b.edges(b.edges[0], propagate=px.Coincident)) == 1
    assert len(b.faces(b.faces.Max(px.z), propagate=px.Tangent)) == 1
    sk = px.QuickSketch().Move((0, 0)).Line((4, 0)).Arc(1, 180).Line((0, 2)).Arc(1, 180)
    slot = own(M._ExtrudedSolid(sk.Face(), O, Z, X, 1), "Pad.1")
    top = slot.faces.Max(px.z)[0]
    assert len(slot.edges(top.edges(kind="line")[0], propagate=px.Tangent)) == 4
    sides = slot.faces - slot.faces.Max(px.z) - slot.faces.Min(px.z)
    assert len(slot.faces(sides[0], propagate=px.Tangent)) == 4
    assert len(slot.faces(top, propagate=px.Curvature)) == 1
    assert len(slot.faces(sides[0], propagate=px.Curvature)) == 1


def test_the_difference_of_selections():
    b = box()
    top = b.faces.Max(px.z)
    assert len(b.faces - top) == 5 and top[0] not in list(b.faces - top)


def test_what_is_not_own_yet_raises():
    b = box()
    with pytest.raises(NotImplementedError, match="Measure"):
        b.Measure(to=(0, 0, 0))
    with pytest.raises(NotImplementedError):
        b.edges[0]._reference
    with pytest.raises(NotImplementedError):
        own(M._CylinderSolid(O, Z, X, 1, 2), "Cylinder.1").faces[1]._reference
    theirs = px3occ.Box(O, 10, 20, 5)
    for a, t in zip(b.faces, theirs.faces):
        ra, rt = a._reference, t._reference
        assert ra["primitive"] == rt["primitive"] == "plane" and ra["direction"] == pytest.approx(rt["direction"], abs=1e-15)
        assert sum((p - q) * n for p, q, n in zip(ra["point"], rt["point"], rt["direction"])) == pytest.approx(0, abs=1e-12)
        assert px.Plane(a).origin == pytest.approx(px.Plane(t).origin, abs=1e-12)


def test_the_core_module_has_the_own_part_without_the_occ_module():
    code = ("import sys\nsys.modules['netgen'] = None\nimport planex\nfrom planex import _occ, _planex\n"
            "assert not _occ.loaded and not hasattr(_planex, '_OwnOcc')\n"
            "p = _planex._px3own._Part(_planex._Shape3d(), '')\n"
            "assert (p.kind, p.mass, p.bounding_box) == ('compound', 0.0, ((0, 0, 0), (0, 0, 0)))\n"
            "try:\n    p.ToOCCShape()\nexcept ImportError as e:\n    print('raised:', e)\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60)
    assert out.returncode == 0, out.stderr
    assert "raised: ToOCCShape needs planex's OCC integration" in out.stdout


def own_box(x0, y0, z0, x1, y1, z1):
    face = px.Move((0, 0)).Rectangle(x1 - x0, y1 - y0).Face()
    return M._SolidMoved(M._ExtrudedSolid(face, O, Z, X, z1 - z0), (x0, y0, z0))


def key(mass, point):
    """an element of netgen's lists, which its explorer gives once per use (a seam twice, a sphere's poles' degenerated
    edges): by its mass and its point to 9 digits"""
    return (round(mass, 9), *(round(c, 9) + 0.0 for c in point))


@pytest.mark.parametrize("name,a,b,inner", [
    ("a cylinder lying on a box", own_box(-2, -1.5, 0, 2, 1.5, 2), M._ExtrudedSolid(px.Face([px.Circle((0, 0), 1)]), (-3.0, 0.0, 3.0), X, (0.0, 1.0, 0.0), 6.0),
     (1, 0)),
    ("a ball on a plate", own_box(-2, -2, -1, 2, 2, 0), M._SphereSolid((0.0, 0.0, 1.0), X, (0.0, 1.0, 0.0), 1.0), (0, 2)),
])
def test_a_face_s_inner_edges_and_vertices_are_its_own_as_on_occ(name, a, b, inner):
    told = M._SolidBoolean(a, b, "g")
    assert not told["refused"], told["refused"]
    part = own(told["result"], "Glue.1")
    netgen = part.ToOCCShape()
    assert len(part.faces) == len(netgen.faces)
    edges = [{key(e.mass, (e.center.x, e.center.y, e.center.z)) for e in f.edges if round(e.mass, 9) > 0} for f in netgen.faces]
    vertices = [{key(0, (v.p.x, v.p.y, v.p.z)) for v in f.vertices} for f in netgen.faces]
    assert [{key(e.mass, e.center) for e in f.edges} for f in part.faces] == edges, name
    assert [{key(0, v.p) for v in f.vertices} for f in part.faces] == vertices, name
    inner_edges = sum(len(f.edges) for f in part.faces) - sum(len(f._outer_edges) for f in part.faces)
    inner_vertices = sum(len(f.vertices) for f in part.faces) - sum(len({v for e in f.edges for v in e.vertices}) for f in part.faces)
    assert (inner_edges, inner_vertices) == inner, name


def test_a_move_and_a_turn_read_as_px3occ_s_and_keep_the_views():
    for ours, theirs in (PAIRS["box"](), PAIRS["cone"](), PAIRS["torus"]()):
        ours.faces[0].name, theirs.faces[0].name = "first", "first"
        top = ours.faces[-1]
        before = top.center
        assert ours.Translate((1, 2, 3)) is ours
        theirs.Translate(1, 2, 3)
        assert top.center == pytest.approx(tuple(c + d for c, d in zip(before, (1, 2, 3))), abs=1e-12)
        same(ours, theirs)
        ours.Rotate((1, 0, 0), (1, 1, 0), 37)
        theirs.Rotate((1, 0, 0), (1, 1, 0), 37)
        same(ours, theirs)
        assert top.name is None or top.name == "first"


def test_the_copies_are_parts_of_their_own():
    b = box()
    b.faces.Max(px.z).name = "top"
    moved = b.Translated((0, 0, 5), id="lifted")
    assert moved.id == "lifted" and moved.faces(name="top")[0].center == pytest.approx((5, 10, 10), abs=1e-12)
    assert b.faces(name="top")[0].center == pytest.approx((5, 10, 5), abs=1e-12)
    turned = b.Rotated((0, 0, 0), (0, 0, 1), 90)
    assert turned.id != b.id and flat(turned.bounding_box) == pytest.approx([-20, 0, 0, 0, 10, 5], abs=1e-12)
    assert [f._local for f in turned.faces] == [f._local for f in b.faces]
    copy = b.Copy(id="twin")
    copy.faces(name="top").name = "lid"
    assert copy.id == "twin" and [f.name for f in b.faces if f.name] == ["top"]
    with pytest.raises(TypeError, match="Rotate: point, dir, angle"):
        b.Rotate((0, 0, 0), 90)
    with pytest.raises(ValueError, match="the direction is"):
        b.Rotate((0, 0, 0), (0, 0, 0), 90)


def filleted():
    """a box's top front edge rounded, through the own fillet's hook and px3occ"""
    shape = M._ExtrudedSolid(px.Move((0, 0)).Rectangle(10, 20).Face(), O, Z, X, 5)
    front = lambda part: [e for e in part.edges if e.kind == "line" and e.start[1] == e.end[1] == 0 and e.start[2] == e.end[2] == 5]
    edges = [e._index for e in front(own(shape, ""))]
    theirs = px3occ.Box(O, 10, 20, 5)
    return own(M._SolidFillet(shape, edges, 2.0), "Box.1"), theirs.Filleted(front(theirs), 2.0)


def sound(part):
    out = M._SolidOut(part._shape)
    assert out["problems"] == [] and all(v is not None and v > 0 for v in out["volumes"]), (out["problems"], out["volumes"])
    return out["volumes"]


MOVES = {"mirror": lambda p: p.Mirrored((3, 0, 0), (1, 0.5, 0.2)), "mirror in a plane": lambda p: p.Mirrored(px.Plane(origin=(0, 0, 1))),
         "scale": lambda p: p.Scaled((1, 2, 3), 1.7, scale_maxh=True)}


@pytest.mark.parametrize("move", sorted(MOVES))
@pytest.mark.parametrize("name", sorted(PAIRS) + ["fillet"])
def test_a_mirror_and_a_scale_read_as_px3occ_s(name, move):
    ours, theirs = filleted() if name == "fillet" else PAIRS[name]()
    for part in (ours, theirs):
        part.faces[0].name = "first"
        part.faces[0].maxh = 0.5
    volumes = sound(ours)
    moved, reference = MOVES[move](ours), MOVES[move](theirs)
    same(moved, reference, by_place=name != "fillet")
    factor = 1.7 if move == "scale" else 1.0
    assert sound(moved) == pytest.approx([v * factor**3 for v in volumes], rel=1e-12)
    assert moved.faces[0].maxh == pytest.approx(0.5 * factor, rel=1e-15) and moved.faces[0].name == "first"
    assert [f._local for f in moved.faces] == [f._local for f in ours.faces]


def test_a_mirrored_part_and_its_original_unite_right():
    b = box()
    mirrored = b.Mirrored((8, 0, 0), (1, 0, 0))
    assert flat(mirrored.bounding_box) == pytest.approx([6, 0, 0, 16, 20, 5], abs=1e-12)
    for op, volume in (("+", 16 * 20 * 5), ("*", 4 * 20 * 5), ("-", 6 * 20 * 5)):
        told = M._SolidBoolean(b._shape, mirrored._shape, op)
        assert not told["refused"], told["refused"]
        out = M._SolidOut(told["result"])
        assert out["problems"] == [] and sum(out["volumes"]) == pytest.approx(volume, rel=1e-12), (op, out)


def test_mirror_and_scale_take_px3_s_arguments():
    b = box()
    assert b.Mirror(px.Plane(origin=(0, 0, 0))) is b and b.Mirrored(b.faces.Max(px.x)[0], id="m").id == "m"
    with pytest.raises(TypeError, match="Mirror: a plane"):
        b.Mirror()
    with pytest.raises(ValueError, match="Mirror\\(normal\\): the direction is"):
        b.Mirror((0, 0, 0), (0, 0, 0))
    with pytest.raises(ValueError, match="Scale: factor = -2, a factor is positive and finite"):
        b.Scale((0, 0, 0), -2)
    c = PAIRS["cylinder"]()[0]
    with pytest.raises(ValueError, match="the face is not flat"):
        b.Mirror(c.faces(kind="cylinder")[0])


def rolled():
    """a half cylinder cut by a tilted plane, the tilted edge over its round side rounded: a rolling-ball face"""
    half = (px.Face([px.Circle((0, 0), 3)]) - px.Move((-4, -4)).Rectangle(8, 4).Face()).faces[0].Copy()
    block = M._SolidMoved(M._ExtrudedSolid(px.Move((0, 0)).Rectangle(20, 20).Face(), O, Z, X, 10), (-10, -10, 6))
    cut = M._SolidBoolean(M._ExtrudedSolid(half, O, Z, X, 10), M._SolidTurned(block, (0, 0, 6), (1, 0, 0), 20), "-")["result"]
    edges = [e._index for e in own(cut, "").edges if e.kind == "bspline"]
    return own(M._SolidFillet(cut, edges, 0.5), "Cut.1")


SEVEN = {"rolling ball": rolled, "flat B-spline": lambda: own(M._BSplineSolid("flat"), "B.1"),
         "rational B-spline": lambda: own(M._BSplineSolid("quarter"), "B.1")}


# the faces OCC's px3 has no counterpart of: each face's area and center moved as the part, the volume kept or scaled
@pytest.mark.parametrize("move", ["mirror", "scale"])
@pytest.mark.parametrize("name", sorted(SEVEN))
def test_rolling_ball_and_b_spline_faces_mirror_and_scale(name, move):
    part = SEVEN[name]()
    a, n = (3.0, 0.5, -1.0), (0.6, 0.0, 0.8)
    if move == "mirror":
        moved, factor = part.Mirrored(a, n), 1.0
        at = lambda c: tuple(ci - 2 * sum((cj - aj) * nj for cj, aj, nj in zip(c, a, n)) * ni for ci, ni in zip(c, n))
    else:
        moved, factor = part.Scaled(a, 1.7), 1.7
        at = lambda c: tuple(aj + (cj - aj) * factor for cj, aj in zip(c, a))
    scale = max(abs(c) for corner in part.bounding_box for c in corner)
    assert sound(moved) == pytest.approx([v * factor**3 for v in sound(part)], rel=REL)
    assert [f.kind for f in moved.faces] == [f.kind for f in part.faces]
    assert ("fillet" if name == "rolling ball" else "bspline") in {f.kind for f in part.faces}
    for f, g in zip(part.faces, moved.faces):
        assert g.mass == pytest.approx(f.mass * factor**2, rel=REL)
        if f.kind != "fillet":
            assert close(g.center, at(f.center), scale)
    assert close(ordered(v.p for v in moved.vertices), ordered(at(v.p) for v in part.vertices), scale)


def ring(degrees):
    profile = px.Move((2, 0)).Rectangle(1, 2).Face()
    return M._RevolvedSolid(profile, O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), degrees)


SLOT = px.QuickSketch().Move((0, 0)).Line((4, 0)).Arc(1, 180).Line((0, 2)).Arc(1, 180)
PRIMITIVES = {
    "box": lambda: M._BoxSolid(O, Z, X, 10, 20, 5),
    "cylinder": lambda: M._CylinderSolid(O, Z, X, 1, 2),
    "cone": lambda: M._ConeSolid(O, Z, X, 3, 1, 5),
    "pointed cone": lambda: M._ConeSolid(O, Z, X, 3, 0, 5),
    "sphere": lambda: M._SphereSolid(O, Z, X, 3),
    "torus": lambda: M._RevolvedSolid(px.Face([px.Circle((5, 0), 1)]), O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0),
    "pad with arcs": lambda: M._ExtrudedSolid(SLOT.Face(), O, Z, X, 1),
    "full revolve": lambda: ring(360.0),
    "partial revolve": lambda: ring(90.0),
    "partial revolve on the axis": lambda: M._RevolvedSolid(px.Move((0, 0)).Rectangle(2, 3).Face(), O, Z, X, (0.0, 0.0), (0.0, 1.0), 120.0),
    "full revolve with an arc": lambda: M._RevolvedSolid(RING, O, Z, X, (0.0, 0.0), (0.0, 1.0), 360.0),
    "partial revolve with an arc": lambda: M._RevolvedSolid(RING, O, Z, X, (0.0, 0.0), (0.0, 1.0), 150.0),
}


def first_appearance(keys):
    out = []
    for k in keys:
        if k not in out:
            out.append(k)
    return out


# item 11: the lists are netgen's first-appearance order of the exported shape, repeats (a seam's second use, a sphere's
# degenerated pole edges) dropped
@pytest.mark.parametrize("name", list(PRIMITIVES))
def test_the_own_lists_follow_netgen_s_first_appearance_order(name):
    part = own(PRIMITIVES[name](), "P.1")
    netgen = part.ToOCCShape()
    lists = {
        "faces": ([key(f.mass, f.center) for f in part.faces], [key(f.mass, (f.center.x, f.center.y, f.center.z)) for f in netgen.faces]),
        "edges": ([key(e.mass, e.center) for e in part.edges],
                  [key(e.mass, (e.center.x, e.center.y, e.center.z)) for e in netgen.edges if round(e.mass, 9) > 0]),
        "vertices": ([key(0, v.p) for v in part.vertices], [key(0, (v.p.x, v.p.y, v.p.z)) for v in netgen.vertices]),
    }
    wrong = []
    for kind, (ours, theirs) in lists.items():
        theirs = first_appearance(theirs)
        if ours != theirs:
            k = next((i for i, (a, b) in enumerate(zip(ours, theirs)) if a != b), min(len(ours), len(theirs)))
            wrong.append("%s (%d own, %d netgen): first difference at %d: own %s, netgen %s" % (
                kind, len(ours), len(theirs), k, ours[k] if k < len(ours) else None, theirs[k] if k < len(theirs) else None))
    assert not wrong, "; ".join(wrong)


RING = px.Wire([px.Line((1, 0), (2, 0)), px.Line((2, 0), (2, 1)), px.Arc((2, 1), (2, 3), (2, 2)), px.Line((2, 3), (1, 3)), px.Line((1, 3), (1, 0))]).Face()
AT = (1.0, 2.0, 3.0)
IN_PX3_ORDER = {
    "box": lambda: (M._BoxSolid(AT, Z, X, 4, 3, 2), px3occ.Box(AT, 4, 3, 2)),
    "cylinder": lambda: (M._CylinderSolid(AT, Z, X, 1.5, 2), px3occ.Cylinder(AT, 1.5, 2)),
    "cone": lambda: (M._ConeSolid(AT, Z, X, 2, 1, 3), px3occ.Cone(AT, 2, 1, 3)),
    "widening cone": lambda: (M._ConeSolid(AT, Z, X, 1, 2, 3), px3occ.Cone(AT, 1, 2, 3)),
    "pointed cone": lambda: (M._ConeSolid(AT, Z, X, 2, 0, 3), px3occ.Cone(AT, 2, 0, 3)),
    "cone pointed down": lambda: (M._ConeSolid(AT, Z, X, 0, 2, 3), px3occ.Cone(AT, 0, 2, 3)),
    "partial revolve": lambda: (M._RevolvedSolid(RING, O, Z, X, (0.0, 0.0), (0.0, 1.0), 90.0), px3occ.Revolve(RING, px.V, 90)),
    "partial revolve on the axis": lambda: (M._RevolvedSolid(px.Move((0, 0)).Rectangle(2, 3).Face(), O, Z, X, (0.0, 0.0), (0.0, 1.0), 120.0),
                                            px3occ.Revolve(px.Move((0, 0)).Rectangle(2, 3).Face(), px.V, 120)),
}


# today's px3 order by place: the box's wedge order, the cylinder's bottom, top, seam, the pointed cone's tip before its
# seam, the partial revolves' loops OCC's way
@pytest.mark.parametrize("name", list(IN_PX3_ORDER))
def test_the_own_primitives_list_faces_edges_and_vertices_in_px3_s_order(name):
    shape, theirs = IN_PX3_ORDER[name]()
    ours = own(shape, "P.1")
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    edges = [e for e in theirs.edges if round(e.mass, 9) > 0]
    assert close([(f.mass, f.center) for f in ours.faces], [(f.mass, f.center) for f in theirs.faces], scale)
    assert close([(e.mass, e.center) for e in ours.edges], [(e.mass, e.center) for e in edges], scale)
    assert close([v.p for v in ours.vertices], [v.p for v in theirs.vertices], scale)


# for now: at the face's first circle in the part's order, px3occ's at the cone's base
@pytest.mark.parametrize("radii", [(3, 1), (1, 3), (3, 0)])
def test_a_cone_face_measures_its_radius_and_axis_point_at_its_first_circle(radii):
    ours, theirs = own(M._ConeSolid(AT, Z, X, radii[0], radii[1], 5), "Cone.1"), px3occ.Cone(AT, radii[0], radii[1], 5)
    a, b = [p.faces(kind="cone")[0].Measure() for p in (ours, theirs)]
    assert a["radius"] == pytest.approx(b["radius"], rel=REL) == radii[0]
    assert close(a["axis"][0], b["axis"][0], 5) and close(a["axis"][0], AT, 5)
    assert close(abs(sum(p * q for p, q in zip(a["axis"][1], b["axis"][1]))), 1.0, 1.0)


def obox(corner, l, w, h, scope):
    return own(M._BoxSolid(tuple(float(c) for c in corner), Z, X, l, w, h), scope)


def ocyl(base, r, h, scope):
    return own(M._CylinderSolid(tuple(float(c) for c in base), Z, X, r, h), scope)


def plain(view):
    """the id within its part, the call's number gone: Unify.Edge.2 of Shape.3.Unify.7.Edge.2"""
    return re.sub(r"\b(Unify|Subtract|Intersect|Glue|Compound)\.\d+\.", r"\1.", re.sub(r"^Shape\.\d+\.", "", view.id))


def places(part, made=()):
    """per kind each element's id by its mass and centre to 6 digits; an id under one of made (the call's new edges and
    vertices, numbered in each kernel's own order) as that scope's word alone"""
    def at(mass, point):
        return (round(mass, 6), *(round(c, 6) + 0.0 for c in point))
    def word(view):
        i = plain(view)
        return next((m for m in made if i.startswith(m + ".")), i)
    return {"solids": sorted((at(s.mass, s.center), word(s)) for s in part.solids),
            "faces": sorted((at(f.mass, f.center), word(f), f.name) for f in part.faces),
            "edges": sorted((at(e.mass, e.center), word(e)) for e in part.edges if round(e.mass, 9) > 0),
            "vertices": sorted((at(0, v.p), word(v)) for v in part.vertices)}


def alike(ours, theirs, made=()):
    a, b = places(ours, made), places(theirs, made)
    for kind in a:
        assert a[kind] == b[kind], kind
    assert ours.mass == pytest.approx(theirs.mass, rel=REL)
    every = [plain(v) for v in (*ours.solids, *ours.faces, *ours.edges, *ours.vertices)]
    assert len(every) == len(set(every))


def made_order(part, scope):
    return [tuple(round(c, 6) for c in e.center) for e in part.edges if plain(e).startswith(scope + ".")]


# test_px3_ids.py's Boolean cases on own parts against px3occ: ids, names, counts and volumes by place; the new edges and
# vertices are numbered in each kernel's own order
def test_a_cut_keeps_the_ids_it_trims_and_numbers_what_it_makes_as_px3occ():
    ours = OWN._Subtract([obox((0, 0, 0), 10, 10, 10, "block"), ocyl((5, 5, -1), 2, 12, "pin")], True, "drill")
    theirs = px3occ.Subtract([px3occ.Box((0, 0, 0), 10, 10, 10, id="block"), px3occ.Cylinder((5, 5, -1), 2, 12, id="pin")], id="drill")
    alike(ours, theirs, made=("drill",))
    rims = [plain(e) for e in ours.edges if plain(e).startswith("drill.")]
    assert rims and rims == [f"drill.Edge.{k}" for k in range(1, len(rims) + 1)]
    assert {e.kind for e in ours.edges if plain(e).startswith("drill.")} == {"circle"}
    print("new edges own", made_order(ours, "drill"), "px3occ", made_order(theirs, "drill"))


@pytest.mark.parametrize("slots", [[((4, -1, 8), 2, 12, 3)], [((-1, 2, 8), 12, 1, 3), ((-1, 6, 8), 12, 1, 3)]])
def test_split_pieces_are_numbered_by_their_centres_as_px3occ(slots):
    ours = OWN._Subtract([obox((0, 0, 0), 10, 10, 10, "block"), *(obox(*s, f"slot{k}") for k, s in enumerate(slots))], True, "groove")
    theirs = px3occ.Subtract([px3occ.Box((0, 0, 0), 10, 10, 10, id="block"), *(px3occ.Box(*s, id=f"slot{k}") for k, s in enumerate(slots))], id="groove")
    alike(ours, theirs, made=("groove",))
    pieces = sorted(plain(f) for f in ours.faces if plain(f).startswith("block.Face.6"))
    assert pieces == [f"block.Face.6.{k}" for k in range(1, len(slots) + 2)]


def test_a_union_keeps_the_first_parts_solid_and_the_faces_it_keeps_as_px3occ():
    ours = OWN._Unify([obox((0, 0, 0), 10, 10, 10, "block"), obox((2, 2, 10), 3, 3, 4, "boss")], True, "joined")
    theirs = px3occ.Unify([px3occ.Box((0, 0, 0), 10, 10, 10, id="block"), px3occ.Box((2, 2, 10), 3, 3, 4, id="boss")], id="joined")
    alike(ours, theirs, made=("joined",))
    assert [plain(s) for s in ours.solids] == ["block.Solid.1"]


def test_a_part_unified_with_its_copy_keeps_the_ids_apart_as_px3occ():
    half, occ_half = obox((0, 0, 0), 10, 10, 10, "half"), px3occ.Box((0, 0, 0), 10, 10, 10, id="half")
    ours = OWN._Unify([half, half.Translated((20, 0, 0))], True, "both")
    theirs = px3occ.Unify([occ_half, occ_half.Translated((20, 0, 0))], id="both")
    alike(ours, theirs, made=("both",))
    assert sorted(plain(s) for s in ours.solids) == ["both.2.half.Solid.1", "half.Solid.1"]
    alike(half + half.Translated((20, 0, 0)), occ_half + occ_half.Translated((20, 0, 0)), made=("Unify",))
    alike(OWN._Compound([half, half.Translated((20, 0, 0))], "pair"), px3occ.Compound([occ_half, occ_half.Translated((20, 0, 0))], id="pair"))
    assert [plain(f) for f in half.faces] == [f"half.Face.{k}" for k in range(1, 7)]


def test_the_operators_and_compounds_read_as_px3occ_s():
    block, pin = obox((0, 0, 0), 10, 10, 10, "block"), ocyl((5, 5, -1), 2, 12, "pin")
    occ_block, occ_pin = px3occ.Box((0, 0, 0), 10, 10, 10, id="block"), px3occ.Cylinder((5, 5, -1), 2, 12, id="pin")
    for ours, theirs, word in ((block + pin, occ_block + occ_pin, "Unify"), (block - pin, occ_block - occ_pin, "Subtract"),
                               (block * pin, occ_block * occ_pin, "Intersect")):
        alike(ours, theirs, made=(word,))
        assert ours.kind == "solid" and ours.id not in (block.id, pin.id)
    pair = OWN._Compound([block, obox((2, 0, 0), 1, 1, 1, "other")], "pair")
    assert [plain(s) for s in pair.solids] == ["block.Solid.1", "other.Solid.1"] and pair.kind == "compound"


# test_px3.py's Boolean cases on own parts
def test_booleans_keep_names_layers_and_leave_their_parts_as_they_were():
    b = box()
    top = b.faces.Max(px.z)
    top.name, top[0].layer, top[0].quad_dominated = "top", 3, True
    cut = b - ocyl((5, 10, 0), 2, 1, "pin")
    assert [f.name for f in cut.faces if f.name] == ["top"]
    assert (cut.faces.Max(px.z)[0].layer, cut.faces.Max(px.z)[0].quad_dominated) == (3, True)
    assert (cut.faces.Min(px.z)[0].layer, cut.faces.Min(px.z)[0].quad_dominated) == (None, None)
    assert (b + obox((10, 0, 0), 1, 1, 1, "x")).mass == pytest.approx(1001, rel=REL)
    assert (b * obox((5, 5, 0), 10, 10, 10, "y")).mass == pytest.approx(250, rel=REL)
    assert b.mass == pytest.approx(1000, rel=REL) and [f.name for f in b.faces if f.name] == ["top"]


def test_empty_results_and_what_is_not_own_yet():
    a = obox((0, 0, 0), 10, 10, 10, "a")
    empty = a * obox((20, 0, 0), 1, 1, 1, "far")
    assert empty.mass == 0 and len(empty.faces) == 0
    assert (a - empty).mass == pytest.approx(1000, rel=REL) and (empty + empty).mass == 0 and (a * empty).mass == 0
    assert (empty - a).mass == 0 and (a + empty).mass == pytest.approx(1000, rel=REL) and OWN._Glue([a, empty], True).mass == pytest.approx(1000, rel=REL)
    assert OWN._Glue([a, a, a], True).mass == pytest.approx(1000, rel=REL)
    with pytest.raises(NotImplementedError, match="anything but px3 parts"):
        OWN._Unify([a, px3occ.Box((0, 0, 0), 1, 1, 1)], True)


def test_glue_keeps_both_parts_ids():
    glued = OWN._Glue([obox((0, 0, 0), 10, 10, 10, "a"), obox((5, 0, 0), 10, 10, 10, "b")], True, "g")
    assert sorted(plain(s) for s in glued.solids) == ["a.Solid.1", "b.Solid.1"]
    assert glued.mass == pytest.approx(1500, rel=REL)
    every = [plain(v) for v in (*glued.faces, *glued.edges, *glued.vertices)]
    assert len(every) == len(set(every))


# the move's M6: Pad, Pocket and Hole on the own kernel against px3occ by place (test_pad_pocket.py,
# test_pad_pocket_offset.py, test_px3_ids.py, test_px3_features.py, test_px3.py)
def plate():
    sk = px.QuickSketch().Move((0, 0))
    for end, name in [((2, 0), "s"), ((2, 1), "e"), ((0, 1), "n"), ((0, 0), "w")]:
        sk.Line(end, name=name)
    f = sk.Face()
    f.name, f.col, f.maxh = "plate", (1, 0, 0), 0.2
    for k, v in enumerate(f.vertices):
        v.name = "v%d" % k
    return f


KEYHOLE = (px.Move((0, 0)).Rectangle(4, 2).Face() + px.Circle((4, 1), 1).Face()).faces[0].Copy()
HOLED = (px.Move((0, 0)).Rectangle(4, 4).Face() - px.Face([px.Circle((2, 2), 1)])).faces[0].Copy()
TILTED = px.Plane(origin=(0, 0, 5), normal=(0, math.sin(math.radians(30)), math.cos(math.radians(30))))
PADS = {
    "named": lambda: ((plate(), 3), {}),
    "length2": lambda: ((plate(), 3), {"length2": 1}),
    "reverse": lambda: ((plate(), 3), {"reverse": True}),
    "dir down": lambda: ((plate(), 3), {"dir": (0, 0, -2)}),
    "both ways down": lambda: ((plate(), 3), {"length2": 1, "reverse": True}),
    "to a plane": lambda: ((plate(),), {"until": px.Plane(origin=(0, 0, 5))}),
    "to a plane, length2 and offset": lambda: ((plate(),), {"length2": 1, "until": px.Plane(origin=(0, 0, 5)), "offset": -1.5}),
    "to a face's plane": lambda: ((plate(),), {"until": px.QuickSketch(px.Plane(origin=(0, 0, 5))).Move((0, 0)).Rectangle(1, 1).Face()}),
    "to a tilted plane": lambda: ((plate(),), {"until": TILTED, "offset": 1}),
    "keyhole": lambda: ((KEYHOLE, 3), {}),
    "keyhole down": lambda: ((KEYHOLE, 3), {"reverse": True, "length2": 1}),
    "ring": lambda: ((RING, 2), {"reverse": True}),
    "holed": lambda: ((HOLED, 2), {"reverse": True}),
}


@pytest.mark.parametrize("name", list(PADS))
def test_a_pad_reads_as_px3occ_s_by_place(name):
    args, kwargs = PADS[name]()
    ours, theirs = OWN.Pad(*args, **kwargs, id="pad"), px3occ.Pad(*args, **kwargs, id="pad")
    same(ours, theirs)
    assert [plain(f) for f in ours.faces] == [plain(f) for f in theirs.faces]
    assert sorted(str(e.name) for e in ours.edges) == sorted(str(e.name) for e in theirs.edges)
    assert [s.name for s in ours.solids] == [s.name for s in theirs.solids]
    assert [(f.col, f.maxh) for f in ours.faces] == [(f.col, f.maxh) for f in theirs.faces]
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    if "until" in kwargs:
        print(name, "edges own", [tuple(round(c, 6) for c in e.center) for e in ours.edges],
              "px3occ", [tuple(round(c, 6) for c in e.center) for e in theirs.edges])
        return
    assert close([(e.mass, e.center) for e in ours.edges], [(e.mass, e.center) for e in theirs.edges], scale)
    assert close([v.p for v in ours.vertices], [v.p for v in theirs.vertices], scale)


def test_a_pad_of_two_regions_has_a_solid_each_as_px3occ():
    two = px.Move((0, 0)).Rectangle(1, 1).Face() + px.Move((3, 0)).Rectangle(1, 2).Face()
    ours, theirs = OWN.Pad(two, 2, id="pad"), px3occ.Pad(two, 2, id="pad")
    alike(ours, theirs)
    assert [plain(f) for f in ours.faces] == [plain(f) for f in theirs.faces] and len(ours.solids) == 2


def test_pad_errors_and_what_is_not_own_yet():
    for kwargs, message in [({}, r"^Pad: give a length or until="), ({"length": 3, "until": px.Plane(origin=(0, 0, 5))}, r"not both"),
                            ({"length": 3, "dir": (1, 0, 0)}, r"^Pad\(dir\): the direction runs parallel"),
                            ({"until": px.first}, r"^Pad\(until=px.first\): a Pad has no target"),
                            ({"until": px.Plane(origin=(0, 0, -1))}, r"^Pad\(until=\): the plane does not lie ahead"),
                            ({"length": -1}, r"^Pad\(length, length2\): lengths are finite and not negative"),
                            ({"until": px.Plane(origin=(0, 0, 5)), "offset": -6}, r"^Pad\(until=, offset=-6\.0+\): the end offset")]:
        with pytest.raises(ValueError, match=message):
            OWN.Pad(plate(), **kwargs)
    for kwargs, message in [({"draft": 5}, r"draft="), ({"dir": px3occ.Normal}, r"dir=px3.Normal")]:
        with pytest.raises(NotImplementedError, match=message):
            OWN.Pad(plate(), 3, **kwargs)


# unit (b): a spline profile edge's side a B-spline face, exact; against px3occ by place
SPLINE_PLATE = px.Face([px.Line((0, 0), (4, 0)), px.Line((4, 0), (4, 2)), px.Spline([(4, 2), (3, 2.8), (1, 2.4), (0, 2)]), px.Line((0, 2), (0, 0))])
SPLINE_LOOP = px.Face([px.Spline([(0, 0), (2, -1), (4, 0), (2, 2)], periodic=True)])
SPLINE_RING = px.Face([px.Spline([(1, 0), (3, 1), (1, 2)]), px.Line((1, 2), (1, 0))])
SPLINE_DOME = px.Face([px.Spline([(0, 0), (2, 1), (0, 2)]), px.Line((0, 2), (0, 0))])
POLES_ACROSS = px.Face([px.BSpline([(1, 0), (-0.5, 1), (1, 2)], degree=2), px.Line((1, 2), (1, 0))])


def spline_same(ours, theirs, profile, by_place):
    """volume, area and Check() against px3occ; by place: the faces, then the edges and vertices in order, a spline edge's
    length the profile's exact one (OCC's own length of a B-spline edge is integrated within 1e-4 here)"""
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    assert ours.mass == pytest.approx(theirs.mass, rel=REL)
    assert sum(f.mass for f in ours.faces) == pytest.approx(sum(f.mass for f in theirs.faces), rel=REL)
    out = M._SolidOut(ours._shape)
    assert out["problems"] == [] and sum(out["volumes"]) == pytest.approx(theirs.mass, rel=REL), out["problems"]
    if by_place is None:
        return
    places = [(f.mass, f.center) for f in ours.faces], [(f.mass, f.center) for f in theirs.faces]
    assert close(*places, scale) if by_place else close(ordered(places[0]), ordered(places[1]), scale)
    if not by_place:
        return
    splines = [e.mass for e in profile.edges if type(e.edge).__name__ == "SplineEdge"]
    edges = [e for e in theirs.edges if round(e.mass, 9) > 0]
    assert len(ours.edges) == len(edges)
    for a, b in zip(ours.edges, edges):
        if any(a.mass == pytest.approx(x, rel=1e-12) for x in splines):
            assert b.mass == pytest.approx(a.mass, rel=1e-4)
        else:
            assert close((a.mass, a.center), (b.mass, b.center), scale)
    assert close([v.p for v in ours.vertices], [v.p for v in theirs.vertices], scale)


@pytest.mark.parametrize("profile", ["plate", "plate down", "loop"])
def test_a_pad_of_a_spline_profile_reads_as_px3occ_s_by_place(profile):
    face, kwargs = {"plate": (SPLINE_PLATE, {}), "plate down": (SPLINE_PLATE, {"reverse": True}), "loop": (SPLINE_LOOP, {})}[profile]
    ours, theirs = OWN.Pad(face, 3, **kwargs, id="pad"), px3occ.Pad(face, 3, **kwargs, id="pad")
    print(profile, "kinds own", [f.kind for f in ours.faces], "px3occ", [f.kind for f in theirs.faces])
    # px3occ's OCC face splits a closed spline in two: a closed spline's own side is one face with one post
    spline_same(ours, theirs, face, None if profile == "loop" else True)
    if profile == "loop":
        assert (len(ours.faces), len(ours.edges), len(ours.vertices)) == (3, 3, 2)


def test_a_pocket_of_a_spline_profile_takes_its_pad_away():
    ours = OWN.Pocket(obox((-1, -2, -3), 6, 5, 3, "block"), SPLINE_LOOP, 3, id="pocket")
    theirs = px3occ.Pocket(px3occ.Box((-1, -2, -3), 6, 5, 3, id="block"), SPLINE_LOOP, 3, id="pocket")
    assert ours.mass == pytest.approx(6 * 5 * 3 - OWN.Pad(SPLINE_LOOP, 3, id="pad").mass, rel=1e-12)
    assert ours.mass == pytest.approx(theirs.mass, rel=REL)
    assert M._SolidOut(ours._shape)["problems"] == []


# a spline window pocketed into a revolved disc across the revolve's seam, its outermost point (a knot of the wall) on the seam
# where the window's wall meets the disc's cone: the seam's pierce and the cut's crossing of the knot line are one point; the
# window removes what it removes turned 36 degrees off the seam, and two windows what one removes twice
def test_a_spline_window_across_a_revolved_seam_pockets_as_off_it():
    from planex._partbody import _OwnPart
    window = [(220, -21), (226, 0), (220, 21), (172, 19), (116, 10), (108, 0), (116, -10), (172, -19)]

    def disc():
        part = _OwnPart(id="Disc")
        part.Revolve(px.Face(px.FromPolyline([(100.0, 0.0), (224.0, 0.0), (246.0, 22.0), (246.0, 40.0), (100.0, 40.0)], closed=True)),
                     ((0.0, 0.0, 0.0), (0.0, 1.0, 0.0)))
        return part

    def pocketed(*angles):
        part = disc()
        sk = part.QuickSketch(px.Plane(origin=(0.0, 60.0, 0.0), normal=(0.0, 1.0, 0.0), axis=(1.0, 0.0, 0.0)))
        for c in angles:
            sk.Spline([(r * math.cos(math.radians(c + a)), r * math.sin(math.radians(c + a))) for r, a in window], periodic=True,
                      start_from_localpos=False)
        part.Pocket(sk, 400.0)
        return part

    whole = disc().solids[0].mass
    across, off = pocketed(0.0), pocketed(36.0)
    assert across.solids[0].mass == pytest.approx(off.solids[0].mass, rel=REL)
    two = pocketed(0.0, 144.0)
    assert whole - two.solids[0].mass == pytest.approx(2.0 * (whole - off.solids[0].mass), rel=REL)


def l_block(kernel):
    if kernel is OWN:
        target = OWN._Unify([obox((0, 0, 0), 10, 20, 30, "upright"), obox((0, 0, 0), 40, 20, 10, "foot")], True, "l")
    else:
        target = px3occ.Unify([px3occ.Box((0, 0, 0), 10, 20, 30, id="upright"), px3occ.Box((0, 0, 0), 40, 20, 10, id="foot")], id="l")
    sk = px.QuickSketch(px.Plane(origin=(0, 0, 30)))
    sk.Move((5, 5)).Rectangle(10, 10)
    return target, sk


def foot_top(target):
    return [f for f in target.faces if f.bounding_box[0][2] == f.bounding_box[1][2] == 10][0]


BORE = px.QuickSketch(px.Plane(origin=(0, 0, 4))).Circle((5, 5), 1, name="bore").Face()
POCKETS = {
    "bore": lambda k: ((k[0]((0, 0, 0), 10, 10, 4), BORE, 2), {}),
    "through first": lambda k: ((k[0]((0, 0, 0), 10, 10, 4), BORE), {"until": px.first}),
    "through last": lambda k: ((k[0]((0, 0, 0), 10, 10, 4), BORE), {"until": px.last}),
    "short of the last face": lambda k: ((k[0]((0, 0, 0), 10, 10, 4), BORE), {"until": px.last, "offset": -1}),
    "both ways": lambda k: ((k[0]((0, 0, 0), 10, 10, 4), BORE, 2), {"length2": 1}),
    "keyhole": lambda k: ((k[0]((-2, -2, -5), 10, 6, 5), KEYHOLE, 3), {}),
    "to a tilted plane": lambda k: ((k[0]((-1, -1, 0), 6, 6, 10), px.Move((0, 0), plane=px.Plane(px.XY, (0, 0, 10))).Rectangle(2, 1).Face()),
                                    {"until": TILTED}),
    "off the edge": lambda k: ((k[0]((0, 0, 0), 40, 20, 10), px.Move((30, 5), plane=px.Plane(px.XY, (0, 0, 10))).Rectangle(20, 10).Face()),
                               {"until": px.last}),
}


def boxes(kernel):
    if kernel is OWN:
        return (lambda corner, l, w, h: obox(corner, l, w, h, "block"),)
    return (lambda corner, l, w, h: px3occ.Box(corner, l, w, h, id="block"),)


@pytest.mark.parametrize("name", list(POCKETS))
def test_a_pocket_reads_as_px3occ_s_by_place(name):
    (target, *rest), kwargs = POCKETS[name](boxes(OWN))
    (occ_target, *_), _ = POCKETS[name](boxes(px3occ))
    ours, theirs = OWN.Pocket(target, *rest, **kwargs, id="pocket"), px3occ.Pocket(occ_target, *rest, **kwargs, id="pocket")
    alike(ours, theirs, made=("pocket.Edge", "pocket.Vertex"))
    assert [s.name for s in ours.solids] == [s.name for s in theirs.solids]
    assert sorted(str((f.name, f.col)) for f in ours.faces) == sorted(str((f.name, f.col)) for f in theirs.faces)
    print(name, "new edges own", made_order(ours, "pocket"), "px3occ", made_order(theirs, "pocket"))


@pytest.mark.parametrize("until, removed", [(px.first, 1000), ("view", 1000), ("selection", 1000), (px.last, 2000)])
def test_a_pocket_over_a_step_ends_at_the_face_it_is_given_or_reaches(until, removed):
    target, sk = l_block(OWN)
    end = foot_top(target) if until == "view" else [foot_top(target)] if until == "selection" else until
    cut = OWN.Pocket(target, sk, until=end)
    assert target.mass - cut.mass == pytest.approx(removed, rel=REL)
    occ_target, _ = l_block(px3occ)
    theirs = px3occ.Pocket(occ_target, sk, until=foot_top(occ_target) if until in ("view", "selection") else until)
    assert cut.mass == pytest.approx(theirs.mass, rel=REL)


def test_a_pocket_on_a_face_and_a_part_standing_on_a_face_warn_nothing():
    block = obox((0, 0, 0), 10, 10, 10, "block")
    sk = px.QuickSketch(px.Plane(px.XY, (0, 0, 10)))
    sk.Move((3, 3)).Rectangle(4, 4)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        pocketed = OWN.Pocket(block, sk, 2, id="pocket")
        joined = OWN._Unify([obox((0, 0, 0), 10, 10, 10, "block"), obox((2, 2, 10), 3, 3, 4, "boss")], True, "joined")
    assert pocketed.mass == pytest.approx(1000 - 32, rel=REL)
    assert joined.mass == pytest.approx(1000 + 36, rel=REL)


def test_a_pocket_keeps_the_targets_ids_and_numbers_its_walls_and_floor():
    block = obox((0, 0, 0), 10, 10, 10, "block")
    sk = px.QuickSketch(px.Plane(px.XY, (0, 0, 10)))
    sk.Move((3, 3)).Rectangle(4, 4)
    pocketed = OWN.Pocket(block, sk, 2, id="pocket")
    assert pocketed.id != block.id
    assert sorted(plain(f) for f in pocketed.faces if not plain(f).startswith("block.")) == [f"pocket.Face.{k}" for k in range(2, 7)]
    assert pocketed.faces("pocket.Face.6")[0].center[2] == pytest.approx(8.0)
    assert "block.Face.6" in [plain(f) for f in pocketed.faces]
    with pytest.raises(ValueError, match=r"^Pocket\(profile\): the prism removes nothing"):
        OWN.Pocket(block, px.Move((20, 20), plane=px.Plane(px.XY, (0, 0, 10))).Rectangle(1, 1).Face(), 2)
    with pytest.raises(ValueError, match=r"^Pocket\(until=px.first\): the prism meets no face"):
        OWN.Pocket(block, px.Move((20, 20), plane=px.Plane(px.XY, (0, 0, 10))).Rectangle(1, 1).Face(), until=px.first)
    with pytest.raises(NotImplementedError, match="anything but px3 parts"):
        OWN.Pocket(px3occ.Box((0, 0, 0), 1, 1, 1), sk, 2)


def hole_sketch():
    sk = px.QuickSketch(px.Plane(px.XY, (0, 0, 10)))
    sk.Circle((5, 5), 2)
    return sk


HOLES = {
    "through": {},
    "blind": {"length": 6},
    "drill point": {"length": 6, "point_angle": 118},
    "to a plane": {"until": px.Plane(px.XY, (0, 0, 4))},
    "short of a plane": {"until": px.Plane(px.XY, (0, 0, 4)), "offset": -1},
    "to the last face": {"until": px.last},
    "counterbore": {"counterbore": (8, 3)},
    "countersink": {"countersink": (8, 90)},
}


@pytest.mark.parametrize("name", list(HOLES))
def test_a_hole_reads_as_px3occ_s_by_place(name, monkeypatch):
    theirs = px3occ.Hole(px3occ.Box((0, 0, 0), 20, 20, 10, id="block"), hole_sketch(), **HOLES[name], id="hole")
    monkeypatch.setattr(M._px3, "_Hole", OWN._Hole)
    ours = px3occ.Hole(obox((0, 0, 0), 20, 20, 10, "block"), hole_sketch(), **HOLES[name], id="hole")
    alike(ours, theirs, made=("hole",))
    print(name, "hole faces own", [plain(f) for f in ours.faces if plain(f).startswith("hole.")],
          "px3occ", [plain(f) for f in theirs.faces if plain(f).startswith("hole.")])


def test_holes_at_named_points_and_their_errors(monkeypatch):
    monkeypatch.setattr(M._px3, "_Hole", OWN._Hole)
    sk = hole_sketch()
    sk.Vertex("h1", (15, 5))
    sk.Vertex("h2", (15, 15))
    drilled = px3occ.Hole(obox((0, 0, 0), 20, 20, 10, "block"), sk, d=[("h1", 2), ("h2", 4)], id="hole")
    assert 4000 - drilled.mass == pytest.approx(math.pi * (4 + 1 + 4) * 10, rel=REL)
    assert {"block.Face.1", "block.Face.6"} <= {plain(f) for f in drilled.faces}
    with pytest.raises(TypeError, match=r"^Hole: give counterbore= or countersink=, not both"):
        px3occ.Hole(obox((0, 0, 0), 20, 20, 10, "block"), hole_sketch(), counterbore=(8, 3), countersink=(8, 90))
    with pytest.raises(ValueError, match=r"^Hole\(counterbore=\): the counterbore of hole 1 \(d = 3, depth = 3\) is not wider"):
        px3occ.Hole(obox((0, 0, 0), 20, 20, 10, "block"), hole_sketch(), counterbore=(3, 3))


# the move's M7: Revolve and RevolvedCut on the own kernel against px3occ by place (test_px3_features.py,
# test_px3_ids.py); px3's Python layer reads the axis, the own calls stand in for its OCC ones. A full turn numbers its
# sides in the profile's edge order (decided), px3occ its flat sides last: compared as sets
def named_ring():
    sk = px.QuickSketch().Move((1, 0))
    for end, name in [((3, 0), "bottom"), ((3, 5), "outside"), ((1, 5), "top"), ((1, 0), "inside")]:
        sk.Line(end, name=name)
    f = sk.Face()
    f.name, f.col, f.maxh = "ring", (0, 1, 0), 0.3
    for k, v in enumerate(f.vertices):
        v.name = "v%d" % k
    return f


def ring_face():
    return px.Move((1, 0)).Rectangle(2, 5).Face()


def axis_sketch():
    sk = px.QuickSketch()
    sk.Move((1, 0)).Rectangle(2, 5)
    sk.Line((0, 0), (0, 5), id="axis", construction=True)
    return sk


HALF_DISC = px.Wire([px.Arc((0, -2), (0, 2), (0, 0)), px.Line((0, 2), (0, -2))]).Face()
REVOLVES = {
    "named ring": lambda: (named_ring(), px.V),
    "named ring, a quarter": lambda: (named_ring(), px.V, 90),
    "ring, both ways": lambda: (ring_face(), px.V, 90, 90),
    "ring about a point and a direction": lambda: (ring_face(), ((0, 0, 0), (0, 1, 0)), 90),
    "ring about a sketch's line": lambda: (axis_sketch(), "axis"),
    "ring about a px.Line": lambda: (ring_face(), px.Line((0, 0), (0, 1))),
    "ring about a box's edge": lambda: (ring_face(), next(e for e in px3occ.Box(O, 10, 20, 5).edges
                                                           if e.center == pytest.approx((0, 10, 0)))),
    "with an arc": lambda: (RING, px.V),
    "with an arc, partly both ways": lambda: (RING, px.V, 120, 30),
    "on the axis": lambda: (px.Move((0, 0)).Rectangle(2, 3).Face(), px.V, 120),
    "half disc": lambda: (HALF_DISC, px.V),
    "half disc, a third": lambda: (HALF_DISC, px.V, 120),
    "in the xz plane": lambda: (px.Move((2, 4), plane=px.XZ).Rectangle(1, 2).Face(), px.V, 270),
}


def is_full(args):
    return (args[2] if len(args) > 2 else 360) + (args[3] if len(args) > 3 else 0) == 360


def at_place(part):
    return sorted((tuple(round(c, 6) for c in (f.mass, *f.center)), f.name, f.col, f.maxh) for f in part.faces)


@pytest.mark.parametrize("name", list(REVOLVES))
def test_a_revolve_reads_as_px3occ_s_by_place(name, monkeypatch):
    args = REVOLVES[name]()
    theirs = px3occ.Revolve(*args, id="rev")
    monkeypatch.setattr(M._px3, "_Revolve", OWN._Revolve)
    ours = px3occ.Revolve(*args, id="rev")
    assert isinstance(ours, OWN.Shape)
    full = is_full(args)
    same(ours, theirs, by_place=not full)
    assert [(s.name, s.col, s.maxh) for s in ours.solids] == [(s.name, s.col, s.maxh) for s in theirs.solids]
    assert [plain(f) for f in ours.faces] == ["rev.Face.%d" % k for k in range(1, len(ours.faces) + 1)]
    print(name, "edge names own", sorted(str(e.name) for e in ours.edges), "px3occ", sorted(str(e.name) for e in theirs.edges if e.kind != "other"))
    if full:
        assert [p[0] for p in at_place(ours)] == [p[0] for p in at_place(theirs)]
        print(name, "faces own", [(tuple(round(c, 6) for c in f.center), f.name) for f in ours.faces],
              "px3occ", [(tuple(round(c, 6) for c in f.center), f.name) for f in theirs.faces])
        return
    assert at_place(ours) == at_place(theirs)
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    edges = [e for e in theirs.edges if round(e.mass, 9) > 0]
    assert close([(e.mass, e.center) for e in ours.edges if round(e.mass, 9) > 0], [(e.mass, e.center) for e in edges], scale)
    assert close([v.p for v in ours.vertices], [v.p for v in theirs.vertices], scale)


def test_a_revolve_of_two_regions_has_a_solid_each_as_px3occ(monkeypatch):
    two = px.Move((1, 0)).Rectangle(1, 1).Face() + px.Move((3, 0)).Rectangle(1, 2).Face()
    theirs = px3occ.Revolve(two, px.V, 90, id="rev")
    monkeypatch.setattr(M._px3, "_Revolve", OWN._Revolve)
    ours = px3occ.Revolve(two, px.V, 90, id="rev")
    alike(ours, theirs)
    assert [plain(f) for f in ours.faces] == [plain(f) for f in theirs.faces] and len(ours.solids) == 2


# test_px3_ids.py: a full turn's sides, a partial turn's caps first and last
def test_a_revolve_numbers_its_sides_and_a_partial_turn_its_caps_first_and_last():
    tube = OWN._Revolve(ring_face(), O, (0, 1, 0), 360, 0, "tube")
    assert [plain(f) for f in tube.faces] == ["tube.Face.%d" % k for k in range(1, 5)]
    assert [f.kind for f in tube.faces] == ["plane", "cylinder", "plane", "cylinder"]
    quarter = OWN._Revolve(ring_face(), O, (0, 1, 0), 90, 0, None)
    assert len(quarter.faces) == 6
    assert quarter.faces[0].center == pytest.approx((2, 2.5, 0))
    assert quarter.faces[-1].kind == "plane" and quarter.faces[-1].center == pytest.approx((0, 2.5, -2))
    assert plain(quarter.faces[0]).startswith("Revolve.") and quarter.id != tube.id


def test_revolve_errors_and_what_is_not_own_yet(monkeypatch):
    monkeypatch.setattr(M._px3, "_Revolve", OWN._Revolve)
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the profile lies on both sides of the axis"):
        px3occ.Revolve(px.Move((-1, 0)).Rectangle(2, 5).Face(), px.V)
    with pytest.raises(ValueError, match=r"^Revolve: angle = 0, angle2 = 0, each at least 0 and together in \(0, 360\] degrees"):
        px3occ.Revolve(ring_face(), px.V, 0)
    with pytest.raises(ValueError, match=r"^Revolve: angle = 300, angle2 = 90"):
        px3occ.Revolve(ring_face(), px.V, 300, 90)
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the axis's direction is \(0, 0, 0\)"):
        px3occ.Revolve(ring_face(), ((0, 0, 0), (0, 0, 0)))
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the axis runs along the profile's normal, so the profile would turn within its own plane"):
        px3occ.Revolve(ring_face(), ((0, 0, 0), (0, 0, 1)))
    with pytest.raises(ValueError, match=r"^Revolve\(axis\): the profile lies on both sides of the axis"):
        px3occ.Revolve(px.Face([px.BSpline([(1, 0), (-2, 1), (1, 2)], degree=2), px.Line((1, 2), (1, 0))]), px.V)
    with pytest.raises(ValueError, match="the profile is a solid; a profile is flat"):
        OWN._Revolve(OWN.Pad(ring_face(), 1), O, (0, 1, 0), 360, 0, None)


# about an axis off the profile's plane: tilted out of it through the origin, or parallel to it one above; the volume is
# angle |n x a| A d, d the centroid's distance from the line where the profile turns along its plane (x = 0). A line
# across the axis a plane, along it a cylinder, meeting it (the triangle's slant, its extension through the origin) a
# cone, by exact tests, as px3occ's; px3occ's surfaces of revolution the own B-spline faces
SKEW = {"tilted": ((0, 0, 0), (0, 1, 0.5)), "above": ((0, 0, 1), (0, 1, 0))}
SKEW_TRIANGLE = px.Wire([px.Line((1, 1), (2, 1)), px.Line((2, 1), (2, 2)), px.Line((2, 2), (1, 1))]).Face()


@pytest.mark.parametrize("name", ["rectangle", "ring", "triangle"])
@pytest.mark.parametrize("axis", sorted(SKEW))
@pytest.mark.parametrize("angle", [360, 120])
def test_a_revolve_about_a_skew_axis_reads_as_px3occ_s(name, axis, angle, monkeypatch):
    face = {"rectangle": ring_face(), "ring": RING, "triangle": SKEW_TRIANGLE}[name]
    theirs = px3occ.Revolve(face, SKEW[axis], angle, id="rev")
    monkeypatch.setattr(M._px3, "_Revolve", OWN._Revolve)
    ours = px3occ.Revolve(face, SKEW[axis], angle, id="rev")
    assert isinstance(ours, OWN.Shape)
    print(name, axis, angle, "kinds own", [f.kind for f in ours.faces], "px3occ", [f.kind for f in theirs.faces])
    assert ours.mass == pytest.approx(theirs.mass, rel=REL)
    assert sum(f.mass for f in ours.faces) == pytest.approx(sum(f.mass for f in theirs.faces), rel=REL)
    out = M._SolidOut(ours._shape)
    assert out["problems"] == [] and sum(out["volumes"]) == pytest.approx(theirs.mass, rel=REL)
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    for a in ours.faces:
        b = next(b for b in theirs.faces if close((a.mass, a.center), (b.mass, b.center), scale))
        assert (a.kind, b.kind) in {(b.kind, b.kind), ("bspline", "revolution")}, (a.kind, b.kind)
    if (name, axis) == ("triangle", "tilted"):
        assert sorted(f.kind for f in ours.faces) == sorted(["cone", "plane", "bspline"] + (["plane", "plane"] if angle < 360 else []))


def test_a_skew_revolve_refuses_a_profile_on_both_sides_of_its_turning_line_in_both_kernels(monkeypatch):
    across = ((2, 0, 0), (0, 1, 0.5))
    message = r"^Revolve\(axis\): the profile lies on both sides of the line where it would turn along its own plane"
    with pytest.raises(ValueError, match=message):
        px3occ.Revolve(ring_face(), across)
    monkeypatch.setattr(M._px3, "_Revolve", OWN._Revolve)
    with pytest.raises(ValueError, match=message):
        px3occ.Revolve(ring_face(), across)


def test_a_skew_revolve_s_circles_carry_their_vertex_s_name_and_maxh():
    f = ring_face()
    corner = next(v for v in f.vertices if (v.x, v.y) == (3.0, 5.0))
    corner.name, corner.maxh = "corner", 0.05
    edges = [e for e in OWN._Revolve(f, *SKEW["tilted"], 360, 0, None).edges if str(e.name) == "corner"]
    assert [(e.kind, e.maxh) for e in edges] == [("circle", 0.05)]


@pytest.mark.parametrize("name", ["ring", "ring, a third", "dome", "dome, a third", "poles across the axis"])
def test_a_revolve_of_a_spline_profile_reads_as_px3occ_s(name, monkeypatch):
    face = {"ring": SPLINE_RING, "dome": SPLINE_DOME, "poles across the axis": POLES_ACROSS}[name.split(",")[0]]
    angle = 120 if "third" in name else 360
    theirs = px3occ.Revolve(face, px.V, angle, id="rev")
    monkeypatch.setattr(M._px3, "_Revolve", OWN._Revolve)
    ours = px3occ.Revolve(face, px.V, angle, id="rev")
    assert isinstance(ours, OWN.Shape)
    print(name, "kinds own", [f.kind for f in ours.faces], "px3occ", [f.kind for f in theirs.faces])
    # px3occ's OCC face starts a loop that begins with a spline at its next edge: the sides as a set
    spline_same(ours, theirs, face, False)


# test_px3_features.py's solid=False: the wires as they are, a face still a solid
def test_a_revolve_gives_a_surface_of_wires():
    line = px.QuickSketch()
    line.Move((1, 0)).Line((1, 5))
    tube = OWN._RevolvedSurface(line, O, (0, 1, 0), 360, 0, None)
    assert tube.kind == "shell" and tube.mass == pytest.approx(2 * math.pi * 5, rel=REL) and len(tube.solids) == 0
    theirs = px3occ.Revolve(line, px.V, solid=False)
    assert (len(tube.faces), len(tube.edges), len(tube.vertices)) == (len(theirs.faces), len([e for e in theirs.edges if e.kind != "other"]),
                                                                       len(theirs.vertices))
    sk = px.QuickSketch()
    sk.Move((1, 0)).Rectangle(2, 5)
    skin = OWN._RevolvedSurface(sk, O, (0, 1, 0), 360, 0, None)
    assert skin.kind != "solid" and skin.mass == pytest.approx(2 * math.pi * (1 + 3) * 5 + 2 * math.pi * 8, rel=REL)
    part = OWN._RevolvedSurface(sk, O, (0, 1, 0), 90, 30, "skin")
    theirs = px3occ.Revolve(sk, px.V, 90, 30, solid=False, id="skin")
    assert part.mass == pytest.approx(theirs.mass, rel=REL) and part.center == pytest.approx(theirs.center, rel=REL, abs=REL)
    assert at_place(part) == at_place(theirs)
    assert OWN._Revolve(ring_face(), O, (0, 1, 0), 360, 0, None).kind == "solid"
    with pytest.raises(NotImplementedError, match="planex Wire, Sketch or QuickSketch"):
        OWN._RevolvedSurface(sk.ToOCCWires(), O, (0, 1, 0), 360, 0, None)


def test_a_revolved_cut_reads_as_px3occ_s_by_place(monkeypatch):
    profile = px.Move((2, 4), plane=px.XZ).Rectangle(1, 2).Face()
    rod_occ = px3occ.Cylinder((0, 0, 0), 3, 10, id="rod")
    rod_occ.name = "steel"
    theirs = px3occ.RevolvedCut(rod_occ, profile, px.V, id="groove")
    notch = px3occ.RevolvedCut(rod_occ, profile, px.V, 90, 45).mass
    monkeypatch.setattr(M._px3, "_RevolvedCut", OWN._RevolvedCut)
    rod = ocyl((0, 0, 0), 3, 10, "rod")
    rod.name = "steel"
    ours = px3occ.RevolvedCut(rod, profile, px.V, id="groove")
    assert ours.mass == pytest.approx(math.pi * 9 * 10 - math.pi * (9 - 4) * 2, rel=REL)
    assert ours.name == "steel"
    a, b = places(ours, ("groove",)), places(theirs, ("groove",))
    assert (a["solids"], a["faces"], a["vertices"]) == (b["solids"], b["faces"], b["vertices"])
    assert [e[0] for e in a["edges"]] == [e[0] for e in b["edges"]]
    print("revolved cut edges own", a["edges"], "px3occ", b["edges"])
    print("revolved cut faces own", [plain(f) for f in ours.faces if plain(f).startswith("groove.")],
          "px3occ", [plain(f) for f in theirs.faces if plain(f).startswith("groove.")])
    part = px3occ.RevolvedCut(rod, profile, px.V, 90, 45, id="notch")
    assert part.mass == pytest.approx(notch, rel=REL)
    with pytest.raises(ValueError, match=r"^RevolvedCut\(profile\): the revolved profile removes nothing from the target"):
        px3occ.RevolvedCut(rod, px.Move((5, 4), plane=px.XZ).Rectangle(1, 2).Face(), px.V)
    with pytest.raises(ValueError, match=r"^RevolvedCut\(profile\): the revolved profile removes the whole target"):
        px3occ.RevolvedCut(rod, px.Move((0, -1), plane=px.XZ).Rectangle(4, 12).Face(), px.V)
    with pytest.raises(NotImplementedError, match="anything but px3 parts"):
        px3occ.RevolvedCut(rod_occ, profile, px.V)


# the move's M8: Fillet and Chamfer on the own kernel against px3occ by place (test_px3_features.py, test_px3_ids.py); the
# new faces numbered in the order the edges came (each chain along its run), new edges and vertices in each kernel's own
# order
def edge_near(part, p):
    return min(part.edges, key=lambda e: math.dist(e.center, p))


def kernel_box(kernel, corner=(0, 0, 0), l=10, w=20, h=5, scope="b"):
    return obox(corner, l, w, h, scope) if kernel is OWN else px3occ.Box(corner, l, w, h, id=scope)


def kernel_rod(kernel):
    return ocyl((0, 0, 0), 5, 10, "rod") if kernel is OWN else px3occ.Cylinder((0, 0, 0), 5, 10, id="rod")


def kernel_holed_plate(kernel, boss=False):
    if kernel is OWN:
        plate_, tool = obox((0, 0, 0), 40, 40, 10, "plate"), ocyl((20, 6, 10) if boss else (20, 6, -1), 3, 5 if boss else 12, "tool")
        return (OWN._Unify if boss else OWN._Subtract)([plate_, tool], True)
    plate_, tool = px3occ.Box((0, 0, 0), 40, 40, 10, id="plate"), px3occ.Cylinder((20, 6, 10) if boss else (20, 6, -1), 3, 5 if boss else 12, id="tool")
    return plate_ + tool if boss else plate_ - tool


VERTICAL = [(0, 0, 2.5), (10, 0, 2.5), (10, 20, 2.5), (0, 20, 2.5)]
ROUNDINGS = {
    "fillet, four vertical edges": (kernel_box, "Filleted", VERTICAL, (2,), {}),
    "fillet, one top edge": (kernel_box, "Filleted", [(5, 0, 5)], (1,), {}),
    "fillet, two edges in the order given": (kernel_box, "Filleted", [(10, 10, 5), (5, 0, 5)], (1,), {}),
    "fillet, a corner of three": (kernel_box, "Filleted", [(5, 0, 5), (10, 10, 5), (10, 0, 2.5)], (1,), {}),
    "fillet, a cylinder's rim": (kernel_rod, "Filleted", [(0, 0, 10)], (1,), {}),
    "fillet, the edge by a hole": (kernel_holed_plate, "Filleted", [(20, 0, 10)], (5,), {}),
    "chamfer, one edge": (kernel_box, "Chamfered", [(5, 0, 5)], (1,), {}),
    "chamfer, two lengths": (kernel_box, "Chamfered", [(5, 0, 5)], (1,), {"d2": 2}),
    "chamfer, two lengths reversed": (kernel_box, "Chamfered", [(5, 0, 5)], (1,), {"d2": 2, "reverse": True}),
    "chamfer, an angle": (kernel_box, "Chamfered", [(5, 0, 5)], (1,), {"angle": 60}),
    "chamfer, an angle reversed": (kernel_box, "Chamfered", [(5, 0, 5)], (1,), {"angle": 30, "reverse": True}),
    "chamfer, four vertical edges": (kernel_box, "Chamfered", VERTICAL, (1,), {}),
    "chamfer, the edge by a hole": (kernel_holed_plate, "Chamfered", [(20, 0, 10)], (4,), {}),
}


@pytest.mark.parametrize("name", list(ROUNDINGS))
def test_a_rounding_reads_as_px3occ_s_by_place(name):
    make, call, at, args, kwargs = ROUNDINGS[name]
    parts = [make(k) for k in (OWN, px3occ)]
    ours, theirs = (getattr(p, call)([edge_near(p, x) for x in at], *args, **kwargs, id="r") for p in parts)
    assert isinstance(ours, OWN.Shape)
    a, b = places(ours, ("r.Edge", "r.Vertex")), places(theirs, ("r.Edge", "r.Vertex"))
    assert (a["solids"], a["faces"], a["vertices"]) == (b["solids"], b["faces"], b["vertices"])
    assert [e[0] for e in a["edges"]] == [e[0] for e in b["edges"]] and ours.mass == pytest.approx(theirs.mass, rel=REL)
    if a["edges"] != b["edges"]:
        print(name, "edge ids by place differ: own", [x for x in a["edges"] if x not in b["edges"]], "px3occ", [x for x in b["edges"] if x not in a["edges"]])


def test_a_rounding_in_place_keeps_the_part_and_its_id_and_a_copy_leaves_it():
    b = obox((0, 0, 0), 10, 20, 5, "b")
    own_id = b.id
    assert b.Fillet([edge_near(b, x) for x in VERTICAL], 2) is b and b.id == own_id and len(b.faces) == 10
    theirs = px3occ.Box((0, 0, 0), 10, 20, 5, id="b")
    theirs.Fillet([edge_near(theirs, x) for x in VERTICAL], 2)
    assert b.mass == pytest.approx(theirs.mass, rel=REL)
    top = [e for e in b.edges if abs(e.start[2] - 5) < 1e-9 and abs(e.end[2] - 5) < 1e-9]
    straight = next(e for e in top if e.kind == "line")
    assert len(b.Filleted(straight, 1).faces) == 18
    for r in (2, 1.5):
        rounded = obox((0, 0, 0), 10, 20, 5, "b")
        rounded.Fillet([edge_near(rounded, x) for x in VERTICAL], r)
        theirs = px3occ.Box((0, 0, 0), 10, 20, 5, id="b")
        theirs.Fillet([edge_near(theirs, x) for x in VERTICAL], r)
        tops = [next(e for e in p.edges if e.kind == "line" and abs(e.start[2] - 5) < 1e-9 and abs(e.end[2] - 5) < 1e-9) for p in (rounded, theirs)]
        cut = rounded.Chamfered(tops[0], 1)
        assert len(cut.faces) == 18 and sorted(f.kind for f in cut.faces).count("cone") == 4
        assert cut.mass == pytest.approx(theirs.Chamfered(tops[1], 1).mass, rel=1e-9)
        sound(cut)
    c = obox((0, 0, 0), 10, 20, 5, "c")
    rounded = c.Filleted(edge_near(c, (5, 0, 5)), 1)
    assert len(c.faces) == 6 and len(rounded.faces) == 7 and rounded.id != c.id
    assert c.Chamfer(edge_near(c, (5, 0, 5)), 1) is c and len(c.faces) == 7


# test_px3_ids.py's fillet cases
def test_a_fillet_numbers_its_faces_in_the_order_the_edges_came_and_call_after_call():
    box_ = obox((0, 0, 0), 10, 10, 10, "b")
    first, second = box_.edges[0], box_.edges[5]
    ends = first.center, second.center
    box_.Fillet([first, second], 1, id="round")
    new = {plain(f): f for f in box_.faces if not plain(f).startswith("b.")}
    assert sorted(new) == ["round.Face.1", "round.Face.2"]
    for face, at in ((new["round.Face.1"], ends[0]), (new["round.Face.2"], ends[1])):
        assert math.dist(face.center, at) < 1.0
    assert {f"b.Face.{k}" for k in range(1, 7)} <= {plain(f) for f in box_.faces}
    every = [plain(v) for v in (*box_.faces, *box_.edges, *box_.vertices)]
    assert len(every) == len(set(every)) and all(i.startswith(("b.", "round.")) for i in every)
    box_ = obox((0, 0, 0), 10, 10, 10, "b")
    front, back, left = (edge_near(box_, p) for p in ((5, 0, 10), (5, 10, 10), (0, 5, 10)))
    once = box_.Filleted(front, 1, id="r1")
    twice = once.Filleted(edge_near(once, back.center), 1, id="r2")
    assert plain(max(twice.faces, key=lambda f: f.center[2])) == "b.Face.6"
    assert sorted(i for i in (plain(f) for f in twice.faces) if not i.startswith("b.")) == ["r1.Face.1", "r2.Face.1"]
    cut = box_.Chamfered(left, 1, id="cut")
    assert "cut.Face.1" in [plain(f) for f in cut.faces] and len(box_.faces) == 6


def test_three_chamfers_of_two_lengths_at_one_corner_as_the_common_part_of_each_alone():
    corner = [(5, 0, 10), (0, 5, 10), (0, 0, 5)]
    box_ = obox((0, 0, 0), 10, 10, 10, "b")
    together = box_.Chamfered([edge_near(box_, p) for p in corner], 1, d2=2)
    alone = [obox((0, 0, 0), 10, 10, 10, f"b{k}") for k in range(3)]
    alone = [b.Chamfered(edge_near(b, p), 1, d2=2) for b, p in zip(alone, corner)]
    common = OWN._Intersect(alone, True, None)
    assert len(together.solids) == 1
    assert together.mass == pytest.approx(common.mass, rel=1e-12)
    assert len(together.faces) == 9


def test_rounding_errors_and_what_is_not_own_yet():
    b = obox((0, 0, 0), 10, 20, 5, "b")
    e = edge_near(b, (5, 0, 5))
    with pytest.raises(ValueError, match=r"^Fillet: b\.Edge\.\d+ is an edge of another part"):
        obox((0, 0, 0), 10, 20, 5, "b").Filleted(e, 1)
    with pytest.raises(ValueError, match=r"^Fillet: r = 0, a size is positive"):
        b.Filleted(e, 0)
    with pytest.raises(TypeError, match=r"^Fillet: .* is no edge of a px3\.Shape"):
        b.Filleted(b.faces[0], 1)
    with pytest.raises(NotImplementedError, match="varying radius"):
        b.Filleted(e, [((0, 0, 5), 1), ((10, 0, 5), 2)])
    with pytest.raises(TypeError, match=r"^Chamfer: give d2= or angle=, not both"):
        b.Chamfered(e, 1, d2=2, angle=30)
    with pytest.raises(ValueError, match=r"^Chamfer: angle = 90, the angle is in \(0, 90\) degrees"):
        b.Chamfered(e, 1, angle=90)
    assert len(b.Chamfered([edge_near(b, x) for x in VERTICAL], 1, angle=30).faces) == len(b.faces) + 4
    rod = ocyl((0, 0, 0), 5, 10, "rod")
    rim = max((x for x in rod.edges if x.kind == "circle"), key=lambda x: x.center[2])
    with pytest.raises(ValueError, match=r"^Fillet: ") as raised:
        rod.Filleted(rim, 6)
    print("rod rim r 6:", raised.value)
    assert re.search(r"\bedge (\S+\.)?" + re.escape(plain(rim)) + r"\b", str(raised.value))
    with pytest.raises(ValueError, match=r"^Chamfer: ") as raised:
        rod.Chamfered(rim, 6)
    print("rod rim chamfer 6:", raised.value)
    pin = own(M._CylinderSolid((0.0, -10.0, 9.0), (0.0, 1.0, 0.0), X, 2, 20), "pin")
    crossed = OWN._Unify([ocyl((0, 0, 0), 5, 10, "rod"), pin], True, None)
    # the edge between the two cylinders: a chamfer that is neither a plane nor a cone
    assert 0 < sum(sound(crossed.Chamfered(edge_near(crossed, (0, 5, 7)), 0.5))) != pytest.approx(crossed.mass, rel=1e-6)


# M9: patterns and the part tree on the own kernel, against px3occ by place
def by_place(ours, theirs, edges_by_place=True, faces_by_place=True, center=True):
    """faces by place (else, after a Boolean that merges or orders faces its own way, by kind, area and centre), solids by
    id, edges by place or their kept ids"""
    scale = max(abs(c) for corner in theirs.bounding_box for c in corner)
    assert flat(ours.bounding_box) == pytest.approx(flat(theirs.bounding_box), abs=2 * OCC_GAP + REL * scale)
    assert close(ours.mass, theirs.mass, scale**3) and (not center or close(ours.center, theirs.center, scale))
    edges = [e for e in theirs.edges if e.kind != "other"]
    assert (ours.kind, len(ours.solids), len(ours.faces), len(ours.edges), len(ours.vertices)) == \
        (theirs.kind, len(theirs.solids), len(theirs.faces), len(edges), len(theirs.vertices))
    assert sorted(s._local for s in ours.solids) == sorted(s._local for s in theirs.solids)
    if not faces_by_place:
        assert close(ordered((f.mass, f.center) for f in ours.faces), ordered((f.mass, f.center) for f in theirs.faces), scale)
        print("faces own:", [f._local for f in ours.faces], "px3occ:", [f._local for f in theirs.faces])
        return
    assert [(f.kind, f._local) for f in ours.faces] == [(f.kind, f._local) for f in theirs.faces]
    for a, b in zip(ours.faces, theirs.faces):
        assert close(a.mass, b.mass, scale**2) and close(a.center, b.center, scale)
    if edges_by_place:
        assert [e._local for e in ours.edges] == [e._local for e in edges]
    else:
        print("edges own:", [e._local for e in ours.edges], "px3occ:", [e._local for e in edges])
        assert sorted(e._local for e in ours.edges if not e._local.startswith("LinearPattern")) == \
            sorted(e._local for e in edges if not e._local.startswith("LinearPattern"))
    assert close(ordered((e.mass, e.center) for e in ours.edges), ordered((e.mass, e.center) for e in edges), scale)


def cubes(size=1.0, at=(0, 0, 0)):
    return obox(at, size, size, size, "boss"), px3occ.Box(at, size, size, size, id="boss")


AXIS = ((0, 0, 0), (0, 0, 1))
PATTERNS = {
    "row": lambda p: px3occ.LinearPattern(p, (1, 0, 0), 3, 2, id="row"),
    "grid": lambda p: px3occ.LinearPattern(p, (1, 0, 0), 3, 2, (0, 1, 0), 2, 2, skip=[(1, 1)], id="grid"),
    "uneven": lambda p: px3occ.LinearPattern(p, (1, 0, 0), 3, [2, 3], id="uneven"),
    "back": lambda p: px3occ.LinearPattern(p, (2, 0, 0), 3, 3, reverse=True, skip=1, id="back"),
    "gap": lambda p: px3occ.LinearPattern(p, (1, 0, 0), 4, 5, skip=2, unify=False, id="gap"),
    "ring": lambda p: px3occ.CircularPattern(p, AXIS, 4, id="ring"),
    "half": lambda p: px3occ.CircularPattern(p, AXIS, 3, angle=90, skip=1, id="half"),
    "steps": lambda p: px3occ.CircularPattern(p, AXIS, 3, angle=[90, 180], unify=False, id="steps"),
}


@pytest.mark.parametrize("name", PATTERNS)
def test_a_pattern_of_an_own_part_reads_as_px3occ_s_by_place(name):
    ours, theirs = cubes(1.0, (1, 1, 0) if name in ("ring", "half", "steps") else (0, 0, 0))
    a, b = PATTERNS[name](ours), PATTERNS[name](theirs)
    assert isinstance(a, OWN.Shape)
    # px3occ's compound of turned copies measures its center off (0.5, 0.479, 0.521); the own the three cubes' mean
    by_place(a, b, center=name != "steps")
    if name == "steps":
        assert a.center == pytest.approx((0.5, 0.5, 0.5), abs=1e-12)


def test_overlapping_and_loose_own_patterns():
    ours, theirs = cubes()
    a, b = (px3occ.LinearPattern(p, (1, 0, 0), 3, 0.5) for p in (ours, theirs))
    assert len(a.solids) == 1 and len(a.faces) == 6 and a.mass == pytest.approx(2, rel=1e-9)
    by_place(a, b, edges_by_place=False, faces_by_place=False)
    # the faces on one surface merged, the first operand's id kept; px3occ keeps a piece's (boss.Face.1.2)
    scope = a.faces[-1]._local.split(".")[0] + "." + a.faces[-1]._local.split(".")[1]
    assert sorted(f._local for f in a.faces) == sorted([f"boss.Face.{k}" for k in (1, 2, 4, 5, 6)] + [f"{scope}.2.boss.Face.3"])
    loose = px3occ.LinearPattern(ours, (1, 0, 0), 3, 0.5, unify=False)
    assert loose.kind == "compound" and len(loose.solids) == 3


def test_a_loose_own_pattern_subtracted_from_a_plate():
    loose = px3occ.LinearPattern(cubes()[0], (1, 0, 0), 3, 0.5, unify=False)
    plate = obox((-1, -1, 0), 5, 3, 1, "plate")
    assert OWN._Subtract([plate, loose], True, None).mass == pytest.approx(13, rel=1e-9)


def test_own_pattern_directions_from_own_edges_and_the_errors():
    ours, _ = cubes()
    edge = [e for e in ours.edges if abs(e.center[1]) < 1e-9 and abs(e.center[2]) < 1e-9][0]
    (x0, _, _), (x1, _, _) = px3occ.LinearPattern(ours, edge, 2, 2).bounding_box
    assert x1 - x0 == pytest.approx(3, abs=1e-9)
    post = ocyl((0, 0, 0), 0.1, 5, "post")
    axis = [e for e in post.edges if e.kind == "line"][0]
    assert len(px3occ.CircularPattern(obox((1, 1, 0), 1, 1, 1, "c"), axis, 2).solids) == 2
    with pytest.raises(ValueError, match=r"^LinearPattern\(skip=\): \(0, 0\) is the part itself"):
        px3occ.LinearPattern(ours, (1, 0, 0), 2, 2, (0, 1, 0), 2, 2, skip=(0, 0))
    with pytest.raises(ValueError, match=r"^LinearPattern\(dir\): the direction is \(0, 0, 0\)"):
        px3occ.LinearPattern(ours, (0, 0, 0), 2, 2)
    with pytest.raises(TypeError, match=r"^CircularPattern\(axis\)"):
        px3occ.CircularPattern(ours, px.H, 2)
    with pytest.raises(ValueError, match=r"^CircularPattern\(axis\): the edge is a circle"):
        px3occ.CircularPattern(ours, [e for e in post.edges if e.kind == "circle"][0], 2)


def test_own_pattern_ids_by_step_and_the_original_keeps_its_own():
    ours, _ = cubes(2.0)
    row = px3occ.LinearPattern(ours, (1, 0, 0), 3, 5, id="row")
    assert sorted(s._local for s in row.solids) == ["boss.Solid.1", "row.1.boss.Solid.1", "row.2.boss.Solid.1"]
    grid = px3occ.LinearPattern(ours, (1, 0, 0), 2, 5, (0, 1, 0), 2, 5, skip=(1, 1), unify=False, id="grid")
    assert sorted(s._local for s in grid.solids) == ["boss.Solid.1", "grid.0.1.boss.Solid.1", "grid.1.0.boss.Solid.1"]
    assert [f._local for f in ours.faces] == [f"boss.Face.{k}" for k in range(1, 7)]


def own_cylinder(base, r, h, id=None):
    return ocyl(base, r, h, id or "Cylinder.1")


def own_box(corner, l, w, h, id=None):
    return obox(corner, l, w, h, id or "Box.1")


def own_px3():
    import types
    from planex._partbody import _OwnPart
    names = {k: getattr(px3occ, k) for k in dir(px3occ) if not k.startswith("__")}
    names.update(Part=_OwnPart, Box=own_box, Cylinder=own_cylinder, Shape=OWN.Shape,
                 Unify=lambda parts, multithreaded=True, *, id=None: OWN._Unify(parts, True, id))
    return types.SimpleNamespace(**names)


def suite(file):
    import importlib.util
    import pathlib
    spec = importlib.util.spec_from_file_location(f"own_{file}", pathlib.Path(__file__).parent / f"{file}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


PART_TESTS = [
    ("test_px3_part", "test_a_part_is_numbered_when_made_and_takes_an_id"),
    ("test_px3_part", "test_features_and_sketches_are_numbered_within_the_part_behind_its_id"),
    ("test_px3_part", "test_a_sketch_on_a_face_id_a_pocket_by_the_sketchs_id_and_a_fillet_by_edge_ids_chain"),
    ("test_px3_part", "test_a_second_pad_unites_and_what_only_it_brings_keeps_its_ids"),
    ("test_px3_part", "test_parts_are_bodies_combined_by_booleans_and_the_shape_is_a_copy"),
    ("test_px3_part", "test_renaming_the_part_moves_its_ids"),
    ("test_px3_part", "test_a_value_changed_rebuilds_from_its_feature_and_the_later_ones_follow"),
    ("test_px3_part", "test_a_sketch_on_a_face_follows_it_and_a_pocket_by_its_id_too"),
    ("test_px3_part", "test_a_sketch_changed_directly_enters_with_update_and_warns_before"),
    ("test_px3_part", "test_formulas_drive_values_from_parameters_other_values_and_sketch_dimensions"),
    ("test_px3_part", "test_a_lost_link_raises_and_nothing_changes"),
    ("test_px3_part", "test_features_are_edited_deleted_deactivated_and_activated"),
    ("test_px3_part_tree", "test_a_sketch_on_a_face_view_follows_the_face_like_one_by_id"),
    ("test_px3_part_tree", "test_deleting_a_feature_in_the_middle_rebuilds_the_later_ones"),
    ("test_px3_part_tree", "test_delete_is_refused_while_a_sketch_or_a_formula_uses_the_feature"),
    ("test_px3_part_tree", "test_a_failing_rebuild_changes_nothing_whatever_started_it"),
    ("test_px3_part_tree", "test_formula_errors_name_what_is_wrong_and_add_nothing"),
    ("test_px3_part_tree", "test_inputs_from_outside_are_checked"),
    ("test_px3_part_tree", "test_a_sketch_goes_on_a_plane_or_a_planar_face"),
    ("test_px3_part_tree", "test_a_sketch_whose_face_is_gone_stops_the_rebuild_and_nothing_moves"),
    ("test_px3_part_tree", "test_a_parameter_update_whose_rebuild_fails_leaves_everything_as_it_was"),
    ("test_px3_part_tree", "test_own_ids_on_a_part_stay_through_its_rebuilds_and_links_by_feature_id_still_find_them"),
    ("test_px3_part_tree", "test_a_later_feature_may_remove_an_own_id_but_a_change_that_loses_it_raises_and_changes_nothing"),
    ("test_px3_part_tree", "test_names_colors_and_mesh_sizes_on_a_part_stay_through_its_rebuilds"),
    ("test_px3_part_tree", "test_a_change_that_loses_a_named_element_raises_and_changes_nothing"),
    ("test_px3_part_tree", "test_a_setting_on_all_faces_belongs_to_the_part_and_follows_its_changes"),
]


@pytest.mark.parametrize("file,name", PART_TESTS, ids=[n for _, n in PART_TESTS])
def test_the_part_tree_s_tests_pass_on_the_own_kernel(file, name, monkeypatch):
    module = suite(file)
    monkeypatch.setattr(module, "px3", own_px3())
    getattr(module, name)()


def parts_both(build):
    from planex._partbody import _OwnPart
    return build(_OwnPart), build(px3occ.Part)


def bracket(kind):
    part = kind(id="bracket")
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(40, 30)
    part.Pad(sk, 8)
    lid = part.Sketch("Pad.1.Face.-1")
    lid.Move((15, 10)).Rectangle(10, 10)
    part.Pocket("Sketch.-1", 2)
    part.Pad(part.QuickSketch(px.Plane(px.XY, (0, 0, 8))).Move((0, 0)).Rectangle(5, 5), 3)
    return part.Fillet("Pad.1.Edge.1", 1).Chamfer("Pad.1.Edge.3", 0.5)


def merged_side(ids):
    """px3occ's ids as the own gives them where faces on one surface merge: the body's id, not the
    boss's, and the whole face's, not a piece's"""
    return sorted(re.sub(r"^(Pad\.1\.Face\.\d+)\.\d+$", r"\1", i).replace("Pad.2.Face.2", "Pad.1.Face.2").replace("Pad.2.Face.5", "Pad.1.Face.5")
                  for i in ids)


def test_an_own_part_s_body_reads_as_px3occ_s_through_its_rebuilds():
    ours, theirs = parts_both(bracket)
    assert [f.id for f in ours.features] == [f.id for f in theirs.features]
    for step in range(3):
        if step == 1:
            for part in (ours, theirs):
                part.Update({"Pad.1.length": 12, "Fillet.1.r": 2})
        if step == 2:
            for part in (ours, theirs):
                part.Delete("Pad.2")
        by_place(ours.shape, theirs.shape, edges_by_place=False, faces_by_place=False)
        # the boss's sides lie on the block's (or the boss sinks into it): the own merged face keeps the body's whole id
        assert sorted(f._local for f in ours.faces) == merged_side(f._local for f in theirs.faces)


def test_an_own_part_raises_for_what_is_not_own_yet():
    from planex._partbody import _OwnPart
    part = _OwnPart()
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(40, 30)
    part.Pad(sk, 8)
    part.Line((0, 0, 0), (1, 0, 0))
    count = len(part.features)
    for call in (lambda: part.Draft("Pad.1.Face.2", 5, "Pad.1.Face.1"),
                 lambda: part.Add(px3occ.Box((0, 0, 0), 1, 1, 1))):
        with pytest.raises(NotImplementedError, match="not on px3's own kernel yet"):
            call()
    assert len(part.features) == count
    with pytest.raises(NotImplementedError, match="not on px3's own kernel yet"):
        part.edges[0]._reference


# M10: Shell, Thickness and ThickSurface on the own kernel, against px3occ by place
def top_of(part):
    return part.faces.Max(px.z)


def bottom_of(part):
    return part.faces.Min(px.z)


def same_ids(ours, theirs, made):
    """faces by place with their ids and names, solids by place (the own solid keeps its id, px3occ's OCC reports a new
    one: the M1d), edges and vertices by count and place (the call's new ones numbered in each kernel's own
    order)"""
    a, b = places(ours, made), places(theirs, made)
    assert ours.mass == pytest.approx(theirs.mass, rel=REL)
    assert [x[0] for x in a["solids"]] == [x[0] for x in b["solids"]] and a["faces"] == b["faces"]
    assert [e[0] for e in a["edges"]] == [e[0] for e in b["edges"]] and [v[0] for v in a["vertices"]] == [v[0] for v in b["vertices"]]
    if a["edges"] != b["edges"]:
        print("edge ids by place differ: own", [x for x in a["edges"] if x not in b["edges"]], "px3occ", [x for x in b["edges"] if x not in a["edges"]])


SHELLS = {
    "top opened": (lambda p: top_of(p), 1, {}),
    "top opened, the bottom 2 thick": (lambda p: top_of(p), 1, {"others": "bottom"}),
    "closed": (lambda p: [], 1, {}),
    "front opened": (lambda p: p.faces.Min(px.y), 1, {}),
}


@pytest.mark.parametrize("name", list(SHELLS))
def test_a_shell_reads_as_px3occ_s_by_place(name):
    faces, t, kwargs = SHELLS[name]
    parts = [kernel_box(k) for k in (OWN, px3occ)]
    made = []
    for p in parts:
        given = dict(kwargs)
        if given.get("others") == "bottom":
            given["others"] = [(bottom_of(p)[0], 2)]
        made.append(px3occ.Shell(p, faces(p), t, **given, id="wall"))
    ours, theirs = made
    assert isinstance(ours, OWN.Shape) and ours.id != parts[0].id
    same_ids(ours, theirs, ("wall.Edge", "wall.Vertex"))


def test_a_shell_numbers_its_walls_by_face_and_its_rim_keeps_the_opened_face_s_id():
    box_ = obox((0, 0, 0), 10, 10, 10, "b")
    box_.faces[5].name = "lid"
    hollow = px3occ.Shell(box_, box_.faces[5], 1, id="wall")
    assert [plain(f) for f in hollow.faces if plain(f).startswith("wall.")] == [f"wall.Face.{k}" for k in range(1, 6)]
    assert {f"b.Face.{k}" for k in range(1, 7)} == {plain(f) for f in hollow.faces if plain(f).startswith("b.")}
    walls = [f for f in hollow.faces if plain(f).startswith("wall.")]
    outer = {plain(f): f for f in hollow.faces if plain(f).startswith("b.")}
    for k, wall in enumerate(walls):
        source = outer[f"b.Face.{k + 1}"]
        assert max(abs(a - b) for a, b in zip(wall.center, source.center)) <= 1 + 1e-9
    rim = outer["b.Face.6"]
    assert rim.name == "lid" and rim.mass == pytest.approx(100 - 64, rel=REL)
    every = [plain(v) for v in (*hollow.faces, *hollow.edges, *hollow.vertices)]
    assert len(every) == len(set(every))


def test_shell_values_and_errors_on_the_own_kernel():
    b = kernel_box(OWN)
    # the opened face stays in its plane (px3occ grows it: 738)
    assert px3occ.Shell(b, top_of(b), 1, outside=0.5).mass == pytest.approx(694.5, rel=REL)
    big = obox((0, 0, 0), 60, 40, 30, "big")
    assert px3occ.Shell(big, top_of(big), 2, outside=1).mass == pytest.approx(62 * 42 * 31 - 56 * 36 * 28, rel=REL)
    with pytest.raises(TypeError, match=r"^Shell\(corners=\): px\.Sharp or px\.Round"):
        px3occ.Shell(b, top_of(b), 1, corners=px.Flat)
    with pytest.raises(ValueError, match=r"^Shell: Face\.\d+ is a face of another part"):
        px3occ.Shell(kernel_box(OWN), top_of(b), 1)
    with pytest.raises(ValueError, match=r"^Shell: t = 0, a size is positive"):
        px3occ.Shell(b, top_of(b), 0)
    rounded = px3occ.Shell(b, [], 1, outside=0.5, corners=px.Round)
    assert rounded.mass == pytest.approx(946.012534494509, rel=1e-9)
    print("closed round shell:", rounded.mass, len(rounded.faces), [plain(f) for f in rounded.faces])


def test_a_shell_of_a_merged_union_is_exact():
    united = OWN._Unify([obox((0, 0, 0), 10, 10, 10, "a"), obox((10, 0, 0), 10, 10, 10, "b")], True, None)
    hollow = px3occ.Shell(united, top_of(united), 1)
    assert hollow.mass == pytest.approx(20 * 10 * 10 - 18 * 8 * 9, rel=REL)


THICKNESSES = {
    "top out": (lambda: kernel_box, lambda p: top_of(p), 2),
    "top in": (lambda: kernel_box, lambda p: top_of(p), -1),
    "two sides": (lambda: kernel_box, lambda p: [p.faces.Max(px.x)[0], p.faces.Max(px.y)[0]], 3),
    "every face": (lambda: kernel_box, lambda p: list(p.faces), 1),
}


@pytest.mark.parametrize("name", list(THICKNESSES))
def test_a_thickness_reads_as_px3occ_s_by_place(name):
    kind, faces, t = THICKNESSES[name]
    parts = [kind()(k) for k in (OWN, px3occ)]
    for p in parts:
        p.faces[1].name = "front"
    ours, theirs = (px3occ.Thickness(p, faces(p), t) for p in parts)
    assert isinstance(ours, OWN.Shape) and ours.id != parts[0].id
    same_ids(ours, theirs, ())
    assert sorted(plain(f) for f in ours.faces) == [f"b.Face.{k}" for k in range(1, 7)]
    assert sorted(plain(x) for x in (*ours.edges, *ours.vertices)) == sorted(plain(x) for x in (*parts[0].edges, *parts[0].vertices))


def own_ring():
    return OWN._Subtract([ocyl((0, 0, 0), 60, 16, "outer"), ocyl((0, 0, 0), 30, 16, "inner")], True, None)


def test_thickness_moves_a_face_with_holes_and_a_pipe_s_outside():
    ring = own_ring()
    thick = px3occ.Thickness(ring, top_of(ring), 1.5)
    assert len(thick.solids) == 1 and thick.mass - ring.mass == pytest.approx(math.pi * (60**2 - 30**2) * 1.5, rel=REL)
    assert thick.bounding_box[1][2] == pytest.approx(17.5)
    plate_ = OWN._Subtract([obox((0, 0, 0), 10, 20, 5, "p"), ocyl((5, 10, 0), 2, 5, "hole")], True, None)
    thinner = px3occ.Thickness(plate_, top_of(plate_), -1)
    assert len(thinner.solids) == 1 and plate_.mass - thinner.mass == pytest.approx(200 - 4 * math.pi, rel=REL)
    theirs = px3occ.Box((0, 0, 0), 10, 20, 5, id="p") - px3occ.Cylinder((5, 10, 0), 2, 5, id="hole")
    same_ids(thinner, px3occ.Thickness(theirs, top_of(theirs), -1), ())
    bore = ocyl((0, 0, -21), 40, 346, "bore")
    flanged = OWN._Subtract([OWN._Unify([ocyl((0, 0, 0), 49, 304, "tube"), ocyl((0, 0, -20), 100, 20, "f1"), ocyl((0, 0, 304), 100, 20, "f2")],
                                        True, None), bore], True, None)
    pipe = OWN._Subtract([ocyl((0, 0, 0), 49, 304, "tube"), bore], True, None)
    ring_ = math.pi * (52**2 - 49**2) * 304
    for part in (pipe, flanged):
        outside = max(part.faces(kind="cylinder"), key=lambda f: f.mass)
        thick = px3occ.Thickness(part, outside, 3)
        assert len(thick.solids) == 1 and thick.mass - part.mass == pytest.approx(ring_, rel=REL)
        assert len(thick.faces) == len(part.faces)
        thinner = px3occ.Thickness(part, outside, -3)
        assert part.mass - thinner.mass == pytest.approx(math.pi * (49**2 - 46**2) * 304, rel=REL)


def test_thickness_errors_and_refusals_on_the_own_kernel():
    b = kernel_box(OWN)
    with pytest.raises(ValueError, match=r"^Thickness: t = 0"):
        px3occ.Thickness(b, top_of(b), 0)
    with pytest.raises(TypeError, match=r"^Thickness\(corners=\): px\.Sharp or px\.Round"):
        px3occ.Thickness(b, top_of(b), 1, corners=px.Flat)


# cases px3occ builds (or OCC cannot), built by the own kernel
def test_a_shell_with_two_opened_faces_sharing_an_edge_reads_as_px3occ_s():
    parts = [kernel_box(k) for k in (OWN, px3occ)]
    ours, theirs = (px3occ.Shell(p, [top_of(p)[0], p.faces.Min(px.y)[0]], 1, id="wall") for p in parts)
    assert ours.mass == pytest.approx(1000 - 8 * 19 * 4, rel=REL) and len(ours.faces) == 10
    sound(ours)
    same_ids(ours, theirs, ("wall.Edge", "wall.Vertex"))


def test_a_round_thickness_of_two_faces_is_px3occ_s():
    blocks = [obox((0, 0, 0), 40, 40, 20, "block"), px3occ.Box((0, 0, 0), 40, 40, 20, id="block")]
    ours, theirs = (px3occ.Thickness(b, [b.faces.Max(px.x)[0], b.faces.Max(px.y)[0]], 5, corners=px.Round) for b in blocks)
    assert theirs.mass == pytest.approx(40392.699081698716, rel=1e-12)
    assert ours.mass == pytest.approx(theirs.mass, rel=REL) and ours.mass == pytest.approx(40000 + 125 * math.pi, rel=REL)
    assert len(ours.faces) == len(theirs.faces) == 7
    sound(ours)


def necked_pipe(kernel):
    if kernel is OWN:
        body = OWN._Unify([ocyl((0, 0, 0), 49, 304, "tube"), ocyl((0, 0, 304), 100, 20, "f")], True, None)
    else:
        body = px3occ.Cylinder((0, 0, 0), 49, 304, id="tube") + px3occ.Cylinder((0, 0, 304), 100, 20, id="f")
    necked = body.Filleted([e for e in body.edges if e.kind == "circle" and abs(e.radius - 49) < 1e-9 and e.center[2] > 300], 6)
    return necked, [f for f in necked.faces if f.kind == "cylinder" and abs(f.bounding_box[1][0] - 49) < 1e-9]


def test_a_moved_face_tangent_to_one_that_stays_gets_px3occ_s_band_and_warning():
    told = []
    for kernel in (OWN, px3occ):
        necked, pipe = necked_pipe(kernel)
        with pytest.warns(px.PlanexWarning, match="meet tangentially; the first of each moves by 3, the second stays, and a band joins them") as caught:
            made = px3occ.Thickness(necked, pipe, 3)
        told.append([re.sub(r"Fillet\.\d+\.", "Fillet.", str(w.message)) for w in caught if "meet tangentially" in str(w.message)])
        if kernel is OWN:
            ours = made
            before = necked.mass
        else:
            theirs = made
    assert theirs.mass == pytest.approx(3207490.145887077786, rel=1e-12)
    assert ours.mass == pytest.approx(theirs.mass, rel=REL) and ours.mass - before == pytest.approx(math.pi * (52**2 - 49**2) * 298, rel=REL)
    assert len(ours.faces) == len(theirs.faces) == 7
    assert told[0] == told[1], told
    sound(ours)


def test_a_round_shell_grown_beside_its_opened_face_is_exact():
    big = obox((0, 0, 0), 60, 40, 30, "big")
    hollow = px3occ.Shell(big, top_of(big), 2, outside=1, corners=px.Round)
    assert hollow.mass == pytest.approx(60 * 40 * 30 + 2400 + 6000 - 56 * 36 * 28 + 242 * math.pi / 3, rel=REL)
    assert len(hollow.faces) == 23
    sound(hollow)
    # OCC rounds the grown part but leaves no hollow
    theirs = px3occ.Box((0, 0, 0), 60, 40, 30, id="big")
    with pytest.raises(ValueError, match="leaves no hollow"):
        px3occ.Shell(theirs, top_of(theirs), 2, outside=1, corners=px.Round)


def enclosure(kernel):
    enc = obox((0, 0, 0), 120, 80, 40, "enc") if kernel is OWN else px3occ.Box((0, 0, 0), 120, 80, 40, id="enc")
    enc = enc.Filleted([e for e in enc.edges if e.kind == "line" and e.start[2] != e.end[2]], 8)
    return enc.Filleted([e for e in enc.edges if max(e.start[2], e.end[2]) < 1e-9], 3)


def test_a_housing_shelled_thicker_than_its_fillets_is_exact():
    ours, theirs = (px3occ.Shell(p, top_of(p), 4) for p in (enclosure(OWN), enclosure(px3occ)))
    # the bottom's fillets vanish: the hollow 112 x 72 x 36, its upright edges rounded 4
    hand = enclosure(OWN).mass - (112 * 72 - (4 - math.pi) * 16) * 36
    assert ours.mass == pytest.approx(hand, rel=REL)
    print("housing t 4: own", ours.mass, "px3occ", theirs.mass, "hand", hand)
    sound(ours)
    # the bottom's wall 4, its fillets' 2.5: each keeps its wall, bands join them inside
    enc = enclosure(OWN)
    with pytest.warns(px.PlanexWarning, match=r"meet tangentially; each face keeps its wall and a band joins the two walls inside"):
        banded = px3occ.Shell(enc, top_of(enc), 2.5, others=[(bottom_of(enc)[0], 4)])
    # the uniform t 2.5 shell, 1.5 more under the bottom's flat face (114 x 74, its corners rounded 5)
    uniform = px3occ.Shell(enc, top_of(enc), 2.5)
    assert banded.mass == pytest.approx(uniform.mass + 1.5 * (114 * 74 - (4 - math.pi) * 25), rel=REL)
    assert len(banded.solids) == 1 and len(banded.faces) == 43
    sound(banded)


def test_a_shell_wall_of_its_own_beside_a_tangent_face_gets_a_band():
    b = obox((0, 0, 0), 40, 30, 20, "b")
    b = b.Filleted([e for e in b.edges if e.kind == "line" and all(abs(q[0] - 40) < 1e-9 and abs(q[1] - 30) < 1e-9 for q in (e.start, e.end))], 5)
    side = [f for f in b.faces if f.kind == "plane" and abs(f.bounding_box[0][0] - 40) < 1e-9]
    with pytest.warns(px.PlanexWarning, match=r"b\.Face\.\d \(3\) and Fillet\.\d+\.Face\.1 \(2\) meet tangentially") as caught:
        hollow = px3occ.Shell(b, top_of(b), 2, others=[(side[0], 3)])
    # the hollow 18 high: x 2..35 by y 2..28, x 35..37 by y 2..25, the fillet's quarter of radius 3; the band 1 wide at y 25
    assert hollow.mass == pytest.approx(24000 - (25 - 25 * math.pi / 4) * 20 - 18 * (33 * 26 + 2 * 23 + 9 * math.pi / 4), rel=REL)
    assert len([w for w in caught if "meet tangentially" in str(w.message)]) == 1 and len(hollow.faces) == 14
    sound(hollow)


def own_skin(id=None):
    line = px.QuickSketch()
    line.Move((2, 0)).Line((2, 5))
    return OWN._RevolvedSurface(line, O, (0, 1, 0), 360, 0, id)


def test_a_thick_surface_reads_as_px3occ_s():
    skin = own_skin()
    skin.faces[0].name = "skin"
    one, other, both = px3occ.ThickSurface(skin, 1), px3occ.ThickSurface(skin, 0, 1), px3occ.ThickSurface(skin, 1, 1)
    assert isinstance(one, OWN.Shape) and one.id != skin.id
    assert sorted([one.mass, other.mass]) == pytest.approx([15 * math.pi, 25 * math.pi], rel=REL)
    assert both.kind == "solid" and both.mass == pytest.approx(40 * math.pi, rel=REL)
    assert sum(f.name == "skin" for f in one.faces) == 2
    with pytest.raises(ValueError, match=r"^ThickSurface: t = 0, t2 = 0; each is at least 0, not both 0"):
        px3occ.ThickSurface(skin, 0)
    with pytest.raises(ValueError, match=r"^ThickSurface: the part is a solid"):
        px3occ.ThickSurface(kernel_box(OWN), 1)
    line = px.QuickSketch()
    line.Move((2, 0)).Line((2, 5))
    theirs = px3occ.ThickSurface(px3occ.Revolve(line, px.V, solid=False, id="skin"), 1, 1, id="thick")
    ours = px3occ.ThickSurface(own_skin("skin"), 1, 1, id="thick")
    print("thick surface ids: own", sorted(plain(f) for f in ours.faces), "px3occ", sorted(plain(f) for f in theirs.faces))
    a, b = places(ours, ("thick.Edge", "thick.Vertex")), places(theirs, ("thick.Edge", "thick.Vertex"))
    assert [f[0] for f in a["faces"]] == [f[0] for f in b["faces"]] and ours.mass == pytest.approx(theirs.mass, rel=REL)
    if a["faces"] != b["faces"]:
        print("thick surface face ids by place: own", a["faces"], "px3occ", b["faces"])


def test_an_offset_copy_moves_the_faces_alone():
    b = box()
    top = max(b._faces, key=lambda f: f.center[2])
    for d, z in ((2.0, 7.0), (-2.0, 3.0)):
        sheet = OWN._OffsetFaces(b, top, d, px.Sharp, None)
        assert sheet.kind == "shell" and len(sheet._faces) == 1
        assert sheet._faces[0].mass == pytest.approx(200, rel=REL) and sheet._faces[0].center[2] == pytest.approx(z, rel=REL)
    assert OWN._OffsetFaces(b, b._faces, 1.0, px.Sharp, None).mass == pytest.approx(12 * 22 * 7, rel=REL)
    sides = [f for f in b._faces if any(f.center == pytest.approx(c, abs=1e-9) for c in ((10.0, 10.0, 2.5), (5.0, 0.0, 2.5)))]
    assert len(sides) == 2
    assert sorted(f.mass for f in OWN._OffsetFaces(b, sides, 1.0, px.Sharp, None)._faces) == pytest.approx([55, 105], rel=REL)
    with pytest.raises(ValueError, match=r"^Offset: d = 0, a distance is finite and not 0"):
        OWN._OffsetFaces(b, top, 0.0, px.Sharp, None)


def test_an_offset_copy_of_a_lofted_face_is_exact():
    from planex._partbody import _OwnPart
    part = _OwnPart(id="Side")
    part.Spline([(0.0, 900.0, 200.0), (0.0, 950.0, 500.0), (0.0, 900.0, 900.0)], id="S0")
    part.Spline([(1000.0, 900.0, 200.0), (1000.0, 960.0, 500.0), (1000.0, 905.0, 900.0)], id="S1")
    part.MultiSections(["S0", "S1"], solid=False)
    sheet = part.shape
    base = sheet._faces[0].mass
    for d in (4.0, -4.0):
        moved = OWN._OffsetFaces(sheet, sheet._faces, d, px.Sharp, None)
        assert [f.kind for f in moved._faces] == ["offset"]
        assert (moved._faces[0].mass - base) * d > 0.0


def lofted_panel():
    from planex._partbody import _OwnPart
    part = _OwnPart(id="Side")
    part.Spline([(0.0, 900.0, 200.0), (0.0, 950.0, 500.0), (0.0, 900.0, 900.0)], id="S0")
    part.Spline([(1000.0, 900.0, 200.0), (1000.0, 960.0, 500.0), (1000.0, 905.0, 900.0)], id="S1")
    part.MultiSections(["S0", "S1"], solid=False)
    return part.shape


def test_a_lofted_face_thickens_with_sides_along_its_normals():
    # the skins at -t2 and t, the sides swept along the normals at the borders; V = A (t + t2) +
    # (t^2 - t2^2) int H + (t^3 + t2^3) / 3 int K, so both sides alike give 4 A but for int K (about 0.03 here)
    sheet = lofted_panel()
    area = sheet._faces[0].mass
    both = OWN._ThickSurface(sheet, 2.0, 2.0, px.Sharp, None)
    assert both.kind == "solid" and sorted(f.kind for f in both._faces) == ["offset", "offset", "swept", "swept", "swept", "swept"]
    assert both.mass == pytest.approx(4.0 * area, rel=1e-6)
    out, into = OWN._ThickSurface(sheet, 4.0, 0.0, px.Sharp, None).mass, OWN._ThickSurface(sheet, 0.0, 4.0, px.Sharp, None).mass
    assert out + into == pytest.approx(8.0 * area, rel=1e-6) and out > 4.0 * area > into


def test_a_thickness_not_proven_free_of_running_into_itself_is_refused():
    with pytest.raises(ValueError, match=r"^ThickSurface: face .* thickened by 2000: that it does not run into itself is not proven"):
        OWN._ThickSurface(lofted_panel(), 2000.0, 0.0, px.Sharp, None)


def test_fillet_and_side_faces_export_to_occ_fitted():
    # the rolling ball's face and a thick surface's sides as B-splines within 5e-8
    for part in (rolled(), OWN._ThickSurface(lofted_panel(), 2.0, 2.0, px.Sharp, None)):
        theirs = px3occ.FromOCC(part.ToOCCShape())
        assert theirs.mass == pytest.approx(part.mass, rel=1e-6)
        assert sorted(round(f.mass, 3) for f in theirs.faces) == pytest.approx(sorted(round(f.mass, 3) for f in part._faces), rel=1e-5)


def test_an_own_part_shells_and_thickens_as_px3occ_s():
    def build(kind):
        part = kind(id="box")
        sk = part.Sketch(px.XY)
        sk.Move((0, 0)).Rectangle(40, 30)
        part.Pad(sk, 8)
        part.Thickness("Pad.1.Face.-1", 2)
        part.Shell("Pad.1.Face.-1", 1)
        return part
    ours, theirs = parts_both(build)
    assert [f.id for f in ours.features] == [f.id for f in theirs.features]
    # the walls in the order of the part's faces: px3occ's Thickness hands OCC's face order on
    same_ids(ours.shape, theirs.shape, ("Shell.1.Face", "Shell.1.Edge", "Shell.1.Vertex"))
    outer = [f for f in ours.shape.faces if not plain(f).startswith("Shell.")]
    walls = [f for f in ours.shape.faces if plain(f).startswith("Shell.")]
    by_wall = {plain(w): min(outer, key=lambda f: math.dist(f.center, w.center) if f.kind == w.kind else math.inf) for w in walls}
    assert [outer.index(by_wall[f"Shell.1.Face.{k}"]) for k in range(1, len(walls) + 1)] == sorted(outer.index(f) for f in by_wall.values())
    print("part's faces before the shell: own", [plain(f) for f in outer], "px3occ", [plain(f) for f in theirs.shape.faces if not plain(f).startswith("Shell.")])


# M11: Split, Trim and Pad/Pocket up to a curved face on the own kernel, against px3occ by place (test_px3_patterns.py,
# test_px3_imprint.py, test_px3_features.py); pieces in the order of their centres
def by_centre(parts):
    return sorted(parts, key=lambda p: (round(p.mass, 6), *(round(c, 6) for c in p.center)))


def same_pieces(ours, theirs, ids=True):
    """per piece in centre order: mass, centre, box, counts, the faces' ids (ids=False: printed) and kinds by area and
    centre, the edges' ids printed where they differ"""
    ours, theirs = by_centre(ours), by_centre(theirs)
    assert len(ours) == len(theirs)
    for a, b in zip(ours, theirs):
        scale = max(abs(c) for corner in b.bounding_box for c in corner)
        assert close(a.mass, b.mass, scale**3) and close(a.center, b.center, scale)
        assert flat(a.bounding_box) == pytest.approx(flat(b.bounding_box), abs=2 * OCC_GAP + REL * scale)
        assert (len(a.solids), len(a.faces), len(a.edges), len(a.vertices)) == (len(b.solids), len(b.faces), len(b.edges), len(b.vertices))
        faces = lambda p: sorted(((round(f.mass, 6), *(round(c, 6) + 0.0 for c in f.center)), f.kind, plain(f)) for f in p.faces)
        assert [x[:2] for x in faces(a)] == [x[:2] for x in faces(b)]
        if ids:
            assert faces(a) == faces(b)
        elif faces(a) != faces(b):
            print("face ids differ: own", [x[2] for x in faces(a)], "px3occ", [x[2] for x in faces(b)])
        if sorted(plain(e) for e in a.edges) != sorted(plain(e) for e in b.edges):
            print("edge ids differ: own", sorted(plain(e) for e in a.edges), "px3occ", sorted(plain(e) for e in b.edges))


def kernel_cube(kernel):
    return obox((0, 0, 0), 10, 10, 10, "c") if kernel is OWN else px3occ.Box((0, 0, 0), 10, 10, 10, id="c")


def test_split_and_trim_by_a_plane_read_as_px3occ_s():
    plane = px.Plane(px.XY, (0, 0, 4))
    same_pieces(kernel_cube(OWN).Split(plane, id="s"), kernel_cube(px3occ).Split(plane, id="s"))
    for kwargs, mass in [({"keep_left": True}, 600), ({"keep_right": True}, 400), ({"keep_smallest": True}, 400), ({"keep_largest": True}, 600),
                         ({"keep_closest_to": (0, 0, 9)}, 600), ({"remove_closest_to": (0, 0, 9)}, 400)]:
        ours, theirs = kernel_cube(OWN).Trim(plane, id="tr", **kwargs), kernel_cube(px3occ).Trim(plane, id="tr", **kwargs)
        assert ours.mass == pytest.approx(mass, rel=REL)
        same_pieces([ours], [theirs])
    far = obox((20, 20, 3), 1, 1, 1, "far").faces.Max(px.z)[0]
    assert kernel_cube(OWN).Trim(far, keep_left=True).mass == pytest.approx(600, rel=REL)
    under = obox((20, 20, 3), 1, 1, 1, "far").faces.Min(px.z)[0]
    assert kernel_cube(OWN).Trim(under, keep_left=True).mass == pytest.approx(300, rel=REL)
    with pytest.raises(ValueError, match=r"^Trim: give exactly one of"):
        kernel_cube(OWN).Trim(plane, keep_left=True, keep_largest=True)


def test_split_and_trim_by_a_curved_face_read_as_px3occ_s():
    ours, theirs = kernel_cube(OWN), kernel_cube(px3occ)
    skin = ocyl((5, 5, -1), 3, 12, "k").faces(kind="cylinder")
    occ_skin = px3occ.Faces(px3occ.Cylinder((5, 5, -1), 3, 12, id="k").faces(kind="cylinder"))
    pieces = ours.Split(skin, id="s")
    assert sorted(p.mass for p in pieces) == pytest.approx([90 * math.pi, 1000 - 90 * math.pi], rel=1e-9)
    same_pieces(pieces, theirs.Split(occ_skin, id="s"))
    assert ours.Trim(skin, keep_left=True).mass == pytest.approx(1000 - 90 * math.pi, rel=1e-9)
    assert ours.Trim(skin, keep_right=True).mass == pytest.approx(90 * math.pi, rel=1e-9)
    ball = own(M._SphereSolid((50.0, 50.0, 50.0), Z, X, 1), "ball")
    with pytest.warns(px.PlanexWarning, match="Split: the cutter separates nothing"):
        unchanged = ours.Split(ball.faces[0])
    assert len(unchanged) == 1 and unchanged[0].mass == pytest.approx(1000, rel=1e-12)
    with pytest.warns(px.PlanexWarning, match="Trim: the cutter separates nothing"):
        assert ours.Trim(ball, keep_left=True).mass == pytest.approx(1000, rel=1e-12)


def test_a_solid_part_cuts_another_with_its_faces():
    ours = kernel_cube(OWN).Split(obox((5, -1, -1), 10, 12, 12, "cutter"), id="s")
    theirs = kernel_cube(px3occ).Split(px3occ.Box((5, -1, -1), 10, 12, 12, id="cutter"), id="s")
    assert sorted(p.mass for p in ours) == pytest.approx([500, 500], rel=REL)
    same_pieces(ours, theirs)


def test_a_surface_splits_and_trims_by_a_plane():
    skin = own_skin("tube")
    plane = px.Plane(px.XZ, (0, 2, 0))
    left = 1 if plane.normal[1] > 0 else -1
    pieces = skin.Split(plane, id="s")
    assert sorted(p.mass for p in pieces) == pytest.approx([8 * math.pi, 12 * math.pi], rel=1e-9)
    assert all(len(p.solids) == 0 for p in pieces)
    assert skin.Trim(plane, keep_left=True).mass == pytest.approx((12 if left > 0 else 8) * math.pi, rel=1e-9)
    assert skin.Trim(plane, keep_largest=True).mass == pytest.approx(12 * math.pi, rel=1e-9)


def test_curves_as_cutters_and_imprints_are_not_own_yet():
    cube = kernel_cube(OWN)
    for call in (lambda: cube.Split(cube.edges[0]), lambda: cube.Imprinted(px.Move((0, 0)).Line(5, 5)),
                 lambda: cube.Trim(px.Move((0, 0)).Line(5, 5), keep_largest=True)):
        with pytest.raises(NotImplementedError, match="not on px3's own kernel yet"):
            call()
    with pytest.raises(ValueError, match="Imprint: the curves are edges or wires"):
        cube.Imprinted(obox((0, 0, 5), 1, 1, 1, "x"))


def test_a_prism_ends_on_a_curved_face_as_px3occ_s():
    def square(z, x, y, size):
        return px.Move((x, y), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(size, size).Face()
    rod = own(M._CylinderSolid(O, X, (0.0, 1.0, 0.0), 5, 20), "rod")
    occ_rod = px3occ.Cylinder((0, 0, 0), 5, 20, plane=px.YZ, id="rod")
    up = OWN.Pad(square(-10, 9, -1, 2), until=rod.faces(kind="cylinder"), id="p")
    assert up.mass == pytest.approx(2 * (20 - math.sqrt(24) - 25 * math.asin(0.2)), rel=1e-7)
    same_pieces([up], [px3occ.Pad(square(-10, 9, -1, 2), until=occ_rod.faces(kind="cylinder"), id="p")])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        slot = OWN.Pocket(rod, square(10, 9, -1, 2), until=px.last, id="q")
    assert rod.mass - slot.mass == pytest.approx(4 * (math.sqrt(24) + 25 * math.asin(0.2)), rel=1e-7)
    # the own prism's faces in the pad order (start cap, sides, end cap); px3occ's OCC prism to a face its own
    same_pieces([slot], [px3occ.Pocket(occ_rod, square(10, 9, -1, 2), until=px.last, id="q")], ids=False)
    with pytest.raises(ValueError, match=r"^Pad\(until=, offset=\): offset= with a curved face is not available yet"):
        OWN.Pad(square(-10, 9, -1, 2), until=rod.faces(kind="cylinder"), offset=1)


def test_an_own_part_trims_by_a_plane():
    from planex._partbody import _OwnPart
    part = _OwnPart()
    sk = part.Sketch(px.XY)
    sk.Move((0, 0)).Rectangle(40, 30)
    part.Pad(sk, 8)
    part.Trim(px.Plane(px.XY, (0, 0, 4)), keep_left=True)
    assert part.shape.mass == pytest.approx(40 * 30 * 4, rel=REL)



# px3.MultiSections(ruled=True) through the own kernel's ruled loft, against px3occ's (OCC's ThruSections, ruled)
def _square(z, size, turn=0.0):
    plane = px.Plane(px.XY, (0, 0, z))
    if turn:
        plane = plane.Rotated((0, 0, z), dir=(0, 0, 1), angle=turn)
    return px.Move((-size / 2, -size / 2), plane=plane).Rectangle(size, size).Face()


def _circle(z, r, turn=0.0):
    plane = px.Plane(px.XY, (0, 0, z))
    if turn:
        plane = plane.Rotated((0, 0, z), dir=(0, 0, 1), angle=turn)
    return px.Circle((0, 0), r, plane=plane).Face()


RULED_LOFTS = {
    "two squares": (lambda: [_square(0, 10), _square(5, 10)], "vertices", 500.0),
    "a twisted square": (lambda: [_square(0, 10), _square(10, 10, 45)], "vertices", None),
    "a square to a circle": (lambda: [_square(0, 10), _circle(10, 5, 225)], "ratio", None),
    "a cone to a point": (lambda: [_circle(0, 3), (0.0, 0.0, 6.0)], "auto", 18.0 * math.pi),
}


# open): the circle's quarter arcs matched at equal parameters of the own rational arcs, OCC's of
# its own conversion: 1.2e-3 of the volume apart
@pytest.mark.parametrize("name", [pytest.param(n, marks=pytest.mark.xfail(strict=True, reason="an arc's parameter in a ruled face"))
                                  if n == "a square to a circle" else n for n in RULED_LOFTS])
def test_a_ruled_multi_sections_solid_is_px3occ_s(name):
    sections, kind, exact = RULED_LOFTS[name]
    ours = OWN._MultiSections(sections(), [None] * 2, [], True, kind, None, None, None)
    coupling = {"vertices": px3occ.Vertices, "ratio": px3occ.Ratio, "auto": px.Auto}[kind]
    theirs = px3occ.MultiSections(sections(), ruled=True, coupling=coupling)
    print(name, "own", ours.mass, [f.kind for f in ours.faces], "px3occ", theirs.mass, [f.kind for f in theirs.faces])
    assert ours.mass == pytest.approx(theirs.mass, rel=1e-9)
    assert len(ours.faces) == len(theirs.faces)
    if exact:
        assert ours.mass == pytest.approx(exact, rel=1e-12)


# a coupling point inside a spline: the lower square's extra vertex at x = 1 on its top side falls inside the upper
# square's top side, a straight spline; split there on its exact curve, every ruling vertical: the prism's volume
def test_a_ruled_loft_couples_a_point_inside_a_spline_side():
    lower, upper = px.Plane(px.XY, (0, 0, 0)), px.Plane(px.XY, (0, 0, 5))
    a = px.Face(px.Wire([px.Line((-5, -5), (5, -5), plane=lower), px.Line((5, -5), (5, 5), plane=lower), px.Line((5, 5), (1, 5), plane=lower),
                         px.Line((1, 5), (-5, 5), plane=lower), px.Line((-5, 5), (-5, -5), plane=lower)]))
    top = px.BSpline([(5, 5), (0, 5), (-5, 5)], [0, 0, 0, 1, 1, 1], 2, [1.0] * 3, False, upper)
    b = px.Face(px.Wire([px.Line((-5, -5), (5, -5), plane=upper), px.Line((5, -5), (5, 5), plane=upper), top, px.Line((-5, 5), (-5, -5), plane=upper)]))
    ours = OWN._MultiSections([a, b], [None] * 2, [], True, "ratio", None, None, None)
    assert M._SolidOut(ours._shape)["problems"] == []
    assert ours.mass == pytest.approx(500.0, rel=1e-12)
    assert ours.mass == pytest.approx(px3occ.MultiSections([a, b], ruled=True, coupling=px3occ.Ratio).mass, rel=1e-9)


# the own smooth loft (px3.MultiSections, ruled=False): the research notes' hand values (lofts_multisection.md section 5),
# canonical kinds from the inputs; px3occ (OCC's approximating ThruSections) for the faces' count
def _smooth(sections, kind="auto"):
    return OWN._MultiSections(sections, [None] * len(sections), [], False, kind, None, None, None)


SMOOTH_LOFTS = {
    "5.1 prism": (lambda: [_square(0, 10), _square(5, 10)], 500.0, ["plane"] * 6),
    "5.2 frustum": (lambda: [_square(0, 10), _square(5, 6)], 980.0 / 3.0, ["plane"] * 6),
    "5.3 cone": (lambda: [_circle(0, 2), _circle(5, 1)], 35.0 * math.pi / 3.0, ["plane", "cone", "plane"]),
    "5.3 cylinder": (lambda: [_circle(0, 1), _circle(10, 1)], 10.0 * math.pi, ["plane", "cylinder", "plane"]),
    "5.4 pyramid": (lambda: [_square(0, 10), (0.0, 0.0, 5.0)], 500.0 / 3.0, ["plane"] * 5),
    "5.4 cone to a point": (lambda: [_circle(0, 1), (0.0, 0.0, 7.0)], 7.0 * math.pi / 3.0, ["plane", "cone"]),
    "5.6 three circles": (lambda: [_circle(0, 1), _circle(1, 2), _circle(2, 1)], 86.0 * math.pi / 15.0, ["plane", "bspline", "plane"]),
}


@pytest.mark.parametrize("name", SMOOTH_LOFTS)
def test_a_smooth_loft_has_the_hand_value(name):
    sections, exact, kinds = SMOOTH_LOFTS[name]
    ours = _smooth(sections())
    out = M._SolidOut(ours._shape)
    theirs = px3occ.MultiSections(sections())
    print(name, "own", ours.mass, [f.kind for f in ours.faces], "px3occ", theirs.mass, [f.kind for f in theirs.faces])
    assert out["problems"] == []
    assert ours.mass == pytest.approx(exact, rel=1e-12)
    assert [f.kind for f in ours.faces] == kinds
    assert len(ours.faces) == len(theirs.faces)


def test_a_ruled_cone_loft_is_a_cone():
    ours = OWN._MultiSections([_circle(0, 2), _circle(5, 1)], [None] * 2, [], True, "auto", None, None, None)
    assert [f.kind for f in ours.faces] == ["plane", "cone", "plane"]
    assert ours.mass == pytest.approx(35.0 * math.pi / 3.0, rel=1e-12)


def test_a_loft_whose_weights_turn_negative_is_refused():
    def section(z, w):
        return px.BSpline([(0, 0), (1, 1), (2, 0)], [0, 0, 0, 1, 1, 1], 2, [1.0, w, 1.0], False, px.Plane(px.XY, (0, 0, z)))
    with pytest.raises(ValueError, match=r"^MultiSections: the surface through the sections' weights turns zero or negative between sections"):
        _smooth([section(0, 10.0), section(1, 0.01), section(2, 10.0)])


def test_a_loft_that_folds_back_is_refused():
    with pytest.raises(ValueError, match=r"^MultiSections: the surface folds through itself or turns back between sections"):
        _smooth([_circle(0, 1), _circle(2, 1), _circle(1, 1)])


# 5.11: circles r = 1 at z = 0 on the cylinder r = 1 below and r = 2 at z = 1 on the cylinder r = 2 above, tangent to both
# with the derivative across of length 1 (tension 1 / L, L the averaged total chord of the rational circles' pole rows:
# five on the circle, sqrt 2 apart, four corners sqrt 3): r(z) = 1 + 3 z^2 - 2 z^3, V = 83 pi / 35, the rims' normals
# horizontal
def test_a_loft_leaves_and_meets_cylinders_tangent():
    below = M._CylinderSolid((0.0, 0.0, -1.0), Z, X, 1.0, 1.0)
    above = M._CylinderSolid((0.0, 0.0, 1.0), Z, X, 2.0, 1.0)
    tension = 9.0 / (5.0 * 2**0.5 + 4.0 * 3**0.5)
    part = OWN._Loft([_circle(0, 1), _circle(1, 2)], "auto", False, [(below, 1, 1, tension), (above, 1, 1, tension)], [])
    assert M._SolidOut(part._shape)["problems"] == []
    assert [f.kind for f in part.faces] == ["plane", "bspline", "plane"]
    assert part.mass == pytest.approx(83.0 * math.pi / 35.0, rel=1e-12)
    for point, normal in M._FaceNormalsAt(part._shape, 1, [(s, t) for s in (0.0, 0.1, 0.35, 0.8) for t in (0.0, 1.0)]):
        print(point, normal)
        assert abs(normal[2]) <= 1e-15 * math.hypot(*normal)


def test_a_loft_tangent_and_curved_to_a_sphere():
    ball = M._SphereSolid((0.0, 0.0, 0.0), Z, X, 1.0)
    part = OWN._Loft([_circle(0, 1), _circle(2, 0.5)], "auto", False, [(ball, 0, 2, 1.0), None], [])
    assert M._SolidOut(part._shape)["problems"] == []
    for point, normal in M._FaceNormalsAt(part._shape, 1, [(s, 0.0) for s in (0.0, 0.2, 0.6)]):
        # on the equator the sphere's normal is radial: the loft's is too
        assert abs(normal[2]) <= 1e-15 * math.hypot(*normal)


def test_continuity_to_a_face_not_about_the_section_is_refused():
    off = M._CylinderSolid((0.5, 0.0, -1.0), Z, X, 1.0, 1.0)
    with pytest.raises(ValueError, match=r"^Loft\(face 1\): the section does not lie on face 1$"):
        OWN._Loft([_circle(0, 1), _circle(1, 2)], "auto", False, [(off, 1, 1, 1.0), None], [])



def test_continuity_to_a_cylinder_the_section_does_not_lie_on_is_refused():
    wider = M._CylinderSolid((0.0, 0.0, -1.0), Z, X, 1.5, 1.0)
    with pytest.raises(ValueError, match=r"^Loft\(face 1\): the section does not lie on face 1$"):
        OWN._Loft([_circle(0, 1), _circle(1, 2)], "auto", False, [(wider, 1, 1, 1.0), None], [])


# the cone r = 2 at z = -1 to r = 1 at z = 0: its top circle lies on it (within the last bits: the cone stores its half
# angle), a circle of r = 1.2 there does not
def test_continuity_to_a_cone_the_section_does_not_lie_on_is_refused():
    cone = M._ConeSolid((0.0, 0.0, -1.0), Z, X, 2.0, 1.0, 1.0)
    part = OWN._Loft([_circle(0, 1), _circle(1, 0.8)], "auto", False, [(cone, 1, 1, 1.0), None], [])
    assert M._SolidOut(part._shape)["problems"] == []
    with pytest.raises(ValueError, match=r"^Loft\(face 1\): the section does not lie on face 1$"):
        OWN._Loft([_circle(0, 1.2), _circle(1, 2)], "auto", False, [(cone, 1, 1, 1.0), None], [])

# a section of four arcs through points computed from r cos a, r sin a (their radii off r by their last bits) leaves an own
# cylinder of radius r tangent: the own faces' on-face test within the last bits
def test_a_computed_circle_section_leaves_an_own_cylinder_tangent():
    r = 0.7
    plane = px.Plane(px.XY, (0, 0, 0))
    p = [(r * math.cos(math.radians(a)), r * math.sin(math.radians(a))) for a in (30, 120, 210, 300)]
    section = px.Face(px.Wire([px.Arc(p[k], p[(k + 1) % 4], (0.0, 0.0), plane=plane) for k in range(4)]))
    cylinder = M._CylinderSolid((0.0, 0.0, -1.0), Z, X, r, 1.0)
    part = OWN._Loft([section, _circle(1, 1.1)], "auto", False, [(cylinder, 1, 1, 1.0), None], [])
    assert M._SolidOut(part._shape)["problems"] == []


# the Gordon sum of two sections and guides through their vertices
def _quadratic(a, b, c):
    return (2, [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], [a, b, c], [])


def _straight(a, b):
    return (1, [0.0, 0.0, 1.0, 1.0], [a, b], [])


def test_a_gordon_loft_is_the_parabolic_cylinder():
    h = 1.0
    sections = [px.Wire([px.Line((0, 0), (1, 0), plane=px.Plane(px.XZ, (0, y, 0)))]) for y in (0, 1)]
    guides = [_quadratic((x, 0.0, 0.0), (x, 0.5, 2.0 * h), (x, 1.0, 0.0)) for x in (0.0, 1.0)]
    part = OWN._Loft(sections, "auto", False, [None, None], guides)
    assert M._SolidOut(part._shape)["problems"] == []
    for (x, y, z), _ in M._FaceNormalsAt(part._shape, 0, [(s, t) for s in (0.0, 0.3, 1.0) for t in (0.0, 0.25, 0.5, 0.9)]):
        assert z == pytest.approx(4.0 * h * y * (1.0 - y), abs=1e-15)
    a = 4.0 * h
    assert part.faces[0].mass == pytest.approx(0.5 * math.sqrt(1.0 + a * a) + math.asinh(a) / (2.0 * a), rel=1e-9)


def _corner_guides(low, high, bulge=None):
    out = []
    for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        a, b = (sx * low, sy * low, 0.0), (sx * high, sy * high, 10.0 if bulge else 5.0)
        out.append(_quadratic(a, (sx * bulge, sy * bulge, 5.0), b) if bulge else _straight(a, b))
    return out


@pytest.mark.parametrize("name, sections, guides, exact", [
    ("5.9 bulged square", lambda: [_square(0, 10), _square(10, 10)], _corner_guides(5.0, 5.0, 7.0), 1288.0),
    ("the frustum", lambda: [_square(0, 10), _square(5, 6)], _corner_guides(5.0, 3.0), 980.0 / 3.0),
])
def test_a_gordon_loft_has_the_hand_value(name, sections, guides, exact):
    part = OWN._Loft(sections(), "auto", False, [None, None], guides)
    print(name, part.mass, [f.kind for f in part.faces])
    assert M._SolidOut(part._shape)["problems"] == []
    assert part.mass == pytest.approx(exact, rel=1e-12)


def test_a_gordon_loft_of_quarter_arcs_and_straight_guides_is_the_cone():
    def circle(z, r):
        p = [(r, 0), (0, r), (-r, 0), (0, -r)]
        return px.Wire([px.Arc(p[k], p[(k + 1) % 4], (0, 0), plane=px.Plane(px.XY, (0, 0, z))) for k in range(4)])
    guides = [_straight((2.0 * c, 2.0 * s, 0.0), (c, s, 5.0)) for c, s in ((1, 0), (0, 1), (-1, 0), (0, -1))]
    part = OWN._Loft([circle(0, 2.0), circle(5, 1.0)], "auto", False, [None, None], guides)
    assert M._SolidOut(part._shape)["problems"] == []
    assert sum(f.mass for f in part.faces) == pytest.approx(3.0 * math.pi * 26**0.5, rel=1e-9)
    for k in range(4):
        for (x, y, z), _ in M._FaceNormalsAt(part._shape, k, [(s, t) for s in (0.1, 0.5) for t in (0.2, 0.7)]):
            assert math.hypot(x, y) == pytest.approx(2.0 - z / 5.0, abs=1e-14)


def test_a_guide_off_the_vertices_is_refused():
    guides = _corner_guides(5.0, 3.0)
    guides[1] = _straight((5.0, 0.0, 0.0), (3.0, 0.0, 5.0))
    with pytest.raises(ValueError, match=r"^Loft\(guides\): guide 2 does not run from a vertex of the first section"):
        OWN._Loft([_square(0, 10), _square(5, 6)], "auto", False, [None, None], guides)


# centripetal spacing, every section met: coaxial circles r = 1 at z = 0, 1, 3 lie at v = 0,
# 1 / (1 + sqrt 2), 1 (the square roots of the steps 1 and 2), the middle one on the face's line v = const there
def test_a_loft_spaces_its_sections_centripetally():
    part = _smooth([_circle(0, 1), _circle(1, 1), _circle(3, 1)])
    assert part.mass == pytest.approx(3.0 * math.pi, rel=1e-12)
    for (x, y, z), _ in M._FaceNormalsAt(part._shape, 1, [(s, 1.0 / (1.0 + 2**0.5)) for s in (0.0, 0.3, 0.8)]):
        assert (z, math.hypot(x, y)) == pytest.approx((1.0, 1.0), abs=1e-14)


# unit (e) round 2, step A: guides over three sections (the Gordon sum at the guides' mean crossing fractions, decision
# 0584 item 7); the squares 10, 12, 10 at z = 0, 5, 10 with 5.9's quadratic corner guides crossing the middle square's
# corners at t = 1/2 (a root on its plane): every z-section a square of half-width 5 + 0.04 z (10 - z), V = 1288
def test_a_gordon_loft_over_three_sections_has_the_hand_value():
    part = OWN._Loft([_square(0, 10), _square(5, 12), _square(10, 10)], "auto", False, [None, None], _corner_guides(5.0, 5.0, 7.0))
    assert M._SolidOut(part._shape)["problems"] == []
    assert part.mass == pytest.approx(1288.0, rel=1e-12)


# the same network, each guide the same curve split at the middle square's corner and parametrised differently there
# (a knot of full multiplicity at a = 3/8, 1/2, 5/8, 7/16): the sections at the mean v1 = 31/64, each guide moved onto
# it by the monotone cubic Hermite r (slopes min(d0, d1), ends the chords') and composed exactly; the sides then the
# ruled faces (1 - s) G0(v) + s G1(v) between neighbouring guides, V = 1000/3 + (1/3) sum of S . (S_s x S_v) over them,
# integrated exactly here in fractions
_MISALIGNED = (0.375, 0.5, 0.625, 0.4375)
_CORNERS = ((-1, -1), (1, -1), (1, 1), (-1, 1))


def _split_guide(sx, sy, a):
    half = [(sx * 5.0, sy * 5.0, 0.0), (sx * 6.0, sy * 6.0, 2.5), (sx * 6.0, sy * 6.0, 5.0), (sx * 6.0, sy * 6.0, 7.5), (sx * 5.0, sy * 5.0, 10.0)]
    return (2, [0.0, 0.0, 0.0, a, a, 1.0, 1.0, 1.0], half, [])


def _misaligned_volume():
    from fractions import Fraction as Fr
    from math import comb

    def power(bezier):
        n = len(bezier) - 1
        out = [Fr(0)] * (n + 1)
        for i, b in enumerate(bezier):
            for k in range(n - i + 1):
                out[i + k] += comb(n, i) * comb(n - i, k) * (-1) ** k * b
        return out

    def plus(a, b):
        return [(a[k] if k < len(a) else 0) + (b[k] if k < len(b) else 0) for k in range(max(len(a), len(b)))]

    def times(a, b):
        out = [Fr(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out

    def scaled(a, k):
        return [x * k for x in a]

    def derived(a):
        return [k * a[k] for k in range(1, len(a))] or [Fr(0)]

    def cross(a, b):
        return [plus(times(a[1], b[2]), scaled(times(a[2], b[1]), -1)), plus(times(a[2], b[0]), scaled(times(a[0], b[2]), -1)),
                plus(times(a[0], b[1]), scaled(times(a[1], b[0]), -1))]

    def dot(a, b):
        return plus(plus(times(a[0], b[0]), times(a[1], b[1])), times(a[2], b[2]))

    def integral(a):
        return sum(x / (k + 1) for k, x in enumerate(a))

    v1 = sum(Fr(a) for a in _MISALIGNED) / 4
    pieces = []
    for (sx, sy), a in zip(_CORNERS, _MISALIGNED):
        a = Fr(a)
        poles = [[Fr(c) for c in p] for p in _split_guide(sx, sy, 0.0)[2]]
        d0, d1 = a / v1, (1 - a) / (1 - v1)
        m = (d0, min(d0, d1), d1)
        r = [[0, v1 * m[0] / 3, a - v1 * m[1] / 3, a], [a, a + (1 - v1) * m[1] / 3, 1 - (1 - v1) * m[2] / 3, 1]]
        lam = [power([x / a for x in r[0]]), power([(x - a) / (1 - a) for x in r[1]])]
        guide = []
        for k, (p0, p1, p2) in enumerate((poles[0:3], poles[2:5])):
            l, rest = lam[k], plus([Fr(1)], scaled(lam[k], -1))
            guide.append([plus(plus(scaled(times(rest, rest), p0[c]), scaled(times(times(rest, l), [Fr(2)]), p1[c])), scaled(times(l, l), p2[c])) for c in range(3)])
        pieces.append(guide)
    total = Fr(0)
    for g in range(4):
        for k in range(2):
            a, b = pieces[g][k], pieces[(g + 1) % 4][k]
            ab = [plus(b[c], scaled(a[c], -1)) for c in range(3)]
            da, db = [derived(x) for x in a], [derived(x) for x in b]
            total += (integral(dot(a, cross(ab, da))) + integral(dot(b, cross(ab, db)))) / 3
            total += (integral(dot(a, cross(ab, db))) + integral(dot(b, cross(ab, da)))) / 6
    return float(Fr(1000, 3) + total / 3)


def test_a_gordon_loft_of_misaligned_guides_is_composed_exactly():
    guides = [_split_guide(sx, sy, a) for (sx, sy), a in zip(_CORNERS, _MISALIGNED)]
    part = OWN._Loft([_square(0, 10), _square(5, 12), _square(10, 10)], "auto", False, [None, None], guides)
    exact = _misaligned_volume()
    print("misaligned", part.mass, exact, [f.kind for f in part.faces])
    assert M._SolidOut(part._shape)["problems"] == []
    assert part.mass == pytest.approx(exact, rel=1e-12)
    for (x, y, z), _ in M._FaceNormalsAt(part._shape, 1, [(s, t) for s in (0.0, 1.0) for t in (0.0, 1.0)]):
        assert (abs(x), abs(y), z) in {(5.0, 5.0, 0.0), (5.0, 5.0, 10.0)}


# three rectangles 10 x 6, 6 x 6, 10 x 6 at z = 0, 2, 10 with px3.MultiSections' guides= as planex Wires: polylines in the
# planes y = +-3 through the corners, kinked at the middle one (the guides' own through points, at v = 1/2): the sides
# planar, V = 12 (int_0^2 (5 - z) dz + int_2^10 (3 + (z - 2) / 4) dz) = 480
def test_a_multi_sections_solid_with_guides_over_three_sections():
    def guide(sx, sy):
        plane = px.Plane(px.XZ, (0, sy * 3.0, 0))
        return px.Wire([px.Line((sx * 5.0, 0.0), (sx * 3.0, 2.0), plane=plane), px.Line((sx * 3.0, 2.0), (sx * 5.0, 10.0), plane=plane)])
    sections = [_rectangle(0, 10, 6), _rectangle(2, 6, 6), _rectangle(10, 10, 6)]
    part = OWN._MultiSections(sections, [None] * 3, [], False, "auto", None, [guide(sx, sy) for sx, sy in _CORNERS], None)
    print("three sections", part.mass, [f.kind for f in part.faces])
    assert M._SolidOut(part._shape)["problems"] == []
    assert part.mass == pytest.approx(480.0, rel=1e-12)


def test_a_guide_off_an_inner_sections_vertex_is_refused():
    guides = _corner_guides(5.0, 5.0, 7.0)
    guides[1] = _quadratic((5.0, -5.0, 0.0), (7.2, -7.0, 5.0), (5.0, -5.0, 10.0))
    with pytest.raises(ValueError, match=r"^Loft\(guides\): guide 2 does not cross section 2 at its coupled vertex"):
        OWN._Loft([_square(0, 10), _square(5, 12), _square(10, 10)], "auto", False, [None, None], guides)


# step B: spines. 5.10: circles r = 1 normal to a quarter arc of radius 5 at its ends and
# middle (their planes' x along the radius): the frame the arc's rotation exactly, a quarter torus, V = 5 pi^2 / 2
def _spine_circle(angle):
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    if angle == 0:
        c, s = 1.0, 0.0
    if angle == 90:
        c, s = 0.0, 1.0
    return px.Circle((0, 0), 1.0, plane=px.Plane(origin=(5.0 * c, 0.0, 5.0 * s), normal=(-s, 0.0, c), axis=(c, 0.0, s))).Face()


def test_a_loft_along_an_arc_spine_is_the_torus():
    spine = px.Wire([px.Arc((5, 0), (0, 5), (0, 0), plane=px.Plane(px.XZ, (0, 0, 0)))])
    part = OWN._MultiSections([_spine_circle(a) for a in (0, 45, 90)], [None] * 3, [], False, "auto", spine, None, None)
    print("torus", part.mass, [f.kind for f in part.faces])
    assert M._SolidOut(part._shape)["problems"] == []
    assert part.mass == pytest.approx(5.0 * math.pi**2 / 2.0, rel=1e-12)


def test_a_straight_spine_is_no_spine():
    sections = [_circle(0, 1), _circle(1, 2), _circle(2, 1)]
    spine = px.Wire([px.Line((0, 0), (0, 2), plane=px.Plane(px.XZ, (0, 0, 0)))])
    plain = OWN._MultiSections(sections, [None] * 3, [], False, "auto", None, None, None)
    along = OWN._MultiSections(sections, [None] * 3, [], False, "auto", spine, None, None)
    assert along.mass == plain.mass
    at = [(s, t) for s in (0.0, 0.3, 0.7) for t in (0.0, 0.4, 1.0)]
    assert M._FaceNormalsAt(along._shape, 1, at) == M._FaceNormalsAt(plain._shape, 1, at)


# a bent spine (a quadratic from (0, 0, 0) to (0, 0, 10) bulging to x = 1/2): built; the same with the top circle's plane
# turned half a turn about its normal (its x along -x) refused
def test_a_spine_whose_frame_turns_half_a_turn_is_refused():
    spine = px.Wire([px.BSpline([(0, 0), (1, 5), (0, 10)], [0, 0, 0, 1, 1, 1], 2, [1.0, 1.0, 1.0], False, px.Plane(px.XZ, (0, 0, 0)))])
    bottom = _circle(0, 1)
    top = px.Circle((0, 0), 1.0, plane=px.Plane(origin=(0.0, 0.0, 10.0), normal=(0.0, 0.0, 1.0), axis=(1.0, 0.0, 0.0))).Face()
    part = OWN._MultiSections([bottom, top], [None] * 2, [], False, "auto", spine, None, None)
    print("bent spine", part.mass, [f.kind for f in part.faces])
    assert M._SolidOut(part._shape)["problems"] == []
    turned = px.Circle((0, 0), 1.0, plane=px.Plane(origin=(0.0, 0.0, 10.0), normal=(0.0, 0.0, 1.0), axis=(-1.0, 0.0, 0.0))).Face()
    with pytest.raises(ValueError, match=r"^MultiSections\(spine\): the frame turns through a half turn or more between sections 1 and 2; add a section between them$"):
        OWN._MultiSections([bottom, turned], [None] * 2, [], False, "auto", spine, None, None)


# a spine through the sections' centres, its last point the last section's centre on a tilted plane (normal along the
# spine's end tangent): the stations found by knowing (the spine's own end points), not by a root on the plane
def test_a_spine_ending_at_a_tilted_sections_centre_finds_it_by_knowing():
    spine = px.Wire([px.BSpline([(0, 0), (1, 5), (0.3, 10.7)], [0, 0, 0, 1, 1, 1], 2, [1.0, 1.0, 1.0], False, px.Plane(px.XZ, (0, 0, 0)))])
    length = math.hypot(0.7, 5.7)
    top = px.Circle((0, 0), 1.0, plane=px.Plane(origin=(0.3, 0.0, 10.7), normal=(-0.7 / length, 0.0, 5.7 / length), axis=(5.7 / length, 0.0, 0.7 / length))).Face()
    part = OWN._MultiSections([_circle(0, 1), top], [None] * 2, [], False, "auto", spine, None, None)
    print("tilted end", part.mass, [f.kind for f in part.faces])
    assert M._SolidOut(part._shape)["problems"] == []
    assert math.pi * 10.0 < part.mass < math.pi * 11.5


# face sections whose circle of four arcs px.Face joins into two edges, between rectangles: px.Auto couples sections of
# other edge counts by length ratio, each length fraction one coupled point (the same fraction of two sections cut once),
# so every section has as many edges; built (once a crash of the process)
def _arcs_circle(z, r):
    plane = px.Plane(px.XY, (0, 0, z))
    p = [(r * math.cos(math.radians(a)), r * math.sin(math.radians(a))) for a in (-135, -45, 45, 135)]
    return px.Face(px.Wire([px.Arc(p[k], p[(k + 1) % 4], (0.0, 0.0), plane=plane) for k in range(4)]))


def _rectangle(z, w, h):
    return px.Move((-w / 2, -h / 2), plane=px.Plane(px.XY, (0, 0, z))).Rectangle(w, h).Face()


FACE_SECTION_LOFTS = {
    "2, 4, 2": (lambda: [_arcs_circle(0, 5), _rectangle(4, 8, 6), _arcs_circle(8, 5)], 7),
    "2, 4, 4, 2": (lambda: [_arcs_circle(0, 5), _rectangle(4, 8, 6), _rectangle(8, 8, 6), _arcs_circle(12, 5)], 7),
    "2, 4, 4, 4, 2": (lambda: [_arcs_circle(0, 5), _rectangle(4, 8, 6), _rectangle(8, 9, 7), _rectangle(12, 8, 6), _arcs_circle(16, 5)], 9),
}


@pytest.mark.parametrize("name", FACE_SECTION_LOFTS)
def test_a_loft_of_face_sections_of_other_edge_counts_is_built(name):
    sections, faces = FACE_SECTION_LOFTS[name]
    sections = sections()
    assert [len(s.edges) for s in sections] == [int(c) for c in name.split(", ")]
    part = OWN._Loft(sections, "auto", False, [None, None], [])
    assert M._SolidOut(part._shape)["problems"] == []
    assert [f.kind for f in part.faces] == ["plane"] + ["bspline"] * (faces - 2) + ["plane"]


# two rectangles' length fractions 1.5e-12 apart: two coupled points, the circle cut at both, the rectangles at neither
def test_a_loft_whose_coupled_points_nearly_meet_is_refused():
    sections = [_arcs_circle(0, 5), _rectangle(4, 8, 6), _rectangle(8, 8 + 1e-10, 6), _arcs_circle(12, 5)]
    with pytest.raises(ValueError, match=r"^Loft\(coupling=px\.Auto\): sections 1 and 2 split into 7 and 5 edges at the sections' length "
                                         r"fractions: two coupled points lie within 1e-9 of the length of each other without being one; such a loft is not built yet$"):
        OWN._Loft(sections, "auto", False, [None, None], [])


# px3.Sweep's exact kinds on the own kernel (unit (f) step 1): a line spine the extrusion (a pad's where it runs along the
# profile's normal), an arc or circle spine with the keep-angle frame the revolve about its axis (in-plane or skew), with
# fixed=True any spine the profile moved unturned; hand values, px3occ for the faces' count and kinds
def _sweep(profile, spine, fixed=False, direction=None, guides=None, corners=px.Sharp, id=None):
    return OWN._Sweep(profile, spine, direction, None, fixed, None, False, guides, corners, id)


def _xz(*edges):
    return px.Wire(list(edges))


XZ = px.Plane(px.XZ, (0, 0, 0))
LINE_UP = _xz(px.Line((0, 0), (0, 10), plane=XZ))
LINE_SLANTED = _xz(px.Line((0, 0), (5, 10), plane=XZ))
QUARTER = px.Wire([px.Arc((5, 0), (0, 5), (0, 0))])
FULL = px.Wire([px.Circle((0, 0), 5)])
CUBIC = _xz(px.BSpline([(0, 0), (1, 3), (-1, 6), (0, 10)], [0, 0, 0, 0, 1, 1, 1, 1], 3, [1.0] * 4, False, XZ))


def test_a_square_swept_along_its_normal_is_the_pad_bit_for_bit():
    ours, pad = _sweep(_square(0, 10), LINE_UP), OWN.Pad(_square(0, 10), 10)
    assert ours.mass == pad.mass == pytest.approx(1000.0, rel=1e-15)
    assert [(f.kind, f.center, f.mass) for f in ours.faces] == [(f.kind, f.center, f.mass) for f in pad.faces]
    assert [(e.kind, e.center) for e in ours.edges] == [(e.kind, e.center) for e in pad.edges]


@pytest.mark.parametrize("profile, exact", [("square", 1000.0), ("circle", 10.0 * math.pi)])
def test_a_sweep_along_a_slanted_line_is_the_slanted_prism(profile, exact):
    face = {"square": lambda: _square(0, 10), "circle": lambda: _circle(0, 1)}[profile]
    ours, theirs = _sweep(face(), LINE_SLANTED), px3occ.Sweep(face(), LINE_SLANTED)
    print(profile, "own", ours.mass, [f.kind for f in ours.faces], "px3occ", theirs.mass, [f.kind for f in theirs.faces])
    assert M._SolidOut(ours._shape)["problems"] == []
    assert ours.mass == pytest.approx(exact, rel=1e-12)
    assert len(ours.faces) == len(theirs.faces)
    assert [f.kind for f in ours.faces] == (["plane"] * 6 if profile == "square" else ["plane", "bspline", "plane"])


def test_a_circle_swept_along_an_arc_is_the_torus_by_pappus():
    circle = px.Circle((5, 0), 1, plane=XZ).Face()
    ours, theirs = _sweep(circle, QUARTER), px3occ.Sweep(px.Circle((5, 0), 1, plane=XZ).Face(), QUARTER)
    print("quarter torus own", ours.mass, [f.kind for f in ours.faces], "px3occ", theirs.mass, [f.kind for f in theirs.faces])
    assert M._SolidOut(ours._shape)["problems"] == []
    assert ours.mass == pytest.approx(math.pi * 5.0 * math.pi / 2.0, rel=1e-12)
    assert [f.kind for f in ours.faces] == ["plane", "torus", "plane"] and len(ours.faces) == len(theirs.faces)
    whole = _sweep(px.Circle((5, 0), 1, plane=XZ).Face(), FULL)
    assert M._SolidOut(whole._shape)["problems"] == []
    assert whole.mass == pytest.approx(math.pi * 5.0 * 2.0 * math.pi, rel=1e-12) and [f.kind for f in whole.faces] == ["torus"]


# the profile's plane tilted off the arc's axis (z): V = angle |n x a| A d (the skew revolve's rule), d = 5
def test_a_sweep_along_an_arc_about_a_skew_axis():
    n = (0.0, 1.0, 0.3)
    circle = px.Circle((0, 0), 1, plane=px.Plane(origin=(5.0, 0.0, 0.0), normal=n, axis=(1.0, 0.0, 0.0))).Face()
    ours = _sweep(circle, QUARTER)
    print("skew own", ours.mass, [f.kind for f in ours.faces])
    assert M._SolidOut(ours._shape)["problems"] == []
    assert ours.mass == pytest.approx(math.pi / 2.0 * (1.0 / math.sqrt(1.09)) * math.pi * 5.0, rel=1e-12)
    assert [f.kind for f in ours.faces] == ["plane", "bspline", "plane"]


@pytest.mark.parametrize("profile, exact, kinds", [("square", 1000.0, ["plane"] + ["bspline"] * 4 + ["plane"]),
                                                   ("circle", 10.0 * math.pi, ["plane", "bspline", "plane"])])
def test_a_fixed_sweep_along_a_cubic_spine_is_area_times_height(profile, exact, kinds):
    face = {"square": lambda: _square(0, 10), "circle": lambda: _circle(0, 1)}[profile]
    ours, theirs = _sweep(face(), CUBIC, fixed=True), px3occ.Sweep(face(), CUBIC, fixed=True)
    print(profile, "fixed own", ours.mass, [f.kind for f in ours.faces], "px3occ", theirs.mass, [f.kind for f in theirs.faces])
    assert M._SolidOut(ours._shape)["problems"] == []
    assert ours.mass == pytest.approx(exact, rel=1e-12)
    assert [f.kind for f in ours.faces] == kinds and len(ours.faces) == len(theirs.faces)


def test_a_swept_wire_is_a_surface_and_a_vertex_a_rail():
    wire = px.Wire([px.Line((0, 0), (4, 0))])
    strip = OWN._SweptSurface(wire, _xz(px.Line((0, 0), (3, 4), plane=XZ)), None, None, False, None, False, None, px.Sharp, None)
    assert strip.kind == "shell" and len(strip.solids) == 0 and strip.mass == pytest.approx(16.0, rel=1e-15)
    tube = OWN._SweptSurface(px.Wire([px.Line((5, 0), (6, 0), plane=XZ)]), QUARTER, None, None, False, None, False, None, px.Sharp, None)
    assert tube.mass == pytest.approx(math.pi / 2.0 * 5.5, rel=1e-12) and [f.kind for f in tube.faces] == ["plane"]
    skin = OWN._SweptSurface(wire, CUBIC, None, None, True, None, False, None, px.Sharp, None)
    assert [f.kind for f in skin.faces] == ["bspline"] and len(skin.solids) == 0
    for spine, fixed, kind, length in [(LINE_SLANTED, False, "line", math.hypot(5, 10)), (QUARTER, False, "arc", math.pi / 2), (CUBIC, True, None, None)]:
        shape = M._SweptEdge((1.0, 2.0), "v", 0.1, O, (0.0, 1.0, 0.0) if spine is QUARTER else Z, X, spine, fixed)
        out = M._SolidOut(shape)
        assert out["problems"] == [] and out["counts"] == (2, 1, 0, 0, 0)
        edge = OWN._Part(shape, "e").edges[0]
        print("rail", edge.kind, edge.mass)
        assert (str(edge.name), edge.maxh) == ("v", 0.1)
        if kind:
            assert edge.kind == kind and edge.mass == pytest.approx(length, rel=1e-12)


def test_a_sweep_s_rails_carry_their_vertex_s_properties():
    for spine, fixed in [(LINE_SLANTED, False), (QUARTER, False), (CUBIC, True)]:
        face = px.Move((6, -1), plane=XZ).Rectangle(2, 2).Face() if spine is QUARTER else _square(0, 10)
        corner = next(v for v in face.vertices if (v.x, v.y, v.z) == ((8.0, 0.0, 1.0) if spine is QUARTER else (5.0, 5.0, 0.0)))
        corner.name, corner.maxh = "corner", 0.05
        ours = _sweep(face, spine, fixed=fixed)
        rails = [e for e in ours.edges if str(e.name) == "corner"]
        print("rails", [(e.kind, e.maxh) for e in rails])
        assert len(rails) == 1 and rails[0].maxh == 0.05


def test_a_swept_cut_cuts_a_channel():
    circle = px.Circle((5, 10), 1, plane=px.Plane(px.XY, (0, 0, -1))).Face()
    ours = OWN._SweptCut(box(), circle, _xz(px.Line((0, 0), (0, 7), plane=XZ)), None, None, False, None, False, None, px.Sharp, "cut")
    assert ours.mass == pytest.approx(1000.0 - 5.0 * math.pi, rel=1e-12)


def test_a_sweep_refuses_what_is_not_built_or_flat():
    with pytest.raises(ValueError, match=r"^Sweep\(spine\): the spine runs along the profile's plane, so the sweep is flat"):
        _sweep(_square(0, 10), px.Wire([px.Line((0, 0), (10, 0))]))
    back = _xz(px.BSpline([(0, 0), (1, 3), (2, -1), (0, 10)], [0, 0, 0, 0, 1, 1, 1, 1], 3, [1.0] * 4, False, XZ))
    with pytest.raises(ValueError, match=r"^Sweep\(spine\): with fixed=True the spine's poles must all rise along the profile's normal"):
        _sweep(_square(0, 10), back, fixed=True)
    with pytest.raises(ValueError, match=r"^Sweep: give one of direction=, surface= and fixed="):
        _sweep(_square(0, 10), CUBIC, fixed=True, direction=(1, 0, 0))
    with pytest.raises(ValueError, match=r"^Sweep\(direction=\): the direction runs along the spine"):
        _sweep(_square(0, 10), LINE_UP, direction=(0, 0, 2))
    assert _sweep(px.Circle((5, 0), 1, plane=XZ).Face(), QUARTER, direction=(0, 0, 3)).mass == pytest.approx(math.pi * 5.0 * math.pi / 2.0, rel=1e-12)


# px3.Sweep along a general spine (unit (f) step 2a to 2c): the frame exact at the stations, the stations halved until the
# surface is within 5e-8 of the true sweep; hand values: the volume of a swept section square to the spine is its area times
# the spine's length (Gauss quadrature here), a tube's side its perimeter times the length
S_POLES = [(0, 0), (0, 4), (3, 5), (3, 10)]


def _s_spine():
    return px.Wire([px.BSpline(S_POLES, [0, 0, 0, 0, 1, 1, 1, 1], 3, [1.0] * 4, False, XZ)])


def _s_length(poles=S_POLES):
    nodes, weights = np.polynomial.legendre.leggauss(40)
    p = np.array(poles, float)
    t = 0.5 * (nodes + 1.0)[:, None]
    d = 3.0 * ((1 - t) ** 2 * (p[1] - p[0]) + 2 * (1 - t) * t * (p[2] - p[1]) + t**2 * (p[3] - p[2]))
    return 0.5 * float(np.sum(weights * np.linalg.norm(d, axis=1)))


def _sweep_to(profile, spine, **kwargs):
    given = dict(direction=None, surface=None, fixed=False, angle=None, move_to_path=False, guides=None, corners=px.Sharp)
    given.update(kwargs)
    return OWN._Sweep(profile, spine, given["direction"], given["surface"], given["fixed"], given["angle"], given["move_to_path"], given["guides"],
                      given["corners"], None)


def test_a_circle_swept_along_a_planar_cubic_is_the_tube():
    r = 0.5
    face = px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, 0))).Face()
    ours, theirs = _sweep_to(face, _s_spine()), px3occ.Sweep(face, _s_spine())
    assert ours.mass == pytest.approx(math.pi * r * r * _s_length(), rel=1e-12)
    assert [f.kind for f in ours.faces] == ["plane", "bspline", "plane"]
    assert ours.faces[1].mass == pytest.approx(2.0 * math.pi * r * _s_length(), rel=1e-12)
    assert theirs.mass == pytest.approx(ours.mass, rel=1e-6)


def test_a_square_swept_along_a_planar_cubic_keeps_its_angle_as_direction_along_the_normal():
    square = px.Move((-0.5, -0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()
    kept, pulled = _sweep_to(square, _s_spine()), _sweep_to(square, _s_spine(), direction=(0, 1, 0))
    assert kept.mass == pytest.approx(_s_length(), rel=1e-12)
    assert pulled.mass == pytest.approx(kept.mass, rel=1e-14)
    for a, b in zip(kept.faces, pulled.faces):
        assert (a.kind, a.mass) == (b.kind, pytest.approx(a.mass, rel=1e-14)) and a.center == pytest.approx(b.center, abs=1e-14)


def test_a_sweep_moved_to_the_path_is_the_sweep_of_the_profile_at_the_spines_start():
    square = px.Move((-0.5, -0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()
    away = px.Move((-0.5, -0.5), plane=px.Plane(px.XY, (4, 4, -2))).Rectangle(1, 1).Face()
    placed, moved = _sweep_to(square, _s_spine()), _sweep_to(away, _s_spine(), move_to_path=True)
    assert moved.mass == pytest.approx(placed.mass, rel=1e-14)
    assert [(f.kind, f.center) for f in moved.faces] == [(f.kind, f.center) for f in placed.faces]


def test_a_swept_cut_along_a_planar_cubic_removes_the_tube():
    r = 0.5
    block = own(M._BoxSolid((-5, -5, -1), (0, 0, 1), (1, 0, 0), 12, 12, 14), "Box.1")
    circle = px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, 0))).Face()
    ours = OWN._SweptCut(block, circle, _s_spine(), None, None, False, None, False, None, px.Sharp, "cut")
    assert ours.mass == pytest.approx(12 * 12 * 14 - math.pi * r * r * _s_length(), rel=1e-12)


def test_a_square_twisted_along_a_line_on_a_plane_surface_keeps_its_area_and_turns_its_end_cap():
    block = box()
    floor = [f for f in block.faces if f.kind == "plane" and abs(f.center[2]) < 1e-9][0]
    spine = px.Wire([px.Line((1, 1), (1, 7), plane=px.Plane(px.XY, (0, 0, 0)))])
    square = px.Move((-1, -1), plane=px.Plane(px.XZ, (1, 1, 0))).Rectangle(2, 2).Face()
    ours = _sweep_to(square, spine, surface=floor, angle=[(0, 0), (1, 90)])
    # px3 on OCC 8's Sweep with surface= and an angle law does not finish: the hand values decide
    assert ours.mass == pytest.approx(2 * 2 * 6, rel=1e-8)
    assert len(ours.faces) == 6
    assert np.array(ours.faces[0].bounding_box)[:, 0] == pytest.approx([-1.0, 1.0], abs=1e-12)
    assert np.array(ours.faces[-1].bounding_box)[:, 0] == pytest.approx([0.0, 2.0], abs=1e-12)


S3_POLES = [(0, 0, 0), (0, 0, 4), (3, 1, 6), (3, 3, 10)]


def _s3_point(t, derivative=0):
    p = np.array(S3_POLES, float)
    if derivative == 0:
        b = [(1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t**2, t**3]
        return sum(bi * pi for bi, pi in zip(b, p))
    return 3 * ((1 - t) ** 2 * (p[1] - p[0]) + 2 * (1 - t) * t * (p[2] - p[1]) + t**2 * (p[3] - p[2]))


def _s3_end_frame(steps):
    frame, ts = np.eye(3), np.linspace(0.0, 1.0, steps + 1)
    for a, b in zip(ts[:-1], ts[1:]):
        v1 = _s3_point(b) - _s3_point(a)
        ta, tb = _s3_point(a, 1), _s3_point(b, 1)
        ta, tb = ta / np.linalg.norm(ta), tb / np.linalg.norm(tb)
        c1 = v1 @ v1
        v2 = tb - (ta - 2.0 / c1 * (v1 @ ta) * v1)

        def reflected(x):
            x = x - 2.0 / c1 * (v1 @ x) * v1
            return x - 2.0 / (v2 @ v2) * (v2 @ x) * v2

        frame = np.stack([reflected(frame[:, i]) for i in range(3)], axis=1)
    return frame


def test_a_square_swept_along_a_3d_cubic_follows_the_rotation_minimising_frame():
    a, spine_length = 0.4, 0.5 * float(np.sum(np.polynomial.legendre.leggauss(60)[1] * [np.linalg.norm(_s3_point(0.5 * (x + 1), 1)) for x in np.polynomial.legendre.leggauss(60)[0]]))
    square = px.Move((-a / 2, -a / 2), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(a, a).Face()
    ours = OWN._SweepCurve(square, 3, [0, 0, 0, 0, 1, 1, 1, 1], S3_POLES, [], None, None)
    assert ours.mass == pytest.approx(a * a * spine_length, rel=1e-12)
    frame = _s3_end_frame(20000)
    corners = [_s3_point(1.0) + frame @ np.array([sx * a / 2, sy * a / 2, 0.0]) for sx in (-1, 1) for sy in (-1, 1)]
    low, high = np.array(ours.faces[-1].bounding_box)
    assert low == pytest.approx(np.min(corners, axis=0), abs=5e-8) and high == pytest.approx(np.max(corners, axis=0), abs=5e-8)


def test_a_circle_swept_along_a_3d_cubic_is_the_tube():
    r = 0.3
    circle = px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, 0))).Face()
    ours = OWN._SweepCurve(circle, 3, [0, 0, 0, 0, 1, 1, 1, 1], S3_POLES, [], None, None)
    length = 0.5 * float(np.sum(np.polynomial.legendre.leggauss(60)[1] * [np.linalg.norm(_s3_point(0.5 * (x + 1), 1)) for x in np.polynomial.legendre.leggauss(60)[0]]))
    assert ours.mass == pytest.approx(math.pi * r * r * length, rel=1e-12)


def test_a_general_sweep_refuses_what_it_cannot_build():
    square = px.Move((-0.5, -0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()
    closed = px.Wire([px.BSpline([(0, 0), (0, 4), (3, 5), (0, 0)], [0, 0, 0, 0, 1, 1, 1, 1], 3, [1.0] * 4, False, XZ)])
    with pytest.raises(ValueError, match=r"^Sweep\(spine\): a closed spine is swept only as one circle"):
        _sweep_to(square, closed)
    with pytest.raises(ValueError, match=r"^Sweep\(angle=\): the angle is to the reference surface; give surface= with it"):
        _sweep_to(square, _s_spine(), angle=30)
    with pytest.raises(ValueError, match=r"^Sweep: give one of direction=, surface= and fixed="):
        _sweep_to(square, _s_spine(), direction=(0, 1, 0), fixed=True)
    flat = px.Move((-0.5, -0.5), plane=px.Plane(px.XZ, (0, 0, 0))).Rectangle(1, 1).Face()
    with pytest.raises(ValueError, match=r"^Sweep\(profile\): its plane holds the spine's direction at the spine's start"):
        _sweep_to(flat, px.Wire([px.BSpline([(0, 0), (4, 0), (5, 3), (10, 3)], [0, 0, 0, 0, 1, 1, 1, 1], 3, [1.0] * 4, False, XZ)]))
    with pytest.raises(ValueError, match=r"^Sweep\(direction=\): the direction runs along the spine at a point"):
        _sweep_to(square, _s_spine(), direction=(0, 0, 1))


# a polyline spine, Sharp (unit (f) step 2e): the legs' mitre planes; hand value: the section's area times the legs' lengths
L_SPINE = px.Wire([px.Line((0, 0), (0, 10), plane=XZ), px.Line((0, 10), (8, 10), plane=XZ)])


def test_a_square_swept_round_a_sharp_corner_is_the_mitred_prism_of_planes():
    square = px.Move((-0.5, -0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()
    ours, theirs = _sweep_to(square, L_SPINE), px3occ.Sweep(square, L_SPINE)
    assert ours.mass == pytest.approx(1.0 * (10.0 + 8.0), rel=1e-12)
    assert [f.kind for f in ours.faces] == ["plane"] * 10 == [f.kind for f in theirs.faces]
    assert theirs.mass == pytest.approx(ours.mass, rel=1e-9)


# a profile with a hole: each loop swept alike, the hole's solid cut from the outline's; hand value round the corner (the
# section's area times the legs' lengths), px3occ along the cubic
def _ring():
    plane = px.Plane(px.XY, (0, 0, 0))
    return px.Face([px.Move((-1, -1), plane=plane).Rectangle(2, 2).Face().Wire(), px.Move((-0.5, -0.5), plane=plane).Rectangle(1, 1).Face().Wire()])


def test_a_square_ring_swept_round_a_sharp_corner():
    ours, theirs = _sweep_to(_ring(), L_SPINE), px3occ.Sweep(_ring(), L_SPINE)
    assert len(ours.solids) == 1 and ours.mass == pytest.approx(3.0 * (10.0 + 8.0), rel=1e-12)
    assert theirs.mass == pytest.approx(ours.mass, rel=1e-9)


def test_a_square_ring_swept_along_a_cubic():
    ours, theirs = _sweep(_ring(), CUBIC), px3occ.Sweep(_ring(), CUBIC)
    assert len(ours.solids) == 1 and M._SolidOut(ours._shape)["problems"] == []
    # the hole in the outline's frame, its stations halved for the outline's reach: within 5e-8 of the true sweep
    #, 1.5e-9 relative in volume here
    assert ours.mass == pytest.approx(theirs.mass, rel=1e-8)


# px.Round on a polyline spine (unit (f) sweeps step 3c): the profile's part on the outer side of the corner's axis revolved about it
# and united with the two prisms (a true elbow); hand values: the prisms less their overlap on the inner side, plus Pappus for the
# outer part (area times its centroid's circle)
def _unit_square(x):
    return px.Move((x, -0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()


def test_a_centred_square_swept_round_a_corner_with_round_is_the_elbow():
    ours = _sweep_to(_unit_square(-0.5), L_SPINE, corners=px.Round)
    assert ours.mass == pytest.approx(10.0 + 8.0 - 0.25 + 0.5 * 0.25 * math.pi / 2.0, rel=1e-12)
    assert len(ours.faces) == 9 and "cylinder" in [f.kind for f in ours.faces]


def test_a_square_wholly_on_the_outer_side_is_revolved_whole_and_one_wholly_inside_is_not():
    outer = _sweep_to(_unit_square(-1.0), L_SPINE, corners=px.Round)
    assert outer.mass == pytest.approx(10.0 + 8.0 + 1.0 * 0.5 * math.pi / 2.0, rel=1e-12)
    inner = _sweep_to(_unit_square(0.0), L_SPINE, corners=px.Round)
    assert inner.mass == pytest.approx(10.0 + 8.0 - 1.0, rel=1e-12)


# a sharp corner next to a curved piece (unit (f) sweeps step 3d): each piece's end profile extended along its end tangent and cut by
# the bisector plane, the curved piece keeping its own surface up to the corner station; px3occ's volume as the reference
def test_a_square_swept_round_a_sharp_corner_next_to_an_arc_is_mitred():
    square = px.Move((-0.5, -0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()
    bent = px.Wire([px.Line((0, 0), (0, 10), plane=XZ), px.Arc((0, 10), (4, 14), (0, 14), plane=XZ)])
    ours = _sweep_to(square, bent)
    assert ours.mass == pytest.approx(px3occ.Sweep(square, bent).mass, rel=1e-9)
    assert sorted({f.kind for f in ours.faces}) == ["cylinder", "plane"]
    with pytest.raises(ValueError, match=r"^Sweep\(corners=px.Round\): a surface swept round a corner is not built yet"):
        OWN._SweptSurface(px.Wire([px.Line((-0.5, 0), (0.5, 0), plane=px.Plane(px.XY, (0, 0, 0)))]), L_SPINE, None, None, False, None, False, None, px.Round, None)


# px3.Sweep with one guide (unit (f) sweeps step 3a): the profile's point at the guide's start keeps to the guide, the profile
# moving in its own plane, not scaled; hand value: a profile square to a straight spine moved in its plane keeps its area, so the
# volume is area times height
def _helix_part(height=10.0, turns=1.0, n=40):
    from planex._partbody import _OwnPart
    r = math.sqrt(0.5)
    points = [(r * math.cos(2 * math.pi * turns * k / n + math.pi / 4), r * math.sin(2 * math.pi * turns * k / n + math.pi / 4), (height + 0.5) * k / n) for k in range(n + 1)]
    points[0] = (0.5, 0.5, 0.0)
    part = _OwnPart(id="W")
    part.Line((0, 0, 0), (0, 0, height), id="S")
    part.Spline(points, id="G")
    return part


def _centred_square(x=0.0, y=0.0):
    return px.Move((x - 0.5, y - 0.5), plane=px.Plane(px.XY, (0, 0, 0))).Rectangle(1, 1).Face()


def test_a_square_swept_along_a_line_with_a_helix_guide_keeps_its_corner_on_the_guide():
    part = _helix_part()
    part.Sweep(_centred_square(), "S", guides="G", id="Q")
    assert part.Measure()["volume"] == pytest.approx(1.0 * 10.0, rel=1e-12)
    guide = part._curves.items["G"].edges[0]
    rail = [e for e in part.edges if max(abs(OWN._PointAlong(e, 0.0)[0][i] - (0.5, 0.5, 0.0)[i]) for i in range(3)) < 1e-12 and OWN._PointAlong(e, 1.0)[0][2] > 1.0]
    assert len(rail) == 1
    worst = 0.0
    for f in (0.05, 0.2, 0.37, 0.5, 0.71, 0.9, 1.0):
        p = OWN._PointAlong(rail[0], f)[0]
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if OWN._PointAlong(guide, mid)[0][2] < p[2] else (lo, mid)
        worst = max(worst, math.dist(p, OWN._PointAlong(guide, lo)[0]))
    assert worst < 5e-8


def test_a_sweep_with_a_guide_refuses_a_profile_off_the_guide_and_more_than_one_guide():
    part = _helix_part()
    with pytest.raises(ValueError, match=r"^Sweep\(guides\): the guide's start \(0.5, 0.5, 0\) does not touch the profile"):
        part.Sweep(_centred_square(2.0, 2.0), "S", guides="G", id="Q")
    part.Spline([(0.5, 0.5, 0), (1, 1, 5)], id="G2")
    with pytest.raises(ValueError, match=r"^Sweep\(guides\): 2 guides; the sweep keeps one guide, and two or more skin through px3.MultiSections"):
        part.Sweep(_centred_square(), "S", guides=["G", "G2"], id="Q")
    with pytest.raises(ValueError, match=r"^Sweep\(guides\): the guide sets how the profile turns"):
        part.Sweep(_centred_square(), "S", guides="G", direction=(1, 0, 0), id="Q")


def test_a_square_swept_along_a_line_with_a_straight_guide_is_sheared_by_the_guide():
    guide = px.Wire([px.Line((0.5, 0), (1.5, 10), plane=px.Plane(px.XZ, (0, 0.5, 0)))])
    ours = _sweep_to(_centred_square(), px.Wire([px.Line((0, 0), (0, 10), plane=XZ)]), guides=guide)
    assert ours.mass == pytest.approx(10.0, rel=1e-12)
    assert np.array(ours.faces[-1].bounding_box)[:, 0] == pytest.approx([0.5, 1.5], abs=1e-9)


# the angle law of three or more pairs (unit (f) sweeps step 3b): a monotone cubic through the (fraction, degrees) pairs over the
# spine's length; the volume of a profile turned about a straight spine is its area times the length, the end cap turned by the
# last angle, the turn never past the pairs' angles
def _rail_twists(shape, h):
    twists = []
    for e in shape._edges:
        if abs(OWN._PointAlong(e, 0.0)[0][1] - 1.0) < 1e-12 and abs(OWN._PointAlong(e, 1.0)[0][1] - 1.0 - h) < 1e-9:
            p0 = OWN._PointAlong(e, 0.0)[0]
            a0 = math.atan2(p0[2], p0[0] - 1.0)
            for k in range(41):
                p = OWN._PointAlong(e, k / 40)[0]
                twists.append(((p[1] - 1.0) / h, math.degrees((math.atan2(p[2], p[0] - 1.0) - a0 + math.pi) % (2 * math.pi) - math.pi)))
            return twists
    raise AssertionError("no rail from the profile's first corner")


def test_a_square_twisted_by_a_three_pair_law_turns_monotonely_between_the_pairs():
    floor = [f for f in box().faces if f.kind == "plane" and abs(f.center[2]) < 1e-9][0]
    spine = px.Wire([px.Line((1, 1), (1, 7), plane=px.Plane(px.XY, (0, 0, 0)))])
    square = px.Move((-1, -1), plane=px.Plane(px.XZ, (1, 1, 0))).Rectangle(2, 2).Face()
    ours = _sweep_to(square, spine, surface=floor, angle=[(0, 0), (0.5, 60), (1, 90)])
    assert ours.mass == pytest.approx(2 * 2 * 6, rel=1e-8)
    assert np.array(ours.faces[-1].bounding_box)[:, 0] == pytest.approx([0.0, 2.0], abs=1e-9)
    twists = _rail_twists(ours, 6.0)
    turns = [-t for _, t in twists]
    assert all(b >= a - 1e-4 for a, b in zip(turns[:-1], turns[1:]))
    assert max(turns) <= 90.0 + 1e-4 and turns[-1] == pytest.approx(90.0, abs=1e-9)
    assert -np.interp(0.5, [s for s, _ in twists], [t for _, t in twists]) == pytest.approx(60.0, abs=0.05)


def test_a_two_pair_law_stays_the_straight_turn_and_a_law_not_from_0_to_1_is_constant_beyond_its_pairs():
    floor = [f for f in box().faces if f.kind == "plane" and abs(f.center[2]) < 1e-9][0]
    spine = px.Wire([px.Line((1, 1), (1, 7), plane=px.Plane(px.XY, (0, 0, 0)))])
    square = px.Move((-1, -1), plane=px.Plane(px.XZ, (1, 1, 0))).Rectangle(2, 2).Face()
    straight = _rail_twists(_sweep_to(square, spine, surface=floor, angle=[(0, 0), (1, 90)]), 6.0)
    assert [t for _, t in straight] == pytest.approx([-90.0 * s for s, _ in straight], abs=1e-4)
    inner = _sweep_to(square, spine, surface=floor, angle=[(0.2, 10), (0.7, 50)])
    turns = [t for _, t in _rail_twists(inner, 6.0)]
    assert turns[-1] == pytest.approx(-40.0, abs=1e-9) and all(a >= b - 1e-4 for a, b in zip(turns[:-1], turns[1:]))
    with pytest.raises(ValueError, match=r"^Sweep\(angle=\): two pairs at the fraction 0.5"):
        _sweep_to(square, spine, surface=floor, angle=[(0, 0), (0.5, 60), (0.5, 70)])



def spline_drum():
    """a solid of revolution about x: its side a revolved spline (a B-spline face), flat caps at x = 0 and x = 20"""
    s = px.QuickSketch(px.XY).Line((20, 0)).Line((20, 8))
    s.Spline([(12, 10.5), (4, 9.5), (0, 9)])
    return M._RevolvedSolid(s.Line((0, 0)).Close().Face(), O, Z, X, (0.0, 0.0), (1.0, 0.0), 360.0)


def rim(part):
    return [e for e in part.edges if abs(e.bounding_box[0][0] - 20.0) < 1e-9 and abs(e.bounding_box[1][0] - 20.0) < 1e-9 and e.bounding_box[1][1] > 7.9]


def test_a_closed_edge_of_a_b_spline_face_rounds_as_occ_rounds_it():
    # the rim where the revolved spline face meets the flat cap, rounded with r 1 by the
    # parametric ball (both faces' own (u, v)); OCC's fillet of the same solid as the reference
    shape = spline_drum()
    ours = own(M._SolidFillet(shape, [e._index for e in rim(own(shape, ""))], 1.0), "Drum")
    assert "bspline" in [f.kind for f in own(shape, "").faces]
    volumes = sound(ours)
    theirs = px3occ.FromOCC(M._SolidOcc(shape))
    theirs = theirs.Filleted(rim(theirs), 1.0)
    assert sum(volumes) == pytest.approx(theirs.mass, rel=1e-6)
    assert sum(volumes) < own(shape, "").mass


def test_an_open_edge_of_a_b_spline_face_rounds_to_its_end_faces_as_occ_rounds_it():
    # the half drum's rim between the revolved spline face and the flat cap, an
    # open edge ending on the two flat faces of the half turn; the contact lines' ends by the parametric search
    s = px.QuickSketch(px.XY).Line((20, 0)).Line((20, 8))
    s.Spline([(12, 10.5), (4, 9.5), (0, 9)])
    shape = M._RevolvedSolid(s.Line((0, 0)).Close().Face(), O, Z, X, (0.0, 0.0), (1.0, 0.0), 180.0)
    curved = lambda part: [e for e in rim(part) if "bspline" in [f.kind for f in e.faces]]
    ours = own(M._SolidFillet(shape, [e._index for e in curved(own(shape, ""))], 1.0), "Half")
    volumes = sound(ours)
    theirs = px3occ.FromOCC(M._SolidOcc(shape))
    theirs = theirs.Filleted(curved(theirs), 1.0)
    assert sum(volumes) == pytest.approx(theirs.mass, rel=1e-6)


def test_corners_of_three_with_a_b_spline_face_round_as_the_same_arc_as_a_cylinder():
    # one profile, its top side the arc through (20, 10), (10, 12), (0, 10)
    # (centre (10, -14), radius 26), once a circular arc (a cylinder face) and once the same arc as a rational quadratic
    # B-spline (a B-spline face); extruded, every edge rounded r 1: eight corners of three, four with the curved face.
    # The corners' balls on the B-spline face by the box search with the normal's length; OCC refuses both
    arc = px.QuickSketch(px.XY).Line((20, 0)).Line((20, 10)).Arc((0, 10), through=(10, 12)).Line((0, 0)).Close().Face()
    lines = px.FromPolyline([(0.0, 10.0), (0.0, 0.0), (20.0, 0.0), (20.0, 10.0)])
    spline = px.BSpline([(20.0, 10.0), (10.0, 10.0 + 100.0 / 24.0), (0.0, 10.0)], [0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, [1.0, 12.0 / 13.0, 1.0])
    volumes = []
    for face in (arc, px.Face([px.Wire([lines, spline])])):
        shape = M._ExtrudedSolid(face, O, Z, X, 8)
        volumes.append(sum(sound(own(M._SolidFillet(shape, [e._index for e in own(shape, "").edges], 1.0), "C"))))
    assert "bspline" in [f.kind for f in own(M._ExtrudedSolid(px.Face([px.Wire([lines, spline])]), O, Z, X, 8), "").faces]
    assert volumes[1] == pytest.approx(volumes[0], rel=1e-9)
