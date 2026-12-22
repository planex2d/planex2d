# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's round trip, stage one step 9: an OCC shape imported into px3's own B-rep and exported again. No shape
gets worse: valid by OCC's check where the original is (no healing), the same counts (vertices on edges only: the import
drops a vertex on no edge), every tolerance at most the larger of 1e-7 and the original's, edges and vertices within
that of the original's, the volume within the original's largest tolerance times its area (1e-9 relative where that is
1e-7) by either of OCC's two volume integrations: each misses on some shapes, a changed shape moves both.
round_trip_misses is the bar the fuzz file and the docs parts' probe use too."""
import math

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
import planex.px3 as px3  # noqa: E402

M = px._planex
FRACTIONS = [0.0, 0.2, 0.5, 0.7, 1.0]
FLOOR = 1e-7
REL = 1e-9


def worst(name, rows):
    """one line for the rows that miss: how many, and the worst against its bound"""
    if not rows:
        return []
    k, value, bound = max(rows, key=lambda r: r[1] / r[2])
    return [f"{name}: {len(rows)}, worst {k}: {value:.3g} > {bound:.3g}"]


def round_trip_misses(told):
    original, exported = told["original"], told["exported"]
    misses = [] if exported["valid"] or not original["valid"] else ["not valid"]
    if tuple(exported["counts"]) != tuple(original["counts"]):
        misses.append(f"counts {tuple(original['counts'])} -> {tuple(exported['counts'])}")
    for kind, name in (("edges", "edge"), ("vertices", "vertex")):
        rows = told[kind]
        misses += worst(f"{name} tolerance", [(k, tol, bound) for k, (_, bound, tol) in enumerate(rows) if tol > bound])
        misses += worst(f"{name} distance", [(k, far, bound) for k, (far, bound, _) in enumerate(rows) if far > bound])
    largest = told["largest_tolerance"]
    allowed = REL * abs(original["volume"]) if largest <= FLOOR else largest * original["area"]
    if min(abs(exported[k] - original[k]) for k in ("volume", "volume_fixed_order")) > allowed:
        misses.append(f"volume {original['volume']:.12g} -> {exported['volume']:.12g}, allowed {allowed:.3g}")
    return misses


def round_trip(shape):
    out, told = M._RoundTrip(shape, FRACTIONS)
    assert round_trip_misses(told) == []
    return out, told


TAU = 2.0 * math.pi


def torus():
    return occ.Face(occ.Wire([occ.Circle(occ.Pnt(6, 0, 0), occ.Y, 1.5)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)


def cone(top):
    return occ.Cone(occ.gp_Ax2(occ.Pnt(1, 2, 3), occ.Dir(1, -2, 2)), 3.0, top, 4.0, TAU)


SHAPES = {
    "box": lambda: occ.Box(occ.Pnt(1, -2, 0.5), occ.Pnt(7, 3, 4.5)),
    "cylinder": lambda: occ.Cylinder(occ.Pnt(1, 2, 3), occ.Dir(1, 2, 2), 4.0, 10.0),
    "frustum": lambda: cone(1.5),
    "cone": lambda: cone(0.0),
    "sphere": lambda: occ.Sphere(occ.Pnt(1, -2, 0.5), 5.0),
    "torus": torus,
    "mirrored cylinder": lambda: occ.Cylinder(occ.Pnt(1, 2, 3), occ.Dir(1, 2, 2), 4.0, 10.0).Mirror(occ.Axes((0, 0, 0), n=occ.X, h=occ.Y)),
    "box with a hole": lambda: occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(60, 30, 20)) - occ.Cylinder(occ.Pnt(20, 15, -1), occ.Z, r=5, h=22),
    "box with a void": lambda: occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(10, 10, 10)) - occ.Sphere(occ.Pnt(5, 5, 5), 3),
    "cylinder and cone": lambda: occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=5) + occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 5), occ.Z), 2.0, 0.5, 3.0,
                                                                                       TAU),
    "oblique cut": lambda: occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=10) - occ.Box(occ.Pnt(-20, -20, 5), occ.Pnt(20, 20, 25)).Rotate(
        occ.Axis((0, 0, 5), occ.X), 30),
    "crossing cylinders": lambda: occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=10) + occ.Cylinder(occ.Pnt(-5, 0, 5), occ.X, r=1, h=10),
    "sphere cut by a box": lambda: occ.Sphere(occ.Pnt(0, 0, 0), 3.0) - occ.Box(occ.Pnt(1, -5, -5), occ.Pnt(5, 5, 5)),
    "torus cut by a cylinder": lambda: torus() - occ.Cylinder(occ.Pnt(6, 0, -5), occ.Z, r=1, h=10),
    "cone cut by a plane": lambda: cone(0.0) - occ.Box(occ.Pnt(-20, -20, 4.5), occ.Pnt(20, 20, 30)),
    "lone face": lambda: occ.Face(occ.Wire([occ.Circle(occ.Pnt(1, 2, 3), occ.Dir(1, 2, 2), 2.0)])),
    "open box": lambda: occ.Sew(list(occ.Box(occ.Pnt(1, -2, 0.5), occ.Pnt(7, 3, 4.5)).faces)[:5]),
}


@pytest.mark.parametrize("name", SHAPES)
def test_shape_round_trips(name):
    round_trip(SHAPES[name]())


def test_free_edges_round_trip():
    edges = [occ.Segment(occ.Pnt(1, 2, 3), occ.Pnt(4, -1, 5)), occ.Circle(occ.Pnt(1, 2, 3), occ.Dir(1, 1, 1), 2.5),
             occ.ArcOfCircle(occ.Pnt(1, 0, 0), occ.Pnt(0, 1, 0.5), occ.Pnt(-1, 0, 1)),
             occ.Edge(occ.SplineInterpolation([occ.Pnt(0, 0, 0), occ.Pnt(1, 2, 1), occ.Pnt(3, 1, 2), occ.Pnt(4, 3, 0)])),
             occ.BSplineCurve([occ.Pnt(2, 0, 0), occ.Pnt(2, 1, 1), occ.Pnt(1, 1, 2), occ.Pnt(0, 0, 2)], [0, 0.4, 1], [3, 1, 3], 2,
                              [1.0, 0.6, 1.4, 1.0])]
    _, told = round_trip(occ.Compound(edges))
    assert told["exported"]["counts"] == (0, 0, 0, 5, 9)


def test_exported_shape_imports_again_the_same():
    out, _ = round_trip(SHAPES["box with a hole"]())
    _, told = round_trip(out)
    assert told["original"]["counts"] == told["exported"]["counts"]


def test_a_worse_round_trip_is_a_miss():
    told = {"original": {"valid": True, "counts": (1, 1, 6, 12, 8), "volume": 1.0, "volume_fixed_order": 1.0, "area": 6.0},
            "exported": {"valid": True, "counts": (1, 1, 6, 12, 8), "volume": 1.0 + 1e-6, "volume_fixed_order": 1.0 + 2e-6, "area": 6.0},
            "largest_tolerance": 1e-7, "edges": [(0.0, 1e-7, 2e-7)], "vertices": [(3e-7, 1e-7, 1e-7)]}
    assert round_trip_misses(told) == ["edge tolerance: 1, worst 0: 2e-07 > 1e-07", "vertex distance: 1, worst 0: 3e-07 > 1e-07",
                                       "volume 1 -> 1.000001, allowed 1e-09"]


def test_an_invalid_export_is_a_miss_only_where_the_original_is_valid():
    told = {"original": {"valid": True, "counts": (1, 1, 6, 12, 8), "volume": 1.0, "volume_fixed_order": 1.0, "area": 6.0},
            "exported": {"valid": False, "counts": (1, 1, 6, 12, 8), "volume": 1.0, "volume_fixed_order": 1.0, "area": 6.0},
            "largest_tolerance": 1e-7, "edges": [(0.0, 1e-7, 1e-7)], "vertices": [(0.0, 1e-7, 1e-7)]}
    assert round_trip_misses(told) == ["not valid"]
    told["original"]["valid"] = False
    assert round_trip_misses(told) == []


KINDS = ("solids", "faces", "edges", "vertices")


def tagged(shape):
    for kind, views in zip(KINDS, (shape.solids, shape.faces, shape.edges, shape.vertices)):
        for i in range(len(views)):
            views[i].name = f"{kind}{i}"
            views[i].id = f"{kind[0]}{i}"
            views[i].maxh = 0.25 + 0.01 * i
    return shape


@pytest.mark.parametrize("make", [lambda: px3.Box((1, -2, 0.5), 6, 5, 4), lambda: px3.Cylinder((1, 2, 3), 4, 10)], ids=["box", "cylinder"])
@pytest.mark.parametrize("move", [((0, 0, 0), (0, 0, 1), 0.0, (0, 0, 0)), ((1, 2, 3), (1, -2, 2), 37.0, (4, -5, 6))], ids=["unmoved", "turned"])
def test_properties_ride_along_into_the_own_model_and_back(make, move):
    """every solid, face, edge and vertex keeps its name, id and maxh in the own model, moved, and in the shape written
    back, found there by its id at its place"""
    told = M._PropsRoundTrip(tagged(make()), *move)
    for k, kind in enumerate(KINDS):
        original = [r for r in told["original"][k] if not r[2]]
        own = told["own"][k]
        assert [r[0] if kind == "vertices" else r for r in own] == [r[0] for r in original], kind
        if kind == "vertices":
            assert max(math.dist(p, r[1]) for (_, p), r in zip(own, original)) < 1e-9
        back = {r[0][1]: r for r in told["exported"][k] if r[0]}
        for props, center, _ in original:
            assert back[props[1]][0] == props and math.dist(back[props[1]][1], center) < 1e-9, (kind, props)


def box_tagged(tag, corner):
    shape = px3.Box(corner, 4, 4, 4)
    for kind, views in zip(KINDS, (shape.solids, shape.faces, shape.edges, shape.vertices)):
        for i in range(len(views)):
            views[i].name = f"{tag}_{kind}{i}"
            views[i].id = f"{tag}{kind[0]}{i}"
            views[i].maxh = 0.25 + 0.01 * i
    return shape


def edges_of_a(at_corner):
    rows = M._SubshapeProps(box_tagged("A", (0, 0, 0)))[2]
    if at_corner:
        return [i for i, r in enumerate(rows) if sum(abs(c - 4) < 1e-9 for c in r[1]) == 2]
    return [next(i for i, r in enumerate(rows) if abs(r[1][0] - 4) < 1e-9 and abs(r[1][2] - 4) < 1e-9)]


OPERATIONS = {
    "move": ("move", lambda a, b, e: a.Translated((1, 2, 3))),
    "turn": ("turn", lambda a, b, e: a.Rotated((1, 2, 3), (1, -2, 2), 37)),
    "unite": ("+", lambda a, b, e: a + b),
    "intersect": ("*", lambda a, b, e: a * b),
    "subtract": ("-", lambda a, b, e: a - b),
    "fillet": ("fillet", lambda a, b, e: a.Filleted([a.edges[i] for i in e], 1)),
    "chamfer": ("chamfer", lambda a, b, e: a.Chamfered([a.edges[i] for i in e], 1)),
    "corner fillet": ("fillet", lambda a, b, e: a.Filleted([a.edges[i] for i in e], 1)),
}


@pytest.mark.parametrize("name", list(OPERATIONS))
def test_properties_ride_through_the_own_operations(name):
    """a box with a name, an id and a maxh on every entity, through an own operation (with a second tagged box for the
    Booleans): every entity the result keeps or splits has its source's properties, every new one none, and the shape
    written back has them; entity by entity as px3's own call gives them, but for px3's numbering: its id for a new
    entity, and its id with a piece's number for a piece"""
    op, reference = OPERATIONS[name]
    edges = edges_of_a(name == "corner fillet") if op in ("fillet", "chamfer") else []
    b = box_tagged("B", (2, 1.5, 2.5)) if op in "+*-" else None
    told = M._PropsOperation(box_tagged("A", (0, 0, 0)), op, b, edges, 1.0)
    px3_rows = M._SubshapeProps(reference(box_tagged("A", (0, 0, 0)), box_tagged("B", (2, 1.5, 2.5)), edges))
    for k, kind in enumerate(KINDS):
        ours = [r for r in told["exported"][k] if not r[2]]
        assert all(r[0] in told["own"][k] for r in ours), kind
        theirs = [r for r in px3_rows[k] if not r[2]]
        assert len(ours) == len(theirs), kind
        for props, center, _ in theirs:
            own = min(ours, key=lambda r: math.dist(r[1], center))
            assert math.dist(own[1], center) < 1e-6, (kind, center)
            if props[0] is None:
                assert own[0] is None, (kind, center, own[0])
            else:
                assert own[0][0] == props[0] and own[0][2] == props[2], (kind, center, own[0], props)
                assert props[1] == own[0][1] or props[1].rsplit(".", 1)[0] == own[0][1], (kind, center, own[0], props)


@pytest.mark.parametrize("name", ["fillet", "chamfer", "corner fillet"])
def test_the_own_rounding_keeps_no_vertex_on_no_edge(name):
    """a box's edge filleted or chamfered, or the three edges at a corner filleted: the own result has as many vertices as
    the shape written back (the export drops a vertex on no edge), and its check is clean"""
    op = OPERATIONS[name][0]
    edges = edges_of_a(name == "corner fillet")
    told = M._PropsOperation(box_tagged("A", (0, 0, 0)), op, None, edges, 1.0)
    assert len(told["own"][3]) == len(told["exported"][3]) == {"fillet": 10, "chamfer": 10, "corner fillet": 13}[name]
    box = occ.Box((0, 0, 0), (4, 4, 4))
    centres = M._EdgeCenters(box)
    at = (4, 4, 4) if name == "corner fillet" else None
    ours = [k for k, (_, s, m) in enumerate(centres)
            if (any(math.dist(q, at) < 1e-9 for q in (s, [2 * b - a for a, b in zip(s, m)])) if at else abs(m[0] - 4) < 1e-9 and abs(m[2] - 4) < 1e-9)]
    report = M._Chamfer3dEdges(box, ours, 1.0, 1.0) if op == "chamfer" else M._Fillet3dEdges(box, ours, 1.0)
    assert report["refused"] is None and report["problems"] == []


def test_properties_ride_through_the_own_glue():
    """Glue([A, B]) of two overlapping boxes is Glue([A - B, B]): two solids, A - B's with A's solid properties and B's
    with B's; every other entity has its source's properties (a piece its parent's) or, made by the glue, none, and the
    shape written back has them"""
    a, b = box_tagged("A", (0, 0, 0)), box_tagged("B", (2, 1.5, 2.5))
    sources = [{r[0] for r in rows} for rows in M._SubshapeProps(a)]
    for k, rows in enumerate(M._SubshapeProps(b)):
        sources[k] |= {r[0] for r in rows}
    told = M._PropsOperation(a, "g", b)
    solids = sorted(told["exported"][0], key=lambda r: r[1][0])
    assert [r[0][0] for r in solids] == ["A_solids0", "B_solids0"]
    assert math.dist(solids[1][1], (4, 3.5, 4.5)) < 1e-9
    for k, kind in enumerate(KINDS):
        for props, _, degenerated in told["exported"][k]:
            assert not degenerated and props in told["own"][k], kind
            assert props is None or props in sources[k], (kind, props)


def open_box_tagged(tag):
    """a 4 x 4 x 4 box without its top, as px3.Faces of the five faces, tagged as box_tagged"""
    box = px3.Box((0, 0, 0), 4, 4, 4)
    rows = M._SubshapeProps(box)[1]
    shape = px3.Faces([box.faces[i] for i in range(len(rows)) if rows[i][1][2] < 3.9])
    for kind, views in zip(KINDS, (shape.solids, shape.faces, shape.edges, shape.vertices)):
        for i in range(len(views)):
            views[i].name = f"{tag}_{kind}{i}"
            views[i].id = f"{tag}{kind[0]}{i}"
            views[i].maxh = 0.25 + 0.01 * i
    return shape


def top_face(shape):
    rows = M._SubshapeProps(shape)[1]
    return max(range(len(rows)), key=lambda i: rows[i][1][2])


# name: (source, own operation, size, px3's call, per kind the entities with properties: (solids, faces, edges, vertices))
OFFSETS = {
    "offset out": (lambda t: box_tagged(t, (0, 0, 0)), "offset", 1.0, lambda a: px3.Thickness(a, list(a.faces), 1.0), (1, 6, 12, 8)),
    "offset in": (lambda t: box_tagged(t, (0, 0, 0)), "offset", -1.0, lambda a: px3.Thickness(a, list(a.faces), -1.0), (1, 6, 12, 8)),
    "offset out round": (lambda t: box_tagged(t, (0, 0, 0)), "offset round", 1.0, lambda a: px3.Thickness(a, list(a.faces), 1.0, px.Round), (1, 6, 24, 24)),
    "offset in round": (lambda t: box_tagged(t, (0, 0, 0)), "offset round", -1.0, lambda a: px3.Thickness(a, list(a.faces), -1.0, px.Round), (1, 6, 12, 8)),
    "thick surface": (open_box_tagged, "thick", 1.0, lambda a: px3.ThickSurface(a, 1.0), (0, 10, 24, 16)),
    "thick surface round": (open_box_tagged, "thick round", 1.0, lambda a: px3.ThickSurface(a, 1.0, 0.0, px.Round), (0, 10, 32, 28)),
    "shell": (lambda t: box_tagged(t, (0, 0, 0)), "shell", 1.0, lambda a: px3.Shell(a, a.faces[top_face(a)], 1.0), (1, 6, 12, 8)),
}


@pytest.mark.parametrize("name", list(OFFSETS))
def test_properties_ride_through_the_own_offsets(name):
    """a tagged box (for the thick surface the box without its top) through an own offset, thick surface or shell: each
    moved face, edge and vertex has its source's properties (the one nearest it), each face, edge and vertex the operation
    makes none, the result's solid its source solid's, and the shape written back has them. Entity by entity as px3's own
    call gives them where px3 names an entity; where px3 names none, OCC's history is why for a moved edge, a moved
    vertex and the solid (it lists them as generated, or the solid as new). A shell's inner walls, their edges and
    vertices are new: none, as in px3. The rim on a shell's opened face, what remains of it, has the opened
    face's properties as in px3"""
    make, op, size, reference, named = OFFSETS[name]
    source = M._SubshapeProps(make("A"))
    opened = [top_face(make("A"))] if op == "shell" else []
    told = M._PropsOperation(make("A"), op, None, opened, size)
    px3_rows = M._SubshapeProps(reference(make("A")))
    for k, kind in enumerate(KINDS):
        ours = [r for r in told["exported"][k] if not r[2]]
        assert all(r[0] in told["own"][k] for r in ours), kind
        assert sum(r[0] is not None for r in ours) == named[k], (kind, [r[0] for r in ours])
        for props, center, _ in ours:
            if props is not None and source[k]:
                nearest = min(source[k], key=lambda r: math.dist(r[1], center))
                assert props == nearest[0], (kind, center, props, nearest[0])
        if kind == "solids" and source[k]:
            assert all(r[0] == source[k][0][0] for r in ours)
        theirs = [r for r in px3_rows[k] if not r[2]]
        assert len(ours) == len(theirs), kind
        for props, center, _ in theirs:
            own = min(ours, key=lambda r: math.dist(r[1], center))
            assert math.dist(own[1], center) < 1e-6, (kind, center)
            if props is not None and props[0] is not None:
                assert own[0][0] == props[0] and own[0][2] == props[2], (kind, center, own[0], props)


def test_both_rims_of_a_cylinder_round_in_one_call():
    # two closed edges in one call, each rounded alone in turn; each rim takes off the corner's section
    # A = r^2 (1 - pi/4) turned about the axis at R - xbar (Pappus), xbar = r (5/6 - pi/4) / (1 - pi/4)
    R, h, r = 2.0, 6.0, 0.5
    cylinder = M._SolidOcc(M._CylinderSolid((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), R, h))
    rims = [k for k in range(6) if (M._Fillet3d(cylinder, k, r).get("refused") or "").find("no edge") < 0 and M._Fillet3d(cylinder, k, r)["refused"] is None]
    assert len(rims) == 2
    report = M._Fillet3dEdges(cylinder, rims, r)
    assert report["refused"] is None and report["problems"] == []
    xbar = r * (5.0 / 6.0 - math.pi / 4.0) / (1.0 - math.pi / 4.0)
    cut = r * r * (1.0 - math.pi / 4.0) * 2.0 * math.pi * (R - xbar)
    assert sum(report["volumes"]) == pytest.approx(math.pi * R * R * h - 2.0 * cut, rel=1e-9)
