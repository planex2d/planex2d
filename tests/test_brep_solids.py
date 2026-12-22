# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's shells and solids, stage one steps 6 and 11: shells in the shape's list, solids by flagged links to their
shells (the outer one first, a void's reversed), and Shape3d::Check: an edge a shell uses more than twice, an edge whose
two uses run the same way, a solid's shell that is open, a solid whose shells do not nest."""
import re

import pytest

import planex as px

M = px._planex
O = (3.0, -2.0, 5.0)
N = (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)
X = (2.0 / 5.0**0.5, -1.0 / 5.0**0.5, 0.0)
TETRA = [(3.0, -2.0, 5.0), (7.5, 1.0, 4.0), (6.0, 6.5, -1.0), (4.0, 2.0, 9.0)]
TRIANGLES = [(0, 1, 2), (0, 3, 1), (1, 3, 2), (0, 2, 3)]


def cylinder(**options):
    return M._CylinderShape(O, N, X, 2.5, 4.0, [], **options)


def named(problems):
    out = {}
    for p in problems:
        m = re.fullmatch(r"(?:solid 0, )?shell 0, edge (\d+): (.*)", p)
        assert m, p
        out[int(m[1])] = m[2]
    return out


def test_valid_solids_have_no_problems():
    *_, shells, solids, problems = cylinder()
    assert problems == []
    assert (shells, solids) == ([[(0, True), (1, False), (2, False)]], [[(0, False)]])
    *_, shells, solids, problems = M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2, 3]])
    assert problems == []
    assert ([f for f, _ in shells[0]], solids) == ([0, 1, 2, 3], [[(0, False)]])


def test_an_open_shell_alone_has_no_problems():
    *_, shells, solids, problems = M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2]], solids=[])
    assert (len(shells), solids, problems) == (1, [], [])


def test_triangle_left_out_of_a_solid_leaves_its_edges_used_once():
    _, _, faces, _, _, problems = M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2]])
    found = named(problems)
    assert sorted(found) == sorted(faces[3][0])
    assert all(problem.startswith("solid 0, shell 0, ") for problem in problems)
    assert all(re.fullmatch(r"used 1 time, by face [012]", text) for text in found.values())


def test_flipped_use_in_an_open_shell_runs_its_edges_the_same_way():
    _, _, faces, shells, _, problems = M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2]], solids=[], flip=[(0, 2)])
    found = named(problems)
    assert sorted(found) == sorted(set(faces[2][0]) - set(faces[3][0]))
    assert all(re.fullmatch(r"runs the same way in faces \d, \d", text) for text in found.values())
    unflipped = M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2]], solids=[])[3]
    assert shells[0][2][1] != unflipped[0][2][1]


def test_flipped_use_in_a_closed_shell_runs_its_edges_the_same_way():
    _, _, faces, _, _, problems = M._TriangleShape(TETRA, TRIANGLES, [[0, 1, 2, 3]], flip=[(0, 2)])
    found = named(problems)
    assert sorted(found) == sorted(faces[2][0])
    assert all(re.fullmatch(r"runs the same way in faces \d, \d", text) for text in found.values())
    *_, problems = cylinder(flip=[2])
    assert named(problems) == {0: "runs the same way in faces 0, 2", 1: "runs the same way in faces 1, 2"}


def test_flipped_side_of_an_open_cylinder_names_its_circle_not_the_seam():
    *_, shells, solids, problems = cylinder(leave_out=1, flip=[2], in_solid=False)
    assert (shells, solids) == ([[(0, True), (2, True)]], [])
    assert named(problems) == {0: "runs the same way in faces 0, 2"}


def test_missing_top_leaves_its_circle_used_once():
    *_, shells, solids, problems = cylinder(leave_out=1)
    assert (shells, solids) == ([[(0, True), (2, False)]], [[(0, False)]])
    assert named(problems) == {1: "used 1 time, by face 2"}


def test_a_projective_plane_runs_some_edge_the_same_way_whatever_its_flags():
    points = [(0.0, 0.0, 0.0), (4.0, 0.5, 1.0), (1.0, 5.0, 0.3), (0.2, 1.0, 6.0), (5.0, 4.0, 3.0), (2.0, -3.0, 4.0)]
    triangles = [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 5, 1), (1, 2, 4), (2, 3, 5), (3, 4, 1), (4, 5, 2), (5, 1, 3)]
    *_, problems = M._TriangleShape(points, triangles, [list(range(10))], solids=[])
    assert problems and all(re.fullmatch(r"shell 0, edge \d+: runs the same way in faces \d, \d", text) for text in problems)


def test_an_edge_used_three_times():
    _, edges, _, _, _, problems = M._TriangleShape(TETRA + [(5.0, 5.0, 5.0)], [(0, 1, 2), (0, 1, 3), (0, 1, 4)], [[0, 1, 2]], solids=[])
    shared = [k for k, e in enumerate(edges) if sorted(e[:2]) == [0, 1]]
    assert problems == [f"shell 0, edge {shared[0]}: used 3 times, by faces 0, 1, 2"]


def nested():
    middle = [sum(p[i] for p in TETRA) / 4.0 for i in range(3)]
    big = [tuple(m + 3.0 * (q - m) for m, q in zip(middle, p)) for p in TETRA]
    return TETRA + big, TRIANGLES + [tuple(k + 4 for k in t) for t in TRIANGLES]


def test_a_void_filled_by_a_second_solid_through_one_shell():
    points, triangles = nested()
    *_, shells, solids, problems = M._TriangleShape(points, triangles, [[4, 5, 6, 7], [0, 1, 2, 3]], solids=[[0, 1], [1]])
    assert problems == []
    assert solids == [[(0, False), (1, True)], [(1, False)]]


def test_two_shells_apart_do_not_nest():
    apart = [(x + 20.0, y, z) for x, y, z in TETRA]
    triangles = TRIANGLES + [tuple(k + 4 for k in t) for t in TRIANGLES]
    *_, problems = M._TriangleShape(TETRA + apart, triangles, [[0, 1, 2, 3], [4, 5, 6, 7]], solids=[[0, 1]])
    assert problems == ["solid 0: no shell holds the others"]


def test_two_solids_share_a_wall():
    middle = [sum(TETRA[k][i] for k in range(3)) / 3.0 for i in range(3)]
    below = tuple(2.0 * m - t for m, t in zip(middle, TETRA[3]))
    points = TETRA + [below]
    triangles = [(0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3), (0, 1, 4), (1, 2, 4), (2, 0, 4)]
    _, edges, _, shells, solids, problems = M._TriangleShape(points, triangles, [[0, 1, 2, 3], [0, 4, 5, 6]])
    assert problems == []
    assert solids == [[(0, False)], [(1, False)]]
    (wall_above, *_), (wall_below, *_) = shells
    assert wall_above[0] == wall_below[0] == 0
    assert wall_above[1] != wall_below[1]
    assert sorted(len(e[4]) for e in edges) == [2] * 6 + [3] * 3


# the own primitives written to OCC against px3's OCC primitives today, by place: the faces in px3's decided orders; the
# edges and vertices as the faces in their order meet them, equal to px3's where its OCC walk
# runs the same way; the own lists in the export's order
from planex import px3  # noqa: E402

Z = (0.0, 0.0, 1.0)
XA = (1.0, 0.0, 0.0)
C = (1.0, 2.0, 3.0)
ORIGIN = (0.0, 0.0, 0.0)


def _unique(shapes):
    out, seen = [], set()
    for s in shapes:
        if hash(s) not in seen:
            seen.add(hash(s))
            out.append(s)
    return out


def _p(v):
    return (v.x, v.y, v.z)


def _places(s):
    faces = [_p(f.center) for f in _unique(s.faces)]
    edges = [_p(e.center) if e.mass > 0.0 else _p(e.vertices[0].p) for e in _unique(s.edges)]
    vertices = [_p(v.p) for v in _unique(s.vertices)]
    return faces, edges, vertices


def _same(a, b, size):
    return len(a) == len(b) and all(abs(x - y) <= 1e-9 * size for p, q in zip(a, b) for x, y in zip(p, q))


def _matched(a, b, size):
    left = list(b)
    for p in a:
        k = next((k for k, q in enumerate(left) if _same([p], [q], size)), None)
        if k is None:
            return False
        left.pop(k)
    return not left


def _rect(x0, y0, x1, y1):
    return px.Wire([px.Line((x0, y0), (x1, y0)), px.Line((x1, y0), (x1, y1)), px.Line((x1, y1), (x0, y1)), px.Line((x0, y1), (x0, y0))]).Face()


RING = px.Wire([px.Line((1, 0), (2, 0)), px.Line((2, 0), (2, 1)), px.Arc((2, 1), (2, 3), (2, 2)), px.Line((2, 3), (1, 3)), px.Line((1, 3), (1, 0))]).Face()
SLOT = px.Wire([px.Line((-2, -1), (2, -1)), px.Arc((2, -1), (2, 1), (2, 0)), px.Line((2, 1), (-2, 1)), px.Arc((-2, 1), (-2, -1), (-2, 0))]).Face()
NOTCH = px.Wire([px.Line((-2, -1), (2, -1)), px.Line((2, -1), (2, 1)), px.Line((2, 1), (1, 1)), px.Arc((1, 1), (-1, 1), (0, 1), True), px.Line((-1, 1), (-2, 1)),
                 px.Line((-2, 1), (-2, -1))]).Face()


def _plate():
    plate = _rect(-3, -2, 3, 2) - px.Circle((1.5, 0.5), 0.75).Face()
    return plate if isinstance(plate, px.Face) else plate.faces[0]


# name: (px3's part, the own shape, size, px3's faces in the decided order, whether edges and vertices match px3's)
def _cases():
    yield "box", px3.Box(C, 4, 3, 2), M._ExtrudedSolid(_rect(0, 0, 4, 3), C, Z, XA, 2.0), 4, None, False
    yield "cylinder", px3.Cylinder(C, 1.5, 2), M._ExtrudedSolid(px.Circle((0, 0), 1.5).Face(), C, Z, XA, 2.0), 2, None, False
    yield "cone narrowing", px3.Cone(C, 2, 1, 3), M._ConeSolid(C, Z, XA, 2.0, 1.0, 3.0), 3, None, True
    yield "cone widening", px3.Cone(C, 1, 2, 3), M._ConeSolid(C, Z, XA, 1.0, 2.0, 3.0), 3, None, True
    yield "cone pointed", px3.Cone(C, 2, 0, 3), M._ConeSolid(C, Z, XA, 2.0, 0.0, 3.0), 3, None, False
    yield "cone pointed down", px3.Cone(C, 0, 2, 3), M._ConeSolid(C, Z, XA, 0.0, 2.0, 3.0), 3, None, True
    yield "sphere", px3.Sphere(C, 2), M._SphereSolid(C, Z, XA, 2.0), 2, None, True
    yield "torus", px3.Torus((0, 0, 0), 5, 1.5), M._RevolvedSolid(px.Circle((5, 0), 1.5).Face(), ORIGIN, (0.0, -1.0, 0.0), XA, (0.0, 0.0), (0.0, 1.0), 360.0), 5, None, True
    yield "pad slot", px3.Pad(SLOT, 1.5), M._ExtrudedSolid(SLOT, ORIGIN, Z, XA, 1.5), 2, None, True
    yield "pad circle", px3.Pad(px.Circle((0, 0), 1.5).Face(), 2.0), M._ExtrudedSolid(px.Circle((0, 0), 1.5).Face(), ORIGIN, Z, XA, 2.0), 2, None, True
    yield "pad notch", px3.Pad(NOTCH, 1.0), M._ExtrudedSolid(NOTCH, ORIGIN, Z, XA, 1.0), 2, None, True
    yield "pad plate with a hole", px3.Pad(_plate(), 1.0), M._ExtrudedSolid(_plate(), ORIGIN, Z, XA, 1.0), 3, None, True
    # px3's full turn lists the sides that are planes last, not in the profile's edge order
    yield "revolve full", px3.Revolve(RING, px.V), M._RevolvedSolid(RING, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 360.0), 3, [3, 0, 1, 4, 2], False
    yield "revolve partial", px3.Revolve(RING, px.V, 90), M._RevolvedSolid(RING, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 90.0), 3, None, False
    disc = _rect(0, 0, 2, 3)
    yield "revolve on the axis full", px3.Revolve(disc, px.V), M._RevolvedSolid(disc, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 360.0), 3, [1, 0, 2], False
    yield "revolve on the axis partial", px3.Revolve(disc, px.V, 120), M._RevolvedSolid(disc, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 120.0), 3, None, False


def test_own_primitives_list_their_faces_edges_and_vertices_as_px3_decided():
    for name, theirs, own, size, decided, same_order in _cases():
        occ = theirs.ToOCCShape()
        exported = M._SolidOcc(own)
        tf, te, tv = _places(occ)
        of, oe, ov = _places(exported)
        assert _same(of, tf if decided is None else [tf[k] for k in decided], size), name
        assert len(oe) == len(te) and len(ov) == len(tv), name
        if same_order:
            assert _same(oe, te, size) and _same(ov, tv, size), name
        else:
            assert _matched(oe, te, size) and _matched(ov, tv, size), name
        out = M._SolidOut(own)
        assert out["problems"] == [], (name, out["problems"])
        assert abs(sum(out["volumes"]) - occ.mass) <= 1e-9 * size**3, name
        vertices, edges, faces, shells = out["shape"][:4]
        assert _same([tuple(v) for v in vertices], ov, size), name
        assert [f for f, _ in shells[0]] == list(range(len(faces))), name
        ends = [(e.vertices[0].p, e.vertices[len(e.vertices) - 1].p) for e in _unique(exported.edges) if e.mass > 0.0 and name != "sphere"]
        if name != "sphere":
            assert _same([_p(a) for a, _ in ends], [vertices[e[0]] for e in edges], size), name
            assert _same([_p(b) for _, b in ends], [vertices[e[1]] for e in edges], size), name


def test_a_profile_pinched_at_a_corner_extrudes_with_one_vertex_there():
    diamond = px.Wire([px.Line((2, 0), (2.5, 1)), px.Line((2.5, 1), (2, 2)), px.Line((2, 2), (1.5, 1)), px.Line((1.5, 1), (2, 0))]).Face()
    pinched = _rect(0, 0, 4, 3) - diamond
    pinched = pinched if isinstance(pinched, px.Face) else pinched.faces[0]
    out = M._SolidOut(M._ExtrudedSolid(pinched, ORIGIN, Z, XA, 1.0))
    assert out["problems"] == []
    assert abs(sum(out["volumes"]) - 11.0) <= 1e-12
    vertices = [tuple(v) for v in out["shape"][0]]
    assert len(vertices) == 16 and len(set(vertices)) == 16


# a triangle whose circular hole touches its side x = 1 at (1, 1), the 2D kernel's vertex in both loops: turned about the
# v axis it is one vertex of the solid with a circle per loop through it, the cylinder's and the torus's
def _touching_hole():
    f = px.Wire([px.Line((1, 0), (2.5, 1)), px.Line((2.5, 1), (1, 2)), px.Line((1, 2), (1, 0))]).Face() - px.Circle((1.25, 1), 0.25).Face()
    return f if isinstance(f, px.Face) else max(f.faces, key=lambda g: g.mass)


def test_a_revolved_hole_touching_the_outline_meets_it_at_a_circle_edge():
    import math
    out = M._SolidOut(M._RevolvedSolid(_touching_hole(), ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 360.0))
    assert out["problems"] == []
    pappus = 2.0 * math.pi * (1.5 * 1.5 - math.pi / 16.0 * 1.25)
    assert abs(sum(out["volumes"]) - pappus) <= 1e-12 * pappus
    vertices, edges = out["shape"][0], out["shape"][1]
    touch = [k for k, v in enumerate(vertices) if v == pytest.approx((1.0, 1.0, 0.0), abs=1e-15)]
    assert len(touch) == 1
    circles = [set(e[4]) for e in edges if e[0] == e[1] == touch[0]]
    assert len(circles) == 2 and not circles[0] & circles[1]


def test_both_circles_of_a_touch_vertex_carry_its_properties(monkeypatch):
    pytest.importorskip("netgen.occ")
    from planex import px3occ
    f = _touching_hole()
    touch = next(v for v in f.vertices if (v.x, v.y) == (1.0, 1.0))
    touch.name, touch.maxh = "touch", 0.05
    monkeypatch.setattr(M._px3, "_Revolve", M._px3own._Revolve)
    edges = [e for e in px3occ.Revolve(f, px.V).edges if str(e.name) == "touch"]
    assert [(e.kind, e.maxh) for e in edges] == [("circle", 0.05), ("circle", 0.05)]
    assert all(e.center == pytest.approx((0.0, 1.0, 0.0), abs=1e-12) for e in edges)


# a triangle with a corner on an axis tilted out of its plane: its side across the axis from that corner a plane, its
# slanted side a cone, the side off the axis a B-spline face; the volume angle |n x a| A d, d the centroid's distance from
# the line where the profile turns along its plane (x = 0)
@pytest.mark.parametrize("degrees", [360.0, 120.0])
def test_a_triangle_revolved_about_a_skew_axis_through_its_corner(degrees):
    import math
    triangle = px.Wire([px.Line((0, 0), (3, 0)), px.Line((3, 0), (3, 2)), px.Line((3, 2), (0, 0))]).Face()
    shape = M._SkewRevolvedSolid(triangle, ORIGIN, Z, XA, (0.0, 0.0, 0.0), (0.0, 1.0, 0.5), degrees)
    out = M._SolidOut(shape)
    assert out["problems"] == []
    exact = math.radians(degrees) / 1.25**0.5 * 3.0 * 2.0
    assert abs(sum(out["volumes"]) - exact) <= 1e-12 * exact
    kinds = M._px3own._Part(shape, "tri").faces
    assert sorted(f.kind for f in kinds if f.kind != "plane") == ["bspline", "cone"]


# spline profiles: the own solid written to OCC and read back by the own import keeps its volume
SPLINE_PLATE = px.Face([px.Line((0, 0), (4, 0)), px.Line((4, 0), (4, 2)), px.Spline([(4, 2), (3, 2.8), (1, 2.4), (0, 2)]), px.Line((0, 2), (0, 0))])
SPLINE_RING = px.Face([px.Spline([(1, 0), (3, 1), (1, 2)]), px.Line((1, 2), (1, 0))])


@pytest.mark.parametrize("name", ["pad", "revolve", "revolve, a third"])
def test_a_spline_profile_s_solid_round_trips_through_occ_with_its_volume(name):
    own = {"pad": lambda: M._ExtrudedSolid(SPLINE_PLATE, ORIGIN, Z, XA, 3.0),
           "revolve": lambda: M._RevolvedSolid(SPLINE_RING, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 360.0),
           "revolve, a third": lambda: M._RevolvedSolid(SPLINE_RING, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 120.0)}[name]()
    out = M._SolidOut(own)
    assert out["problems"] == []
    exported = M._SolidOcc(own)
    back = M._Integrals(exported)
    print(name, "own", sum(out["volumes"]), "read back", sum(back["volumes"]), "OCC", sum(back["occ_volumes"]))
    assert sum(back["volumes"]) == pytest.approx(sum(out["volumes"]), rel=1e-12)
    assert sum(back["occ_volumes"]) == pytest.approx(sum(out["volumes"]), rel=1e-9)


# wires and vertices one dimension up: an extruded wire is the pad's sides without its caps, a vertex a line, a turned
# vertex a circle or an arc; each carries what it was made from
def _faces(shape, scope="s"):
    return M._px3own._Part(shape, scope).faces


SLOT_WIRE = px.Wire([px.Line((-2, -1), (2, -1)), px.Arc((2, -1), (2, 1), (2, 0)), px.Line((2, 1), (-2, 1)), px.Arc((-2, 1), (-2, -1), (-2, 0))])
SPLINE_WIRE = px.Wire([px.Line((0, 0), (4, 0)), px.Line((4, 0), (4, 2)), px.Spline([(4, 2), (3, 2.8), (1, 2.4), (0, 2)]), px.Line((0, 2), (0, 0))])


@pytest.mark.parametrize("wire", [SLOT_WIRE, SPLINE_WIRE], ids=["slot", "spline plate"])
def test_an_extruded_closed_wire_is_the_pad_s_sides(wire):
    surface = M._ExtrudedSurface(wire, ORIGIN, Z, XA, 1.5)
    out = M._SolidOut(surface)
    assert out["problems"] == [] and out["counts"][3:] == (1, 0)
    ours, pad = _faces(surface), _faces(M._ExtrudedSolid(wire.Face(), ORIGIN, Z, XA, 1.5))[1:-1]
    assert [(f.kind, f.mass) for f in ours] == [(f.kind, f.mass) for f in pad]


def test_an_extruded_open_wire_of_a_line_an_arc_and_a_spline():
    import math
    wire = px.Wire([px.Line((0, 0), (3, 0)), px.Arc((3, 0), (3, 2), (3, 1)), px.Spline([(3, 2), (2, 3), (0, 2.5)])])
    surface = M._ExtrudedSurface(wire, ORIGIN, Z, XA, 2.0)
    out = M._SolidOut(surface)
    assert out["problems"] == []
    assert out["counts"] == (8, 10, 3, 1, 0)
    faces = _faces(surface)
    assert [f.kind for f in faces] == ["plane", "cylinder", "bspline"]
    assert faces[0].mass == 6.0
    assert faces[1].mass == pytest.approx(2.0 * math.pi, rel=1e-15)
    closed = px.Wire([px.Line((0, 0), (3, 0)), px.Arc((3, 0), (3, 2), (3, 1)), px.Spline([(3, 2), (2, 3), (0, 2.5)]), px.Line((0, 2.5), (0, 0))])
    assert faces[2].mass == _faces(M._ExtrudedSolid(closed.Face(), ORIGIN, Z, XA, 2.0))[3].mass


def test_an_extruded_wire_s_faces_and_edges_carry_its_edges_and_vertices():
    line = px.Line((0, 0), (3, 0))
    line.name = "bottom"
    wire = px.Wire([line, px.Line((3, 0), (3, 2))])
    corner = next(v for v in wire.vertices if (v.x, v.y) == (3.0, 0.0))
    corner.name, corner.maxh = "corner", 0.05
    part = M._px3own._Part(M._ExtrudedSurface(wire, ORIGIN, Z, XA, 1.0), "s")
    assert [str(f.name) for f in part.faces] == ["bottom", "None"]
    posts = [e for e in part.edges if str(e.name) == "corner"]
    assert len(posts) == 1 and posts[0].maxh == 0.05 and posts[0].center == pytest.approx((3.0, 0.0, 0.5))


def test_an_extruded_vertex_is_a_line_with_its_properties():
    shape = M._ExtrudedEdge((1.0, 2.0), "v", 0.1, ORIGIN, Z, XA, 2.5)
    out = M._SolidOut(shape)
    assert out["problems"] == [] and out["counts"] == (2, 1, 0, 0, 0)
    edge = M._px3own._Part(shape, "e").edges[0]
    assert (edge.kind, edge.mass, str(edge.name), edge.maxh) == ("line", 2.5, "v", 0.1)
    assert edge.center == pytest.approx((1.0, 2.0, 1.25), abs=1e-15)


@pytest.mark.parametrize("degrees, kind, vertices", [(360.0, "circle", 1), (120.0, "arc", 2)])
def test_a_turned_vertex_is_a_circle_or_an_arc_with_its_properties(degrees, kind, vertices):
    import math
    shape = M._RevolvedEdge((2.0, 1.0), "v", 0.1, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), degrees)
    out = M._SolidOut(shape)
    assert out["problems"] == [] and out["counts"] == (vertices, 1, 0, 0, 0)
    edge = M._px3own._Part(shape, "e").edges[0]
    assert (edge.kind, str(edge.name), edge.maxh) == (kind, "v", 0.1)
    assert edge.mass == pytest.approx(2.0 * math.radians(degrees), rel=1e-15)


def test_a_vertex_on_the_axis_is_not_turned():
    with pytest.raises(ValueError, match=r"^RevolvedEdge: the vertex \(0, 1\) is on the axis, so it would turn into itself"):
        M._RevolvedEdge((0.0, 1.0), "v", 0.1, ORIGIN, Z, XA, (0.0, 0.0), (0.0, 1.0), 360.0)


# ruled surfaces between two edges on the planes z = 0 and z = 3, against px3occ's ruled loft of the same two wires
def _at(z):
    return px.Plane(px.XY, (0, 0, z))


RULED = {
    "two lines": ([px.Line((0, 0), (4, 0), plane=_at(0))], [px.Line((1, 2), (3, 2), plane=_at(3))], "plane", 3.0 * 13**0.5),
    "skew lines": ([px.Line((0, 0), (4, 0), plane=_at(0))], [px.Line((0, 2), (1, 5), plane=_at(3))], "bspline", None),
    "a line and an arc": ([px.Line((0, 0), (2, 0), plane=_at(0))], [px.Arc((2, 0), (0, 2), (0, 0), plane=_at(3))], "bspline", None),
    "two coaxial arcs": ([px.Arc((2, 0), (0, 2), (0, 0), plane=_at(0))], [px.Arc((1, 0), (0, 1), (0, 0), plane=_at(3))], "cone", None),
    "two splines": ([px.Spline([(0, 0), (1, 1), (3, -1), (4, 0)], plane=_at(0))], [px.Spline([(0, 1), (2, 2), (4, 1)], plane=_at(3))], "bspline", None),
}


# open): a ruled face matches at equal parameters, and an arc's parameter is its NURBS form's: the
# own quarter arcs and OCC's conversion differ, so the line-and-arc face differs from px3occ's by 1.3e-4 of its area
ARC_PARAMETER = pytest.mark.xfail(strict=True, reason="an arc's parameter in a ruled face: the own rational arcs, not OCC's form")


@pytest.mark.parametrize("name", [pytest.param(n, marks=ARC_PARAMETER) if n == "a line and an arc" else n for n in RULED])
def test_a_ruled_surface_is_px3occ_s(name):
    import math
    pytest.importorskip("netgen.occ")
    from planex import px3occ
    a, b, kind, exact = RULED[name]
    shape = M._RuledSurface(px.Wire(a), (0.0, 0.0, 0.0), Z, XA, px.Wire(b), (0.0, 0.0, 3.0), Z, XA)
    out = M._SolidOut(shape)
    assert out["problems"] == []
    ours = _faces(shape)
    # coupling=px3.Vertices: OCC's own matching (it may turn a section round) off, as the own ruled surface takes the edges as given
    theirs = px3occ.MultiSections([px.Wire(a), px.Wire(b)], ruled=True, coupling=px3occ.Vertices)
    area = sum(f.mass for f in theirs.faces)
    print(name, "own", [f.kind for f in ours], ours[0].mass, "px3occ", [f.kind for f in theirs.faces], area)
    assert [f.kind for f in ours] == [kind]
    assert ours[0].mass == pytest.approx(area, rel=1e-9)
    if name == "two coaxial arcs":
        exact = 3.0 * math.pi * 10**0.5 / 4.0
    if exact:
        assert ours[0].mass == pytest.approx(exact, rel=1e-14)


def test_two_lines_whose_rulings_cross_are_refused():
    with pytest.raises(ValueError, match=r"^RuledSurface: the lines between the two curves cross each other"):
        M._RuledSurface(px.Wire([px.Line((0, 0), (4, 0))]), ORIGIN, Z, XA, px.Wire([px.Line((4, 2), (0, 2))]), ORIGIN, Z, XA)


# The NURBS Book A5.9: the raised curve is the same curve (a line, a rational quarter circle, a cubic with a double knot)
@pytest.mark.parametrize("degree, knots, poles, weights, by", [
    (1, [0, 0, 1, 1], [(0, 0, 0), (1, 2, 3)], [], 2),
    (2, [0, 0, 0, 1, 1, 1], [(1, 0, 0), (1, 1, 0), (0, 1, 0)], [1, 0.5**0.5, 1], 1),
    (3, [0, 0, 0, 0, 0.3, 0.7, 0.7, 1, 1, 1, 1], [(0, 0, 0), (1, 2, 0), (2, -1, 1), (3, 0, 2), (4, 1, 0), (5, 2, 1), (6, 0, 0)], [], 2),
])
def test_a_raised_degree_keeps_the_curve(degree, knots, poles, weights, by):
    at = [knots[0] + (knots[-1] - knots[0]) * k / 200 for k in range(201)]
    out = M._CurveElevated(degree, [float(t) for t in knots], [tuple(map(float, p)) for p in poles], [float(w) for w in weights], by, at)
    assert out["degree"] == degree + by
    assert len(out["knots"]) == out["poles"] + degree + by + 1
    worst = max(abs(x - y) for p, q in zip(out["before"], out["after"]) for x, y in zip(p, q))
    print("worst", worst)
    assert worst <= 4e-15
    if weights:
        assert all(abs(x * x + y * y - 1.0) <= 1e-15 for x, y, _ in out["after"])
