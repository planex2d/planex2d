# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's calls on the own kernel that were on OCC only before: each own route against px3occ for the same input (counts, volume, area or length, the own check clean), and
the cases that stay refused."""
import math

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3, px3occ
from planex._part import _revolve

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
REL = 1e-9


def own_box(corner, l, w, h, scope):
    return OWN._Part(M._BoxSolid(corner, Z, X, l, w, h), scope)


def checked(part):
    out = M._SolidOut(part._shape)
    assert out["problems"] == []
    return out


def test_own_close_surface_of_a_closed_revolved_sheet():
    profile = px.Wire([px.Line((0, 0), (5, 0)), px.Line((5, 0), (5, 10)), px.Line((5, 10), (0, 10))])
    closed = px3.CloseSurface(_revolve(OWN, profile, px.V, solid=False))
    ref = px3occ.CloseSurface(px3occ.Revolve(profile, px.V, solid=False))
    out = checked(closed)
    assert out["counts"][2:] == (len(ref.faces), 1, 1)
    assert closed.Measure()["volume"] == pytest.approx(ref.Measure()["volume"], rel=REL)
    assert closed.Measure()["volume"] == pytest.approx(250 * math.pi, rel=REL)


def test_own_close_surface_caps_planar_openings():
    tube = px.Line((5, 0), (5, 10))
    closed = px3.CloseSurface(_revolve(OWN, tube, px.V, solid=False), id="Closed")
    ref = px3occ.CloseSurface(px3occ.Revolve(tube, px.V, solid=False), id="Closed")
    out = checked(closed)
    assert out["counts"][2:] == (len(ref.faces), 1, 1)
    assert closed.Measure()["volume"] == pytest.approx(ref.Measure()["volume"], rel=REL)

    def caps(part):
        return [f.id[len(part.id) + 1:] for f in part.faces if ".Closed." in f.id]
    assert caps(closed) == caps(ref) == ["Closed.Face.1", "Closed.Face.2"]


def test_own_close_surface_refuses_an_opening_not_planar_and_a_solid():
    half = _revolve(OWN, px.Line((5, 0), (5, 10)), px.V, angle=180, solid=False)
    with pytest.raises(ValueError, match="is not planar; close it with px3.Face and px3.Join first"):
        px3.CloseSurface(half)
    with pytest.raises(ValueError, match="the part is a solid already"):
        px3.CloseSurface(own_box(O, 10, 20, 5, "Box.1"))


def test_own_faces_of_a_box_against_occ():
    box, ref = own_box(O, 10, 20, 5, "Box.1"), px3occ.Box(O, 10, 20, 5)
    shell = px3.Faces(box.faces)
    assert checked(shell)["counts"] == (8, 12, 6, 1, 0)
    assert shell.Measure()["area"] == pytest.approx(px3occ.Faces(ref.faces).Measure()["area"], rel=REL)
    apart = px3.Faces([box.faces.Max(px.z)[0], box.faces.Min(px.z)[0]])
    assert checked(apart)["counts"] == (8, 8, 2, 2, 0)
    assert apart.Measure()["area"] == pytest.approx(400.0, rel=REL)
    assert checked(px3.Faces(box.faces, tol=1e-6))["counts"] == (8, 12, 6, 1, 0)


def test_own_wires_of_a_face_against_occ():
    box, ref = own_box(O, 10, 20, 5, "Box.1"), px3occ.Box(O, 10, 20, 5)
    wire = px3.Wires(box.faces.Max(px.z)[0].edges)
    assert checked(wire)["counts"] == (4, 4, 0, 0, 0)
    assert wire.Measure()["length"] == pytest.approx(px3occ.Wires(ref.faces.Max(px.z)[0].edges).Measure()["length"], rel=REL)


def test_own_merge_faces_of_a_fused_pair_against_occ():
    from netgen import occ

    fused = occ.Fuse([occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(10, 10, 10)), occ.Box(occ.Pnt(10, 0, 0), occ.Pnt(20, 10, 10))])
    ref = px3occ.FromOCC(fused, merge_faces=False)
    part = OWN._Part(M._SolidOf(ref), "Fused.1")
    assert len(part.faces) == len(ref.faces) == 10
    merged = px3.MergeFaces(part)
    out = checked(merged)
    assert out["counts"][2:] == (len(px3occ.MergeFaces(ref).faces), 1, 1) == (6, 1, 1)
    assert merged.Measure()["volume"] == pytest.approx(2000.0, rel=REL)


def test_own_merge_faces_of_chosen_groups_against_occ():
    from netgen import occ

    fused = occ.Fuse([occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(10, 10, 10)), occ.Box(occ.Pnt(10, 0, 0), occ.Pnt(20, 10, 10))])
    ref = px3occ.FromOCC(fused, merge_faces=False)
    part = OWN._Part(M._SolidOf(ref), "Fused.1")
    tops = lambda p: p.faces.Sorted(px.z)[-2:]
    bottoms = lambda p: p.faces.Sorted(px.z)[:2]
    for groups in (tops, lambda p: [tops(p), bottoms(p)]):
        merged, expected = px3.MergeFaces(part, groups(part), id="M"), px3occ.MergeFaces(ref, groups(ref), id="M")
        out = checked(merged)
        assert out["counts"][2:] == (len(expected.faces), 1, 1)
        # the merged face takes the first face's id (the ids' first scope is the read part's own number)
        assert sorted(f.id.split(".", 2)[2] for f in merged.faces) == sorted(f.id.split(".", 2)[2] for f in expected.faces)
        assert merged.Measure()["volume"] == pytest.approx(2000.0, rel=REL)
    for given in (part, ref):
        with pytest.raises(ValueError, match="MergeFaces: .*Face.* touch"):
            px3.MergeFaces(given, [given.faces.Sorted(px.z)[-1], given.faces.Sorted(px.x)[0]])
    with pytest.raises(ValueError, match="MergeFaces: Face.[0-9]+ is in two groups"):
        px3.MergeFaces(part, [tops(part), tops(part)[1:]])
    # two cylinders on one axis, the second's seam a quarter turn on: its side face is split at the first's seam and both
    # pieces stay in the group (OCC refuses: its seams do not line up)
    stacked = occ.Fuse([occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, 5, 10),
                        occ.Cylinder(occ.Pnt(0, 0, 10), occ.Z, 5, 10).Rotate(occ.Axis((0, 0, 0), occ.Z), 90)])
    ref = px3occ.FromOCC(stacked, merge_faces=False)
    part = OWN._Part(M._SolidOf(ref), "Stacked.1")
    with pytest.raises(ValueError, match="seams that do not line up"):
        px3occ.MergeFaces(ref, ref.faces(kind="cylinder"))
    merged = px3.MergeFaces(part, part.faces(kind="cylinder"))
    out = checked(merged)
    assert out["counts"][2:] == (3, 1, 1)
    assert merged.Measure()["volume"] == pytest.approx(500 * math.pi, rel=REL)
    assert merged.Measure()["area"] == pytest.approx(250 * math.pi, rel=REL)


def test_own_glue_of_more_than_two_parts_against_occ():
    def boxes(kind, places):
        if kind is OWN:
            parts = [own_box(p, 10, 10, 10, f"B{k}.1") for k, p in enumerate(places)]
            for k, p in enumerate(parts):
                p.solids[0].name = f"s{k}"
            return OWN._Glue(parts, True)
        return px3occ.Glue([px3occ.Box(p, 10, 10, 10) for p in places])
    for places in ([O, (10, 0, 0), (20, 0, 0)], [O, (10, 0, 0), (0, 10, 0), (10, 10, 0)]):
        made, expected = boxes(OWN, places), boxes(px3occ, places)
        out = checked(made)
        assert (len(made.solids), len(made.faces)) == (len(expected.solids), len(expected.faces))
        assert out["volumes"] == pytest.approx([1000.0] * len(places), rel=REL)
        assert [s.name for s in made.solids] == [f"s{k}" for k in range(len(places))]
    # the rule, the later part wins: A - C, B - C and C (OCC's general fuse keeps A and C's overlap apart)
    overlap = boxes(OWN, [O, (10, 0, 0), (5, 0, 0)])
    assert checked(overlap)["volumes"] == pytest.approx([500.0, 500.0, 1000.0], rel=REL)


def test_own_projection_of_a_wire_onto_a_box_face_against_occ():
    box, ref = own_box(O, 10, 10, 10, "Box.1"), px3occ.Box(O, 10, 10, 10)
    wire = px.Wire([px.Line((2, 2), (8, 2)), px.Line((8, 2), (8, 8))])
    wire.edges[0].name = "first"
    made, expected = px3.Projection(wire, box.faces.Max(px.z), id="Proj"), px3occ.Projection(wire, ref.faces.Max(px.z), id="Proj")

    def local(part, views):
        return [(v.id[len(part.id) + 1:], v.name) for v in views]
    assert local(made, made.edges) == local(expected, expected.edges) == [("Proj.Edge.1", "first"), ("Proj.Edge.2", None)]
    assert local(made, made.vertices) == local(expected, expected.vertices)
    assert made.Measure()["length"] == pytest.approx(expected.Measure()["length"], rel=REL)
    assert checked(made)["counts"] == (3, 2, 0, 0, 0)


def test_own_projection_of_a_circle_onto_a_cylinder_nearest_against_occ():
    cylinder = M._CylinderSolid(O, Z, X, 5, 10)
    part, ref = OWN._Part(cylinder, "Cyl.1"), px3occ.FromOCC(M._SolidOcc(cylinder))
    circle = px.Circle((0, 5), 1, plane=px.Plane(px.XZ, (0, -10, 0)))
    made = px3.Projection(circle, part.faces(kind="cylinder"), nearest=True)
    expected = px3occ.Projection(circle, ref.faces(kind="cylinder"), nearest=True)
    assert made.Measure()["length"] == pytest.approx(expected.Measure()["length"], rel=1e-7)
    checked(made)


def test_own_projection_onto_a_cylinder_every_piece_against_occ():
    cylinder = M._CylinderSolid(O, Z, X, 5, 10)
    part, ref = OWN._Part(cylinder, "Cyl.1"), px3occ.FromOCC(M._SolidOcc(cylinder))
    circle = px.Circle((0, 5), 1, plane=px.Plane(px.XZ, (0, -10, 0)))
    made = px3.Projection(circle, part.faces(kind="cylinder"), nearest=False)
    expected = px3occ.Projection(circle, ref.faces(kind="cylinder"), nearest=False)
    # the cut curves are fitted (the shearing's fit tolerance, 1e-9 of the size at most 1e-7)
    assert made.Measure()["length"] == pytest.approx(expected.Measure()["length"], rel=1e-7)
    checked(made)
    with pytest.raises(NotImplementedError, match="along the face's normals"):
        px3.Projection(circle, part.faces(kind="cylinder"), direction=px3.Normal)
    with pytest.raises(NotImplementedError, match="vertices=True"):
        px3.Projection(circle, part.faces(kind="cylinder"), vertices=True)


def test_own_measure_of_several_faces_and_edges_against_occ():
    for part in (own_box(O, 10, 10, 10, "Box.1"), px3occ.Box(O, 10, 10, 10)):
        top, bottom = part.faces.Max(px.z)[0], part.faces.Min(px.z)[0]
        faces, edges = part.Measure([top, bottom]), part.Measure(list(top.edges))
        assert (faces["type"], faces["faces"], faces["edges"]) == ("compound", 2, 8)
        assert faces["area"] == pytest.approx(200.0, rel=REL)
        assert faces["center"] == pytest.approx((5.0, 5.0, 5.0), abs=1e-12)
        assert np.allclose(faces["inertia"], [[20000 / 3, 0, 0], [0, 20000 / 3, 0], [0, 0, 10000 / 3]], rtol=REL, atol=1e-9)
        assert (edges["type"], edges["edges"]) == ("compound", 4)
        assert edges["length"] == pytest.approx(40.0, rel=REL)
        assert edges["center"] == pytest.approx((5.0, 5.0, 10.0), abs=1e-12)
    box = own_box(O, 10, 10, 10, "Box.1")
    with pytest.raises(NotImplementedError, match="Measure\\(to=\\): a distance between shapes"):
        box.Measure(to=(20, 0, 0))


def test_own_measure_of_solids_vertices_mixed_kinds_and_parts_against_occ():
    def measures(kernel):
        if kernel is OWN:
            a, b, c = own_box(O, 10, 10, 10, "A"), own_box((20, 0, 0), 5, 5, 5, "B"), own_box((10, 0, 0), 10, 10, 10, "C")
            glued = OWN._Glue([a, c], True)
        else:
            a, b = px3occ.Box(O, 10, 10, 10), px3occ.Box((20, 0, 0), 5, 5, 5)
            glued = px3occ.Glue([a, px3occ.Box((10, 0, 0), 10, 10, 10)])
        top = a.faces.Max(px.z)[0]
        corner = lambda part, p: [v for v in part.vertices if np.allclose(v.Measure()["center"], p)][0]
        return [glued.Measure(list(glued.solids)), a.Measure([corner(a, (0, 10, 0)), corner(a, (10, 10, 10))]),
                a.Measure([top, a.faces.Min(px.z)[0].edges.Min(px.y)[0]]), a.Measure([a.solids[0], b.faces.Max(px.z)[0]]),
                a.Measure([a, b]), a.Measure([top.edges.Min(px.y)[0], corner(b, (25, 5, 5))])]

    for own, occ in zip(measures(OWN), measures(px3occ)):
        assert own["type"] == occ["type"] == "compound"
        assert [own.get(k) for k in ("solids", "faces", "edges")] == [occ.get(k) for k in ("solids", "faces", "edges")]
        for k in ("volume", "area", "length"):
            assert own.get(k, 0.0) == pytest.approx(occ.get(k, 0.0), rel=REL)
        assert np.allclose(own["center"], occ["center"], rtol=REL, atol=1e-9)
        assert np.allclose(own["inertia"], occ["inertia"], rtol=REL, atol=1e-9)
        assert np.allclose(own["bounding_box"], occ["bounding_box"], rtol=REL, atol=1e-9)
    # two solids glued: 2000, the shared wall once
    assert measures(OWN)[0]["volume"] == pytest.approx(2000.0, rel=REL) and measures(OWN)[0]["faces"] == 11
    with pytest.raises(TypeError, match="is no px3 part, solid, face, edge or vertex"):
        own_box(O, 10, 10, 10, "A").Measure([px.Line((0, 0), (1, 0))])


def test_own_join_of_curves():
    c, s = 2.5, 5 * math.sin(math.pi / 3)
    a, b, d, e = (c, 2.0, -s), (-c, 2.0, -s), (-c, 8.0, -s), (c, 8.0, -s)
    parts = [OWN._ArcThrough(a, (0.0, 2.0, -5.0), b, "Arc.1"), OWN._CurveLine(b, d, "Line.1"),
             OWN._ArcThrough(d, (0.0, 8.0, -5.0), e, "Arc.2"), OWN._CurveLine(e, a, "Line.2")]
    joined = px3.Join(parts)
    assert checked(joined)["counts"] == (4, 4, 0, 0, 0)
    assert joined.Measure()["length"] == pytest.approx(10 * math.pi / 3 + 12, rel=REL)
    with pytest.raises(ValueError, match="surfaces and curves mixed"):
        px3.Join([parts[0], _revolve(OWN, px.Line((5, 0), (5, 10)), px.V, solid=False)])
    # tol: ends at one point joined as without it; ends apart beyond tol stay apart, within it they are moved onto one point
    joined = px3.Join(parts, tol=1e-6)
    assert checked(joined)["counts"] == (4, 4, 0, 0, 0)
    assert joined.Measure()["length"] == pytest.approx(10 * math.pi / 3 + 12, rel=REL)
    moved = parts[:3] + [OWN._CurveLine(e, (a[0], a[1], a[2] + 1e-4), "Line.3")]
    assert checked(px3.Join(moved, tol=1e-6))["counts"] == (5, 4, 0, 0, 0)
    assert checked(px3.Join(moved, tol=1e-3))["counts"] == (4, 4, 0, 0, 0)
    with pytest.raises(ValueError, match="tol is a length >= 0"):
        px3.Join(parts, tol=-1.0)
    pipe = _revolve(OWN, px.Line((5, 0), (5, 10)), px.V, solid=False)
    assert px3.Join([pipe], tol=1e-6).Measure()["area"] == pytest.approx(pipe.Measure()["area"], rel=REL)


def test_own_wires_with_tol_join_ends_across_parts_against_occ():
    from netgen import occ

    ends = [((0, 0, 0), (10, 0, 0)), ((10, 0, 0), (10, 5, 0)), ((10, 5, 0), (0, 5, 0)), ((0, 5, 1e-4), (0, 0, 0))]
    own = [OWN._CurveLine(p, q, f"Line.{k + 1}") for k, (p, q) in enumerate(ends)]
    ref = [px3occ.FromOCC(occ.Segment(occ.Pnt(*p), occ.Pnt(*q))) for p, q in ends]
    edges = lambda parts: [e for p in parts for e in p.edges]
    for tol in (1e-6, None):
        made, expected = px3.Wires(edges(own), tol=tol), px3occ.Wires(edges(ref), tol=tol)
        assert checked(made)["counts"][:2] == (len(expected.vertices), len(expected.edges))
        assert made.Measure()["length"] == pytest.approx(expected.Measure()["length"], rel=REL)
    assert checked(px3.Wires(edges(own), tol=1e-6))["counts"][:2] == (5, 4)
    assert checked(px3.Wires(edges(own), tol=1e-3))["counts"][:2] == (4, 4)


def test_own_pad_and_pocket_along_a_tilted_dir_against_occ():
    square = px.Move((0, 0)).Rectangle(10, 10).Face()
    holed = (px.Move((0, 0)).Rectangle(20, 20).Face() - px.Face([px.Circle((10, 10), 4)])).faces[0].Copy()
    top = px.Move((10, 10), plane=px.Plane(px.XY, (0, 0, 10))).Rectangle(5, 5).Face()
    cases = [(lambda k: k.Pad(square, 5, dir=(1, 0, 1)), None),
             (lambda k: k.Pad(holed, 5, length2=2, dir=(1, 1, 2), reverse=True), None),
             (lambda k: k.Pad(square, dir=(1, 0, 1), until=px.Plane(px.XY, (0, 0, 7))), 700.0),
             (lambda k: k.Pocket(own_box(O, 30, 30, 10, "Box.1") if k is OWN else px3occ.Box(O, 30, 30, 10), top, 4, dir=(1, 0, -2)), None),
             (lambda k: k.Pocket(own_box(O, 30, 30, 10, "Box.1") if k is OWN else px3occ.Box(O, 30, 30, 10), top, dir=(1, 0, -2), until=px.last), 8750.0)]
    for build, exact in cases:
        made, expected = build(OWN), build(px3occ)
        checked(made)
        assert made.Measure()["volume"] == pytest.approx(expected.Measure()["volume"], rel=REL)
        assert made.Measure()["center"] == pytest.approx(expected.Measure()["center"], rel=REL, abs=1e-12)
        assert (len(made.faces), len(made.edges)) == (len(expected.faces), len(expected.edges))
        if exact is not None:
            assert made.Measure()["volume"] == pytest.approx(exact, rel=REL)
    assert OWN.Pad(square, 5, dir=(1, 0, 1)).Measure()["volume"] == pytest.approx(500 / math.sqrt(2), rel=REL)


def test_own_revolved_cut_about_an_axis_off_the_profile_plane_against_occ():
    profile = px.Move((5, 1), plane=px.Plane(px.XY, (0, 0, 10))).Rectangle(4, 4).Face()
    axis = ((0, 0, 0), (1, 0, 0))
    made = px3.RevolvedCut(own_box(O, 20, 20, 20, "Box.1"), profile, axis)
    expected = px3.RevolvedCut(px3occ.Box(O, 20, 20, 20), profile, axis)
    checked(made)
    assert made.Measure()["volume"] == pytest.approx(expected.Measure()["volume"], rel=REL)
    assert 8000 - made.Measure()["volume"] == pytest.approx(24 * math.pi, rel=REL)


def test_own_hole_until_a_curved_face_against_occ():
    sphere = M._SphereSolid((10.0, 10.0, -5.0), Z, X, 12.0)
    own_sphere, occ_sphere = OWN._Part(sphere, "Sph.1"), px3occ.FromOCC(M._SolidOcc(sphere))
    sketch = px.Move((10, 10), plane=px.Plane(px.XY, (0, 0, 20))).Circle(2)
    for angle in (None, 118):
        made = px3.Hole(own_box(O, 20, 20, 20, "Box.1"), sketch, until=own_sphere.faces[0], point_angle=angle)
        expected = px3.Hole(px3occ.Box(O, 20, 20, 20), sketch, until=occ_sphere.faces[0], point_angle=angle)
        checked(made)
        assert made.Measure()["volume"] == pytest.approx(expected.Measure()["volume"], rel=REL)
        assert len(made.faces) == len(expected.faces)
    plain = px3.Hole(own_box(O, 20, 20, 20, "Box.1"), sketch, until=own_sphere.faces[0])
    assert 8000 - plain.Measure()["volume"] == pytest.approx(4 * math.pi * 13, rel=REL)
    with pytest.raises(ValueError, match="offset= with a curved face is not available yet"):
        px3.Hole(own_box(O, 20, 20, 20, "Box.1"), sketch, until=own_sphere.faces[0], offset=1)


def test_a_curve_developed_on_a_curved_face_goes_to_netgen_as_a_curve_in_space():
    cylinder = OWN._Part(M._CylinderSolid(O, Z, X, 5, 30), "C.1")
    for end in ((0, 3), (10, 5), (6 * math.pi * 5, 9)):
        helix = px3.Develop(px.Line((0, 0), end, plane=px.Plane(px.YZ, (5, 0, 0))), cylinder.faces(kind="cylinder"), origin=(5, 0, 2))
        (edge,) = helix.ToOCCShape().edges
        assert edge.mass == pytest.approx(math.hypot(*end), rel=1e-9)
        lo, hi = edge.parameter_interval
        for t in np.linspace(lo, hi, 40):
            p = edge.Value(t)
            assert math.hypot(p.x, p.y) == pytest.approx(5, abs=1e-7)


def test_an_own_part_is_meshed_and_checked_as_any_part():
    drilled = own_box(O, 10, 10, 4, "Box.1") - OWN._Part(M._CylinderSolid((5.0, 5.0, 0.0), Z, X, 2, 4), "C.1")
    drilled.faces.Max(px.z).name = "top"
    drilled.faces(kind="cylinder")[0].maxh = 0.5
    assert px.debug.CheckShape(drilled) == px.debug.CheckShape(drilled.ToOCCShape())
    mesh = px.OCCGeometry(drilled).GenerateMesh(maxh=5)
    names = [mesh.GetBCName(k) for k in range(len(drilled.faces))]
    assert names.index("top") == [f.name for f in drilled.faces].index("top")
    round_face = [f.kind for f in drilled.faces].index("cylinder") + 1
    assert sum(1 for e in mesh.Elements2D() if mesh.FaceDescriptor(e.index).surfnr == round_face) >= 2 * math.pi * 2 / 0.5


def test_own_develop_onto_a_cylinder_and_a_cone_against_occ():
    plane = px.Plane(px.YZ, (5, 0, 0))
    rectangle = px.Move((-2, 3), plane=plane).Rectangle(4, 4)
    circle = px.Circle((0, 5), 1.5, plane=plane)
    arc = px.Arc((3, 1), (0, 4), (0, 1), plane=plane)
    for shape, kind in ((M._CylinderSolid(O, Z, X, 5, 10), "cylinder"), (M._ConeSolid(O, Z, X, 5, 2, 10), "cone")):
        part, ref = OWN._Part(shape, "S.1"), px3occ.FromOCC(M._SolidOcc(shape))
        for obj, origin in ((rectangle, None), (circle, None), (arc, None), (circle, (6, 1, 5))):
            made = px3.Develop(obj, part.faces(kind=kind), origin=origin)
            expected = px3.Develop(obj, ref.faces(kind=kind), origin=origin)
            checked(made)
            assert (len(made.edges), len(made.vertices)) == (len(expected.edges), len(expected.vertices))
            # the development keeps lengths: exact on the own maps, OCC's within its fit
            assert made.Measure()["length"] == pytest.approx(sum(e.Measure()["length"] for e in _own_wires_of(obj)), rel=1e-12)
            assert made.Measure()["length"] == pytest.approx(expected.Measure()["length"], rel=1e-9)
            assert made.Measure()["center"] == pytest.approx(expected.Measure()["center"], abs=1e-8)
            theirs = np.array([v.Measure()["center"] for v in expected.vertices])
            for v in made.vertices:
                assert np.min(np.linalg.norm(theirs - np.array(v.Measure()["center"]), axis=1)) <= 1e-9
    named = px.Move((-2, 3), plane=plane).Rectangle(4, 4)
    wire = named.Wires()[0]
    wire.edges[0].name = "first"
    cylinder = OWN._Part(M._CylinderSolid(O, Z, X, 5, 10), "C.1")
    assert [e.name for e in px3.Develop(wire, cylinder.faces(kind="cylinder")).edges][0] == "first"
    with pytest.raises(NotImplementedError, match="px3.Develop with a flag or vertices=True"):
        px3.Develop(circle, cylinder.faces(kind="cylinder"), px3.DevelopHV)
    with pytest.raises(ValueError, match="the face is no surface of revolution"):
        px3.Develop(circle, cylinder.faces(kind="plane")[0])
    with pytest.raises(ValueError, match="the origin lies on the surface's axis"):
        px3.Develop(circle, cylinder.faces(kind="cylinder"), origin=(0, 0, 3))


def _own_wires_of(obj):
    return [e for w in (obj.Wires() if hasattr(obj, "Wires") else [obj]) for e in w.edges]


def test_own_part_intersection_against_occ():
    from planex._partbody import Part, _OwnPart

    def pad(kind):
        part = kind(id="P")
        part.Sketch(px.XY).Move((0, 0)).Rectangle(20, 10)
        part.Pad("Sketch.1", 10)
        return part

    def made(kind, a, b, line=False):
        part = pad(kind)
        if line:
            part.Line((5, 5, -5), (5, 5, 20))
        part.Intersection(a(part), b(part))
        curve = part._curves.items["Intersection.1"]
        return ([e.id for e in curve.edges], [v.id for v in curve.vertices], curve.Measure().get("length", 0.0),
                sorted(v.Measure()["center"] for v in curve.vertices))

    cases = [(lambda p: p, lambda p: px.Plane(px.XZ, (0, 5, 0)), False),
             (lambda p: p.faces.Max(px.z), lambda p: p.faces.Max(px.x), False),
             (lambda p: "Line.1", lambda p: p.faces.Max(px.z), True),
             (lambda p: "Line.1", lambda p: p, True)]
    for a, b, line in cases:
        own, occ = made(_OwnPart, a, b, line), made(Part, a, b, line)
        assert own[:2] == occ[:2]
        assert own[2] == pytest.approx(occ[2], rel=REL)
        assert np.allclose(own[3], occ[3], atol=1e-9)
    with pytest.raises(ValueError, match="two planes"):
        pad(_OwnPart).Intersection(px.Plane(px.XY, (0, 0, 1)), px.Plane(px.XZ, (0, 1, 0)))


def test_own_selection_propagates_by_curvature_against_occ():
    rounded = px.Face([px.Line((0, 0), (10, 0)), px.Arc((10, 0), (12, 2), (10, 2)), px.Line((12, 2), (12, 10)), px.Line((12, 10), (0, 10)),
                       px.Line((0, 10), (0, 0))])
    for part in (OWN.Pad(rounded, 5), px3occ.Pad(rounded, 5)):
        plane = part.faces.Min(px.y)[0].id
        arc = [f for f in part.faces if f.Measure()["type"] == "cylinder"][0].id
        top = part.faces.Max(px.z)[0].edges[0].id

        def chosen(prop):
            return (sorted(f.Measure()["type"] for f in part.faces(plane, propagate=prop)),
                    sorted(f.Measure()["type"] for f in part.faces(arc, propagate=prop)), len(part.edges(top, propagate=prop)))
        assert chosen(px.Tangent) == (["cylinder", "plane", "plane"], ["cylinder", "plane", "plane"], 3)
        assert chosen(px.Curvature) == (["plane"], ["cylinder"], 1)


def test_own_chamfer_by_angle_of_several_edges_against_occ():
    def along_x(part):
        return [e for e in part.faces.Max(px.z)[0].edges if abs(e.Measure()["direction"][0]) == 1.0]
    made = own_box(O, 10, 20, 5, "Box.1")
    made = made.Chamfered(along_x(made), 1, angle=30)
    ref = px3occ.Box(O, 10, 20, 5)
    expected = ref.Chamfered(along_x(ref), 1, angle=30)
    checked(made)
    assert made.Measure()["volume"] == pytest.approx(expected.Measure()["volume"], rel=REL)
    assert made.Measure()["volume"] == pytest.approx(1000 - 2 * 10 * 0.5 * math.tan(math.radians(30)), rel=REL)
    assert (len(made.faces), len(made.edges)) == (len(expected.faces), len(expected.edges))


def test_own_profiles_with_spline_edges_cut_against_occ():
    parabola = px.Face([px.Spline([(0, 0), (2, 1), (4, 0)]), px.Line((4, 0), (0, 0))])
    upper = px.Plane(px.XY, (0, 0, 10))
    pocket = px.Face([px.Spline([(5, 5), (7, 7), (9, 5)], plane=upper), px.Line((9, 5), (5, 5), plane=upper)])
    ring = px.Face([px.Spline([(5, 0), (6, 1), (5, 2)]), px.Line((5, 2), (5, 0))])
    rod = M._CylinderSolid(O, (0.0, 1.0, 0.0), X, 5.5, 3)
    cases = [(lambda k: k.Pad(parabola, until=px.Plane(px.XY, (0, 0, 5))), 40 / 3),
             (lambda k: k.Pad(parabola, until=px.Plane(origin=(0, 0, 5), normal=(0.2, 0, 1))), None),
             (lambda k: k.Pocket(own_box(O, 20, 20, 10, "B.1") if k is OWN else px3occ.Box(O, 20, 20, 10), pocket, until=px.last), None),
             (lambda k: px3.RevolvedCut(OWN._Part(rod, "C.1") if k is OWN else px3occ.FromOCC(M._SolidOcc(rod)), ring, px.V), None)]
    for build, exact in cases:
        made, expected = build(OWN), build(px3occ)
        checked(made)
        # OCC's spline faces are its approximations, 3.5e-10 off at most here
        assert made.Measure()["volume"] == pytest.approx(expected.Measure()["volume"], rel=1e-8)
        if exact is not None:
            assert made.Measure()["volume"] == pytest.approx(exact, rel=REL)


def test_own_fill_with_planex_wires_on_own_faces_against_occ():
    top = px.Plane(px.XY, (0, 0, 5))
    corners = [(0, 0), (10, 0), (10, 10), (0, 10)]
    sides = [px.Line(corners[k], corners[(k + 1) % 4], plane=top) for k in range(4)]
    made = own_box(O, 10, 10, 5, "Box.1")
    ref = px3occ.Box(O, 10, 10, 5)
    fill = px3.Face([(w, made.faces.Max(px.z)[0], px.Tangent) for w in sides])
    expected = px3.Face([(w, ref.faces.Max(px.z)[0], px.Tangent) for w in sides])
    checked(fill)
    assert fill.Measure()["area"] == pytest.approx(100.0, rel=REL)
    # OCC's fill is approximate: within its tolerance, 1e-4 of the boundary's size by default
    assert fill.Measure()["area"] == pytest.approx(expected.Measure()["area"], rel=1e-4)


def test_own_split_and_trim_of_closed_curves_against_occ():
    from planex._partbody import Part, _OwnPart

    plane = px.Plane(px.YZ, (4, 0, 0))

    def curve(kind, op):
        part = kind(id="P")
        part.Polyline([(0, 0, 0), (10, 0, 0), (10, 6, 0), (0, 6, 0)], closed=True)
        op(part)
        made = part._curves.items["Polyline.1"]
        return len(made.edges), len(made.vertices), made.Measure()["length"]

    # OCC's seam rule: a closed curve's first and last runs are one, so the run through the start goes whole
    ops = [lambda p: p.Split("Polyline.1", plane), lambda p: p.Trim(("Polyline.1", (0, 3, 0)), plane),
           lambda p: p.Trim(("Polyline.1", (0, 3, 0)), plane, reverse=True)]
    for op, length in zip(ops, (32.0, 18.0, 14.0)):
        own, occ = curve(_OwnPart, op), curve(Part, op)
        assert own[:2] == occ[:2]
        assert own[2] == pytest.approx(occ[2], rel=REL) and own[2] == pytest.approx(length, rel=REL)
    for kind in (_OwnPart, Part):
        with pytest.raises(ValueError, match="the cutter meets the curve once round, which leaves nothing to take away"):
            curve(kind, lambda p: p.Trim(("Polyline.1", (0, 3, 0)), (10, 3, 0)))
    # a periodic spline: one closed edge, its pieces from its start vertex on (OCC's periodic spline is another curve)
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (10, 0, 0), (10, 6, 0), (0, 6, 0)], periodic=True)
    whole = part._curves.items["Spline.1"].Measure()["length"]
    part.Split("Spline.1", plane)
    split = part._curves.items["Spline.1"]
    pieces = [e.Measure()["length"] for e in split.edges]
    assert [e.id for e in split.edges] == ["P.Spline.1.1", "P.Spline.1.2", "P.Spline.1.3"]
    assert sum(pieces) == pytest.approx(whole, rel=REL)
    assert sorted(v.Measure()["center"][0] for v in split.vertices) == [0.0, 4.0, 4.0]
    for reverse, kept in ((False, [pieces[1]]), (True, [pieces[2], pieces[0]])):
        part = _OwnPart(id="P")
        part.Spline([(0, 0, 0), (10, 0, 0), (10, 6, 0), (0, 6, 0)], periodic=True)
        part.Trim(("Spline.1", (0, 3, 0)), plane, reverse=reverse)
        trimmed = part._curves.items["Spline.1"]
        assert [e.Measure()["length"] for e in trimmed.edges] == pytest.approx(kept, rel=REL)


def test_own_part_extend_and_fillet_of_curves_against_occ():
    from planex._partbody import Part, _OwnPart

    def made(kind, build):
        part = kind(id="P")
        out = []
        for key in build(part):
            curve = part._curves.items[key]
            out.append(([e.id for e in curve.edges], len(curve.vertices), curve.Measure()["length"],
                        sorted(v.Measure()["center"] for v in curve.vertices)))
        return out

    def pad(p):
        p.Sketch(px.XY).Move((20, -5)).Rectangle(10, 10)
        p.Pad("Sketch.1", 10)
        p.Line((0, 0, 5), (10, 0, 5))

    quarter = lambda p: p.Arc((10, 0, 0), (0, 10, 0), center=(0, 0, 0))
    cases = [lambda p: (p.Line((0, 0, 0), (10, 0, 0)), p.Extend("Line.1.start", 5, px.Tangent), ["Line.1"])[-1],
             lambda p: (quarter(p), p.Extend("Arc.1.end", 3), ["Arc.1"])[-1],
             lambda p: (quarter(p), p.Extend("Arc.1.start", 3), ["Arc.1"])[-1],
             lambda p: (quarter(p), p.Extend("Arc.1.end", 3, px.Tangent), ["Arc.1"])[-1],
             lambda p: (p.Spline([(0, 0, 0), (5, 3, 0), (10, 0, 1)]), p.Extend("Spline.1.end", 4, px.Tangent), ["Spline.1"])[-1],
             lambda p: (p.Line((0, 0, 0), (10, 0, 0)), p.Extend("Line.1", px.Plane(px.YZ, (17, 0, 0))), ["Line.1"])[-1],
             lambda p: (pad(p), p.Extend("Line.1.end", p.faces.Min(px.x)), ["Line.1"])[-1],
             lambda p: (pad(p), p.Extend("Line.1.end", p), ["Line.1"])[-1],
             lambda p: (p.Polyline([(0, 0, 0), (10, 0, 0), (10, 8, 0)]), p.Fillet((10, 0, 0), 2), ["Polyline.1", "Fillet.1"])[-1],
             lambda p: (p.Line((0, 0, 0), (10, 0, 0)), p.Line((10, 0, 0), (14, 6, 0)), p.Fillet((10, 0, 0), 2),
                        ["Line.1", "Line.2", "Fillet.1"])[-1],
             lambda p: (p.Arc((0, 0, 0), (10, 0, 0), through=(5, 3, 0)), p.Line((10, 0, 0), (10, 8, 0)), p.Fillet((10, 0, 0), 1.5),
                        ["Arc.1", "Line.1", "Fillet.1"])[-1],
             lambda p: (p.Line((0, 0, 0), (10, 0, 0)), p.Arc((10, 0, 0), (10, 8, 0), through=(12, 4, 0)), p.Fillet((10, 0, 0), 1.5, px.Curvature),
                        ["Line.1", "Arc.1", "Fillet.1"])[-1]]
    for build in cases:
        own, occ = made(_OwnPart, build), made(Part, build)
        for a, b in zip(own, occ):
            assert a[:2] == b[:2]
            assert a[2] == pytest.approx(b[2], rel=REL)
            assert np.allclose(a[3], b[3], atol=1e-9)
    # the quarter circle's turn 3 / 10 on: exact
    assert made(_OwnPart, cases[1])[0][2] == pytest.approx(5 * math.pi + 3, rel=1e-12)
    for kind in (_OwnPart, Part):
        with pytest.raises(ValueError, match="the arc would close on itself"):
            made(kind, lambda p: (quarter(p), p.Extend("Arc.1.end", 60), ["Arc.1"])[-1])
        with pytest.raises(ValueError, match="the radius 50 does not fit at the corner"):
            made(kind, lambda p: (p.Line((0, 0, 0), (10, 0, 0)), p.Line((10, 0, 0), (14, 6, 0)), p.Fillet((10, 0, 0), 50), [])[-1])
    with pytest.raises(NotImplementedError, match="give the end, e.g. 'Line.1.end'"):
        made(_OwnPart, lambda p: (pad(p), p.Extend("Line.1", p), [])[-1])


def test_own_revolve_and_sweep_of_px3_curves_and_faces_against_occ():
    from netgen import occ

    from planex._part import _sweep

    a, b, c, top, d = (5.0, 0.0, 0.0), (8.0, 0.0, 0.0), (8.0, 0.0, 4.0), (6.5, 0.0, 5.5), (5.0, 0.0, 4.0)
    own_curve = lambda: px3.Join([OWN._CurveLine(a, b, "L1"), OWN._CurveLine(b, c, "L2"), OWN._ArcThrough(c, top, d, "A1")])
    occ_curve = lambda: px3occ.FromOCC(occ.Wire([occ.Segment(occ.Pnt(*a), occ.Pnt(*b)), occ.Segment(occ.Pnt(*b), occ.Pnt(*c)),
                                                 occ.ArcOfCircle(occ.Pnt(*c), occ.Pnt(*top), occ.Pnt(*d))]))
    axis = ((0, 0, 0), (0, 0, 1))
    box, ref = own_box((10, 0, 0), 4, 4, 4, "B"), px3occ.Box((10, 0, 0), 4, 4, 4)
    side = lambda part: part.faces.Min(px.y)[0]
    spine = lambda: list(OWN._CurveLine((5.0, 0.0, 0.0), (5.0, 20.0, 0.0), "S").edges)
    occ_spine = lambda: px3occ.FromOCC(occ.Segment(occ.Pnt(5, 0, 0), occ.Pnt(5, 20, 0))).edges
    cases = [(lambda: _revolve(OWN, own_curve(), axis, solid=False), lambda: px3occ.Revolve(occ_curve(), axis, solid=False)),
             (lambda: _sweep(OWN, own_curve(), spine(), solid=False), lambda: px3occ.Sweep(occ_curve(), occ_spine(), solid=False)),
             # a face still gives a solid
             (lambda: _revolve(OWN, side(box), axis, angle=90, solid=False), lambda: px3occ.Revolve(side(ref), axis, angle=90, solid=False)),
             (lambda: _revolve(OWN, px3.Faces([side(box)]), axis, angle=90), lambda: px3occ.Revolve(px3occ.Faces([side(ref)]), axis, angle=90)),
             (lambda: OWN.Pad(side(box), 3), lambda: px3occ.Pad(side(ref), 3))]
    for own, expected in cases:
        made, want = own(), expected()
        checked(made)
        assert (len(made.faces), len(made.edges)) == (len(want.faces), len(want.edges))
        assert sorted(f.kind for f in made.faces) == sorted(f.kind for f in want.faces)
        assert made.Measure()["area"] == pytest.approx(want.Measure()["area"], rel=REL)
    # the quarter turn of the 4 x 4 square from x = 10 to 14: its volume 4 (14^2 - 10^2) pi / 4
    assert _revolve(OWN, side(box), axis, angle=90, solid=False).Measure()["volume"] == pytest.approx(96 * math.pi, rel=REL)
    # curves in no plane: each turned on its own
    space = px3.Join([OWN._CurveLine(a, b, "L1"), OWN._CurveLine(b, (8, 3, 4), "L2"), OWN._CurveLine((8, 3, 4), (5, 5, 9), "L3")])
    assert len(checked(_revolve(OWN, space, axis, solid=False))["counts"]) == 5
    with pytest.raises(ValueError, match="Face.2 is not flat"):
        _revolve(OWN, OWN._Part(M._CylinderSolid((10.0, 0.0, 0.0), Z, X, 2, 4), "C").faces(kind="cylinder")[0], axis, angle=90, solid=False)


def test_own_glue_of_a_part_inside_one_solid_touching_none_against_occ():
    for inner, volumes in (((2, 2, 2), [992.0, 1000.0, 8.0]), ((13, 3, 3), [1000.0, 992.0, 8.0])):
        parts = [own_box(O, 10, 10, 10, "A"), own_box((10, 0, 0), 10, 10, 10, "C"), own_box(inner, 2, 2, 2, "D")]
        for k, p in enumerate(parts):
            p.solids[0].name = f"s{k}"
        made = OWN._Glue(parts, True)
        expected = px3occ.Glue([px3occ.Box(O, 10, 10, 10), px3occ.Box((10, 0, 0), 10, 10, 10), px3occ.Box(inner, 2, 2, 2)])
        out = checked(made)
        assert (len(made.solids), len(made.faces)) == (len(expected.solids), len(expected.faces)) == (3, 17)
        assert out["volumes"] == pytest.approx(volumes, rel=REL)
        assert sorted(out["volumes"]) == pytest.approx(sorted(s.Measure()["volume"] for s in expected.solids), rel=REL)
        assert [s.name for s in made.solids] == ["s0", "s1", "s2"]


def _circles(kind):
    low, high = px.Plane(px.XY), px.Plane(px.XY, (0, 0, 10))
    if kind == "wires":
        return [px.Wire([px.Circle((0, 0), r, plane=p)]) for r, p in ((3, low), (2, high))]
    if kind == "clockwise wires":
        return [px.Wire([px.Circle((0, 0), r, plane=p)]).Reversed() for r, p in ((3, low), (2, high))]
    if kind == "faces":
        return [px.Circle((0, 0), r, plane=p).Face() for r, p in ((3, low), (2, high))]
    out = []
    for r, p in ((3, low), (2, high)):
        sketch = px.QuickSketch(p) if kind == "quick sketches" else px.Sketch(p)
        sketch.Circle((0, 0), r)
        out.append(sketch)
    return out


@pytest.mark.parametrize("kind", ["wires", "clockwise wires", "faces", "quick sketches", "sketches"])
def test_a_loft_of_closed_sections_is_a_solid_where_asked(kind):
    from planex._part import _multi_sections
    own = px._planex._px3own
    frustum = math.pi * 10 / 3 * (9 + 6 + 4)
    whole = _multi_sections(own, _circles(kind), True)
    assert len(whole.solids) == 1 and whole.mass == pytest.approx(frustum, rel=1e-12)
    skin = _multi_sections(own, _circles(kind), False)
    assert (len(skin.solids), len(skin.faces)) == ((1, 3) if kind == "faces" else (0, 1))


def test_a_loft_of_open_sections_is_no_solid():
    from planex._part import _multi_sections
    lines = [px.Wire([px.Line((0, 0), (3, 1), plane=px.Plane(px.XY, (0, 0, z)))]) for z in (0, 10)]
    with pytest.raises(ValueError, match="open and bounds no face"):
        _multi_sections(px._planex._px3own, lines, True)


def _duct(at, turned=False):
    """a 400 x 400 square with corners of 40 at z = 0 and a circle of 150 in two halves at z = 600, the circle started at the angle at"""
    low, high = px.Plane(px.XY), px.Plane(px.XY, (0, 0, 600))
    sides = [((-160, -200), (160, -200)), ((200, -160), (200, 160)), ((160, 200), (-160, 200)), ((-200, 160), (-200, -160))]
    corners = [(160, -160), (160, 160), (-160, 160), (-160, -160)]
    square = []
    for k in range(4):
        square += [px.Line(*sides[k], plane=low), px.Arc(sides[k][1], sides[(k + 1) % 4][0], corners[k], plane=low)]
    a, b = [(150 * math.cos(math.radians(at + t)), 150 * math.sin(math.radians(at + t))) for t in (0, 180)]
    circle = px.Wire([px.Arc(a, b, (0, 0), plane=high), px.Arc(b, a, (0, 0), plane=high)])
    return [px.Wire(square), circle.Reversed() if turned else circle]


@pytest.mark.parametrize("at", [0, 45, 90, 180, 231.34])
@pytest.mark.parametrize("turned", [False, True])
def test_a_square_to_round_duct_is_not_twisted_wherever_the_circle_starts(at, turned):
    from planex._part import _multi_sections
    own = px._planex._px3own
    theirs = px3occ.MultiSections(_duct(at, turned)).mass
    assert _multi_sections(own, _duct(at, turned), False).mass == pytest.approx(theirs, rel=2e-3)
    assert _multi_sections(own, _duct(at, turned)[::-1], False).mass == pytest.approx(theirs, rel=2e-3)


def test_a_start_given_is_kept():
    from planex._part import _multi_sections
    twisted = _multi_sections(px._planex._px3own, _duct(0), False, starts=[None, (150.0, 0.0, 600.0)])
    assert twisted.mass < 0.8 * _multi_sections(px._planex._px3own, _duct(0), False).mass
