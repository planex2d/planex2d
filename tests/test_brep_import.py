# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's import, stage one step 7: an OCC shape's solids read into px3's own B-rep, every picture checked by
OCC's own distances to its edge and its surface, and by its distance from the surfaces of its edge's faces: to rounding
where the picture has a closed form, within the fit (5e-8) where it is fitted."""
import math
from collections import Counter

import pytest

import planex as px

occ = pytest.importorskip("netgen.occ")
M = px._planex
FRACTIONS = [0.0, 0.2, 0.5, 0.7, 1.0]
TAU = 2.0 * math.pi
SLACK = 1e-9
ROUNDING = 1e-11
FIT = 5e-8


def imported(shape, fitted=False):
    (vertices, edges, faces, shells, solids, problems), told = M._Shape3dOf(shape, FRACTIONS)
    assert problems == []
    assert (len(vertices), len(edges), len(faces)) == told["counts"]
    bound = FIT + ROUNDING if fitted else ROUNDING
    for f, ((_, pictures), distances, gaps) in enumerate(zip(faces, told["distances"], told["gaps"])):
        for (link, *_), points, gap in zip(pictures, distances, gaps):
            for to_edge, to_surface in points:
                assert to_surface <= told["face_tolerances"][f] + SLACK
                if link is not None:
                    assert to_edge <= told["edge_tolerances"][link] + SLACK
            if link is not None:
                assert gap <= bound, (f, link, gap)
        ends = Counter(end for _, start, finish, _ in pictures for end in (start, finish))
        assert all(n % 2 == 0 for n in ends.values()), ends
    return vertices, edges, faces, shells, solids, told


def cylinder():
    return occ.Cylinder(occ.Pnt(1, 2, 3), occ.Dir(1, 2, 2), 4.0, 10.0)


def sphere():
    return occ.Sphere(occ.Pnt(1, -2, 0.5), 5.0)


def cone(top):
    return occ.Cone(occ.gp_Ax2(occ.Pnt(1, 2, 3), occ.Dir(1, -2, 2)), 3.0, top, 4.0, TAU)


def torus():
    return occ.Face(occ.Wire([occ.Circle(occ.Pnt(6, 0, 0), occ.Y, 1.5)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)


PRIMITIVES = {
    "box": (lambda: occ.Box(occ.Pnt(1, -2, 0.5), occ.Pnt(7, 3, 4.5)), ["plane"] * 6),
    "cylinder": (cylinder, ["cylinder", "plane", "plane"]),
    "frustum": (lambda: cone(1.5), ["cone", "plane", "plane"]),
    "cone": (lambda: cone(0.0), ["cone", "plane"]),
    "sphere": (sphere, ["sphere"]),
    "torus": (torus, ["torus"]),
}


@pytest.mark.parametrize("name", PRIMITIVES)
def test_primitives_import(name):
    make, maps = PRIMITIVES[name]
    *_, shells, solids, told = imported(make())
    assert (len(shells), solids) == (1, [[(0, False)]])
    assert sorted(told["face_maps"]) == maps


def test_mirrored_cylinder_flips_its_curved_face():
    shape = cylinder().Mirror(occ.Axes((0, 0, 0), n=occ.X, h=occ.Y))
    *_, shells, solids, told = imported(shape)
    for f, flag in shells[solids[0][0][0]]:
        assert flag == (told["reversed"][f] != (told["face_maps"][f] != "plane"))


def test_box_with_a_hole():
    shape = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(60, 30, 20)) - occ.Cylinder(occ.Pnt(20, 15, -1), occ.Z, r=5, h=22)
    *_, told = imported(shape)
    assert sorted(told["face_maps"]) == ["cylinder"] + ["plane"] * 6


def test_box_with_a_void_has_two_shells():
    shape = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(10, 10, 10)) - occ.Sphere(occ.Pnt(5, 5, 5), 3)
    *_, shells, solids, told = imported(shape)
    assert len(solids) == 1
    found = sorted([told["face_maps"][f] for f, _ in shells[k]] for k, _ in solids[0])
    assert found == [["plane"] * 6, ["sphere"]]


def test_cylinder_fused_with_a_cone():
    shape = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=5) + occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 5), occ.Z), 2.0, 0.5, 3.0, TAU)
    *_, told = imported(shape)
    assert sorted(told["face_maps"]) == ["cone", "cylinder", "plane", "plane"]


def test_oblique_cut_cylinder_fits_its_ellipse():
    cut = occ.Box(occ.Pnt(-20, -20, 5), occ.Pnt(20, 20, 25)).Rotate(occ.Axis((0, 0, 5), occ.X), 30)
    shape = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=10) - cut
    *_, told = imported(shape, fitted=True)
    assert sorted(told["face_maps"]) == ["cylinder", "plane", "plane"]


def test_crossing_cylinders_fit_their_intersection():
    shape = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=10) + occ.Cylinder(occ.Pnt(-5, 0, 5), occ.X, r=1, h=10)
    *_, told = imported(shape, fitted=True)
    assert set(told["face_maps"]) == {"cylinder", "plane"}


def test_edges_are_made_by_their_preferred_face():
    _, _, faces, *_, told = imported(cylinder())
    assert sorted(told["edge_kinds"]) == [("Circle3d", "plane"), ("Circle3d", "plane"), ("Line3d", "cylinder")]
    _, _, faces, *_, told = imported(sphere())
    assert told["edge_kinds"] == [("Line3d", "sphere")]
    assert [link for link, *_ in faces[0][1]].count(None) == 2
    _, _, faces, *_, told = imported(cone(0.0))
    side = told["face_maps"].index("cone")
    assert None not in [link for link, *_ in faces[side][1]]


def test_spline_face_with_a_seam_is_read_with_its_volume():
    sections = [occ.Wire([occ.Circle(occ.Pnt(0, 0, 0), occ.Z, 1)]), occ.Wire([occ.Circle(occ.Pnt(0.5, 0, 2), occ.Z, 2)]),
                occ.Wire([occ.Circle(occ.Pnt(0, 0.3, 4), occ.Z, 1)])]
    loft = occ.ThruSections(sections)
    (vertices, edges, faces, *_, problems), told = M._Shape3dOf(loft, FRACTIONS)
    assert problems == []
    assert (len(vertices), len(edges), len(faces)) == told["counts"]
    assert "B-spline" in told["face_maps"]
    integrals = M._Integrals(loft)
    assert sum(integrals["volumes"]) == pytest.approx(sum(integrals["occ_volumes"]), rel=1e-9)


def test_an_open_shell_is_a_shell_of_no_solid():
    *_, shells, solids, told = imported(occ.Sew(list(occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 2, 3)).faces)[:5]))
    assert ([len(s) for s in shells], solids) == ([5], [])


def test_lone_face_is_a_one_face_open_shell():
    *_, shells, solids, told = imported(occ.Face(occ.Wire([occ.Circle(occ.Pnt(0, 0, 0), occ.Z, 1)])))
    assert ([[f for f, _ in s] for s in shells], solids) == ([[0]], [])


def spline_pad(direction):
    flank = occ.SplineInterpolation([occ.Pnt(0, 0, 0), occ.Pnt(1, 0.6, 0), occ.Pnt(2, -0.3, 0), occ.Pnt(3, 0.2, 0)])
    edges = [flank, occ.Segment(occ.Pnt(3, 0.2, 0), occ.Pnt(3, 2, 0)), occ.Segment(occ.Pnt(3, 2, 0), occ.Pnt(0, 2, 0)),
             occ.Segment(occ.Pnt(0, 2, 0), occ.Pnt(0, 0, 0))]
    return occ.Face(occ.Wire(edges)).Extrude(occ.Vec(*direction))


def spline_revolve(start, degrees):
    flank = occ.SplineInterpolation([occ.Pnt(*start), occ.Pnt(1.6, 0, 0.8), occ.Pnt(1.2, 0, 1.6), occ.Pnt(1.5, 0, 2.4)])
    corners = [occ.Pnt(1.5, 0, 2.4), occ.Pnt(0, 0, 2.4) if start[0] == 0 else occ.Pnt(0.6, 0, 2.4), occ.Pnt(0.6, 0, 0)]
    edges = [flank] + [occ.Segment(a, b) for a, b in zip(corners, corners[1:])]
    if start[0] != 0:
        edges.append(occ.Segment(corners[-1], occ.Pnt(*start)))
    else:
        edges = [flank, occ.Segment(corners[0], corners[1]), occ.Segment(corners[1], occ.Pnt(*start))]
    return occ.Face(occ.Wire(edges)).Revolve(occ.Axis((0, 0, 0), occ.Z), degrees)


def gear_twin(teeth=12):
    root, tip, edges = 4.0, 5.0, []
    step = TAU / teeth

    def at(r, a):
        return occ.Pnt(r * math.cos(a), r * math.sin(a), 0)

    for k in range(teeth):
        a = k * step
        rise = [at(root + (tip - root) * t, a + 0.06 * t - 0.02 * t * t) for t in (0.0, 0.3, 0.6, 1.0)]
        fall = [at(root + (tip - root) * t, a + 0.5 * step - 0.06 * t + 0.02 * t * t) for t in (1.0, 0.6, 0.3, 0.0)]
        edges.append(occ.SplineInterpolation(rise))
        edges.append(occ.ArcOfCircle(rise[-1], at(tip, a + 0.25 * step), fall[0]))
        edges.append(occ.SplineInterpolation(fall))
        edges.append(occ.ArcOfCircle(fall[-1], at(root, a + 0.75 * step), at(root, a + step)))
    wheel = occ.Face(occ.Wire(edges)).Extrude(occ.Vec(0, 0, 2))
    return wheel - occ.Cylinder(occ.Pnt(0, 0, -1), occ.Z, r=1.5, h=4)


SWEPT = {
    "extruded spline": (lambda: spline_pad((0, 0, 1.5)), 1),
    "extruded spline askew": (lambda: spline_pad((0.3, 0.2, 1.5)), 1),
    "revolved spline": (lambda: spline_revolve((1, 0, 0), 360), 1),
    "revolved spline 270": (lambda: spline_revolve((1, 0, 0), 270), 1),
    "revolved spline from the axis": (lambda: spline_revolve((0, 0, 0), 360), 1),
}


# OCC's own integrals of its swept faces miss (its area of the extruded spline face by 8e-4, its volume of the revolved
# one by 5e-9; ours agree with an independent quadrature): the reference is OCC's integrals of our export, the same faces as
# B-splines, and of the other faces OCC's own
@pytest.mark.parametrize("name", SWEPT)
def test_swept_spline_faces_are_read_exactly(name):
    make, splines = SWEPT[name]
    shape = make()
    (vertices, edges, faces, *_, problems), told = M._Shape3dOf(shape, FRACTIONS)
    assert problems == []
    assert told["face_maps"].count("B-spline") == splines
    ours, out = M._Integrals(shape), M._RoundTrip(shape, FRACTIONS)[0]
    exported = M._Integrals(out)
    for kind, a, b in zip(told["face_maps"], ours["faces"], M._Integrals(shape)["occ_faces"]):
        if kind != "B-spline":
            assert a[0] == pytest.approx(b[0], rel=1e-12)
    assert sum(f[0] for f in ours["faces"]) == pytest.approx(sum(f[0] for f in exported["occ_faces"]), rel=5e-9)
    assert sum(ours["volumes"]) == pytest.approx(sum(exported["occ_volumes"]), rel=2e-12)
    assert sum(exported["volumes"]) == pytest.approx(sum(ours["volumes"]), rel=1e-12)


def test_an_extruded_spline_face_is_its_length_times_its_height():
    flank = occ.SplineInterpolation([occ.Pnt(0, 0, 0), occ.Pnt(1, 0.6, 0), occ.Pnt(2, -0.3, 0), occ.Pnt(3, 0.2, 0)])
    integrals = M._Integrals(spline_pad((0, 0, 1.5)))
    assert integrals["faces"][0][0] == pytest.approx(1.5 * flank.mass, rel=1e-10)


def test_a_gear_of_extruded_spline_flanks_is_read_with_its_volume():
    shape = gear_twin()
    (*_, problems), told = M._Shape3dOf(shape, FRACTIONS)
    assert problems == []
    assert told["face_maps"].count("B-spline") == 24
    integrals = M._Integrals(shape)
    assert sum(integrals["volumes"]) == pytest.approx(sum(integrals["occ_volumes"]), rel=1e-9)


def as_swept(shape, path, swaps):
    shape.WriteBrep(str(path))
    head, surfaces = path.read_text().split("\nSurfaces ")
    for old, new in swaps:
        assert surfaces.count(old + "\n") == 1, old
        surfaces = surfaces.replace(old + "\n", new + "\n")
    path.write_text(head + "\nSurfaces " + surfaces)
    return occ.OCCGeometry(str(path)).shape


# OCC's own sweeps of lines and circles are its kinds: the surfaces below are rewritten in the file as the same surfaces
# swept (OCC's text: 6 extrusion, 7 revolution; 1 line, 2 circle)
KINDS = {
    "cylinder turned": (lambda: occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=3),
                        [("2 0 0 0 0 0 1 1 0 -0 -0 1 0 2", "7 0 0 0 0 0 1\n1 2 0 0 0 0 1")], ["cylinder", "plane", "plane"]),
    "cylinder extruded": (lambda: occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=2, h=3),
                          [("2 0 0 0 0 0 1 1 0 -0 -0 1 0 2", "6 0 0 1\n2 0 0 0 0 0 1 1 0 0 0 1 0 2"),
                           ("1 0 0 3 0 0 1 1 0 -0 -0 1 0 ", "6 0 1 0\n1 0 0 3 1 0 0")], ["cylinder", "plane", "plane"]),
    "sphere turned": (lambda: occ.Sphere(occ.Pnt(0, 0, 0), 2),
                      [("4 0 0 0 0 0 1 1 0 -0 -0 1 0 2", "7 0 0 0 0 0 1\n2 0 0 0 0 -1 0 1 0 0 0 0 1 2")], ["sphere"]),
    "torus turned": (lambda: occ.Face(occ.Wire([occ.Circle(occ.Pnt(6, 0, 0), occ.Y, 1.5)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360),
                     None, ["torus"]),
}


@pytest.mark.parametrize("name", KINDS)
def test_swept_lines_and_circles_are_read_as_their_kinds(name, tmp_path):
    make, swaps, maps = KINDS[name]
    original = make()
    if swaps is None:
        original.WriteBrep(str(tmp_path / "a.brep"))
        line = next(x for x in (tmp_path / "a.brep").read_text().splitlines() if x.startswith("5 "))
        n = [float(x) for x in line.split()]
        o, z, x, y, major, minor = n[1:4], n[4:7], n[7:10], n[10:13], n[13], n[14]
        def cross(a, b):
            return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

        centre = [a + major * b for a, b in zip(o, x)]
        words = " ".join(repr(v) for v in o + cross(x, y)) + "\n2 " + " ".join(repr(v) for v in centre + cross(x, z) + x + z + [minor])
        swaps = [(line, "7 " + words)]
    shape = as_swept(original, tmp_path / "b.brep", swaps)
    (*_, problems), told = M._Shape3dOf(shape, FRACTIONS)
    assert problems == []
    assert all(g is None or g <= FIT + ROUNDING for gaps in told["gaps"] for g in gaps)
    assert sorted(told["face_maps"]) == maps
    integrals = M._Integrals(shape)
    assert sum(integrals["volumes"]) == pytest.approx(sum(M._Integrals(original)["volumes"]), rel=1e-12)
