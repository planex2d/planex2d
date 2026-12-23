# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""A body as a file gives it, read into px3's own B-rep: without the edges' pictures (curves on the surfaces), without
seams, with outlines that pass a pole or a tip. Loops run with their face on the left, seen against its surface's normal."""
import math
import re
from pathlib import Path

import pytest

occ = pytest.importorskip("netgen.occ")

import planex as px
from test_brep_import import SWEPT, spline_pad
from test_brep_roundtrip import SHAPES

M = px._planex
OWN = M._px3own
X, Y, Z, O = (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)
TAU = 2 * math.pi
DATA = Path(__file__).parent / "data"


def read(vertices, edges, faces):
    return OWN._Part(M._ReadShape3d(vertices, edges, faces), "Read.1")


def ring(k, z, r, x=X):
    """a full circle about the z axis from its vertex k"""
    return ("circle", k, k, (0, 0, z), Z, x, r, 0.0, TAU)


def disc(z, loops, up):
    """in a plane with its normal up, the face's own up or down"""
    return ("plane", (0, 0, z), Z, X, 0, 0, 0, loops, not up)


ALONG, BACK = False, True


@pytest.mark.parametrize("turn", [0.0, 1.0, 4.0])
def test_a_cylinder_band_without_a_seam(turn):
    r, h = 3.0, 5.0
    at = (math.cos(turn), math.sin(turn), 0.0)
    part = read([(r, 0, 0), (r * at[0], r * at[1], h)], [ring(0, 0, r), ring(1, h, r, at)],
                [disc(0, [[(0, ALONG)]], False), disc(h, [[(1, ALONG)]], True), ("cylinder", O, Z, X, r, 0, 0, [[(0, ALONG)], [(1, BACK)]], False)])
    assert part.mass == pytest.approx(math.pi * r * r * h, rel=1e-13)
    assert len(part._faces) == 3 and len(part._edges) == (3 if turn == 0.0 else 4)


def test_a_bore_without_a_seam_faces_inwards():
    ring4 = [ring(0, 0, 3), ring(1, 5, 3), ring(2, 0, 2), ring(3, 5, 2)]
    part = read([(3, 0, 0), (3, 0, 5), (2, 0, 0), (2, 0, 5)], ring4,
                [("plane", O, Z, X, 0, 0, 0, [[(0, ALONG)], [(2, BACK)]], True), disc(5, [[(1, ALONG)], [(3, BACK)]], True),
                 ("cylinder", O, Z, X, 3, 0, 0, [[(0, ALONG)], [(1, BACK)]], False), ("cylinder", O, Z, X, 2, 0, 0, [[(2, ALONG)], [(3, BACK)]], True)])
    assert part.mass == pytest.approx(math.pi * 5 * 5, rel=1e-13)


@pytest.mark.parametrize("inner, tip", [(1.0, False), (0.0, True)])
def test_a_cone_without_a_seam(inner, tip):
    """r 3 at z = 0 to r `inner` at z = 4; its tip in no loop"""
    half = math.atan((3 - inner) / 4)
    edges, vertices = [ring(0, 0, 3)], [(3, 0, 0)]
    top = 3 / math.tan(half)
    faces = [disc(0, [[(0, ALONG)]], False), ("cone", (0, 0, top), Z, X, 3, 0, -half, [[(0, ALONG)]], False)]
    if not tip:
        edges.append(ring(1, 4, inner))
        vertices.append((inner, 0, 4))
        faces[1] = faces[1][:7] + ([[(0, ALONG)], [(1, BACK)]], False)
        faces.append(disc(4, [[(1, ALONG)]], True))
    part = read(vertices, edges, faces)
    assert part.mass == pytest.approx(math.pi * 4 / 3 * (9 + 3 * inner + inner * inner), rel=1e-13)


@pytest.mark.parametrize("upper", [True, False])
def test_a_ball_cap_over_the_pole(upper):
    """the ball r 5 cut at z = 3: the cap above it or the rest below"""
    cap = [[(0, ALONG)]] if upper else [[(0, BACK)]]
    part = read([(4, 0, 3)], [ring(0, 3, 4)], [disc(3, [[(0, ALONG)]], not upper), ("sphere", O, Z, X, 5, 0, 0, cap, False)])
    small = math.pi * 4 * (15 - 2) / 3
    assert part.mass == pytest.approx(small if upper else 4 / 3 * math.pi * 125 - small, rel=1e-13)


def test_a_sphere_and_a_torus_without_edges():
    ball = read([], [], [("sphere", (1, 2, 3), Z, X, 5, 0, 0, [], False)])
    assert ball.mass == pytest.approx(4 / 3 * math.pi * 125, rel=1e-13)
    tyre = read([], [], [("torus", (1, 2, 3), Z, X, 5, 2, 0, [], False)])
    assert tyre.mass == pytest.approx(2 * math.pi ** 2 * 5 * 4, rel=1e-13)


def test_a_loop_round_a_cylinder_with_one_end_is_refused():
    with pytest.raises(ValueError, match=r"^ReadBody: face 1: its outline runs once round a surface that has no end on that side$"):
        read([(3, 0, 0)], [ring(0, 0, 3)], [disc(0, [[(0, ALONG)]], False), ("cylinder", O, Z, X, 3, 0, 0, [[(0, ALONG)]], False)])


def test_outlines_the_wrong_way_round_are_turned():
    """a cylinder's two circles each against the face's side: told, and read as meant"""
    with pytest.warns(UserWarning, match=r"^ReadBody: the outlines of 1 face run the wrong way round"):
        part = read([(3, 0, 0), (3, 0, 5)], [ring(0, 0, 3), ring(1, 5, 3)],
                    [disc(0, [[(0, ALONG)]], False), disc(5, [[(1, ALONG)]], True), ("cylinder", O, Z, X, 3, 0, 0, [[(0, BACK)], [(1, ALONG)]], False)])
    assert part.mass == pytest.approx(45 * math.pi, rel=1e-13)


def solids():
    ball = occ.Sphere((1, -2, 0.5), 5)
    rod = occ.Cylinder(occ.Pnt(0, 0, -10), occ.Z, 3, 20)
    yield "drilled rod", rod - occ.Cylinder(occ.Pnt(-5, 0.7, 1), occ.X, 1, 10)
    yield "ball in a box", occ.Box((-9, -9, -9), (9, 9, 9)) - ball
    yield "ball cut beside its pole", ball - occ.Box((1.5, -9, 0), (9, 9, 9))
    yield "ball cut through its pole", ball - occ.Box((1, -9, -9), (9, 9, 9))
    yield "cone", occ.Cone(occ.gp_Ax2(occ.Pnt(1, 2, 3), occ.Dir(1, -2, 2)), 3, 0, 4, TAU)
    yield "cone cut through its tip", occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0, 0, 1)), 3, 0, 4, TAU) - occ.Box((0, -9, -9), (9, 9, 9))


@pytest.mark.parametrize("name, shape", list(solids()), ids=[n for n, _ in solids()])
def test_the_same_without_the_files_pictures(name, shape):
    given, bare = (OWN._Part(M._ImportedShape3d(shape, pictures), "Import.1") for pictures in (True, False))
    assert given.mass == pytest.approx(shape.mass, rel=1e-9)
    assert bare.mass == pytest.approx(given.mass, rel=1e-9)
    assert (len(bare._faces), len(bare._edges), len(bare._vertices)) == (len(given._faces), len(given._edges), len(given._vertices))


FILES = ["docs_parts/wheel", "docs_parts/coupling_hub", "docs_parts/clevis_pin", "docs_parts/valve_cover_gasket", "docs_parts/swashplate_plate_and_two_balls", "turned_frames/torus_quarter_turned",
         "turned_frames/cone_flipped_half", "turned_frames/sphere_half_turned", "analytic_bspline/torus_half_as_bspline", "analytic_bspline/ball_half_as_bspline"]


@pytest.mark.parametrize("name", FILES)
def test_a_file_without_its_pictures(name):
    shape = occ.OCCGeometry(str(DATA / f"{name}.brep")).shape
    given, bare = (OWN._Part(M._ImportedShape3d(shape, pictures), "Import.1") for pictures in (True, False))
    assert bare.mass == pytest.approx(given.mass, rel=1e-9) and len(bare._faces) == len(given._faces)


# BREP files, read from their text alone
def written(shape, path):
    shape.WriteBrep(str(path / "a.brep"))
    return (path / "a.brep").read_text()


def own(text, **how):
    return OWN._Part(M._ReadBrep(text, **how), "BREP.1")


def counts(part):
    return len(part._faces), len(part._edges), len(part._vertices)


def same(part, shape, rel=1e-12):
    through = OWN._Part(M._ImportedShape3d(shape), "Import.1")
    assert counts(part) == counts(through)
    assert part.mass == pytest.approx(through.mass, rel=rel)
    assert sorted(f.mass for f in part._faces) == pytest.approx(sorted(f.mass for f in through._faces), rel=1e-9)


@pytest.mark.parametrize("pictures", [True, False])
@pytest.mark.parametrize("name", SHAPES)
def test_a_written_shape_is_read_as_through_occ(name, pictures, tmp_path):
    shape = SHAPES[name]()
    same(own(written(shape, tmp_path), pictures=pictures), shape, 1e-12 if pictures else 1e-9)


@pytest.mark.parametrize("name", SWEPT)
def test_a_written_swept_spline_is_read_as_through_occ(name, tmp_path):
    shape = SWEPT[name]() if callable(SWEPT[name]) else SWEPT[name][0]()
    # an area under a spline drawn with other knots than OCC's: the integral's own error, 5e-12
    same(own(written(shape, tmp_path)), shape, 1e-11)


ALL_FILES = sorted(str(p.relative_to(DATA)) for d in ("docs_parts", "seam_cut", "turned_frames", "closed_surfaces", "measure", "merge_faces", "stored_tolerance", "brep_meshes", "flat_faults")
                   for p in (DATA / d).glob("*.brep"))


@pytest.mark.parametrize("name", ALL_FILES)
def test_a_file_is_read_as_through_occ(name):
    shape = occ.OCCGeometry(str(DATA / name)).shape
    try:
        M._ImportedShape3d(shape)
    except ValueError as e:
        pytest.skip(f"not read through OCC either: {e}")
    # the elliptic prism: the caps' ellipse is ours, exact in its own quarter arcs, OCC's another form of it
    same(own((DATA / name).read_text()), shape, 1e-11 if "elliptic" in name else 1e-12)


@pytest.mark.parametrize("version", [1, 2, 3])
def test_the_formats_versions(version, tmp_path):
    shape = occ.Cylinder(occ.Pnt(1, 2, 3), occ.Dir(1, 2, 2), 4, 10)
    text = re.sub(r"CASCADE Topology V\d", f"CASCADE Topology V{version}", written(shape, tmp_path))
    if version == 2:
        text = re.sub(r"(?m)^(2 +\d+ +\d+ +\d+ +\S+ +\S+) *$", r"\1\n0 0 0 0", text)
        text = re.sub(r"(?m)^(3 +\d+ +\d+ *C\S+ +\d+ +\d+ +\S+ +\S+) *$", r"\1\n0 0 0 0 0 0 0 0", text)
    assert own(text).mass == pytest.approx(160 * math.pi, rel=1e-13)


def placed(text, rows):
    """the text's root shape at a place of its own, after those the file has: three rows of a matrix"""
    n = int(re.search(r"(?m)^Locations (\d+)$", text).group(1))
    text = text.replace(f"Locations {n}\n", f"Locations {n + 1}\n", 1).replace("\nCurve2ds ", "\n1\n" + "\n".join(" ".join(map(str, r)) for r in rows) + "\nCurve2ds ", 1)
    head, root = text.rstrip().rsplit("\n", 1)
    assert re.fullmatch(r"\+\d+ 0 *", root)
    return head + "\n" + re.sub(r" 0 *$", f" {n + 1}", root) + "\n"


def test_a_mirrored_place(tmp_path):
    shape = occ.Box((0, 0, 0), (4, 4, 4)) - occ.Cylinder(occ.Pnt(1, 1, -1), occ.Z, 0.5, 6)
    part = own(placed(written(shape, tmp_path), [(-1, 0, 0, 10), (0, 1, 0, 0), (0, 0, 1, 0)]))
    assert part.mass == pytest.approx(64 - math.pi, rel=1e-13)
    assert part.center[0] == pytest.approx(10 - shape.center[0], rel=1e-12)


def test_a_place_that_scales_is_refused(tmp_path):
    with pytest.raises(ValueError, match=r"^FromBrep: a shape is placed with a scale of 2, which is not read yet$"):
        own(placed(written(occ.Box((0, 0, 0), (1, 1, 1)), tmp_path), [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0)]))


def test_one_shape_at_two_places(tmp_path):
    rod = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, 1, 3)
    part = own(written(occ.Compound([rod, rod.Move((5, 0, 0)), rod.Rotate(occ.Axis((0, 9, 0), occ.X), 90)]), tmp_path))
    assert len(part._solids) == 3 and len(part._faces) == 9
    assert part.mass == pytest.approx(9 * math.pi, rel=1e-13)


def test_what_is_refused_by_name(tmp_path):
    curves, surfaces = written(occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, 2, 3), tmp_path).split("\nSurfaces ")
    assert surfaces.count("\n2 0 0 0 0 0 1 1 0 -0 -0 1 0 2\n") == 1
    with pytest.raises(ValueError, match=r"^FromBrep: a surface of type 12 "):
        own(curves + "\nSurfaces " + surfaces.replace("\n2 0 0 0 0 0 1 1 0 -0 -0 1 0 2\n", "\n12 0 0 0 0 0 1 1 0 -0 -0 1 0 2\n"))
    with pytest.raises(ValueError, match=r"^FromBrep: not a BRep file"):
        own("ISO-10303-21;")
    # three edges of a square
    square = written(occ.Face(occ.Wire([occ.Segment(a, b) for a, b in zip([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)], [(1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 0)])])), tmp_path)
    wire = re.search(r"\nWi\n+\d{7}\n((?:[+-]\d+ 0 )+)\*", square)
    open_ = square.replace(wire.group(1), wire.group(1).split(" 0 ", 1)[1])
    with pytest.raises(ValueError, match=r"^FromBrep: face 0: its outline does not close, at \(0, 0, 0\)$"):
        own(open_)


# a file without seams: the edges a face uses twice taken out of it
def no_seam(shape, path):
    part = own(written(shape, path), seams=False)
    assert part.mass == pytest.approx(shape.mass, rel=1e-9) and len(part._faces) == len(shape.faces)
    return part


@pytest.mark.parametrize("turn", [0, 90, 180, 270])
@pytest.mark.parametrize("body", ["cylinder", "sphere"])
def test_a_hole_at_every_quarter_of_a_face_without_a_seam(body, turn, tmp_path):
    at = occ.Dir(math.cos(math.radians(turn)), math.sin(math.radians(turn)), 0)
    whole = occ.Cylinder(occ.Pnt(0, 0, -5), occ.Z, 4, 10) if body == "cylinder" else occ.Sphere(occ.Pnt(0, 0, 0), 4)
    no_seam(whole - occ.Cylinder(occ.Pnt(0, 0, 0), at, 1, 10), tmp_path)


def test_a_hole_away_from_the_seam_lies_in_the_outlines_turn(tmp_path):
    """the seam goes through the first hole, the second lies a turn from where it is read first"""
    ball = occ.Sphere(occ.Pnt(0, 0, 0), 4)
    for turn in (200, 90):
        ball = ball - occ.Cylinder(occ.Pnt(0, 0, 0), occ.Dir(math.cos(math.radians(turn)), math.sin(math.radians(turn)), 0), 1, 10)
    no_seam(ball, tmp_path)


def test_a_torus_band_round_the_tube_without_a_seam(tmp_path):
    ring = occ.Face(occ.Wire([occ.Circle(occ.Pnt(6, 0, 0), occ.Y, 1.5)]))
    part = no_seam(ring.Revolve(occ.Axis((0, 0, 0), occ.Z), 90), tmp_path)
    assert part.mass == pytest.approx(math.pi * 1.5 ** 2 * 6 * math.pi / 2, rel=1e-9)


def test_a_lofted_tube_without_a_seam(tmp_path):
    rings = [occ.Wire([occ.Circle(occ.Pnt(0, 0, z), occ.Z, r)]) for z, r in ((0, 3), (4, 2), (9, 4))]
    no_seam(occ.ThruSections(rings, solid=True), tmp_path)


# a torus R 6, r 1.5 about z, and holes into it: over its outer equator at a turn, or from above
def tyre():
    return occ.Face(occ.Wire([occ.Circle(occ.Pnt(6, 0, 0), occ.Y, 1.5)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360)


def into_tyre(turn, above=False):
    c, s = math.cos(math.radians(turn)), math.sin(math.radians(turn))
    return occ.Cylinder(occ.Pnt(6 * c, 6 * s, 0), occ.Z if above else occ.Dir(c, s, 0), 0.5, 5)


@pytest.mark.parametrize("turn", [0, 90, 180, 270])
def test_a_torus_with_a_hole_over_its_equator_and_no_seams(turn, tmp_path):
    no_seam(tyre() - into_tyre(turn), tmp_path)


def test_a_torus_with_two_holes_and_no_seams(tmp_path):
    no_seam(tyre() - into_tyre(45) - into_tyre(200, above=True), tmp_path)


def test_a_torus_whose_seams_have_to_cross_holes(tmp_path):
    """six holes in a ring over the equator and one from above"""
    whole = tyre()
    for turn in range(0, 360, 60):
        whole = whole - into_tyre(turn)
    no_seam(whole - into_tyre(30, above=True), tmp_path)


def thick_tube():
    rings = [occ.Wire([occ.Circle(occ.Pnt(0, 0, z), occ.Z, r)]) for z, r in ((0, 3), (4, 2), (9, 4))]
    tube = occ.ThruSections(rings, solid=True)
    return tube.MakeThickSolid([f for f in tube.faces if abs(f.center[2]) < 1e-6 or abs(f.center[2] - 9) < 1e-6], -0.25, 1e-3)


def test_the_offset_of_a_closed_spline_surface(tmp_path):
    text = written(thick_tube(), tmp_path)
    assert re.search(r"(?m)^11 \S+ *$", text.split("\nSurfaces ")[1])
    # the caps' outlines are fitted within 5e-8 of the walls
    assert own(text).mass == pytest.approx(OWN._Part(M._ImportedShape3d(occ.OCCGeometry(str(tmp_path / "a.brep")).shape), "I.1").mass, rel=1e-8)
    with pytest.raises(ValueError, match=r"^FromBrep: face \d+: the offset of a closed B-spline surface without a seam edge is not read yet$"):
        own(text, seams=False)


def changed(text, section, old, new):
    """the first line of the section that matches old, rewritten"""
    head, rest = text.split("\n" + section + " ", 1)
    out, n = re.subn(r"(?m)^" + old, new, rest, count=1)
    assert n == 1
    return head + "\n" + section + " " + out


BROKEN = {
    "a curve the file has not": ("TShapes", r"1 +(\d+) 0 0 1 *$", r"1  99 0 0 1", r"names curve 99, the file has \d+"),
    "a surface the file has not": ("TShapes", r"0  1e-07 1 0 *$", r"0  1e-07 77 0", r"names surface 77, the file has \d+"),
    "a place the file has not": ("TShapes", r"0  1e-07 1 0 *$", r"0  1e-07 1 5", r"location 5 of 0 is asked for"),
}


@pytest.mark.parametrize("name", BROKEN)
def test_a_number_that_names_nothing_is_refused(name, tmp_path):
    section, old, new, said = BROKEN[name]
    text = written(occ.Box((0, 0, 0), (1, 1, 1)), tmp_path)
    with pytest.raises(ValueError, match=r"^FromBrep: .*" + said):
        own(changed(text, section, old, new))


def test_a_root_the_file_has_not_or_none(tmp_path):
    head = written(occ.Box((0, 0, 0), (1, 1, 1)), tmp_path).rstrip().rsplit("\n", 1)[0]
    with pytest.raises(ValueError, match=r"^FromBrep: the file's root is shape \d+, it has \d+$"):
        own(head + "\n+999 0\n")
    with pytest.raises(ValueError, match=r"^FromBrep: no root shape"):
        own(head + "\n*\n")
    with pytest.raises(ValueError, match=r"^FromBrep: unexpected end of the file"):
        own(head + "\n")


def spline_text(degree, poles, knots, periodic=0):
    """a file whose only curve is a B-spline: knots as (value, multiplicity)"""
    points = "".join(f"{k} {k % 2} 0 " for k in range(poles))
    return (f"CASCADE Topology V1, (c) Matra-Datavision\nLocations 0\nCurve2ds 0\nCurves 1\n7 0 {periodic} {degree} {poles} {len(knots)} {points}"
            + "".join(f"{u} {m} " for u, m in knots) + "\nPolygon3D 0\nPolygonOnTriangulations 0\nSurfaces 0\nTriangulations 0\n\nTShapes 0\n*\n")


@pytest.mark.parametrize("degree, poles, knots, periodic, said", [
    (3, 5, [(0, 4), (1, 4)], 0, r"a B-spline of degree 3 with 5 poles has 8 knots, not 9"),
    (3, 5, [], 0, r"a B-spline of degree 3 with 5 poles and 0 knots, or knots that do not grow"),
    (2, 4, [(0, 3), (2, 1), (1, 3)], 0, r"a B-spline of degree 2 with 4 poles and 7 knots, or knots that do not grow"),
    (2, 4, [(0, 1), (1, 1), (2, 1), (3, 1)], 1, r"a B-spline of degree 2 with 4 poles has 4 knots, not 5"),
    (2, 4, [(0, 2), (1, 1), (2, 1), (3, 1)], 1, r"a periodic B-spline's first and last knot have the multiplicities 2 and 1"),
])
def test_knots_that_do_not_fit_are_refused(degree, poles, knots, periodic, said):
    with pytest.raises(ValueError, match="^FromBrep: " + said):
        own(spline_text(degree, poles, knots, periodic))


# BREP files draw no edge on a plane: the edge's own curve is laid into it where it lies in it
def ellipse_face(a, b):
    return occ.WorkPlane(occ.Axes((0, 0, 0), n=occ.Z, h=occ.X)).Ellipse(a, b).Face()


def test_an_offset_wall_beside_flat_rims_needs_no_search(tmp_path):
    text = written(thick_tube(), tmp_path)
    M.ResetTimers()
    own(text)
    assert sum(t["counts"] for t in M.Timers() if t["name"] == "planex brep box search") < 60


@pytest.mark.parametrize("pictures", [True, False])
def test_an_ellipse_between_two_faces_of_one_plane(pictures, tmp_path):
    plate = occ.WorkPlane().Rectangle(20, 20).Face().Move((-10, -10, 0))
    part = own(written(occ.Glue([plate, ellipse_face(6, 3)]), tmp_path), pictures=pictures)
    # this file has pictures on its planes: they are fitted as before, within 5e-8 of the edge
    assert sorted(f.mass for f in part._faces) == pytest.approx([18 * math.pi, 400 - 18 * math.pi], rel=1e-9 if pictures else 1e-13)
    assert len([e for e in part._edges if e.kind != "line"]) == 1


def test_an_elliptic_prism_is_exact(tmp_path):
    part = own(written(ellipse_face(6, 3).Extrude(5 * occ.Z), tmp_path))
    assert part.mass == pytest.approx(90 * math.pi, rel=1e-13)


def test_a_spline_pocket_runs_its_outline_backwards(tmp_path):
    pad = spline_pad((0, 0, 1.5))
    shape = occ.Box((-1, -1, 0), (4, 3, 4)) - pad.Move((0, 0, 3))
    part = own(written(shape, tmp_path))
    same(part, shape)
    # the pocket's rim is OCC's own cut
    assert part.mass == pytest.approx(80 - own(written(pad, tmp_path)).mass * 2 / 3, rel=1e-9)


def test_a_mirrored_spline_pad(tmp_path):
    shape = spline_pad((0.3, 0.2, 1.5))
    text = written(shape, tmp_path)
    part, plain = own(placed(text, [(-1, 0, 0, 10), (0, 1, 0, 0), (0, 0, 1, 0)])), own(text)
    assert part.mass == pytest.approx(plain.mass, rel=1e-13)
    assert part.center[0] == pytest.approx(10 - plain.center[0], rel=1e-12)
    assert sorted(f.mass for f in part._faces) == pytest.approx(sorted(f.mass for f in plain._faces), rel=1e-12)


@pytest.mark.parametrize("across", [2.0, 2.0 / math.cos(0.1)], ids=["a circle tilted", "an ellipse seen as the circle"])
def test_a_conic_that_only_projects_onto_the_plane_is_not_laid_into_it(across, tmp_path):
    """a cylinder's lower circle stored as a conic tilted by 0.1 about x: laid into the plane the first would make the face too small"""
    curves, rest = written(occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, 2, 3), tmp_path).split("\nCurves ")
    c, s = math.cos(0.1), math.sin(0.1)
    circle = "\n2 0 0 0 0 0 1 1 0 -0 -0 1 0 2\n"
    assert rest.count(circle) >= 1
    text = curves + "\nCurves " + rest.replace(circle, f"\n3 0 0 0 0 {-s!r} {c!r} 1 0 0 0 {c!r} {s!r} 2 {across!r}\n", 1)
    part = own(text)
    assert sorted(f.mass for f in part._faces if f.kind == "plane") == pytest.approx([4 * math.pi] * 2, rel=1e-9)
    assert part.mass == pytest.approx(12 * math.pi, rel=1e-9)
