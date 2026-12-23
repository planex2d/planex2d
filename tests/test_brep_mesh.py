# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""the own kernel's triangles for views: closed, on the surface within the tolerance, each edge's points shared by its faces."""
import math
import os
import pathlib
import subprocess
import sys
import warnings

import numpy as np
import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
O, Z, X = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)


def box(corner, l, w, h, scope="b"):
    return OWN._Part(M._BoxSolid(tuple(float(c) for c in corner), Z, X, float(l), float(w), float(h)), scope)


def cylinder(base, r, h, along=Z, x=X, scope="c"):
    return OWN._Part(M._CylinderSolid(tuple(float(c) for c in base), along, x, float(r), float(h)), scope)


def ball(r, scope="s"):
    return OWN._Part(M._SphereSolid(O, Z, X, float(r)), scope)


def cone(low, high, h):
    return OWN._Part(M._ConeSolid(O, Z, X, float(low), float(high), float(h)), "cone")


def torus(major, minor):
    profile = px.Face([px.Circle((major, 0), minor)])
    return OWN._Part(M._RevolvedSolid(profile, O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0), "Torus.1")


def drilled():
    return OWN._Subtract([box((0, 0, 0), 40, 30, 20), cylinder((20, 15, -1), 6, 22)], True, None)


def side_hole():
    return OWN._Subtract([cylinder((0, 0, 0), 10, 40), cylinder((0, -12, 20), 4, 24, (0.0, 1.0, 0.0))], True, None)


def filleted():
    block = box((0, 0, 0), 20, 20, 20)
    return block.Filleted(block.edges, 3)


def loft():
    rings = [px.Circle((0, 0), r, plane=px.Plane(px.XY, (0, 0, z))).Face() for r, z in ((8, 0), (5, 10), (9, 20))]
    return OWN._Loft(rings, "auto", False, [None, None], [])


def shelled():
    block = box((0, 0, 0), 20, 20, 10)
    return px3.Shell(block, block.faces.Max(px.z), 1)


def spindle():
    profile = px.Face([px.Arc((0, -math.sqrt(8)), (0, math.sqrt(8)), (1, 0)), px.Line((0, math.sqrt(8)), (0, -math.sqrt(8)))])
    return OWN._Part(M._RevolvedSolid(profile, O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0), "Spindle.1")


def housing():
    # its walls' corners and the bottom's edges rounded, then hollowed: corners whose (u, v) two pictures hold with their own rounding
    block = box((0, 0, 0), 120, 80, 40)
    block = block.Filleted([e for e in block.edges if e.kind == "line" and e.start[2] != e.end[2]], 8)
    block = block.Filleted([e for e in block.edges if max(e.start[2], e.end[2]) < 1e-9], 3)
    return px3.Shell(block, block.faces.Max(px.z), 4)


def bracket():
    # with a boss, two holes and a pin, its edges rounded with four radii
    def cyl(at, along, r, h):
        return cylinder(at, r, h, along, (0.0, 0.0, 1.0), f"c{at[0]}")

    def upright(p, *places):
        return [e for x, y in places for e in p.edges if e.kind == "line" and abs(e.center[0] - x) < 1e-6 and abs(e.center[1] - y) < 1e-6 and e.mass > 50]

    def rings(p, *radii):
        return [e for e in p.edges if e.kind == "circle" and any(abs(e.radius - r) < 1e-6 for r in radii)]

    b = OWN.Pad(px.QuickSketch().Move((0, 0)).Line((64, 0)).Line((64, 14)).Line((14, 14)).Line((14, 64)).Line((0, 64)).Close(), 90)
    b = OWN._Unify([b, cyl((42, 14, 26), (0.0, 1.0, 0.0), 10, 16), cyl((30, 14, 80), (0.0, 1.0, 0.0), 2.2, 12)], True, None, "")
    b = OWN._Subtract([b, cyl((44, 0, 64), (0.0, 1.0, 0.0), 8, 14), cyl((0, 42, 45), (1.0, 0.0, 0.0), 12, 14)], True, None)
    b = b.Filleted(upright(b, (14, 14)), 3)
    b = b.Filleted(upright(b, (0, 0), (64, 14), (14, 64)), 2)
    b = b.Filleted(rings(b, 10), 1.5)
    return b.Filleted(rings(b, 8, 12), 1)


def thick_loft():
    # offset faces and, at its rims, side faces square to the skin
    skin = px3.Faces([f for f in loft().faces if f.kind != "plane"])
    return OWN._ThickSurface(skin, 1.0, 0.0, px.Sharp, None)


def rounded_branch():
    # two crossing cylinders with their edge rounded: a ball rolling on both, no torus
    pipe, branch = cylinder((0, 0, -20), 10, 40, scope="pipe"), cylinder((0, 0, 0), 6, 25, (0.0, 1.0, 0.0), Z, "branch")
    tee = OWN._Unify([pipe, branch], True, None, "")
    return tee.Filleted([e for e in tee.edges if e.kind == "bspline"], 1.5)


# the bodies with the number of their holes
SOLIDS = {"box": (lambda: box((0, 0, 0), 10, 20, 30), 0), "cylinder": (lambda: cylinder(O, 10, 30), 0), "pointed cone": (lambda: cone(5, 0, 10), 0),
          "cut cone": (lambda: cone(5, 2, 10), 0), "ball": (lambda: ball(5), 0), "torus": (lambda: torus(5, 1), 1), "drilled": (drilled, 1),
          "side hole": (side_hole, 1), "filleted": (filleted, 0), "loft": (loft, 0), "shelled": (shelled, 0), "spindle": (spindle, 0),
          "housing": (housing, 0), "bracket": (bracket, 2),
          "thick loft": (thick_loft, 1), "rounded branch": (rounded_branch, 0)}


def mesh(part, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = OWN._Mesh(part, **kwargs)
    assert out["left_out"] == [] and out["worst"] == 1.0
    return out


def is_closed(m):
    t = m["triangles"].astype(np.int64)
    sides = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    n = len(m["points"])
    there, back = np.sort(sides[:, 0] * n + sides[:, 1]), np.sort(sides[:, 1] * n + sides[:, 0])
    return len(np.unique(there)) == len(there) and np.array_equal(there, back)


def areas(m):
    p = m["points"][m["triangles"]]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


@pytest.mark.parametrize("name", SOLIDS)
def test_a_solid_s_mesh_is_closed_and_keeps_its_volume(name):
    make, holes = SOLIDS[name]
    part = make()
    m = mesh(part)
    assert is_closed(m)
    used = len(np.unique(m["triangles"]))
    assert used - 3 * len(m["triangles"]) // 2 + len(m["triangles"]) == 2 - 2 * holes
    assert areas(m).min() > 0
    fine = mesh(part, tolerance=1e-4)
    assert is_closed(fine) and fine["volume"] == pytest.approx(part.mass, rel=2e-3)
    assert abs(fine["volume"] - part.mass) <= abs(m["volume"] - part.mass) + 1e-9 * part.mass
    normals = np.cross(m["points"][m["triangles"]][:, 1] - m["points"][m["triangles"]][:, 0], m["points"][m["triangles"]][:, 2] - m["points"][m["triangles"]][:, 0])
    assert (np.einsum("ij,ikj->ik", normals, m["normals"]) > 0).all()


def test_volumes_within_the_tolerance():
    assert mesh(box((0, 0, 0), 10, 20, 30))["volume"] == pytest.approx(6000, rel=1e-15)
    volume = mesh(ball(1), tolerance=1e-3, relative=False)["volume"]
    assert 4 * math.pi * (1 - 1e-3) ** 3 / 3 < volume < 4 * math.pi / 3


@pytest.mark.parametrize("name", ["torus", "loft", "ball", "side hole", "filleted", "thick loft", "rounded branch"])
def test_every_point_of_a_triangle_lies_within_the_tolerance(name):
    part = SOLIDS[name][0]()
    tol = 0.02
    m = mesh(part, tolerance=tol, relative=False)
    random = np.random.default_rng(1)
    n = 25 if name == "rounded branch" else 60
    some = random.choice(len(m["triangles"]), n)
    points = np.einsum("tk,tkc->tc", random.dirichlet((1, 1, 1), n), m["points"][m["triangles"][some]])
    # each the distance to a point of the surface, the foot found and the nearest of a grid: the nearer bounds the distance from above
    feet = [M._OwnFoot(part._shape, int(m["faces"][t]), tuple(p)) for t, p in zip(some, points)]
    off = [min(foot[1], foot[3]) for foot in feet]
    assert max(off) <= tol * (1 + 1e-9)


def test_a_cylinder_is_strips_and_with_a_hole_turns_no_more_than_the_angle():
    plain = mesh(cylinder(O, 10, 200), angle=15.0)
    side = plain["faces"] == max(range(3), key=lambda f: (plain["faces"] == f).sum())
    n = len(plain["edges"][0]) - 1 if len(plain["edges"][0]) > 2 else len(plain["edges"][1]) - 1
    assert (plain["faces"] == 0).sum() <= 2 * n and side.sum() <= 2 * n
    part = side_hole()
    m = mesh(part, angle=15.0)
    for k, face in enumerate(part.faces):
        if face.kind == "cylinder":
            u = m["uv"][m["faces"] == k][:, :, 0]
            assert (u.max(axis=1) - u.min(axis=1)).max() <= math.radians(15) * (10 if face.mass > 1000 else 4) * (1 + 1e-9)


def test_a_thin_ring_has_no_crossing():
    profile = px.Face([px.Circle((0, 0), 50)]) - px.Face([px.Circle((0, 0), 49.99)])
    ring = OWN.Pad(profile, 1)
    m = mesh(ring)
    top = [k for k, f in enumerate(ring.faces) if f.kind == "plane"]
    area = areas(m)[np.isin(m["faces"], top)].sum()
    assert is_closed(m) and area == pytest.approx(2 * math.pi * (50**2 - 49.99**2), rel=0.3)


@pytest.mark.subprocess
def test_the_same_mesh_on_one_thread_and_on_eight():
    code = ("import sys, hashlib; sys.path.insert(0, sys.argv[1]); import test_brep_mesh as t; h = hashlib.sha256()\n"
            "for name in ('bracket', 'loft', 'housing'):\n"
            "    m = t.mesh(t.SOLIDS[name][0]())\n"
            "    for key in ('points', 'triangles', 'faces', 'uv', 'normals'): h.update(m[key].tobytes())\n"
            "print(h.hexdigest())")
    told = [subprocess.run([sys.executable, "-c", code, str(pathlib.Path(__file__).parent)], env={**os.environ, "PLANEX_NUM_THREADS": n}, capture_output=True, text=True, check=True).stdout
            for n in ("1", "8")]
    assert told[0] == told[1] and len(told[0].strip()) == 64


def test_each_edge_s_points_are_its_faces_points():
    part = drilled()
    m = mesh(part)
    sides = {tuple(sorted((int(a), int(b)))) for t in m["triangles"] for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))}
    for run in m["edges"]:
        assert all(tuple(sorted(s)) in sides for s in zip(run, run[1:]))


def test_a_contact_line_inside_a_face_has_the_sides_of_all_faces_on_the_same_points():
    # a cylinder lying on a block: the line they touch along lies inside the block's top and parts the cylinder's side in two
    glued = OWN._Glue([box((0, 0, 0), 40, 40, 10, "a"), cylinder((10, 20, 15), 5, 20, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), "b")], True, None)
    (top, line), = [(f, e) for f, (edges, _) in enumerate(M._SolidOut(glued._shape)["inner"]) for e in edges]
    m = mesh(glued)
    run = m["edges"][line]
    for p, q in zip(run, run[1:]):
        on = m["faces"][np.isin(m["triangles"], (p, q)).sum(axis=1) == 2]
        assert (on == top).sum() == 2 and (on != top).sum() == 2
    assert m["volume"] == pytest.approx(glued.mass, rel=0.02)


def test_the_plate_with_144_holes():
    outline = px.Move((0, 0)).Rectangle(120, 120).Face()
    holes = px.Glue([px.Circle((5 + 10 * i, 5 + 10 * j), 3).Face() for i in range(12) for j in range(12)])
    plate = OWN.Pad((outline - holes).faces[0].Copy(), 2)
    m = mesh(plate)
    top = max(range(len(plate.faces)), key=lambda k: (plate.faces[k].kind == "plane", plate.faces[k].center[2]))
    corners = len(np.unique(m["triangles"][m["faces"] == top]))
    # a flat face takes no inner points: its triangles by its corners and holes; netgen's view has 5188
    assert is_closed(m) and (m["faces"] == top).sum() == corners + 2 * 144 - 2 < 5188


def test_a_planex_face_and_a_wire_go_the_same_way():
    outline = px.Move((0, 0)).Rectangle(120, 120).Face()
    face = (outline - px.Glue([px.Circle((5 + 10 * i, 5 + 10 * j), 3).Face() for i in range(12) for j in range(12)])).faces[0].Copy()
    m = mesh(face)
    assert len(m["triangles"]) == len(np.unique(m["triangles"])) + 2 * 144 - 2
    assert face.mass < areas(m).sum() < face.mass + 144 * math.pi * 9 * 0.03
    assert np.allclose(m["normals"], (0, 0, 1), atol=1e-15) and set(m["faces"]) == {0}
    ring = mesh(px.Circle((0, 0), 5, plane=px.Plane(px.XZ, (0, 2, 0))))
    run = ring["edges"][0]
    assert run[0] == run[-1] and len(ring["triangles"]) == 0 and np.allclose(ring["points"][:, 1], 2.0)
    assert np.allclose(np.hypot(ring["points"][:, 0], ring["points"][:, 2]), 5.0)


def test_the_bracket_s_volume_is_within_its_bound():
    part, tol = bracket(), 0.02
    m = mesh(part, tolerance=tol, relative=False)
    assert is_closed(m) and abs(m["volume"] - part.mass) <= tol * sum(f.mass for f in part.faces)


def test_the_place_of_a_point_on_a_closed_fillet_all_round():
    # the mesh's points with their own (u, v), some near the end of the turn, where the first and the last knot of the centre line are one point
    part = rounded_branch()
    face = next(k for k, f in enumerate(part.faces) if f.kind == "fillet")
    m = mesh(part, tolerance=0.02, relative=False)
    mine = m["faces"] == face
    uv, normals = m["uv"][mine].reshape(-1, 2), m["normals"][mine].reshape(-1, 3)
    points = m["points"][m["triangles"][mine]].reshape(-1, 3)
    turn = uv[:, 0].max()
    for share in (0.001, 0.13, 0.37, 0.61, 0.85, 0.97, 0.99, 0.998):
        k = np.argmin(np.abs(uv[:, 0] - share * turn) + 100 * (np.abs(uv[:, 1] - 1.2) > 0.9))
        for off in (0.0, 1e-9, 1e-7, -1e-7):
            u, v = M._OwnFoot(part._shape, face, tuple(points[k] + off * normals[k]))[0]
            assert abs((u - uv[k, 0] + turn / 2) % turn - turn / 2) < 1e-5 and abs(v - uv[k, 1]) < 1e-5


def test_the_values_are_checked():
    with pytest.raises(ValueError, match="Mesh: tolerance and angle are positive"):
        OWN._Mesh(ball(1), tolerance=0.0)
