# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The B-rep's integrals, stage one step 10: Face3d::Integrate(f(point, normal)) by Green's theorem in (u, v), the area
(the domain's own on developed maps), and the volume of closed shells and solids by the divergence theorem. Checked
against closed forms to 1e-11 and against OCC's adaptive rule (1e-10) to 1e-8: pictures fitted as splines carry 5e-8."""
import math

import pytest

import planex as px

M = px._planex
EXACT = 1e-11
NEAR_OCC = 1e-8
TETRA = [(3.0, -2.0, 5.0), (7.5, 1.0, 4.0), (6.0, 6.5, -1.0), (4.0, 2.0, 9.0)]
TRIANGLES = [(0, 1, 2), (0, 3, 1), (1, 3, 2), (0, 2, 3)]
# (area, volume)
CLOSED = {
    "box": (148.0, 120.0),
    "cylinder": (112.0 * math.pi, 160.0 * math.pi),
    "mirrored cylinder": (112.0 * math.pi, 160.0 * math.pi),
    "frustum": (4.5 * math.pi * math.sqrt(18.25) + 11.25 * math.pi, 21.0 * math.pi),
    "cone": (24.0 * math.pi, 12.0 * math.pi),
    "sphere": (100.0 * math.pi, 500.0 * math.pi / 3.0),
    "torus": (36.0 * math.pi**2, 27.0 * math.pi**2),
    "box with a hole": (7200.0 + 150.0 * math.pi, 36000.0 - 500.0 * math.pi),
    "box with a void": (600.0 + 36.0 * math.pi, 1000.0 - 36.0 * math.pi),
}


def tetra_volume(p):
    a, b, c, d = p
    u, v, w = ([q[k] - a[k] for k in range(3)] for q in (b, c, d))
    return abs(u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6.0


def shapes():
    pytest.importorskip("netgen.occ")
    from test_brep_roundtrip import SHAPES
    return SHAPES


def test_a_tetrahedron_has_its_volume_and_an_open_one_none():
    told = M._TriangleVolumes(TETRA, TRIANGLES, [[0, 1, 2, 3]])
    assert told["shells"] == told["solids"] == pytest.approx([tetra_volume(TETRA)], rel=EXACT)
    assert M._TriangleVolumes(TETRA, TRIANGLES, [[0, 1, 2]]) == {"shells": [None], "solids": [None]}


def test_a_closed_shell_s_volume_is_by_its_flags():
    told = M._TriangleVolumes(TETRA, TRIANGLES, [[0, 1, 2, 3]], flip=[(0, f) for f in range(4)])
    assert told["shells"] == pytest.approx([-tetra_volume(TETRA)], rel=EXACT)


def test_a_void_counts_against_its_solid():
    middle = [sum(p[i] for p in TETRA) / 4.0 for i in range(3)]
    big = [tuple(m + 3.0 * (q - m) for m, q in zip(middle, p)) for p in TETRA]
    triangles = TRIANGLES + [tuple(k + 4 for k in t) for t in TRIANGLES]
    told = M._TriangleVolumes(TETRA + big, triangles, [[4, 5, 6, 7], [0, 1, 2, 3]], solids=[[0, 1], [1]])
    small = tetra_volume(TETRA)
    assert told["shells"] == pytest.approx([27.0 * small, small], rel=EXACT)
    assert told["solids"] == pytest.approx([26.0 * small, small], rel=EXACT)


def test_a_tetrahedron_far_from_the_origin_keeps_its_volume():
    far = [(x + 1e6, y - 2e6, z + 3e6) for x, y, z in TETRA]
    assert M._TriangleVolumes(far, TRIANGLES, [[0, 1, 2, 3]])["solids"] == pytest.approx([tetra_volume(TETRA)], rel=1e-8)


@pytest.mark.parametrize("name", list(CLOSED))
def test_closed_forms(name):
    told = M._Integrals(shapes()[name]())
    area, volume = CLOSED[name]
    assert sum(f[0] for f in told["faces"]) == pytest.approx(area, rel=EXACT)
    assert told["volumes"] == pytest.approx([volume], rel=EXACT)


@pytest.mark.parametrize("name", ["box", "cylinder", "frustum", "cone", "sphere", "torus", "box with a hole", "box with a void",
                                  "cylinder and cone", "oblique cut", "crossing cylinders", "sphere cut by a box",
                                  "torus cut by a cylinder", "cone cut by a plane"])
def test_faces_and_volumes_agree_with_occ(name):
    told = M._Integrals(shapes()[name]())
    misses = []
    for k, (ours, theirs) in enumerate(zip(told["faces"], told["occ_faces"])):
        scale = theirs[0] * (1.0 + max(abs(x) for x in theirs[1:]) / theirs[0] + math.sqrt(theirs[0]))
        for what, a, b in zip(("area", "x", "y", "z"), ours, theirs):
            if abs(a - b) > NEAR_OCC * (theirs[0] if what == "area" else scale):
                misses.append(f"face {k} {what}: {a!r} against OCC's {b!r}")
    assert misses == []
    assert told["volumes"] == pytest.approx(told["occ_volumes"], rel=NEAR_OCC)
