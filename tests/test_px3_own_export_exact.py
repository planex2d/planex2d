# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3's own kernel, out to OCC: the export is the body: OCC's check, the tolerance each edge states, OCC's volume by hand."""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3

M = px._planex
OWN = M._px3own
assert px3.Shape


def cut_by_a_plane(ring, size, tilt, turn, height, op):
    # the ring less ("-") or within ("*") what lies above a plane `height` over the middle, tilted by `tilt` degrees and turned about z
    a, far = math.radians(tilt), 8 * size
    normal, along = (math.sin(a), 0, math.cos(a)), (math.cos(a), 0, -math.sin(a))
    corner = tuple(height * normal[i] - far * along[i] - far * (0, 1, 0)[i] for i in range(3))
    above = OWN._Part(M._BoxSolid(corner, normal, along, 2 * far, 2 * far, far), "").Rotated((0, 0, 0), (0, 0, 1), turn)
    made = M._OwnBoolean(ring._shape, above._shape, op)
    assert not isinstance(made, str), made
    return made


def exported(shape, states):
    out = M._SolidOcc(shape)
    told = M.CheckShape(out)
    assert told["valid"] and told["free_edges"] == 0
    assert max(M._EdgeTolerances(out)) <= states
    return out


# a thin ring's outline turns back within a hundredth of its length: OCC's `SameParameter` wrote it up to 0.17 beside the edge, and OCC's check passed it
@pytest.mark.parametrize("radius, tube, tilt, turn, height", [(16.0, 0.8, 5, 90, 0.0), (5.0, 1.0, 5, 30, 0.7), (5.0, 1.5, 40, 0, 1.05), (1.0, 0.05, 5, 90, 0.045), (1.0, 0.05, 5, 30, 0.0)])
def test_a_ring_cut_by_one_plane_goes_out_as_it_is(radius, tube, tilt, turn, height):
    ring, whole = OWN.Torus((0, 0, 0), radius, tube), 2 * math.pi**2 * radius * tube**2
    parts = [cut_by_a_plane(ring, radius, tilt, turn, height, op) for op in "-*"]
    out = [exported(p, 1.01e-7).mass for p in parts]
    assert sum(out) == pytest.approx(whole, rel=1e-8)
    assert out[0] == pytest.approx(sum(M._SolidOut(parts[0])["volumes"]), rel=1e-7)
    if height == 0.0:
        assert out[0] == pytest.approx(0.5 * whole, rel=1e-8)


# the picture on the revolved spline is a straight line, the edge a circle: at the middles of its quarters both run alike, between them 0.085 apart
def test_a_turned_spline_cut_square_to_its_axis():
    profile = px.Wire([px.BSpline([(0, 5), (3, 5), (6, 2), (5, -2), (2, -4), (0, -4)]), px.Line((0, -4), (0, 5))]).Face()
    dome = OWN._Part(M._RevolvedSolid(profile, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 0.0), (0.0, 1.0), 360.0), "")
    block = OWN.Box((-9, 0, -9), 18, 18, 18)
    parts = OWN._Subtract([dome, block], True, None), OWN._Intersect([dome, block], True, None)
    # Pappus: the profile's area on the way of its centre
    whole = 2 * math.pi * profile.center[0] * profile.mass
    assert sum(exported(p._shape, 1.01e-7).mass for p in parts) == pytest.approx(whole, rel=1e-8)


# a cut's fit of 1e-9 grows with the body: it goes out, each edge stating what was measured
def test_a_body_made_larger_states_its_edges_inaccuracy():
    size = 300.0
    pierced = OWN._Unify([OWN.Torus((0, 0, 0), 3, 1), OWN.Cylinder((3, 0, -4), 0.8, 8)], True, None)
    large = pierced.Scaled((0.0, 0.0, 0.0), size)
    out = exported(large._shape, 1e-6)
    assert max(M._EdgeTolerances(out)) > 1.01e-7
    assert out.mass == pytest.approx(size**3 * pierced.mass, rel=1e-8)
