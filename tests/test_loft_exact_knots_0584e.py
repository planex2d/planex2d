import math
import re

import numpy as np
import planex as px
from planex import px3  # noqa: F401

OWN = px._planex._px3own


def plane(z):
    return px.Plane((0.0, 0.0, z), (0.0, 0.0, 1.0), origin=(0.0, 0.0, z), axis=(1.0, 0.0, 0.0))


def surface_knots(part, tmp_path):
    """per face of the part: its U and V flattened knots and its degrees, from the face's BRep text"""
    out = []
    for k, f in enumerate(part.faces):
        path = str(tmp_path / f"face{k}.brep")
        f.ToOCCFace().WriteBrep(path)
        text = open(path).read()
        tok = re.search(r"\nSurfaces (\d+)\n(.*?)\nTriangulations", text, re.S).group(2).split()
        i = 0
        while tok[i] == "10":
            i += 5
        if tok[i] != "9":
            continue
        ur, vr, _, _, p, q, nu, nv, nku, nkv = map(int, tok[i + 1:i + 11])
        i += 11 + nu * nv * (4 if ur or vr else 3)
        knots = []
        for count in (nku, nkv):
            flat = []
            for _ in range(count):
                flat += [float(tok[i])] * int(tok[i + 1])
                i += 2
            knots.append(flat)
        out.append((p, q, knots[0], knots[1]))
    return out


def closest_distinct(knots):
    distinct = np.unique(knots)
    return float(np.min(np.diff(distinct)))


def nonlinear_ellipse(z, a, b):
    angle = "360*t+36*sin(360*t)"
    return px.Curve((f"{a}*cos({angle})", f"{b}*sin({angle})"), (0, 1), plane=plane(z))


def test_loft_of_curves_with_a_nonlinear_parameter_builds():
    specs = [(0, 100, 30), (100, 120, 25), (200, 90, 20)]
    sections = [px.Curve((f"{a}*cos(90*t^2)", f"{b}*sin(90*t^2)"), (0.2, 1), plane=plane(z)) for z, a, b in specs]
    OWN._Loft(sections, "auto", False, [None, None], [])


def test_loft_knots_of_nonlinear_parameter_curves_are_not_within_1e15(tmp_path):
    specs = [(0, 100, 30), (100, 120, 25), (200, 90, 20)]
    sections = [px.Curve((f"{a}*cos(90*t^2)", f"{b}*sin(90*t^2)"), (0.2, 1), plane=plane(z)) for z, a, b in specs]
    part = OWN._Loft(sections, "auto", False, [None, None], [])
    for _, _, u, v in surface_knots(part, tmp_path):
        assert closest_distinct(u) >= 1e-15
        assert closest_distinct(v) >= 1e-15


def test_loft_volume_of_similar_ellipses_with_a_nonlinear_parameter():
    specs = [(0, 100, 30), (100, 80, 25), (200, 60, 20)]
    solid = OWN._Loft([px.Face(nonlinear_ellipse(z, a, b)) for z, a, b in specs], "auto", False, [None, None], [])
    expected = math.pi * 200.0 / 6.0 * (100 * 30 + 4 * 80 * 25 + 60 * 20)
    assert abs(solid.mass - expected) <= 1e-9 * expected


def test_curve_knots_are_multiples_of_a_power_of_two_times_a_dyadic_fraction():
    for formula, rng in ((("100*cos(90*t^2)", "30*sin(90*t^2)"), (0.2, 1)), (("100*cos(t)", "30*sin(t)"), (0, 90)), (("t", "t^2"), (0, 1))):
        knots = px.Curve(formula, rng).splines[0].bspline["knots"]
        reach = knots[-1]
        assert math.frexp(reach)[0] == 0.5
        assert all(float.is_integer(k / reach * 2.0 ** 20) for k in knots)


def test_same_parameter_gives_the_same_knot_on_curves_of_different_length():
    a = px.Curve(("100*cos(90*t^2)", "30*sin(90*t^2)"), (0.2, 1)).splines[0].bspline["knots"]
    b = px.Curve(("90*cos(90*t^2)", "20*sin(90*t^2)"), (0.2, 1)).splines[0].bspline["knots"]
    xa, xb = {k / a[-1] for k in a}, {k / b[-1] for k in b}
    assert {k / 8.0 for k in range(9)} <= xa & xb


def perturbed(z, a, b, ulps):
    data = px.Curve((f"{a}*cos(90*t)", f"{b}*sin(90*t)"), (0.1, 1), plane=plane(z)).splines[0].bspline
    inner = set(data["knots"][6:-6])
    knots = []
    for k in data["knots"]:
        for _ in range(ulps if k in inner else 0):
            k = float(np.nextafter(k, 1e9))
        knots.append(k)
    return px.BSpline(data["poles"], knots, data["degree"], plane=plane(z))


def test_loft_merges_knots_differing_in_their_last_bits(tmp_path):
    specs = [(0, 100, 30), (100, 120, 25), (200, 90, 20)]
    sections = [perturbed(z, a, b, ulps) for ulps, (z, a, b) in enumerate(specs)]
    part = OWN._Loft(sections, "auto", False, [None, None], [])
    for _, _, u, _ in surface_knots(part, tmp_path):
        assert closest_distinct(u) >= 1e-15


def test_skin_degree_across_follows_the_trial_argument(tmp_path):
    sections = [px.Face(px.Circle((0.0, 0.0), 10.0 + 3.0 * k, plane=plane(40.0 * k))) for k in range(6)]
    cubic = OWN._Loft(sections, "auto", False, [None, None], [])
    quintic = OWN._Loft(sections, "auto", False, [None, None], [], across=5)
    assert {q for _, q, _, _ in surface_knots(cubic, tmp_path)} == {3}
    assert {q for _, q, _, _ in surface_knots(quintic, tmp_path)} == {5}
    assert cubic.mass == OWN._Loft(sections, "auto", False, [None, None], [], across=3).mass


def test_skin_degree_across_is_the_number_of_sections_less_one_for_few_sections(tmp_path):
    sections = [px.Face(px.Circle((0.0, 0.0), 10.0 + 3.0 * k, plane=plane(40.0 * k))) for k in range(3)]
    quintic = OWN._Loft(sections, "auto", False, [None, None], [], across=5)
    assert {q for _, q, _, _ in surface_knots(quintic, tmp_path)} == {2}
