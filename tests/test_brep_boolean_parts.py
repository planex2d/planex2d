import math

import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px

M = px._planex


def cylinder(p, axis, r, h):
    return occ.Cylinder(occ.Pnt(*p), axis, r=r, h=h)


def lens(d):
    return 2.0 * math.acos(d / 2.0) - 0.5 * d * math.sqrt(4.0 - d * d)


def parts():
    disc = cylinder((0, 0, 0), occ.Z, 1.0, 2.0)
    tube = disc - cylinder((0, 0, 0), occ.Z, 0.5, 2.0)
    plate = occ.Box(occ.Pnt(-2, -1, 0), occ.Pnt(2, 1, 0.5)) - cylinder((0, 0, 0), occ.Z, 0.4, 0.5)
    along_x = cylinder((-5, 0, 0), occ.X, 1.0, 10.0)
    turned = along_x.Rotate(occ.Axis(occ.Pnt(0, 0, 0), occ.Z), 30)
    return [
        ("a cylinder and its copy moved sideways: the caps on one plane, the walls crossing", disc, disc.Move((0.3, 0, 0)), 2.0 * lens(0.3)),
        ("a tube and its copy moved sideways", tube, tube.Move((0.3, 0, 0)), None),
        ("a plate with a hole and its copy moved along it", plate, plate.Move((0.3, 0, 0)), None),
        ("a plate with a hole and its copy moved across it", plate, plate.Move((0, 0.3, 0)), None),
        ("two holes of one radius crossing at right angles: the cut runs through the two points where they touch", along_x,
         cylinder((0, -5, 0), occ.Y, 1.0, 10.0), 16.0 / 3.0),
        ("two holes of one radius crossing at 30 degrees", along_x, turned, 16.0 / (3.0 * math.sin(math.radians(30)))),
        ("two holes that each end at the other's axis: each end circle touches the other hole", cylinder((0, -2, 0), occ.Y, 1.0, 2.0),
         cylinder((0, 0, 0), occ.X, 1.0, 2.0), 4.0 / 3.0),
    ]


@pytest.mark.parametrize("name,a,b,common", parts(), ids=[p[0] for p in parts()])
def test_patterns_of_real_parts(name, a, b, common):
    volume = {}
    for op in "+*-g":
        ours = M._Boolean3d(a, b, op)["ours"]
        assert ours["refused"] is None, (name, op, ours["refused"])
        assert ours["problems"] == [], (name, op, ours["problems"])
        volume[op] = sum(ours["volumes"])
    va, vb = a.mass, b.mass
    if common is not None:
        assert abs(volume["*"] - common) <= 1e-9, (name, volume["*"], common)
    assert abs(volume["+"] + volume["*"] - va - vb) <= 1e-9 * (va + vb), (name, volume, va, vb)
    assert abs(volume["-"] + volume["*"] - va) <= 1e-9 * va, (name, volume, va)
    assert abs(volume["g"] - volume["+"]) <= 1e-9 * (va + vb), (name, volume)


# turned solids with a cavity: the outer shell's own vertices lie off its box by a rounding in some of these places
def test_a_turned_box_with_a_cavity_keeps_its_outer_shell():
    o, z, x = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0)
    for k in range(40):
        def turned(s):
            return M._SolidMoved(M._SolidTurned(s, o, (0.48, 0.6, 0.64), 7.3 * k), (0.1 * k, -0.37 * k, 0.21))
        r = M._SolidBoolean(turned(M._BoxSolid(o, z, x, 3.0, 2.0, 1.7)), turned(M._BoxSolid((0.5, 0.5, 0.5), z, x, 1.0, 1.0, 0.7)), "-")
        assert r["refused"] is None, (k, r["refused"])
        assert M._px3own._Part(r["result"], "").mass == pytest.approx(9.5, abs=1e-12)


# a ball that fits a drum and touches its end as well taken out, then a second one: the first cavity was a solid of its own (its test point the one
# where it touches the end), and the next operation lost it
# the first ball touches the drum's side all the way round: nothing holds the two ends together, two solids
@pytest.mark.parametrize("x0, touches_end", [(-2.0, False), (-0.5, True)])
def test_a_cavity_that_touches_the_wall_is_kept(x0, touches_end):
    x, z = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    drum = M._CylinderSolid((x0, 0.0, 0.0), x, z, 0.5, 4.0)
    volume = math.pi
    for centre, r in (((0.0, 0.0, 0.0), 0.5), ((1.2, 0.0, 0.0), 0.2), ((1.7, 0.0, 0.0), 0.1)):
        made = M._SolidBoolean(drum, M._SphereSolid(centre, z, x, r), "-")
        assert made["refused"] is None
        drum = made["result"]
        volume -= 4 / 3 * math.pi * r ** 3
        part = M._px3own._Part(drum, "")
        assert part.mass == pytest.approx(volume, abs=1e-9)
        assert len(part._solids) == 2


# an outline whose hole touches its slanting side in one point, extruded: an edge there. Cut askew through it, the hole's ellipse leaves that point in the
# outline's direction; which lies on which side is not told by the last digits of a fitted curve's direction (refused in these places before)
@pytest.mark.parametrize("r, share, lean, turn", [(0.417, 0.707, 72.2, 246.2), (0.724, 0.681, 53.5, 256.4), (0.294, 0.813, 61.8, 91.8), (0.321, 0.544, 57.1, 242.8),
                                                  (0.239, 0.833, 46.9, 71.9), (0.27, 0.784, 62.1, 71.8)])
def test_a_hole_that_touches_the_outline_cut_askew(r, share, lean, turn):
    o, x, z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    corner = (0.6, 2.0)
    d = math.hypot(*corner)
    touch = (share * corner[0], share * corner[1])
    centre = (touch[0] + r * corner[1] / d, touch[1] - r * corner[0] / d)
    points = [o[:2], (4.0, 0.0), (4.0, 2.0), corner]
    block = px.Face(px.Wire([px.Line(p, q) for p, q in zip(points, points[1:] + points[:1])]))
    disc = px.Circle(centre, r).Face()
    face = block - disc
    face = face if isinstance(face, px.Face) else face.faces[0]
    half = M._SolidTurned(M._BoxSolid((-9.0, -9.0, 0.0), z, x, 18.0, 18.0, 9.0), o, x, lean)
    half = M._SolidMoved(M._SolidTurned(half, o, z, turn), touch + (1.0,))
    part, whole, bore = (M._ExtrudedSolid(f, o, z, x, 2.0) for f in (face, block, disc))

    def volume(op, s):
        made = M._SolidBoolean(s, half, op)
        assert made["refused"] is None, made["refused"]
        return M._px3own._Part(made["result"], "").mass

    for op in "*-":
        assert volume(op, part) == pytest.approx(volume(op, whole) - volume(op, bore), abs=1e-8)


# an operand with nothing in it: two solids apart, intersected
def test_booleans_with_an_empty_body():
    x, z = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    a, b = M._BoxSolid((0.0, 0.0, 0.0), z, x, 1.0, 1.0, 1.0), M._BoxSolid((5.0, 0.0, 0.0), z, x, 1.0, 1.0, 2.0)
    nothing = M._SolidBoolean(a, b, "*")["result"]
    for first, op, second, expected in ((nothing, "+", a, 1.0), (a, "+", nothing, 1.0), (nothing, "-", a, 0.0), (a, "-", nothing, 1.0), (nothing, "*", a, 0.0),
                                        (a, "*", nothing, 0.0), (nothing, "+", nothing, 0.0)):
        out = M._OwnBoolean(first, second, op)
        assert not isinstance(out, str), out
        assert sum(M._SolidOut(out)["volumes"]) == pytest.approx(expected, abs=1e-12)


# a small torus at the far end of a long plate: the lines of the plate's plane run no further than the torus reaches (over the whole plate their
# polynomials of degree 4 lost the roots' digits, "the cut of two faces is not clean")
@pytest.mark.parametrize("reach", [5.0, 60.0, 400.0])
@pytest.mark.parametrize("lean", [0.0, 17.0, 48.0])
def test_a_small_torus_far_out_on_a_long_plate(reach, lean):
    x, z = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    disc = px.Circle((0.0, 0.0), 0.3).Face()
    # the disc turned about an axis 1 beside it: a ring of radius 1 about the y axis
    ring = M._RevolvedSolid(disc, (0.0, 0.0, 0.0), z, x, (-1.0, 0.0), (0.0, 1.0), 360.0)
    whole = 2 * math.pi ** 2 * 0.09
    ring = M._SolidMoved(M._SolidTurned(ring, (-1.0, 0.0, 0.0), x, 90.0 - lean), (reach - 1.0, 0.7, 0.1))
    plate = M._BoxSolid((-reach, -reach, -1.0), z, x, 2 * reach + 9.0, 2 * reach + 9.0, 1.0)
    volume = {}
    for op in "*-":
        made = M._SolidBoolean(ring, plate, op)
        assert made["refused"] is None, made["refused"]
        volume[op] = M._px3own._Part(made["result"], "").mass
    assert volume["*"] + volume["-"] == pytest.approx(whole, rel=1e-9)
    assert 0.0 < volume["*"] < whole
