import math

import pytest

occ = pytest.importorskip("netgen.occ")
import planex as px

M = px._planex


def pairs():
    box = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(2, 1.5, 1))
    yield "box and sphere at its corner", box, occ.Sphere(occ.Pnt(2, 1.5, 1), 0.8)
    yield "cylinder through a box", box, occ.Cylinder(occ.Pnt(1, 0.75, -1), occ.Dir(0.1, 0.05, 1.0), r=0.4, h=3.0)
    yield "two spheres", occ.Sphere(occ.Pnt(0, 0, 0), 1.0), occ.Sphere(occ.Pnt(1.2, 0.3, 0.1), 0.9)
    yield "torus and box", occ.Face(occ.Wire([occ.Circle(occ.Pnt(1.2, 0, 0), occ.Y, 0.4)])).Revolve(occ.Axis((0, 0, 0), occ.Z), 360), \
        occ.Box(occ.Pnt(0.5, -2, -1), occ.Pnt(3, 2, 0.2))
    yield "cone and cylinder", occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Z), 1.0, 0.2, 2.0, 2 * math.pi), \
        occ.Cylinder(occ.Pnt(-2, 0, 0.8), occ.X, r=0.5, h=4.0)
    yield "sphere inside a box", occ.Box(occ.Pnt(-2, -2, -2), occ.Pnt(2, 2, 2)), occ.Sphere(occ.Pnt(0.1, 0.2, -0.3), 1.0)
    # a cut ends on a rim 7e-3 rad after the rim's own start: the point lies past the last of the samples along a closed edge
    yield "cylinder through a rim next to the rim's start", \
        occ.Cylinder(occ.Pnt(-0.040248821141808055, 0.39106121794659676, -0.05883950647107172),
                     occ.Dir(0.31454013483092497, -0.24348765824787677, -0.9174847485716091), r=0.782069624549641, h=1.661535733767424), \
        occ.Cylinder(occ.Pnt(-0.09352588583978994, 0.004743969192810504, 0.22707348776586578),
                     occ.Dir(-0.6622757879711082, -0.021457287704558348, -0.7489528459600188), r=0.43997547304102047, h=2.410091857817249)


def on_one_surface():
    yield "stacked boxes", occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 1, 1)), occ.Box(occ.Pnt(0.5, 0.25, 1), occ.Pnt(1.5, 0.75, 2))
    yield "flush tops", occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 1, 1)), occ.Box(occ.Pnt(0.5, 0.25, 0.4), occ.Pnt(1.5, 0.75, 1))
    yield "boxes side by side, shifted", occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 1, 1)), occ.Box(occ.Pnt(1, 0.5, 0), occ.Pnt(2, 1.5, 1))
    yield "boxes side by side, apart by rounding", occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(1, 1, 1)), \
        occ.Box(occ.Pnt(1 + 1e-15, 0.5, 0), occ.Pnt(2 + 1e-15, 1.5, 1))
    # the other face's outline arrives with the cut of its neighbour along it: the hole's rim twice, as an edge and as a fit
    drilled = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=4, h=25) - occ.Cylinder(occ.Axes(occ.Pnt(0, 0, 19), n=occ.X, h=occ.Y), r=1.5, h=10)
    yield "drilled shaft and itself moved along its axis", drilled, drilled.Move((0, 0, 4))
    # the other face's seam crosses this face's rim: the vertex there comes from the cut of the cap next to the rim
    yield "coaxial cylinders, one shifted and turned about the axis", occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=2.0), \
        occ.Cylinder(occ.Pnt(0, 0, 1), occ.Z, r=1.0, h=2.0).Rotate(occ.Axis((0, 0, 0), occ.Z), 40)
    # faces of one surface whose seams lie apart: split at the first face's seam, the part beyond it moved one turn
    axis = occ.Axis((0, 0, 0), occ.Z)
    yield "coaxial cylinders, the seams half a turn apart", occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=2.0), \
        occ.Cylinder(occ.Pnt(0, 0, 1), occ.Z, r=1.0, h=2.0).Rotate(axis, 180)
    yield "one cylinder twice, the seams apart", occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=2.0), \
        occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=2.0).Rotate(axis, 40)
    yield "a short cylinder within a long one, the seams apart", occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=1.0, h=3.0), \
        occ.Cylinder(occ.Pnt(0, 0, 1), occ.Z, r=1.0, h=1.0).Rotate(axis, 40)
    yield "one sphere twice, turned about its poles' axis", occ.Sphere(occ.Pnt(0, 0, 0), 1.0), occ.Sphere(occ.Pnt(0, 0, 0), 1.0).Rotate(axis, 40)
    torus = occ.Face(occ.Wire([occ.Circle(occ.Pnt(1.2, 0, 0), occ.Y, 0.4)])).Revolve(axis, 360)
    yield "one torus twice, turned about its axis", torus, torus.Rotate(axis, 40)
    # a cone's seam is a ray from the tip and its turn a rotation about it: each part placed through the first face's map
    yield "frusta of one cone, the seams apart", occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0, 0, 1)), 2.0, 1.0, 2.0, 2 * math.pi), \
        occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 1), occ.Dir(0, 0, 1)), 1.5, 0.5, 2.0, 2 * math.pi).Rotate(axis, 40)
    yield "a frustum and its cone's top with the tip, the seams apart", occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 0), occ.Dir(0, 0, 1)), 2.0, 1.0, 2.0, 2 * math.pi), \
        occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, 1), occ.Dir(0, 0, 1)), 1.5, 0.0, 3.0, 2 * math.pi).Rotate(axis, 40)
    # half angle 60 degrees: the unrolled sector, 312 degrees, lies over its own copy one turn on
    def wide(z0, z1):
        radius = lambda z: (1.8 - z) * math.tan(math.radians(60.0))
        return occ.Cone(occ.gp_Ax2(occ.Pnt(0, 0, z0), occ.Dir(0, 0, 1)), radius(z0), radius(z1), z1 - z0, 2 * math.pi)
    yield "frusta of a wide cone, the seams 80 degrees apart", wide(0.0, 1.0), wide(0.5, 1.5).Rotate(axis, 80)
    yield "frusta of a wide cone, the seams 200 degrees apart", wide(0.0, 1.0), wide(0.5, 1.5).Rotate(axis, 200)
    yield "a wide frustum and its cone's top with the tip, the seams apart", wide(0.0, 1.0), wide(0.5, 1.8).Rotate(axis, 80)


def volume(told):
    return sum(told["ours"]["volumes"])


@pytest.mark.parametrize("name,a,b", list(pairs()) + list(on_one_surface()), ids=[p[0] for p in list(pairs()) + list(on_one_surface())])
def test_booleans_are_valid_and_their_volumes_add_up(name, a, b):
    told = {op: M._Boolean3d(a, b, op) for op in "+*-"}
    for op, t in told.items():
        assert t["ours"]["refused"] is None, (name, op, t["ours"]["refused"])
        assert t["ours"]["problems"] == [], (name, op, t["ours"]["problems"])
        assert None not in t["ours"]["volumes"], (name, op)
    va, vb = a.mass, b.mass
    union, common, difference = (volume(told[op]) for op in "+*-")
    assert abs(union + common - (va + vb)) <= 1e-9 * (va + vb), (name, union, common, va, vb)
    assert abs(difference - (va - common)) <= 1e-9 * va, (name, difference, va, common)
    # OCC's volume is compared, not the bar: only
    # a gross difference, a wrong piece kept, fails here
    for op, t in told.items():
        assert abs(volume(t) - t["occ"]["volume"]) <= 1e-3 * (va + vb), (name, op, volume(t), t["occ"]["volume"])


@pytest.mark.parametrize("name,a,b", list(pairs()) + list(on_one_surface()), ids=[p[0] for p in list(pairs()) + list(on_one_surface())])
def test_glue_is_a_minus_b_and_b(name, a, b):
    glue = M._Boolean3d(a, b, "g")["ours"]
    assert glue["refused"] is None, (name, glue["refused"])
    assert glue["problems"] == [], (name, glue["problems"])
    common = volume(M._Boolean3d(a, b, "*"))
    va, vb = a.mass, b.mass
    *first, second = glue["volumes"]
    assert abs(sum(first) - (va - common)) <= 1e-9 * va, (name, first, va, common)
    assert abs(second - vb) <= 1e-9 * vb, (name, second, vb)


# a quarter cylinder cut askew: the top's edge on the wall is a quarter ellipse, a spline in both faces, and the copy's
# top plane cuts the wall along that very edge
def test_a_cut_along_an_edge_is_that_edge():
    quarter = occ.Box(occ.Pnt(0, 0, 0), occ.Pnt(8, 8, 30)) * occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=8, h=30)
    a = quarter - occ.HalfSpace(occ.Pnt(0, 0, 20), occ.Vec(0.3, 0.1, 1))
    for op in "+*g":
        ours = M._Boolean3d(a, a, op)["ours"]
        assert ours["refused"] is None, (op, ours["refused"])
        assert ours["problems"] == [], (op, ours["problems"])
        # vertices, edges, faces, shells, solids: the part's own
        assert tuple(ours["counts"]) == (6, 9, 5, 1, 1), (op, ours["counts"])
        assert abs(sum(ours["volumes"]) - a.mass) <= 1e-9 * a.mass, (op, ours["volumes"])
    difference = M._Boolean3d(a, a, "-")["ours"]
    assert difference["refused"] is None, difference["refused"]
    assert difference["volumes"] == [], difference["volumes"]


# a cylinder with a radial hole whose seam lies at its side: the seam ends on the hole's mouth, away from the cylinder's
# own seam, so the copy's cut along the mouth passes that vertex and no edge crosses a face there
def test_an_edges_end_on_the_other_solid_is_a_cut_point():
    hole = occ.Cylinder(occ.Axes(occ.Pnt(0, 0, 19), n=occ.X, h=occ.Y), r=1.5, h=10)
    a = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=4, h=25) - hole
    vertex = (math.sqrt(4.0**2 - 1.5**2), 1.5, 19.0)
    cuts = M._SsiCuts(a, a)
    assert cuts["refused"] is None, cuts["refused"]
    assert min(math.dist(vertex, j) for j in cuts["junctions"]) <= 1e-12, cuts["junctions"]
    for op in "+*g":
        ours = M._Boolean3d(a, a, op)["ours"]
        assert ours["refused"] is None, (op, ours["refused"])
        assert ours["problems"] == [], (op, ours["problems"])
        # vertices, edges, faces, shells, solids: the part's own
        assert tuple(ours["counts"]) == (6, 9, 5, 1, 1), (op, ours["counts"])
        assert abs(sum(ours["volumes"]) - a.mass) <= 1e-9 * a.mass, (op, ours["volumes"])
    difference = M._Boolean3d(a, a, "-")["ours"]
    assert difference["refused"] is None, difference["refused"]
    assert difference["volumes"] == [], difference["volumes"]


# a tube's end circle lying on a ball: a meridian through both poles (or along the seam), and a touching cone's circle
# through one pole and across the seam; drawn on the ball in pieces split there. The volumes by hand
def lying_on_a_ball():
    x, y, z = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
    tube = M._ExtrudedSolid(px.Circle((0, 0), 1).Face(), (0.0, 0.0, 0.0), x, y, 4.0)
    half = 2.0 * math.pi / 3.0
    yield "tube's end circle through the ball's poles", M._SphereSolid((0.0, 0.0, 0.0), z, x, 1.0), tube, (4.0 * math.pi + half, half, half)
    yield "tube's end circle along the ball's seam", M._SphereSolid((0.0, 0.0, 0.0), z, y, 1.0), tube, (4.0 * math.pi + half, half, half)
    c = math.sqrt(0.5)
    cone = M._ConeSolid((0.5, 0.0, 0.5), (c, 0.0, c), y, c, 0.0, c)
    by_cone, cap = math.pi * 0.5 * c / 3.0, math.pi * (1.0 - c) ** 2 * (2.0 + c) / 3.0
    ball = 4.0 * math.pi / 3.0
    yield "cone touching the ball through a pole and across the seam", M._SphereSolid((0.0, 0.0, 0.0), z, x, 1.0), cone, \
        (ball + by_cone - cap, cap, ball - cap)


@pytest.mark.parametrize("name,a,b,hand", list(lying_on_a_ball()), ids=[p[0] for p in lying_on_a_ball()])
def test_an_edge_lying_on_a_ball_through_its_poles_or_seam_is_drawn(name, a, b, hand):
    for op, expected in zip("+*-", hand):
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (name, op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (name, op, out["problems"])
        assert None not in out["volumes"], (name, op)
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * expected, (name, op, out["volumes"], expected)


def test_the_own_booleans_check_their_result_unless_configured_off():
    """px.config.check_on_3d_booleans is True by default: every own Boolean checks its result in full and refuses on its
    first problem; False skips the check"""
    assert px.config.check_on_3d_booleans is True
    px.config.check_on_3d_booleans = False
    try:
        assert px.config.check_on_3d_booleans is False
    finally:
        px.config.check_on_3d_booleans = True
    assert px.config.check_on_3d_booleans is True


# two equal discs extruded, the second turned and moved (the generator's crossing spec), crossing shallowly where the
# cut edges are short: each face's picture of a cut lies within the 1e-7 tube of the edge's curve, the volumes as OCC's
def shallow_crossing():
    disc = px.QuickSketch().Circle((-1.5840003721069333, 0.01), 0.27304617143127385).Face()
    length = 0.45245582201488216
    a = M._ExtrudedSolid(disc, (-0.15462579063252485, 0.32987882392633655, 1.5680780062267843),
                         (5.547795768964195e-225, -0.9978154970534271, 0.06606234812676921),
                         (-0.10389623210673832, 0.06570482810436946, 0.9924154616478917), length)
    b = M._ExtrudedSolid(disc, (0.5224856921017565, -0.20751023550605957, -1.4880936047009778),
                         (-0.942667476738075, 0.25666261049207556, -0.21331275788302892),
                         (0.1935030530929684, -0.10041581875110321, -0.9759473509304921), length)
    a, b = (M._SolidMoved(M._SolidTurned(s, (0.0, 0.0, 0.0), (4.663676991084768e-225, -0.8387996546283665, 0.05553438983089465),
                                         310.5865256295083), (4.910736897112315, -5e-324, -2.9798070616764445)) for s in (a, b))
    return a, b


def test_a_shallow_crossing_cuts_pictures_lie_on_their_edges():
    a, b = shallow_crossing()
    va, vb = (sum(M._SolidOut(s)["volumes"]) for s in (a, b))
    volumes = {}
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert told["refused"] is None, (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        volumes[op] = sum(out["volumes"])
        assert abs(volumes[op] - told["occ"]["volume"]) <= 1e-6 * max(va, vb), (op, volumes[op], told["occ"]["volume"])
    assert abs(volumes["+"] + volumes["*"] - (va + vb)) <= 1e-9 * (va + vb), volumes
    assert abs(volumes["-"] + volumes["*"] - va) <= 1e-9 * va, volumes


# the same pair: a cut ending at a fork (the cylinders touch there, their angle 0) takes the branch's exact tangent and
# curvature, so its end piece is fitted like any other: within the fit's target (a hundredth of 1e-7, the
# same target at a fork), with no spike (before, the first piece rose to 2e-9 over the last sixteenth)
def test_a_fork_ended_cuts_pictures_lie_on_their_edges_at_the_fork():
    a, b = shallow_crossing()
    for op in "+*-":
        s = M._OwnBoolean(a, b, op)
        out = M._SolidOut(s)
        forks = 0
        for e, edge in enumerate(out["shape"][1]):
            if len(set(edge[4])) != 2:
                continue
            course = M._PictureCourse(s, e, 256)
            ends = course["pictures"][0]["rows"][0][4], course["pictures"][0]["rows"][-1][4]
            if min(ends) >= 1e-6:
                continue
            forks += 1
            for p in course["pictures"]:
                off = [r[1] for r in p["rows"]]
                end = off[:17] if ends[0] < 1e-6 else off[-17:]
                rest = off[32:-32]
                assert max(end) <= 1e-9 and max(rest) <= 1e-9, (op, e, p["face"], max(end), max(rest))
        assert forks == 8, (op, forks)


# a boss standing on a plate, its circle tangent to the plate's front top edge: the plate's top face is pinched at the
# tangent point (its outline and the boss's footprint share that vertex). The circle's own start there or away from it.
# The volumes by hand
def tangent_boss():
    x, z = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    plate = M._ExtrudedSolid(px.Move((-50.0, -30.0)).Rectangle(100.0, 60.0).Face(), (0.0, 0.0, 0.0), z, x, 10.0)
    boss = M._ExtrudedSolid(px.Circle((0, 0), 8.0).Face(), (0.0, -22.0, 10.0), z, x, 15.0)
    hand = (60000.0 + math.pi * 64.0 * 15.0, 0.0, 60000.0)
    yield "the circle's start away from the tangent point", plate, boss, hand
    yield "the circle's start at the tangent point", plate, M._SolidTurned(boss, (0.0, -22.0, 0.0), z, -90.0), hand


@pytest.mark.parametrize("name,a,b,hand", list(tangent_boss()), ids=[p[0] for p in tangent_boss()])
def test_a_face_pinched_at_a_vertex_splits(name, a, b, hand):
    for op, expected in zip("+*-", hand):
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (name, op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (name, op, out["problems"])
        assert None not in out["volumes"], (name, op)
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * max(expected, 1.0), (name, op, out["volumes"], expected)


# Glue keeps a contact without an area: an edge or a vertex both solids share; where the contact ends inside a face, an
# edge inside it with free ends. The volumes by hand; the Booleans leave the contact out
def own_box(x0, y0, z0, x1, y1, z1):
    w, d = 0.5 * (x1 - x0), 0.5 * (y1 - y0)
    face = px.Wire([px.Line((-w, -d), (w, -d)), px.Line((w, -d), (w, d)), px.Line((w, d), (-w, d)), px.Line((-w, d), (-w, -d))]).Face()
    return M._SolidMoved(M._ExtrudedSolid(face, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), z1 - z0), (0.5 * (x0 + x1), 0.5 * (y0 + y1), z0))


# the generator's case 0 of "a cylinder on a plane": a cylinder lying on a box's top from inside the top over its edge,
# its seam along the line of contact; with the box's volume and the cylinder's
def seam_on_plate():
    w = d = 0.5158994415316158
    h, r, length, turn = 0.7655286328425457, 0.2, 0.8392280395390554, math.radians(0.01)
    plate = M._ExtrudedSolid(px.Move((0.0, 0.0)).Rectangle(w, d).Face(), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), h)
    axis = (math.cos(turn), math.sin(turn), 0.0)
    centre = (1.1285971662981111 * w, 0.5158994415316158 * d, h + r)
    base = tuple(c - length * (0.5 + 0.5 * 0.01) * a for c, a in zip(centre, axis))
    across = (axis[2], 0.0, -axis[0])
    norm = math.sqrt(sum(c * c for c in across))
    lying = M._ExtrudedSolid(px.Circle((0.0, 0.0), r).Face(), base, axis, tuple(c / norm for c in across), length)
    return plate, lying, w * d * h, math.pi * r * r * length


def touching():
    x, y, z = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
    pi = math.pi
    box = own_box(-2, -1.5, 0, 2, 1.5, 2)
    # (name, a, b, volumes per solid, shared (edges, vertices), inner (edges, vertices) over the faces)
    yield "box and cylinder along a line", box, M._ExtrudedSolid(px.Circle((0, 0), 1.0).Face(), (3.0, 0.0, 0.0), z, x, 2.0), \
        (24.0, 2 * pi), (1, 2), (0, 0)
    yield "a cylinder 6 long lying on a box 4 long", box, M._ExtrudedSolid(px.Circle((0, 0), 1.0).Face(), (-3.0, 0.0, 3.0), x, y, 6.0), \
        (24.0, 6 * pi), (1, 2), (1, 0)
    yield "ball on a plate", own_box(-2, -2, -1, 2, 2, 0), M._SphereSolid((0.0, 0.0, 1.0), x, y, 1.0), (16.0, 4 * pi / 3), (0, 1), (0, 2)
    tube = M._ExtrudedSolid((px.Circle((0, 0), 2.0).Face() - px.Circle((0, 0), 1.0).Face()).Face(), (-1.0, 0.0, 0.0), x, y, 5.0)
    yield "ball in a tube's bore", tube, M._SphereSolid((0.0, 0.0, 0.0), x, y, 1.0), (15 * pi, 4 * pi / 3), (2, 2), (0, 0)
    # contacts ending at a vertex resting on the other face: the cylinder's seam vertex inside the plate's top (the
    # contact a free-ended edge there); a ball inside a cylinder of its radius, its poles across the axis on the contact
    # circle (the cylinder less the ball two pieces, the ball touching the near end's disk at a point)
    plate, lying, box_volume, roll = seam_on_plate()
    yield "a cylinder whose seam vertex ends the contact", plate, lying, (box_volume, roll), (1, 2), (1, 0)
    yield "a ball whose poles lie on the contact", M._ExtrudedSolid(px.Circle((0, 0), 1.0).Face(), (-1.0, 0.0, 0.0), x, y, 5.0), \
        M._SphereSolid((0.0, 0.0, 0.0), z, x, 1.0), (pi / 3, 10 * pi / 3, 4 * pi / 3), (4, 4), (0, 2)


@pytest.mark.parametrize("name,a,b,volumes,shared,inner", list(touching()), ids=[p[0] for p in touching()])
def test_glue_keeps_line_and_point_contacts(name, a, b, volumes, shared, inner):
    told = M._SolidBoolean(a, b, "g")
    assert not told["refused"], (name, told["refused"])
    out = M._SolidOut(told["result"])
    assert out["problems"] == [], (name, out["problems"])
    assert len(out["volumes"]) == len(volumes) and all(abs(v - w) <= 1e-9 * max(w, 1.0) for v, w in zip(out["volumes"], volumes)), (name, out["volumes"])
    vertices, edges, _faces, shells, solids, _check = out["shape"]
    solidsOf = {}
    for k, links in enumerate(solids):
        for shell, _ in links:
            for face, _ in shells[shell]:
                solidsOf.setdefault(face, set()).add(k)
    byVertex = [set() for _ in vertices]
    sharedEdges = 0
    for start, end, _a, _b, faces, _along in edges:
        held = set().union(*(solidsOf.get(f, set()) for f in faces))
        sharedEdges += len(held) > 1
        byVertex[start] |= held
        byVertex[end] |= held
    for f, (_, at) in enumerate(out["inner"]):
        for v in at:
            byVertex[v] |= solidsOf.get(f, set())
    assert (sharedEdges, sum(len(s) > 1 for s in byVertex)) == shared, name
    assert (sum(len(e) for e, _ in out["inner"]), sum(len(v) for _, v in out["inner"])) == inner, name
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (name, op, told["refused"])
        result = M._SolidOut(told["result"])
        assert result["problems"] == [] and all(not e and not v for e, v in result["inner"]), (name, op)


# a ball inside a cylinder of its radius, its poles along the axis: the cylinder less the ball is two pieces meeting along
# the contact circle, which they share with each other and with the ball; the ball's pole rests on the cylinder's end
def test_glue_splits_a_solid_touching_itself_along_a_contact():
    pi = math.pi
    cylinder = M._ExtrudedSolid(px.Circle((0, 0), 1.0).Face(), (-1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 5.0)
    told = M._SolidBoolean(cylinder, M._SphereSolid((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 1.0), "g")
    assert not told["refused"], told["refused"]
    out = M._SolidOut(told["result"])
    assert out["problems"] == [], out["problems"]
    expected = sorted([pi / 3, 10 * pi / 3, 4 * pi / 3])
    assert all(abs(v - w) <= 1e-9 for v, w in zip(sorted(out["volumes"]), expected)) and len(out["volumes"]) == 3, out["volumes"]
    assert sum(len(v) for _, v in out["inner"]) == 1, out["inner"]


# a ball's pole resting on a disk: the disk gets an inner vertex there, the ball's pole
def test_glue_puts_a_resting_vertex_inside_the_face():
    pi = math.pi
    disk = M._ExtrudedSolid(px.Circle((0, 0), 2.0).Face(), (0.0, 0.0, -1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 1.0)
    told = M._SolidBoolean(disk, M._SphereSolid((0.0, 0.0, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 1.0), "g")
    assert not told["refused"], told["refused"]
    out = M._SolidOut(told["result"])
    assert out["problems"] == [], out["problems"]
    assert all(abs(v - w) <= 1e-9 for v, w in zip(out["volumes"], (4 * pi, 4 * pi / 3))), out["volumes"]
    inner = [v for _, at in out["inner"] for v in at]
    assert len(inner) == 1 and all(abs(c) <= 1e-12 for c in out["shape"][0][inner[0]]), inner


# an operation that does not take inner edges yet raises naming them
def test_a_fillet_of_a_glued_result_with_an_inner_edge_raises():
    box = own_box(-2, -1.5, 0, 2, 1.5, 2)
    lying = M._ExtrudedSolid(px.Circle((0, 0), 1.0).Face(), (-3.0, 0.0, 3.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 6.0)
    glued = M._SolidBoolean(box, lying, "g")["result"]
    with pytest.raises(ValueError, match=r"Fillet: face \d+ holds 1 edges and 0 vertices inside it"):
        M._SolidFillet(glued, [0], 0.1)


# a box whose vertical edge lies on a cylinder's side, both of the edge's faces going into the cylinder: a contact line
# that bounds nothing, left out of the cuts. The cylinder r 5 within the box's x from -3 to 4 and y from -4: the area by
# hand, F the integral of sqrt(25 - x^2)
def test_a_box_whose_edge_lies_on_a_cylinder_with_both_its_faces_going_in():
    def F(x):
        return (x * math.sqrt(25 - x * x) + 25 * math.asin(x / 5)) / 2
    common = 4 * (F(4) - F(-3) + 24 + F(4) - F(3))
    cylinder, box = occ.Cylinder(occ.Pnt(0, 0, 0), occ.Z, r=5.0, h=10.0), occ.Box(occ.Pnt(-3, -4, 2), occ.Pnt(4, 15, 6))
    for op, expected in zip("+*-", (250 * math.pi + 532 - common, common, 250 * math.pi - common)):
        ours = M._Boolean3d(cylinder, box, op)["ours"]
        assert ours["refused"] is None, (op, ours["refused"])
        assert ours["problems"] == [], (op, ours["problems"])
        assert abs(sum(ours["volumes"]) - expected) <= 1e-9 * expected, (op, ours["volumes"], expected)


# the docs' swashplate's top plate and a ball resting on it at a corner of its top face, turned 30 degrees about x and
# moved: the plane passes the ball's centre at its radius only within the file's tube, a point contact; each operand
# is its solids' union, a copy's Booleans the two solids again
def test_a_ball_resting_on_a_turned_plate_and_its_copy():
    import pathlib

    from planex import px3
    part = px3.FromBrep(pathlib.Path(__file__).parent / "data" / "docs_parts" / "swashplate_plate_and_ball.brep")
    plate, ball = (s.mass for s in part.solids)
    assert ball == pytest.approx(4.0 / 3.0 * math.pi * 20.0 ** 3, rel=1e-12)
    cut = M._SsiCutContacts(part.solids[0].ToOCCShape(), part.solids[1].ToOCCShape())
    assert cut["refused"] is None and len(cut["junctions"]) == 1, cut
    sa, sb = M._SolidOf(part), M._SolidOf(part.Translated((0, 0, 0)))
    for op, expected in zip("+*-", ([plate, ball], [plate, ball], [])):
        result = M._OwnBoolean(sa, sb, op)
        assert not isinstance(result, str), (op, result)
        out = M._SolidOut(result)
        assert out["problems"] == [], (op, out["problems"])
        volumes = [v for v in out["volumes"] if v > 1e-9 * plate]
        assert sorted(volumes) == pytest.approx(sorted(expected), rel=1e-12), (op, out["volumes"], expected)


# the docs' swashplate's top plate against its copy moved 22.8 along x with two balls resting on it: the moved ball 6's
# pole lies on the moved plate's edge (one edge after the copy's own union with ball 5) and inside the plate's top
# face; a point contact of the ball with the plate, no point shared, so that edge stays one edge on both sides
def test_a_ball_touching_a_plate_edge_at_its_pole_and_a_moved_copy(tmp_path):
    import pathlib

    from planex import px3
    part = px3.FromBrep(pathlib.Path(__file__).parent / "data" / "docs_parts" / "swashplate_plate_and_two_balls.brep")
    part.solids[0].ToOCCShape().WriteBrep(str(tmp_path / "plate.brep"))
    plate = px3.FromBrep(tmp_path / "plate.brep")
    ball = 4.0 / 3.0 * math.pi * 20.0 ** 3
    assert [s.mass for s in part.solids[1:]] == pytest.approx([ball, ball], rel=1e-12)
    sa = M._SolidOf(plate)
    overlap = M._OwnBoolean(sa, M._SolidOf(plate.Translated((22.8, 0, 0))), "*")
    assert not isinstance(overlap, str), overlap
    common = sum(M._SolidOut(overlap)["volumes"])
    va = plate.mass
    expected = {"+": 2.0 * va + 2.0 * ball - common, "*": common, "-": va - common}
    sb = M._SolidOf(part.Translated((22.8, 0, 0)))
    for op in "+*-":
        result = M._OwnBoolean(sa, sb, op)
        assert not isinstance(result, str), (op, result)
        out = M._SolidOut(result)
        assert out["problems"] == [], (op, out["problems"])
        assert sum(out["volumes"]) == pytest.approx(expected[op], rel=1e-11), (op, out["volumes"], expected[op])
        assert (sum(v == pytest.approx(ball, rel=1e-12) for v in out["volumes"]) == 2) == (op == "+"), (op, out["volumes"])


# the docs' valve cover gasket (straight tubes and quarter tori joined tangentially) and its copy: each torus touches the
# copy's neighbouring tubes along their joint circle, a contact left out of the cuts
def test_the_gasket_and_its_copy():
    import pathlib

    from planex import px3
    part = px3.FromBrep(pathlib.Path(__file__).parent / "data" / "docs_parts" / "valve_cover_gasket.brep")
    sa, sb = M._SolidOf(part), M._SolidOf(part.Translated((0, 0, 0)))
    for op, expected in zip("+*-", (part.mass, part.mass, 0.0)):
        result = M._OwnBoolean(sa, sb, op)
        assert not isinstance(result, str), (op, result)
        out = M._SolidOut(result)
        assert out["problems"] == [], (op, out["problems"])
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * part.mass, (op, out["volumes"], expected)


# the docs' coupling hub and its copy: the plane x = 14 against the copy's fillet torus (major 28, minor 4) tangent along
# their shared circle edge, the contact on both faces' borders; the search's prism chains follow it over the window
def test_the_coupling_hub_and_its_copy():
    import pathlib

    from planex import px3
    part = px3.FromBrep(pathlib.Path(__file__).parent / "data" / "docs_parts" / "coupling_hub.brep")
    sa, sb = M._SolidOf(part), M._SolidOf(part.Translated((0, 0, 0)))
    for op, expected in zip("+*-", (part.mass, part.mass, 0.0)):
        result = M._OwnBoolean(sa, sb, op)
        assert not isinstance(result, str), (op, result)
        out = M._SolidOut(result)
        assert out["problems"] == [], (op, out["problems"])
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * part.mass, (op, out["volumes"], expected)


# the docs' wheel and its copy moved along x: the copy's fillet tori touch the wheel's side planes along their border
# circles, partly inside the plane faces, partly beyond them; the two fillet tori cut in two branches crossing at forks
def test_the_wheel_and_its_moved_copy():
    moved_copy_booleans("docs_parts", "wheel.brep")


# a quarter torus (3, 1) about z and a tube r 1 along -y from its end disc in y = 0: the tube's side touches the torus
# along the disc's circle, a contact; Glue keeps the circle as the two solids' shared edge. The volumes by hand
def test_a_tube_touching_a_torus_along_a_circle():
    torus = M._RevolvedSolid(px.Circle((3.0, 0.0), 1.0).Face(), (0.0, 0.0, 0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0), (0.0, 1.0), 90.0)
    tube = M._ExtrudedSolid(px.Circle((0.0, 0.0), 1.0).Face(), (3.0, 0.0, 0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0), 4.0)
    ring, rod = 1.5 * math.pi ** 2, 4 * math.pi
    for op, expected in zip("+*-g", ([ring + rod], [], [ring], [ring, rod])):
        told = M._SolidBoolean(torus, tube, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        assert sorted(out["volumes"]) == pytest.approx(sorted(expected), rel=1e-12), (op, out["volumes"], expected)
    glued = M._SolidOut(M._SolidBoolean(torus, tube, "g")["result"])
    circle = [k for k, c in enumerate(glued["shape"][0]) if abs(c[1]) <= 1e-12 and abs((c[0] - 3) ** 2 + c[2] ** 2 - 1) <= 1e-12]
    assert circle, glued["shape"][0]


# a cylinder lying on a box's top, its seam along the line of contact (the generator's case 0 of "a cylinder on a
# plane"): the seam lies on the top's plane but no face of it crosses the plane, a contact the Booleans leave out (two
# solids sharing nothing). The volumes by hand
def test_a_cylinder_whose_seam_is_its_line_of_contact_with_a_plane():
    plate, lying, box, roll = seam_on_plate()
    for op, expected in zip("+*-", (box + roll, 0.0, box)):
        told = M._SolidBoolean(plate, lying, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * max(expected, 1.0), (op, out["volumes"], expected)


# a torus lying on a plate: the box search runs out of its budget along the contact circle, which the prism-layer mesh
# about the traced circle closes; at R 28 r 4 on a plate of half-width 50 (a coupling hub's fillet) the sample lines'
# first spacing at the fold was wider than the fold piece's two last nodes. The volumes by hand
@pytest.mark.parametrize("big, small, half", [(3.0, 1.0, 5.0), (28.0, 4.0, 50.0)])
def test_a_torus_lying_on_a_plate(big, small, half):
    torus = M._RevolvedSolid(px.Circle((big, 0.0), small).Face(), (0.0, 0.0, 0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0), (0.0, 1.0), 360.0)
    plate = own_box(-half, -half, -small - 1.0, half, half, -small)
    ring = 2 * math.pi ** 2 * big * small ** 2
    for op, expected in zip("+*-", (4 * half * half + ring, 0.0, ring)):
        told = M._SolidBoolean(torus, plate, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * max(expected, 1.0), (op, out["volumes"], expected)


# a torus R 3 r 1 touching a plate (as it lies, turned about its axis, both tilted), a pin, a bore or a groove along a
# circle its seam circle crosses (on the plate where the lines fold) or a seam line grazes: Glue keeps the circle, split
# there, as edges both solids share. The volumes by hand
def torus_contacts():
    pi, x, z = math.pi, (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    ring = 6 * pi ** 2

    def torus(big=3.0, small=1.0, h=0.0):
        return M._SolidMoved(M._RevolvedSolid(px.Circle((big, 0.0), small).Face(), (0.0, 0.0, 0.0), (0.0, -1.0, 0.0), x, (0.0, 0.0), (0.0, 1.0), 360.0),
                             (0.0, 0.0, h))

    def minus(a, b):
        return M._SolidBoolean(a, b, "-")["result"]

    plate = own_box(-5, -5, -2, 5, 5, -1)
    yield "on a plate", torus(), plate, (ring, 100.0)
    yield "on a plate, turned about z", M._SolidTurned(torus(), (0.0, 0.0, 0.0), z, 30.0), plate, (ring, 100.0)
    yield "on a tilted plate", *(M._SolidTurned(s, (0.0, 0.0, 0.0), x, 20.0) for s in (torus(), plate)), (ring, 100.0)
    yield "round a pin", torus(), M._CylinderSolid((0.0, 0.0, -3.0), z, x, 2.0, 6.0), (ring, 24 * pi)
    yield "in a bore", torus(), minus(own_box(-6, -6, -2, 6, 6, 2), M._CylinderSolid((0.0, 0.0, -3.0), z, x, 4.0, 6.0)), (ring, 576 - 64 * pi)
    theta = 2 * math.acos(0.5 / 1.5)
    yield "in a groove", torus(), minus(own_box(-5, -5, -2, 5, 5, 0), torus(3.0, 1.5, 0.5)), (ring, 200 - 6 * pi * 1.125 * (theta - math.sin(theta)))


@pytest.mark.parametrize("name,a,b,volumes", list(torus_contacts()), ids=[p[0] for p in torus_contacts()])
def test_glue_keeps_a_torus_contact_circle(name, a, b, volumes):
    told = M._SolidBoolean(a, b, "g")
    assert not told["refused"], (name, told["refused"])
    out = M._SolidOut(told["result"])
    assert out["problems"] == [], (name, out["problems"])
    assert len(out["volumes"]) == 2 and all(abs(v - w) <= 1e-9 * w for v, w in zip(out["volumes"], volumes)), (name, out["volumes"])
    _vertices, edges, _faces, shells, solids, _check = out["shape"]
    solidsOf = {}
    for k, links in enumerate(solids):
        for shell, _ in links:
            for face, _ in shells[shell]:
                solidsOf.setdefault(face, set()).add(k)
    assert sum(len(set().union(*(solidsOf.get(f, set()) for f in e[4]))) > 1 for e in edges) == 2, name
    assert all(not e and not v for e, v in out["inner"]), name


# a torus R 3 r 1 resting on a cylinder r 3 across its axis: two point contacts, (3, 0, -1) on the torus's seam circle
# (that edge's vertex, inside the cylinder's face) and (-3, 0, -1) inside both faces; each point one vertex
def test_glue_keeps_a_torus_point_contact_on_its_seam_once():
    pi = math.pi
    torus = M._RevolvedSolid(px.Circle((3.0, 0.0), 1.0).Face(), (0.0, 0.0, 0.0), (0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0), (0.0, 1.0), 360.0)
    cylinder = M._CylinderSolid((-5.0, 0.0, -4.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 3.0, 10.0)
    told = M._SolidBoolean(torus, cylinder, "g")
    assert not told["refused"], told["refused"]
    out = M._SolidOut(told["result"])
    assert out["problems"] == [], out["problems"]
    assert all(abs(v - w) <= 1e-9 * w for v, w in zip(out["volumes"], (6 * pi ** 2, 90 * pi))) and len(out["volumes"]) == 2, out["volumes"]
    vertices = out["shape"][0]
    at = [tuple(round(c, 9) + 0.0 for c in p) for p in vertices]
    assert len(set(at)) == len(at), at
    inner = sorted(at[v] for _, vs in out["inner"] for v in vs)
    assert inner == [(-3.0, 0.0, -1.0), (-3.0, 0.0, -1.0), (3.0, 0.0, -1.0)], inner


# the generator's case 0 of the cone fit refusals: a star revolved twice (two profiles of one family), the second turned
# 60 degrees about z: its wide cones (half angle 78 degrees) meet each other's far nappe, which the cones' equations and
# lines hold too; a cut there lies on no face. The volumes add up and match OCC's
def test_wide_cones_crossing_each_others_far_nappe():
    import pathlib
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).parent / "fuzz"))
    import fuzzlib

    def revolved(tip, origin, base):
        shape = fuzzlib.build(("star", (1.4065989672927817, 0.01, tip, (0.9503791553325232, 0.99999, 0.6847602031590962, 0.7727208873135831,
                                                                       0.6318530031030309, 0.738613064119028),
                                        (0.3949045036332959, 0.3333333333333333, 0.7010453748643017, 0.5154010427224548, 0.6192013111689993,
                                         0.9517424691467906), 1.1), 0.3080309670204417))
        face = shape if isinstance(shape, px.Face) else max(shape.faces, key=lambda f: f.mass)
        return M._RevolvedSolid(face, origin, (-0.9426864719916497, -9.426958989506391e-06, -0.3336798097504092),
                                (-0.1019198415556689, -0.9522025353345186, 0.28796297956470507), base, (0.9996573249755573, 0.026176948307873153), 360.0)

    def placed(s):
        return M._SolidMoved(M._SolidTurned(s, (0.0, 0.0, 0.0), (-0.8405665258628789, 0.8699346133437267, 0.0), 60.0), (0.0, 0.0, 0.41110302719700265))

    a = placed(revolved(0.7727208873135831, (0.043231683550079114, 1.3711360677498172, 0.843355254693139), (0.03804053566540507, -1.4527094478953724)))
    b = placed(revolved(0.19249220677692366, (0.004106674886238393, 1.487120707313092, 0.9538849359139039), (0.04194033505955795, -1.601636778325545)))
    va, vb = 17.899326866945064, 19.10173516530559
    volumes = {}
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        volumes[op] = sum(out["volumes"])
        assert abs(volumes[op] - told["occ"]["volume"]) <= 1e-6 * (va + vb), (op, volumes[op], told["occ"]["volume"])
    assert abs(volumes["+"] + volumes["*"] - (va + vb)) <= 1e-9 * (va + vb), volumes
    assert abs(volumes["-"] + volumes["*"] - va) <= 1e-9 * va, volumes


# the generator's case 25 of the cone fit refusals: a holey profile revolved 240 degrees about an axis nearly in its plane
# (a cone of half angle 89.9994 degrees, its nappes 3.6e-5 apart) against a rounded profile extruded: the extrusion's
# rulings pierce the nearly flat cone, the double cone's equation placed those points only to 3e-10, the cut lost its two
# junctions on the narrow cylinder strip and was traced from fold to fold. The volumes add up and match OCC's
def test_rulings_piercing_a_nearly_flat_cone():
    import pathlib
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).parent / "fuzz"))
    import fuzzlib

    def profile(spec):
        shape = fuzzlib.build(spec)
        return shape if isinstance(shape, px.Face) else max(shape.faces, key=lambda f: f.mass)

    def placed(s):
        return M._SolidMoved(M._SolidTurned(s, (0.0, 0.0, 0.0), (0.6947561004899119, 8.978574579148499e-263, -0.8615941706735555), 24.6418885417455),
                             (3.6082763266556697, -1.4540652828868512, -5.0))

    holey = profile(("holey", (0.01, -0.2861603164216979, 1e-05, (0.6889247590548871, 0.7808585559947223, 0.3773863188807387),
                               (0.6835019440728456, 0.750756356809736, 0.577642927216043), 1.2823525488599583), 0.5884943081060042))
    rounded = profile(("rounded", (0.20157096767908067, 0.01, 0.3355613161875235, (0.655906991531217, 0.5991737734725157, 0.8838564634528807, 0.8629708795196156),
                                   (0.90614245293771, 0.7303090425942023, 0.4592901204125163, 0.2128936876918086), 0.6646399304404738), 0.46733318783295424))
    a = placed(M._RevolvedSolid(holey, (1.0104756118703286, 0.009999664764091786, 1.2694947749904621), (-3.3176051383668825e-07, -0.999999999999945, 3.2246645762175074e-19),
                                (0.0015211437239381488, -5.046554237956676e-10, -0.9999988430602164), (1.3818450452303657, -0.7978086088421025),
                                (0.5000000000000001, 0.8660254037844386), 239.97248490975352))
    b = placed(M._ExtrudedSolid(rounded, (0.6388359689997706, -0.2614926354964564, 0.924127091397064), (-5.1477844587561985e-33, 0.09654836636518306, -0.9953282940579025),
                                (-0.4250652950057477, 0.9009340358701391, 0.08739197899360927), 1.9))
    va, vb = 12.805840386738199, 1.6561095200910163
    volumes = {}
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        volumes[op] = sum(out["volumes"])
        assert abs(volumes[op] - told["occ"]["volume"]) <= 1e-6 * (va + vb), (op, volumes[op], told["occ"]["volume"])
    assert abs(volumes["+"] + volumes["*"] - (va + vb)) <= 1e-9 * (va + vb), volumes
    assert abs(volumes["-"] + volumes["*"] - va) <= 1e-9 * va, volumes


# a revolved star's cone against the plane side of the same profile extruded (the generator's revolved against extruded):
# their cut a circle, a junction where the plane's lines touch it, its u a rounding short of the fold's (the span from it
# did not resolve: "the cut of two faces is not clean")
def test_a_seed_at_a_fold_of_a_plane_s_cut_with_a_cone():
    import pathlib
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).parent / "fuzz"))
    import fuzzlib

    def profile(spec):
        shape = fuzzlib.build(spec)
        return shape if isinstance(shape, px.Face) else max(shape.faces, key=lambda f: f.mass)

    def placed(s):
        return M._SolidMoved(M._SolidTurned(s, (0.0, 0.0, 0.0), (0.01, -0.9862584554579921, 0.03571472833509648), 295.77619564957536),
                             (1.772136591187134e-215, -4.250656791526823, 0.01))

    outline = (4.1838844682337195e-297, -1.1184967437034554, 1.0170987916355252,
               (0.3333333333333333, 0.30160603845743716, 0.5649505478660513, 0.8362072310159732, 0.5535069202715861, 0.9715597140715331, 0.5),
               (0.4077074685827548, 0.3698200954580092, 0.32074987263891797, 0.3698200954580092, 0.8632779675133782, 0.5, 0.4968101482015712), 1.70785942369847)
    n = (-0.6430127475894509, -0.30706216459088953, 0.7016034731343785)
    x = (0.00013366699540814366, -0.9161492569700332, -0.4008372750710573)
    a = placed(M._RevolvedSolid(profile(("star", outline, 0.3395670349899902)), (0.7566902845570552, 1.8434481576729895, 1.6948540801521428), n, x,
                                (1.6013796139495735, 0.31536319655120004), (-0.1932210534237949, 0.9811552499547658), 360.0))
    b = placed(M._ExtrudedSolid(profile(("holey", outline, 0.31057849867524373)), (1.6000835765945705, -0.07557651297074841, 0.12688455331659057), n, x,
                                2.8213461230672263))
    va, vb = 32.051027690234385, 22.42555117086982
    volumes = {}
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        volumes[op] = sum(out["volumes"])
        assert abs(volumes[op] - told["occ"]["volume"]) <= 1e-6 * (va + vb), (op, volumes[op], told["occ"]["volume"])
    assert abs(volumes["+"] + volumes["*"] - (va + vb)) <= 1e-9 * (va + vb), volumes
    assert abs(volumes["-"] + volumes["*"] - va) <= 1e-9 * va, volumes


# a rounded profile revolved about an axis in its plane and extruded across it in one frame (the generator's revolved
# against extruded): the cylinder's rulings and the plane's lines run across the torus's axis, along each the torus's
# quartic even about the plane through its centre across them (the cut crossed it along the lines: "the cut of two faces
# is not clean"); the cylinder's circles and the plane's lines along the axis seen in it cross the cut
def test_a_torus_against_the_sides_of_a_profile_extruded_across_its_axis():
    import pathlib
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).parent / "fuzz"))
    import fuzzlib

    def profile(spec):
        shape = fuzzlib.build(spec)
        return shape if isinstance(shape, px.Face) else max(shape.faces, key=lambda f: f.mass)

    def placed(s):
        return M._SolidMoved(M._SolidTurned(s, (0.0, 0.0, 0.0), (0.7537129602091839, 0.58365699768299, -0.2061585290397694), 173.9375531607499),
                             (-1.8711780575011612, -2.2894933033923133, 4.631262903383288))

    def rounded(widths):
        return profile(("rounded", (0.3181934410139484, 1.3099854046297912, 2.166253601227473, widths,
                                    (0.2633356691831738, 0.32154117064542836, 0.22027691370672572), 1.043962014386055), 0.576478396708443))

    n = (-0.33060412711423437, -0.9437695222537307, -0.0)
    x = (-0.9129320298455074, 0.31980169917010376, 0.2535389163226744)
    a = placed(M._RevolvedSolid(rounded((0.3, 0.32154117064542836, 0.3)), (0.7040085457784462, -0.06842722913627007, -0.5950994365962546), n, x,
                                (1.3324964063011929e-45, -0.21307948448717495), (1.0, 6.253518068659466e-45), 360.0))
    b = placed(M._ExtrudedSolid(rounded((0.3873730367386247, 0.3333333333333333, 0.4359053131781334)), (1.5588309787537038, 1.0617992921455783, 0.9360179601310672),
                                n, x, 2.6985623366402347))
    va, vb = 8.785105584043688, 2.9808207868978815
    volumes = {}
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        volumes[op] = sum(out["volumes"])
        assert abs(volumes[op] - told["occ"]["volume"]) <= 1e-6 * (va + vb), (op, volumes[op], told["occ"]["volume"])
    assert abs(volumes["+"] + volumes["*"] - (va + vb)) <= 1e-9 * (va + vb), volumes
    assert abs(volumes["-"] + volumes["*"] - va) <= 1e-9 * va, volumes


# the generator's case 1117 of revolved against extruded: a triangle with a hole tangent to one side revolved, a cone and
# a thin torus (tube 0.0498) tangent along a circle; the extrusion's plane cuts both, the two cuts tangent where they meet
# that circle. Each cut's end there was solved anew from the shared point, Newton stepping by the quartic's rounding and
# the thin tube turning the normal by it (the ends' directions 6.8e-14 apart, read as two directions). The profile's touch
# vertex is one vertex of the revolve, the cone's and the torus's circle edges through it
def test_a_plane_s_cuts_of_a_cone_and_a_thin_torus_tangent_to_it():
    import pathlib
    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).parent / "fuzz"))
    import fuzzlib

    def profile(spec):
        shape = fuzzlib.build(spec)
        return shape if isinstance(shape, px.Face) else max(shape.faces, key=lambda f: f.mass)

    def placed(s):
        return M._SolidMoved(M._SolidTurned(s, (0.0, 0.0, 0.0), (-1.196373837541511e-303, 0.01, 0.5976244849415919), 121.74674096475724),
                             (3.2325614548146826e-307, 4.687213803430694, 2.7851683783353254))

    triangle = profile(("holey", (-1.4755583193619284, -1.1291692535144564, 0.01, (0.44118886231244325, 0.8681634723272524, 0.3184022763727864),
                                  (0.2210865060538085, 0.2379804433643809, 0.7225705477717592), 0.8292049671487548), 0.1631274562238093))
    outline = profile(("holey", (0.01, 6.103515625e-05, 6.278210753964403, (0.3333333333333333, 0.32261263072057317, 0.882203575105251, 0.6217750220029743, 1.0),
                                 (0.6484506895876179, 0.8796026235443524, 0.33305639183809765, 0.3333333333333333, 0.6876152367207882), 1.5006299843852533), 0.5))
    a = placed(M._RevolvedSolid(triangle, (-0.9812351672285171, 1.9949469799415724, -2.3947433845903827), (0.5614812334665109, -0.5305836903213713, -0.6349958834747519),
                                (-0.8181451441496438, -0.2409575046247816, -0.5220900344474668), (1.0526388978506203e-18, -2.851391870416082),
                                (1.0, 3.691666897040766e-19), 360.0))
    b = placed(M._ExtrudedSolid(outline, (0.07497071606723561, 0.5021981864624602, -0.9166133391881052), (-0.3546027731660192, -0.34583275746967, 0.8687097197130312),
                                (1.631912598652754e-07, -0.9290843908643446, -0.3698678069962337), 2.8505069388609603))
    va, vb = 9.565613826333161, 15.04435603401874
    edges = M._SolidOut(a)["shape"][1]
    assert sorted(sum(e[0] == e[1] == v for e in edges) for v in {e[0] for e in edges}) == [1, 1, 1, 1, 2]
    volumes = {}
    for op in "+*-":
        told = M._SolidBoolean(a, b, op)
        assert not told["refused"], (op, told["refused"])
        out = M._SolidOut(told["result"])
        assert out["problems"] == [], (op, out["problems"])
        volumes[op] = sum(out["volumes"])
        assert abs(volumes[op] - told["occ"]["volume"]) <= 1e-6 * (va + vb), (op, volumes[op], told["occ"]["volume"])
    assert abs(volumes["+"] + volumes["*"] - (va + vb)) <= 1e-9 * (va + vb), volumes
    assert abs(volumes["-"] + volumes["*"] - va) <= 1e-9 * va, volumes


# the docs' link part below z = 12 (cut by OCC, written as BRep): the file stores the vertex
# where the arm's side plane leaves the boss tangentially 8.5e-12 inside the boss cylinder, so the arm's edges dip into
# the cylinder and cross it again 2e-5 on. Within the 1e-7 the file stored them with they touch it at the
# vertex: the part with itself is the part
def test_stored_data_grazing_within_its_tolerance_touches():
    import pathlib

    from planex import px3
    part = px3.FromBrep(pathlib.Path(__file__).parent / "data" / "stored_tolerance" / "link_boss_tangent_arm.brep")
    s = M._SolidOf(part)
    for op, expected in zip("+*-", (part.mass, part.mass, 0.0)):
        result = M._OwnBoolean(s, s, op)
        assert not isinstance(result, str), (op, result)
        out = M._SolidOut(result)
        assert out["problems"] == [], (op, out["problems"])
        assert abs(sum(out["volumes"]) - expected) <= 1e-9 * part.mass, (op, out["volumes"], expected)


# the same piece of the docs' link moved along x by 3 % of its size: the two bottoms on one plane merge into one face, the
# moved one's pictures placed by a motion found from points, off the other's ends beyond the snap; each end takes its
# vertex's picture, so the merged face's loops close
def test_merged_plane_of_a_moved_copy_closes_its_loops():
    moved_copy_booleans("stored_tolerance", "link_boss_tangent_arm.brep")


# the docs' clevis pin and its copy moved along its cross hole: the copy's hole end lies in the pin's hole face and its
# hole is flush with it, so the carried outline is the cut there, not traced a second time as the hole's cut with the shank
def test_hole_end_lying_in_a_flush_hole_is_cut_once():
    moved_copy_booleans("docs_parts", "clevis_pin.brep")


# a file's part and its copy moved along x by 3 % of its size, each Boolean closed and the volumes adding up
def moved_copy_booleans(folder, name):
    import pathlib

    from planex import px3
    part = px3.FromBrep(pathlib.Path(__file__).parent / "data" / folder / name)
    (x0, y0, z0), (x1, y1, z1) = part.bounding_box
    moved = part.Translated((0.03 * max(x1 - x0, y1 - y0, z1 - z0), 0, 0))
    sa, sb = M._SolidOf(part), M._SolidOf(moved)
    volume = {}
    for op in "+*-":
        result = M._OwnBoolean(sa, sb, op)
        assert not isinstance(result, str), (op, result)
        out = M._SolidOut(result)
        assert out["problems"] == [], (op, out["problems"])
        volume[op] = sum(out["volumes"])
    assert abs(volume["+"] + volume["*"] - 2 * part.mass) <= 1e-9 * part.mass, volume
    assert abs(volume["*"] + volume["-"] - part.mass) <= 1e-9 * part.mass, volume


# a lofted sheet cut by a cylinder along y whose cut ends where the sheet's two borders pierce the cylinder, twice each:
# the trim builds, the piece kept and the piece removed are the sheet's two parts (their areas add up to the sheet's),
# the Boolean checks its own result (it raises otherwise)
@pytest.mark.parametrize("x, z, r", [(15.0, 0.0, 6.0), (15.0, 1.5, 3.0)])
def test_a_sheet_cut_by_a_cylinder_across_its_border(x, z, r):
    from planex._partbody import _OwnPart

    def sheet():
        part = _OwnPart(id="Sheet")
        for k, station in enumerate((0, 30)):
            part.Spline([(station, 0, 0), (station, 20, 3 + station / 10), (station, 40, 0)], id=f"S{k}")
        return part.MultiSections(["S0", "S1"], solid=False)

    def cylinder():
        tool = _OwnPart(id="Cylinder")
        tool.Pad(tool.QuickSketch(px.Plane(px.XZ)).Move((x, z)).Circle(r), 200, length2=200)
        return tool

    whole = sum(f.mass for f in sheet().faces)
    kept, removed = sheet(), sheet()
    kept.Trim(cylinder(), remove_closest_to=(x, 20, z))
    removed.Trim(cylinder(), keep_closest_to=(x, 20, z))
    assert abs(sum(f.mass for f in kept.faces) + sum(f.mass for f in removed.faces) - whole) <= 1e-9 * whole
    assert len(kept.faces) == 2 and len(removed.faces) == 1
