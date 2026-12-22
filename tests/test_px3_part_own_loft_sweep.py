import math

import pytest

from planex import px3, _planex as px
from planex._partbody import _OwnPart

OWN = px._px3own


def _frame():
    part = _OwnPart(id="Car")
    part.Spline([(0, 0, 0), (0, 50, -10)], id="X1").Spline([(100, 0, 5), (100, 50, -5)], id="X2")
    part.Spline(["X1.p0", (50, 0, 8), "X2.p0"], id="G1").Spline(["X1.p1", (50, 50, 0), "X2.p1"], id="G2")
    return part


def test_multisections_of_part_curves_one_surface():
    part = _frame()
    part.MultiSections(["X1", "X2"], solid=False, guides=["G1", "G2"])
    assert len(part.faces) == 1
    assert len(part.edges) == 4
    for guide in ("G1", "G2"):
        poles = OWN._CurvePoles(part._curves.items[guide].edges[0])[0]
        borders = [OWN._CurvePoles(e) for e in part.edges]
        assert any(b is not None and b[0][1:-1] == poles[1:-1] for b in borders)


def test_multisections_grid_shares_the_inner_guide():
    part = _OwnPart(id="G")
    for k, x in enumerate((0, 50, 100), 1):
        part.Spline([(x, 0, 0), (x, 25, 6 - k), (x, 50, 0)], id=f"X{k}")
    for k, (g, y) in enumerate((("A", 0), ("B", 25), ("C", 50))):
        part.Spline([f"X1.p{k}", (25, y, 3), f"X2.p{k}", (75, y, 3), f"X3.p{k}"], id=g)
    part.MultiSections(["X1", "X2", "X3"], solid=False, guides=["A", "B", "C"])
    assert len(part.faces) == 2
    assert sum(1 for e in part.edges if len(e.faces) == 2) >= 1


def test_sweep_along_a_part_line_is_a_cylinder():
    part = _OwnPart(id="L")
    part.Line((0, 0, 0), (0, 0, 40), id="P")
    sk = part.Sketch(px.XY)
    sk.Circle((0, 0), 3)
    part.Sweep(sk, "P")
    assert part.Measure()["volume"] == pytest.approx(9 * math.pi * 40, rel=1e-12)


def test_swept_cut_along_a_part_line():
    box = _OwnPart(id="B")
    sk = box.Sketch(px.XY)
    sk.Rectangle((-10, -10), (10, 10))
    box.Pad(sk, 40)
    box.Line((0, 0, -5), (0, 0, 45), id="Q")
    hole = box.Sketch(px.XY)
    hole.Circle((0, 0), 3)
    volume = box.Measure()["volume"]
    box.SweptCut(hole, "Q")
    assert box.Measure()["volume"] == pytest.approx(volume - 9 * math.pi * 40, rel=1e-12)


def test_refusals_keep_the_hooks_messages():
    part = _frame()
    with pytest.raises(ValueError, match="a start is for a closed curve"):
        part.MultiSections(["X1", "X2"], solid=False, guides=["G1", "G2"], starts=[(0, 0, 0), (100, 0, 5)])
    sk = part.Sketch(px.YZ)
    sk.Circle((0, 0), 3)
    with pytest.raises(ValueError, match="2 guides; the sweep keeps one guide"):
        part.Sweep(sk, "G1", guides=["G1", "G2"])


@pytest.mark.parametrize("points", [[(0, 0, 0), (30, 0, 10), (60, 0, 0)], [(0, 0, 0), (30, 10, 10), (60, 0, 20)]])
def test_sweep_along_a_part_spline_planar_and_3d(points):
    part = _OwnPart(id="S")
    part.Spline(points, tangents={0: (1, 0, 0)})
    sk = part.Sketch(px.YZ)
    sk.Circle((0, 0), 3)
    part.Sweep(sk, "Spline.1")
    length = OWN._Measure(part._curves.items["Spline.1"].edges[0], None)["length"]
    assert part.Measure()["volume"] == pytest.approx(9 * math.pi * length, rel=1e-9)


def test_sweep_fixed_along_a_3d_part_spline_is_the_translated_profile():
    # the profile moved unturned along a spline in no plane: every horizontal slice the circle, so pi r^2 times the rise
    part = _OwnPart(id="F")
    part.Spline([(0, 0, 0), (10, 0, 7), (10, 10, 14), (0, 5, 20)])
    sk = part.Sketch(px.XY)
    sk.Circle((0, 0), 3)
    sk.Circle((0, 0), 1)
    part.Sweep(sk, "Spline.1", fixed=True)
    assert len(part.solids) == 1
    assert part.Measure()["volume"] == pytest.approx(8 * math.pi * 20, rel=1e-12)


def test_section_in_a_tilted_plane_and_in_no_plane():
    part = _OwnPart(id="T")
    part.Spline([(0, 0, 0), (10, 10, 5), (20, 20, 0)], id="X1").Spline([(0, 0, 40), (10, 10, 45), (20, 20, 40)], id="X2")
    part.MultiSections(["X1", "X2"], solid=False)
    assert len(part.faces) == 1
    bent = _OwnPart(id="N")
    bent.Spline([(0, 0, 0), (0, 10, 5), (5, 20, 0), (0, 30, 3)], id="X1").Spline([(40, 0, 0), (40, 30, 3)], id="X2")
    with pytest.raises(ValueError, match="lies in no plane"):
        bent.MultiSections(["X1", "X2"], solid=False)


def test_guides_split_past_the_end_sections_still_cross_the_inner_ones():
    # a piece of a split guide keeps the through points of the curve it was cut from
    part = _OwnPart(id="P")
    for g, y in (("A", 0.0), ("B", 50.0)):
        part.Spline([(-30.0, y, 1.0), (0.0, y, 0.0), (25.0, y, 3.0), (50.0, y, 0.0), (75.0, y, 3.0), (100.0, y, 0.0),
                     (130.0, y, 1.0)], id=g)
    for k, i in enumerate((1, 3, 5), 1):
        part.Spline([f"A.p{i}", ((0.0, 50.0, 100.0)[k - 1], 25.0, 6.0 - k), f"B.p{i}"], id=f"X{k}")
    part.Split("A", "A.p1").Split("A.2", "A.p5").Split("B", "B.p1").Split("B.2", "B.p5")
    part.MultiSections(["X1", "X2", "X3"], solid=False, guides=["A.2.1", "B.2.1"])
    assert len(part.faces) == 1


# two part splines through points in the planes x = 660 and x = 1350 (the docs' side panel sections): each lies on its plane
# exactly (the poles' x the points' own, not the solve's rounding), so they loft to one face
def test_splines_through_points_in_planes_x_const_loft_as_planar_sections():
    from planex._partbody import _OwnPart
    part = _OwnPart(id="P")
    part.Spline([(660.0, 800.0, 925.0), (660.0, 895.0, 790.0), (660.0, 902.0, 540.0), (660.0, 880.0, 230.0)], id="A")
    part.Spline([(1350.0, 835.0, 950.0), (1350.0, 900.0, 800.0), (1350.0, 900.0, 530.0), (1350.0, 880.0, 230.0)], id="B")
    part.MultiSections(["A", "B"], solid=False)
    assert len(part.faces) == 1



def test_splines_through_clustered_points_on_tilted_planes_loft_as_planar_sections():
    # a NACA 2412 lower side, cosine spaced, on planes turned by a 3 degree dihedral about x
    from planex._partbody import _OwnPart
    tilt = math.radians(3.0)
    up = (0.0, -math.sin(tilt), math.cos(tilt))

    def section(at):
        xs = [0.5 * (1.0 - math.cos(math.pi * k / 12)) for k in range(13)]
        out = []
        for x in xs:
            t = 0.12 / 0.2 * (0.2969 * math.sqrt(x) - 0.126 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1015 * x ** 4)
            camber = 0.02 / 0.16 * (0.8 * x - x * x) if x < 0.4 else 0.02 / 0.36 * (0.2 + 0.8 * x - x * x)
            h = (camber - t) * 1000.0
            out.append((1000.0 * x, at * math.cos(tilt) + h * up[1], at * math.sin(tilt) + h * up[2]))
        return out

    part = _OwnPart(id="W")
    part.Spline(section(0.0), id="root")
    part.Spline(section(4000.0), id="tip")
    part.MultiSections(["root", "tip"], solid=False)
    assert len(part.faces) == 1



def test_edge_guides_meet_a_twisted_tip_section_at_its_ends():
    # the tip section turned 3 degrees nose down about its quarter chord on a 3 degree dihedral plane; the
    # guides' ends are the sections' ends, the same given points
    from planex._partbody import _OwnPart
    tilt, twist = math.radians(3.0), math.radians(3.0)
    span, up = (0.0, math.cos(tilt), math.sin(tilt)), (0.0, -math.sin(tilt), math.cos(tilt))

    def section(at, turn):
        out = []
        for k in range(9):
            x = 0.5 * (1.0 - math.cos(math.pi * k / 8))
            h = 0.12 / 0.2 * (0.2969 * math.sqrt(x) - 0.126 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1015 * x ** 4)
            c, z = 100.0 * (x - 0.25), 100.0 * h
            c, z = c * math.cos(turn) + z * math.sin(turn), -c * math.sin(turn) + z * math.cos(turn)
            out.append((25.0 + c, at * span[1] + z * up[1], at * span[2] + z * up[2]))
        return out

    root, tip = section(0.0, 0.0), section(400.0, twist)
    part = _OwnPart(id="W")
    part.Spline(root, id="ru")
    part.Spline(tip, id="tu")
    part.Line(root[0], tip[0], id="le")
    part.Line(root[-1], tip[-1], id="te")
    part.MultiSections(["ru", "tu"], solid=False, guides=["le", "te"])
    assert len(part.faces) == 1


def test_guide_chains_that_start_with_a_spline():
    # each guide a part spline then a line; the chain joined with each piece on [0, 1]
    from planex._partbody import _OwnPart
    part = _OwnPart(id="G")
    xs, cabin = (0.0, 10.0, 25.0), 60.0
    for k, x in enumerate(xs + (cabin,)):
        r = 4.0 + 0.2 * x if x < 25.0 else 9.0
        part.Spline([(x, 0.0, r), (x, 0.7 * r, 0.7 * r), (x, r, 0.0)], id=f"f{k}")
    for g, at in (("top", lambda r: (0.0, r)), ("side", lambda r: (r, 0.0))):
        pts = [(x, *at(4.0 + 0.2 * x)) for x in xs]
        part.Spline(pts, tangents={2: (1.0, 0.0, 0.0)}, id=f"{g}_nose")
        part.Line(pts[-1], (cabin, *at(9.0)), id=f"{g}_cabin")
    part.MultiSections([f"f{k}" for k in range(4)], solid=False, guides=[["top_nose", "top_cabin"], ["side_nose", "side_cabin"]])
    assert len(part.faces) >= 1
