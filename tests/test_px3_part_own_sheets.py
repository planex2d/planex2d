import pytest

import planex as px

from planex._partbody import _OwnPart


def _first_sheet():
    part = _OwnPart(id="P")
    part.Spline([(0, 0, 0), (0, 50, -10)], id="X1").Spline([(100, 0, 5), (100, 50, -5)], id="X2")
    part.Spline(["X1.p0", (50, 0, 8), "X2.p0"], id="G1").Spline(["X1.p1", (50, 50, 0), "X2.p1"], id="G2")
    part.MultiSections(["X1", "X2"], solid=False, guides=["G1", "G2"])
    return part


def _uses(part):
    return sorted(len(e.faces) for e in part.edges)


def test_second_sheet_sharing_a_guide_is_one_shell_with_one_shared_edge():
    part = _first_sheet()
    part.Spline(["X1.p1", (0, 100, -20)], id="Y1").Spline(["X2.p1", (100, 100, -15)], id="Y2")
    part.Spline(["Y1.p1", (50, 100, -8), "Y2.p1"], id="G3")
    part.MultiSections(["Y1", "Y2"], solid=False, guides=["G2", "G3"])
    assert len(part.faces) == 2
    assert len(part.edges) == 7
    assert len(part.vertices) == 6
    assert _uses(part) == [1, 1, 1, 1, 1, 1, 2]
    assert part.Measure()["type"] == "shell"


def test_second_sheet_meeting_at_a_corner_shares_the_vertex():
    part = _first_sheet()
    part.Spline([(100, 50, -5), (100, 100, -30)], id="Z1").Spline([(200, 50, 0), (200, 100, -30)], id="Z2")
    part.Spline(["Z1.p0", (150, 50, 3), "Z2.p0"], id="H1").Spline(["Z1.p1", (150, 100, -20), "Z2.p1"], id="H2")
    part.MultiSections(["Z1", "Z2"], solid=False, guides=["H1", "H2"])
    assert len(part.faces) == 2
    assert len(part.vertices) == 7
    assert _uses(part) == [1] * 8


def test_disjoint_sheets_are_two_pieces():
    part = _first_sheet()
    part.Spline([(0, 300, 0), (0, 350, -10)], id="Z1").Spline([(100, 300, 5), (100, 350, -5)], id="Z2")
    part.Spline(["Z1.p0", (50, 300, 8), "Z2.p0"], id="H1").Spline(["Z1.p1", (50, 350, 0), "Z2.p1"], id="H2")
    part.MultiSections(["Z1", "Z2"], solid=False, guides=["H1", "H2"])
    assert len(part.faces) == 2
    assert len(part.vertices) == 8
    assert part.Measure()["type"] == "compound"


def test_sheets_crossing_each_other_are_refused():
    part = _first_sheet()
    part.Spline([(50, 20, -50), (45, 20, 0), (50, 20, 50)], id="Z1").Spline([(70, 20, -50), (75, 20, 0), (70, 20, 50)], id="Z2")
    part.Spline(["Z1.p0", (60, 25, -40), "Z2.p0"], id="H1").Spline(["Z1.p2", (60, 15, 40), "Z2.p2"], id="H2")
    with pytest.raises(ValueError, match="surfaces crossing each other are not united"):
        part.MultiSections(["Z1", "Z2"], solid=False, guides=["H1", "H2"])
    assert len(part.faces) == 1


def test_a_two_skin_wing_trims_by_a_lofted_body():
    # both skins share the leading and trailing edge lines; the flat wing's junctions lie at one height on
    # the body (two roots ending on one line, no fold), and the sewn skins are turned to one orientation
    import math
    from planex._partbody import _OwnPart

    def naca(x, upper):
        t = 0.12 / 0.2 * (0.2969 * math.sqrt(x) - 0.126 * x - 0.3516 * x * x + 0.2843 * x ** 3 - 0.1015 * x ** 4)
        m = 0.02 / 0.16 * (0.8 * x - x * x) if x < 0.4 else 0.02 / 0.36 * (0.2 + 0.8 * x - x * x)
        return m + t if upper else m - t

    body = _OwnPart(id="Body")
    for k, x in enumerate((100.0, 320.0)):
        body.Spline([(x, 33.0 * math.sin(a), 33.0 * math.cos(a)) for a in (0.0, 0.5 * math.pi, math.pi)], id=f"s{k}")
    body.MultiSections(["s0", "s1"], solid=False)
    wing = _OwnPart(id="Wing")
    ends = {}
    for name, y, c in (("root", 0.0, 100.0), ("tip", 300.0, 50.0)):
        xs = [0.5 * (1.0 - math.cos(math.pi * k / 10)) for k in range(11)]
        for s in ("u", "l"):
            pts = [(200.0 - c / 4 + c * x, y, -18.0 + c * naca(x, s == "u")) for x in xs]
            pts[-1] = (200.0 + 0.75 * c, y, -18.0)
            wing.Spline(pts, id=name + s)
            ends[name] = (pts[0], pts[-1])
    wing.Line(ends["root"][0], ends["tip"][0], id="le")
    wing.Line(ends["root"][1], ends["tip"][1], id="te")
    for s in ("u", "l"):
        wing.MultiSections(["root" + s, "tip" + s], solid=False, guides=["le", "te"])
    wing.Trim(body, remove_closest_to=(200.0, 15.0, -13.0))
    assert len(wing.faces) == 2


def _fuselage_one_loft():
    # the docs' toy plane fuselage: six half frames, three guides each a chain nose spline, cabin line,
    # tail spline; one MultiSections: degree 15 along its length, Bezier patches joined at C0
    import math as _m
    L, R, NOSE, TAIL = 520.0, 33.0, 95.0, 330.0
    crown_pts = [(0, -8), (3, 1), (10, 10), (22, 18), (38, 24), (55, 29.5), (75, 32.5), (NOSE, R)]
    chin_pts = [(0, -8), (4, -16), (14, -23), (30, -28.5), (50, -31.6), (72, -32.9), (NOSE, -R)]
    plan_pts = [(0, 0), (3, 9), (10, 17), (22, 23.5), (40, 28.5), (60, 31.6), (80, 32.8), (NOSE, R)]
    side = px.Plane(normal=(0, -1, 0), axis=(1, 0, 0))

    def spline(points, plane):
        return px.Spline([tuple(map(float, p)) for p in points], tangents={0: (0, 1) if points[1][1] > points[0][1] else (0, -1), len(points) - 1: (1, 0)},
                         plane=plane)

    crown, chin, plan = spline(crown_pts, side), spline(chin_pts, side), spline(plan_pts, px.XY)

    def read(curve, x, plane):
        return curve.Intersections(px.Line((x, -100), (x, 100), plane=plane))[0].y

    def lines(x):
        if x < NOSE:
            return read(crown, x, side), read(chin, x, side), read(plan, x, px.XY)
        u = min(max((x - TAIL) / (L - TAIL), 0.0), 1.0)
        step = 3 * u**2 - 2 * u**3
        top, bottom = R - 6 * step, -R + (R + 17) * step
        return top, bottom, (top - bottom) / 2

    def half_frame(x, n=8):
        top, bottom, w = lines(x)
        zc, h = (top + bottom) / 2, (top - bottom) / 2
        points = [(x, w * _m.sin(_m.pi * k / n), zc + h * _m.cos(_m.pi * k / n)) for k in range(n + 1)]
        points[0], points[n // 2], points[n] = (x, 0.0, top), (x, w, zc), (x, 0.0, bottom)
        return points

    def guide_point(x, which):
        top, bottom, w = lines(x)
        return {"crown": (x, 0.0, top), "side": (x, w, (top + bottom) / 2), "chin": (x, 0.0, bottom)}[which]

    from planex._partbody import _OwnPart
    part = _OwnPart(id="Fuselage")
    nose_x, tail_x, frames = [3.0, 12.0, 30.0, 55.0, NOSE], [TAIL, 380.0, 430.0, 480.0, L], [3.0, 30.0, NOSE, TAIL, 430.0, L]
    for g in ("crown", "side", "chin"):
        part.Spline([guide_point(x, g) for x in nose_x], tangents={len(nose_x) - 1: (1, 0, 0)}, id=f"{g}_nose")
        part.Line(guide_point(NOSE, g), guide_point(TAIL, g), id=f"{g}_cabin")
        part.Spline([guide_point(x, g) for x in tail_x], tangents={0: (1, 0, 0)}, id=f"{g}_tail")
    for k, x in enumerate(frames):
        p = half_frame(x)
        part.Spline(p[:5], tangents={0: (0, 1, 0), 4: (0, 0, -1)}, id=f"frame{k}u")
        part.Spline(p[4:], tangents={0: (0, 0, -1), 4: (0, -1, 0)}, id=f"frame{k}l")
    part.MultiSections([[f"frame{k}u", f"frame{k}l"] for k in range(len(frames))], solid=False,
                       guides=[[f"{g}_{piece}" for piece in ("nose", "cabin", "tail")] for g in ("crown", "side", "chin")])
    return part


def test_a_point_of_a_degree_15_loft_has_its_foot_on_itself():
    # the one-loft fuselage's surface crossed by a ray near the tail; the crossing's foot (ToUV) was 1e-9 off
    # along V there, 2.8e-6 in space (the stabilizer's trim then refused it as off the surface); now on it to rounding
    M = px._planex
    body = _fuselage_one_loft().shape._shape
    P = (496.5741681667216, 6.284577456459608, 19.746808514917657)
    for face in range(2):
        for d in ((1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.6, 0.8)):
            o = tuple(P[i] - 10.0 * d[i] for i in range(3))
            settled, hits = M._OwnRayCrossings(body, face, o, d, 20.0)
            assert settled
            for h in hits:
                x = tuple(o[i] + h[0] * d[i] for i in range(3))
                assert M._OwnFoot(body, face, x)[1] < 1e-11


def test_two_sheets_whose_borders_meet_join_into_one_shell():
    from planex import px3
    middle = [(0.0, 50.0, 0.0), (50.0, 50.0, 8.0), (100.0, 50.0, 0.0)]
    a = _OwnPart(id="A")
    a.Spline([(0.0, 0.0, 0.0), (50.0, 0.0, 5.0), (100.0, 0.0, 0.0)], id="S0").Spline(middle, id="S1")
    a.MultiSections(["S0", "S1"], solid=False)
    b = _OwnPart(id="B")
    b.Spline(middle, id="S1").Spline([(0.0, 100.0, 0.0), (50.0, 100.0, 3.0), (100.0, 100.0, 0.0)], id="S2")
    b.MultiSections(["S1", "S2"], solid=False)
    joined = px3.Join([a.shape, b.shape])
    assert joined.Measure()["type"] == "shell" and len(joined.faces) == 2
    assert _uses(joined) == [1, 1, 1, 1, 1, 1, 2]
    box = px._planex._px3own._Part(px._planex._BoxSolid((0.0, 0.0, -20.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0), 10.0, 10.0, 10.0), "Box")
    with pytest.raises(ValueError, match="a part is a solid"):
        px3.Join([a.shape, box])
    assert len(px3.Join([a.shape, b.shape], tol=1e-6).faces) == 2
