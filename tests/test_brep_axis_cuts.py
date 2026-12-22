# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""the own Booleans of planes through the axis of a sphere, a pointed cone, a truncated cone: halves at every angle, wedges by one tool and by two cuts one after the
other, each the share of the whole its angle says"""
import math

import pytest

pytest.importorskip("netgen.occ")
import planex as px
from planex import px3  # noqa: F401

M = px._planex
OWN = M._px3own
O, X, Z = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
REL = 1e-12
HALF = M._BoxSolid((0.0, -10.0, -10.0), Z, X, 20.0, 20.0, 20.0)


def turned_about_z(*edges):
    return M._RevolvedSolid(px.Face(list(edges)), O, (0.0, -1.0, 0.0), X, (0.0, 0.0), (0.0, 1.0), 360.0)


def outline(*points):
    return turned_about_z(*[px.Line(points[k], points[(k + 1) % len(points)]) for k in range(len(points))])


BODIES = {"sphere": lambda: M._SphereSolid((0.0, 0.0, 1.0), Z, X, 1.0), "turned sphere": lambda: turned_about_z(px.Arc((0, 0), (0, 2), (0, 1)), px.Line((0, 2), (0, 0))),
          "wide cone, tip down": lambda: outline((0, 0), (2, 1), (0, 1)), "wide cone, tip up": lambda: outline((0, 0), (2, 0), (0, 1)),
          "slim cone, tip down": lambda: outline((0, 0), (1, 2), (0, 2)), "slim cone, tip up": lambda: outline((0, 0), (1, 0), (0, 2)),
          "truncated cone": lambda: outline((0, 0), (2, 0), (1, 1), (0, 1))}
everywhere = pytest.mark.parametrize("body", BODIES)


def mass(s):
    return OWN._Part(s, "").mass


def cut(s, tool, op):
    r = M._SolidBoolean(s, tool, op)
    assert r["refused"] is None, (op, r["refused"])
    assert M._SolidOut(r["result"])["problems"] == [], op
    return r["result"]


@everywhere
def test_halved_at_every_angle(body):
    s = BODIES[body]()
    for angle in range(0, 360, 15):
        for op in "-*":
            assert mass(cut(s, M._SolidTurned(HALF, O, Z, angle), op)) == pytest.approx(mass(s) / 2, rel=REL), (angle, op)


def wedge(width, at):
    n = max(2, math.ceil(width / 60))
    turns = [math.radians(at - width / 2 + width * k / n) for k in range(n + 1)]
    corners = [(0.0, 0.0)] + [(9 * math.cos(a), 9 * math.sin(a)) for a in turns]
    return M._ExtrudedSolid(px.Face([px.Line(corners[k], corners[(k + 1) % len(corners)]) for k in range(len(corners))]), (0.0, 0.0, -5.0), Z, X, 10.0)


@everywhere
@pytest.mark.parametrize("width", [30, 90, 170, 180, 270])
def test_a_wedge_by_one_tool(body, width):
    s = BODIES[body]()
    for at in (0, 10, 100, 180):
        for op, share in (("*", width), ("-", 360 - width)):
            assert mass(cut(s, wedge(width, at), op)) == pytest.approx(mass(s) * share / 360, rel=REL), (at, op)


# the second cut's new edge and the first cut's old one run between the same two poles
@everywhere
@pytest.mark.parametrize("width", [30, 90, 170])
def test_a_wedge_by_two_cuts_one_after_the_other(body, width):
    s = BODIES[body]()
    for at in (0, 10, 100):
        half = cut(s, M._SolidTurned(HALF, O, Z, at + 90 - width / 2), "*")
        for op, share in (("*", width), ("-", 180 - width)):
            assert mass(cut(half, M._SolidTurned(HALF, O, Z, at - 90 + width / 2), op)) == pytest.approx(mass(s) * share / 360, rel=REL), (at, op)
