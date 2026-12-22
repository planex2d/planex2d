# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""A px3.Part's curves in space: points, lines, arcs and polylines, each a feature of the part, made from points and
directions it reads anew at every rebuild, so they follow what they were given by id."""
from __future__ import annotations

import math
import numbers
from typing import Any

from . import _planex as px
from . import _part
from ._select import Selection

_m = px._px3
_WORDS = ("start", "end", "mid", "center")
_EDGE_VIEWS = (_part.EdgeView, _part._own.EdgeView)
_FACE_VIEWS = (_part.FaceView, _part._own.FaceView)
_VERTEX_VIEWS = (_part.VertexView, _part._own.VertexView)


def _is_number(v):
    return isinstance(v, numbers.Real) and not isinstance(v, bool)


def _plus(a, b, s=1.0):
    return tuple(a[k] + s * b[k] for k in range(3))


def _distance(a, b):
    return math.dist(a, b)


def _reflected(plane, p):
    """the point p mirrored in the px.Plane plane"""
    d = 2.0 * sum((p[k] - plane.origin[k]) * plane.normal[k] for k in range(3))
    return tuple(p[k] - d * plane.normal[k] for k in range(3))


class _NormalOf:
    """the normal of a face at the point nearest where a direction is taken, px3.Normal(face)"""

    def __init__(self, face):
        self.face = face

    def __repr__(self):
        return f"px3.Normal({self.face!r})"


class _Curves:
    """a part's curves after a feature: each by its id, the groups (a Join's, a split curve's pieces) by theirs, a
    spline's through points"""

    def __init__(self, items=None, groups=None, through=None):
        self.items = dict(items or {})
        self.groups = dict(groups or {})
        self.through = dict(through or {})

    def copy(self):
        return _Curves(self.items, self.groups, self.through)

    def mirrored(self, plane, owner):
        """the curves mirrored in the px.Plane plane, their ids kept and the part owner's: each a mirrored copy, the
        points a spline runs through reflected"""
        items = {}
        for id, shape in self.items.items():
            items[id] = shape.Copy()
            items[id].Mirror(plane)
            items[id]._SetOwnId(owner)
        through = {id: [_reflected(plane, p) for p in points] for id, points in self.through.items()}
        return _Curves(items, self.groups, through)


class _Run:
    """what a curve feature reads when it runs: the part's curves and body before it"""

    def __init__(self, part, curves, body, call):
        self.part, self.curves, self.body, self.call = part, curves.copy(), body, call
        self.k = part._calls._m

    def add(self, id, shape):
        shape._SetOwnId(self.part.id)
        self.curves.items[id] = shape

    def _elements(self, key, kind):
        for top, shape in self.curves.items.items():
            if key == top or key.startswith(top + "."):
                return [v for v in getattr(shape, kind) if v._local == key or (kind == "edges" and v._local.startswith(key + "."))]
        return []

    def views(self, key):
        """the curve's edges, or the Vertex feature's point, for part(key)"""
        key = self.part._local(key)
        if key in self.curves.groups:
            return [v for k in self.curves.groups[key] for v in self.views(k)]
        return self._elements(key, "edges") or self._elements(key, "vertices")

    def edges(self, key):
        """the edges of a curve, a group, a piece or the body by id, view or selection"""
        if isinstance(key, _EDGE_VIEWS):
            return [key]
        if isinstance(key, Selection):
            return [e for x in key for e in self.edges(x)]
        if not isinstance(key, str):
            raise TypeError(f"{self.call}: {key!r} is no curve or edge; give its id or view")
        local = self.part._local(key)
        if local in self.curves.groups:
            return [e for k in self.curves.groups[local] for e in self.edges(k)]
        found = self._elements(local, "edges")
        if not found and self.body is not None:
            found = [e for e in self.part._found(self.body.edges, local)]
        if not found:
            raise ValueError(f"{self.call}: no curve or edge {key!r} in {self.part.id}")
        return found

    def faces(self, key):
        if isinstance(key, _FACE_VIEWS):
            return [key]
        if isinstance(key, Selection):
            return [f for x in key for f in self.faces(x)]
        if isinstance(key, str) and self.body is not None:
            found = self.part._found(self.body.faces, self.part._local(key))
            if found:
                return found
        raise ValueError(f"{self.call}: no face {key!r} in {self.part.id}")

    def point(self, p):
        """a point: coordinates, a Vertex feature or a body vertex by id or view, a curve's or edge's point word"""
        if _part._is_point(p):
            return tuple(float(c) for c in p)
        if isinstance(p, Selection) and len(p) == 1:
            p = p[0]
        if isinstance(p, _VERTEX_VIEWS):
            return p.p
        if not isinstance(p, str):
            raise TypeError(f"{self.call}: {p!r} is no point; give (x, y, z), a point's id or a vertex")
        local = self.part._local(p)
        base, _, word = local.rpartition(".")
        if base and (word in _WORDS or (word[:1] == "p" and word[1:].isdigit())):
            return self.word(base, word)
        found = self._elements(local, "vertices")
        if not found and self.body is not None:
            found = self.part._found(self.body.vertices, local)
        if len(found) != 1:
            raise ValueError(f"{self.call}: no point {p!r} in {self.part.id}; a point is a Vertex, a body vertex or a "
                             "curve's or edge's .start, .end, .mid, .center")
        return found[0].p

    def word(self, base, word):
        if word[0] == "p" and word not in _WORDS:
            points = self.curves.through.get(base)
            if points is None:
                raise ValueError(f"{self.call}: {base} is no spline of {self.part.id}; .{word} names a spline's point")
            k = int(word[1:])
            if k >= len(points):
                raise ValueError(f"{self.call}: {base} has {len(points)} points, .p0 to .p{len(points) - 1}")
            return points[k]
        edges = self.edges(base)
        if word == "start":
            return tuple(self.k._PointAlong(edges[0], 0.0)[0])
        if word == "end":
            return tuple(self.k._PointAlong(edges[-1], 1.0)[0])
        if word == "mid":
            return self.along(edges, 0.5)[0]
        center = self.k._CenterOf(edges[0]) if len(edges) == 1 else None
        if center is None:
            raise ValueError(f"{self.call}: {base} is not round; .center is an arc's or circle's center")
        return tuple(center)

    def along(self, edges, fraction):
        """the point and tangent a fraction of the length along a chain of edges"""
        lengths = [self.k._Measure(e, None)["length"] for e in edges]
        left = fraction * sum(lengths)
        for e, length in zip(edges, lengths):
            if left <= length or e is edges[-1]:
                at = self.k._PointAlong(e, min(max(left / length, 0.0), 1.0))
                return tuple(at[0]), tuple(at[1])
            left -= length

    def nearest(self, edges, p):
        """the point and tangent of the chain nearest p"""
        best = min((self.k._NearestOn(e, p) for e in edges), key=lambda at: _distance(at[0], p))
        return tuple(best[0]), tuple(best[1])

    def direction(self, d, at, name):
        """a direction: (x, y, z); a line's or straight edge's own; a curve's tangent at the point nearest at;
        px3.Normal(face), the face's normal there"""
        if _part._is_point(d):
            return tuple(float(c) for c in d)
        if isinstance(d, _NormalOf):
            faces = self.faces(d.face)
            if len(faces) != 1:
                raise ValueError(f"{self.call}: px3.Normal takes one face, {d.face!r} chooses {len(faces)}")
            return tuple(self.k._NormalNear(faces[0], at))
        edges = self.edges(d)
        if len(edges) == 1 and self.k._IsStraight(edges[0]):
            return tuple(self.k._PointAlong(edges[0], 0.0)[1])
        return self.nearest(edges, at)[1]

    def straight(self, d, name):
        edges = self.edges(d) if not _part._is_point(d) else []
        if len(edges) != 1 or not self.k._IsStraight(edges[0]):
            raise ValueError(f"{self.call}: {name}={d!r} is no line or straight edge")
        return tuple(self.k._PointAlong(edges[0], 0.0)[1])

    def plane_normal(self, x, at, name):
        """the normal of a plane, or of a face at the point nearest at; a line has none"""
        if isinstance(x, (str, *_FACE_VIEWS, Selection)):
            try:
                faces = self.faces(x)
            except ValueError:
                faces = []
            if len(faces) == 1:
                return tuple(self.k._NormalNear(faces[0], at))
            raise ValueError(f"{self.call}: {name}={x!r} is no face or plane; a line has no one normal")
        return tuple(px.Plane(x).normal)

    def top(self, key):
        """the id of the part's curve that key names, or an element of it"""
        local = self.part._local(key) if isinstance(key, str) else None
        for top in self.curves.items:
            if local == top or (local or "").startswith(top + "."):
                return top
        raise ValueError(f"{self.call}: {key!r} is no curve of {self.part.id}")

    def operand(self, x):
        """what cuts or meets a curve: a point, a curve's or the body's edges or faces, the part's body, a plane, a shape"""
        if x is self.part:
            if self.body is None:
                raise ValueError(f"{self.call}: {self.part.id} has no body yet")
            return self.body
        if _part._is_point(x) or isinstance(x, _VERTEX_VIEWS):
            return self.point(x)
        if isinstance(x, str):
            try:
                return self.point(x)
            except ValueError:
                pass
            try:
                return list(self.edges(x))
            except ValueError:
                return list(self.faces(x))
        if isinstance(x, Selection):
            return list(x)
        if hasattr(x, "_shape3"):
            return x._shape3
        return x

    def targets(self, until):
        """what a line ends at: faces by id or view, a plane, a shape or part"""
        if isinstance(until, (str, *_FACE_VIEWS, Selection)):
            return self.faces(until)
        if hasattr(until, "_shape3"):
            return [until._shape3]
        return [until]


def _vertex(run, id, a, values, at):
    if at is not None:
        if values:
            raise TypeError("Vertex: at= places the point on one curve or edge, without other values")
        edges = run.edges(a)
        p = run.along(edges, float(at))[0] if _is_number(at) else run.nearest(edges, run.point(at))[0]
    elif not values:
        p = run.point(a)
    elif len(values) == 3 and all(_is_number(v) for v in values):
        p = _plus(run.point(a), values)
    elif len(values) in (1, 2) and not _is_number(values[0]) and (len(values) == 1 or _is_number(values[1])):
        start, end = run.point(a), run.point(values[0])
        ratio = float(values[1]) if len(values) == 2 else 0.5
        p = _plus(start, tuple(end[k] - start[k] for k in range(3)), ratio)
    else:
        raise TypeError("Vertex: a point; a point and dx, dy, dz; two points and a ratio; or a curve with at=")
    run.add(id, run.k._CurveVertex(p, id))


def _line(run, id, a, values, length, dir, parallel, perpendicular, tangent, through, length2, reverse, until):
    start = run.point(a)
    given = {k: v for k, v in (("dir", dir), ("parallel", parallel), ("perpendicular", perpendicular), ("tangent", tangent),
                               ("through", through)) if v is not None}
    if len(given) > 1:
        raise TypeError(f"Line: one direction, not {', '.join(k + '=' for k in given)}")
    if not given:
        if length2 or reverse or until is not None:
            raise TypeError("Line: length2=, reverse= and until= go with a direction (dir=, parallel=, perpendicular=, "
                            "tangent=, through=)")
        if len(values) == 1 and _is_number(values[0]):
            raise ValueError("Line: a length needs a direction: dir=, parallel=, perpendicular=, tangent= or through=")
        if len(values) == 1:
            end = run.point(values[0])
        elif len(values) == 3 and all(_is_number(v) for v in values):
            end = _plus(start, values)
        else:
            raise TypeError("Line: two points; a point and dx, dy, dz; or a point, a length and a direction")
        run.add(id, run.k._CurveLine(start, end, id))
        return
    (name, value), = given.items()
    if name == "dir":
        if not _part._is_point(value):
            raise TypeError("Line: dir= is a direction (x, y, z); a line's or face's direction goes by parallel=, "
                            "perpendicular= or tangent=")
        d = tuple(float(c) for c in value)
    elif name == "parallel":
        d = run.straight(value, name)
    elif name == "perpendicular":
        d = run.plane_normal(value, start, name)
    elif name == "tangent":
        d = run.direction(value, start, name)
    else:
        target = run.point(value)
        d = tuple(target[k] - start[k] for k in range(3))
    norm = math.sqrt(sum(c * c for c in d))
    if not norm > 0.0:
        raise ValueError(f"Line: {name}= gives no direction")
    d = tuple((-c if reverse else c) / norm for c in d)
    if until is not None:
        if values or length is not None:
            raise TypeError("Line: a length or until=, not both")
        hits = [h for t in run.targets(until) if (h := run.k._FirstHit(start, d, t)) is not None]
        if not hits:
            raise ValueError(f"Line: the line from {start} along {d} meets until= nowhere")
        end = min(hits, key=lambda h: _distance(h, start))
    else:
        if values or length is None:
            raise TypeError("Line: with a direction, the point and one length (or until=)")
        if not length > 0:
            raise ValueError(f"Line: the length {length} is not above 0")
        end = _plus(start, d, float(length))
    if length2:
        start = _plus(start, d, -float(length2))
    run.add(id, run.k._CurveLine(start, end, id))


def _arc(run, id, a, b, r, through, center, tangent, normal, reverse):
    start, end = run.point(a), run.point(b)
    forms = [k for k, v in (("through", through), ("center", center), ("tangent", tangent), ("r", r)) if v is not None]
    if len(forms) != 1:
        raise TypeError("Arc: its two ends and one of through=, center=, tangent= or a radius with normal=")
    form = forms[0]
    if normal is not None and form != "r":
        raise TypeError("Arc: normal= goes with a radius")
    if reverse and form in ("through", "tangent"):
        raise TypeError(f"Arc: reverse= goes with center= or a radius; {form}= fixes the arc")
    if form == "through":
        shape = run.k._ArcThrough(start, run.point(through), end, id)
    elif form == "center":
        shape = run.k._ArcAround(start, end, run.point(center), bool(reverse), id)
    elif form == "tangent":
        shape = run.k._ArcLeaving(start, run.direction(tangent, start, "tangent"), end, id)
    else:
        if normal is None:
            raise ValueError("Arc: a radius needs normal=, the normal of the arc's plane")
        shape = run.k._ArcOfRadius(start, end, float(r), run.direction(normal, start, "normal"), bool(reverse), id)
    run.add(id, shape)


def _polyline(run, id, points, closed, radii):
    at = [run.point(p) for p in points]
    corners = range(len(at)) if closed else range(1, len(at) - 1)
    if radii is None:
        rounded = {}
    elif _is_number(radii):
        rounded = {i: float(radii) for i in corners}
    elif isinstance(radii, dict):
        rounded = {int(i): float(r) for i, r in radii.items()}
    else:
        raise TypeError("Polyline: radii= is one radius for every corner or {point index: radius}")
    run.add(id, run.k._PolylineCurve(at, bool(closed), rounded, id))


def _along_run(points, i, closed):
    """the way the points run at point i"""
    n = len(points)
    before, after = (points[(i - 1) % n], points[(i + 1) % n]) if closed else (points[max(i - 1, 0)], points[min(i + 1, n - 1)])
    return tuple(after[k] - before[k] for k in range(3))


def _spline(run, id, points, periodic, tol, tangents, style, tensions, curvature_radii):
    at = [run.point(p) for p in points]
    directions = {}
    for i, t in (tangents or {}).items():
        i = int(i)
        if not 0 <= i < len(at):
            raise ValueError(f"Spline: a tangent at point {i}; the points are 0 to {len(at) - 1}")
        if _part._is_point(t):
            directions[i] = tuple(float(c) for c in t)
            continue
        d = run.direction(t, at[i], "tangents")
        way = _along_run(at, i, periodic)
        directions[i] = tuple(-c for c in d) if sum(d[k] * way[k] for k in range(3)) < 0 else d
    shape = run.k._SplineCurve(at, bool(periodic), float(tol), directions, style, tensions, curvature_radii, id)
    run.curves.through[id] = at
    run.add(id, shape)


def _end(run, key, word):
    """a curve's point at its start or end, the direction leaving the curve there and its curvature vector"""
    edges = run.edges(key)
    e, fraction, sign = (edges[-1], 1.0, 1.0) if word == "end" else (edges[0], 0.0, -1.0)
    p, t = run.k._PointAlong(e, fraction)
    return tuple(p), tuple(sign * c for c in t), tuple(run.k._CurvatureAt(e, fraction))


def _ends(run, x):
    """the ends of x a Connect may join: a named end alone, else its start and end"""
    if not isinstance(x, str):
        raise TypeError(f"Connect: {x!r} is no curve; give its id or an end, e.g. 'Line.1.end'")
    base, _, word = run.part._local(x).rpartition(".")
    if base and word in ("start", "end"):
        return [_end(run, base, word)]
    return [_end(run, x, "start"), _end(run, x, "end")]


def _connect(run, id, a, b, continuity, reverse, tensions):
    if run.part._local(a) == run.part._local(b):
        raise ValueError("Connect: a and b are one curve")
    ends_a, ends_b = _ends(run, a), _ends(run, b)
    if reverse and len(ends_a) == 1 and len(ends_b) == 1:
        raise ValueError("Connect: reverse= with two named ends")
    pairs = [(x, y) for x in range(len(ends_a)) for y in range(len(ends_b))]
    ia, ib = min(pairs, key=lambda xy: _distance(ends_a[xy[0]][0], ends_b[xy[1]][0]))
    if reverse:
        ia, ib = (len(ends_a) - 1 - ia), (len(ends_b) - 1 - ib)
    (p0, t0, k0), (p1, t1, k1) = ends_a[ia], ends_b[ib]
    if _distance(p0, p1) <= 1e-9:
        raise ValueError(f"Connect: the ends meet already at {p0}")
    if continuity == px.Coincident:
        run.add(id, run.k._CurveLine(p0, p1, id))
        return
    if continuity != px.Tangent and continuity != px.Curvature:
        raise ValueError("Connect: continuity is px.Coincident, px.Tangent or px.Curvature")
    tension0, tension1 = (tensions, tensions) if _is_number(tensions) else tensions
    run.add(id, run.k._ConnectCurve(p0, t0, k0, p1, tuple(-c for c in t1), k1, continuity == px.Curvature, float(tension0),
                                 float(tension1), id))


def _join(run, id, curves, tol):
    keys = [k if isinstance(k, str) else k._local for k in ([curves] if isinstance(curves, str) else list(curves))]
    if len(keys) < 2:
        raise ValueError("Join: two curves at least")
    ends = []
    for k in keys:
        edges = run.edges(k)
        ends.append((tuple(run.k._PointAlong(edges[0], 0.0)[0]), tuple(run.k._PointAlong(edges[-1], 1.0)[0])))
    _part._check_chain(ends, keys, _part._chain_tol(ends, tol), "Join")
    run.curves.groups[id] = keys


def _split(run, id, curve, cutter):
    top = run.top(curve)
    run.add(top, run.k._CutCurve(run.curves.items[top], run.operand(cutter), run.curves.through.get(top, []), top))


def _trim_curve(run, id, a, b, reverse):
    if not (isinstance(a, tuple) and len(a) == 2 and not _part._is_point(a)):
        raise TypeError("Trim: a curve's trim takes the curve with a point on the piece to take away, (curve, point), and "
                        "what cuts it")
    curve, near = a
    top = run.top(curve)
    run.add(top, run.k._TrimCurve(run.curves.items[top], run.operand(b), run.curves.through.get(top, []), run.point(near), bool(reverse), top))
    if top in run.curves.through:
        run.curves.through[top] = _kept_through(run, top)


def _kept_through(run, top, key=None):
    """what a trimmed spline, or the piece key of a split one, runs through: its ends, and between them the old through
    points it still passes (to the last bits of their size)"""
    edges = run.edges(key or top)
    ends = [tuple(run.k._PointAlong(edges[0], 0.0)[0]), tuple(run.k._PointAlong(edges[-1], 1.0)[0])]
    kept = []
    for q in run.curves.through[top]:
        tol = 1e-13 * max(1.0, *(abs(c) for c in q))
        if _distance(run.nearest(edges, q)[0], q) <= tol and all(_distance(q, e) > tol for e in ends):
            kept.append(q)
    return [ends[0], *kept, ends[1]]


def _through_on(run, key):
    """what a curve runs through: its own through points, or for a piece of a split curve (Spline.1.2) those of the curve
    it was cut from that lie on the piece"""
    through = run.curves.through
    top = key
    while top not in through and "." in top:
        top = top.rpartition(".")[0]
    if top not in through:
        return []
    return through[top] if top == key else _kept_through(run, top, key)


def _intersection(run, id, a, b):
    run.add(id, run.k._SectionCurve(run.operand(a), run.operand(b), id))


def _combine(run, id, a, b, directions):
    if not hasattr(run.k, "_CombineCurve"):
        raise NotImplementedError("px3.Part.Combine is made on px3's own kernel only")
    pair = (None, None) if directions is None else tuple(directions)
    if len(pair) != 2:
        raise TypeError("Combine(directions=): a pair, one direction per curve, each (x, y, z), a line or None")

    def view(x):
        return x if isinstance(x, px.Wire) or hasattr(x, "_axes") else list(run.edges(x))

    given = [None if d is None else tuple(run.direction(d, (0.0, 0.0, 0.0), "directions")) for d in pair]
    run.add(id, run.k._CombineCurve(view(a), view(b), given, id))


def _projection(run, id, curve, face, direction, nearest):
    faces = run.faces(face)
    if len(faces) != 1:
        raise ValueError(f"Projection: {face!r} chooses {len(faces)} faces; it takes one face")
    # the own kernel: along a direction given
    if hasattr(run.k, "_ProjectCurve"):
        if direction is _part.Normal:
            raise NotImplementedError("px3.Part.Projection along the face's normals (px3.Normal) is not on px3's own kernel yet; give "
                                      "direction=(x, y, z) or none (the curve plane's normal)")
        top = run.top(curve)
        d = None if direction is None else tuple(run.direction(direction, (0.0, 0.0, 0.0), "direction"))
        run.add(id, run.k._ProjectCurve(run.curves.items[top], faces[0], d, bool(nearest), id))
        return
    shape = _m._Wires(run.edges(curve), None, "PartProjection")
    if direction is _part.Normal:
        made = _m._Projection(shape, px.XY, faces[0], None, True, bool(nearest), id)
    elif direction is None:
        if not shape._IsPlanar():
            raise ValueError("Projection: the curve lies in no plane, which gives no direction: give direction= or "
                             "direction=px3.Normal")
        made = _m._Projection(shape, px.Plane(shape.ToOCCShape()), faces[0], None, False, bool(nearest), id)
    else:
        d = run.direction(direction, shape.center, "direction")
        made = _m._Projection(shape, px.Plane(origin=shape.center, normal=d), faces[0], d, False, bool(nearest), id)
    run.add(id, made)


def _fillet_curves(run, id, at, r, continuity):
    corners = at if isinstance(at, list) else [at]
    for k, corner in enumerate(corners):
        p = run.point(corner)
        found = [(top, e) for top, shape in run.curves.items.items() for e in shape.edges
                 if min(_distance(run.k._PointAlong(e, f)[0], p) for f in (0.0, 1.0)) <= 1e-7]
        if len(found) != 2:
            raise ValueError(f"Fillet: {len(found)} curve ends at {p}; a corner is where two curves meet")
        (ta, ea), (tb, eb) = found
        arc_id = id if len(corners) == 1 else f"{id}.{k + 1}"
        arc, na, nb = run.k._FilletCorner(ea, eb, p, float(r), continuity == px.Curvature, arc_id)
        if ta == tb:
            run.add(ta, run.k._ReplaceEdges(run.curves.items[ta], [ea, eb], [na, nb], ta))
        else:
            run.add(ta, run.k._ReplaceEdges(run.curves.items[ta], [ea], [na], ta))
            run.add(tb, run.k._ReplaceEdges(run.curves.items[tb], [eb], [nb], tb))
        run.add(arc_id, arc)


def _distance_to(target, p):
    if isinstance(target, (list, _part.Shape, _part.FaceView, _part.EdgeView, _part.VertexView)):
        return _m._Measure(target, p)["distance"]
    plane = px.Plane(target)
    return abs(sum((p[k] - plane.origin[k]) * plane.normal[k] for k in range(3)))


def _extend(run, id, a, b, continuity):
    if continuity != px.Tangent and continuity != px.Curvature:
        raise ValueError("Extend: continuity is px.Tangent or px.Curvature")
    base, _, word = run.part._local(a).rpartition(".") if isinstance(a, str) else ("", "", "")
    if not (base and word in ("start", "end")):
        if _is_number(b):
            raise ValueError("Extend: a length needs the end it is added at, e.g. 'Line.1.end'")
        target = run.operand(b)
        if run.k is not _m and not isinstance(target, px.Plane):
            raise NotImplementedError("px3.Part.Extend until a shape, without the end it is added at, is not on px3's own kernel yet; "
                                      "give the end, e.g. 'Line.1.end'")
        edges = run.edges(a)
        ends = [tuple(run.k._PointAlong(edges[0], 0.0)[0]), tuple(run.k._PointAlong(edges[-1], 1.0)[0])]
        distance = [_distance_to(target, e) for e in ends]
        base, word = a, ("end" if distance[1] <= distance[0] else "start")
    top = run.top(base)
    by = float(b) if _is_number(b) else run.operand(b)
    run.add(top, run.k._ExtendCurve(run.curves.items[top], word == "end", by, continuity == px.Curvature, top))


def _names_corner(part, at):
    """whether at names corners between the part's curves (points), not the body's edges"""
    def corner(x):
        if _part._is_point(x):
            return True
        if isinstance(x, str):
            base, _, word = part._local(x).rpartition(".")
            return bool(base) and word in ("start", "end") or part._local(x) in part._curves.items
        return False
    items = at if isinstance(at, list) else [at]
    found = [corner(x) for x in items]
    if any(found) and not all(found):
        raise TypeError("Fillet: corners between curves and the body's edges in one call")
    return bool(items) and all(found)


class CurveMembers:
    """the members of a px3.Part that make curves in space"""

    def Vertex(self, a: Any, /, *values: Any, at: Any = None, id: str | None = None) -> Any:
        """A point of the part: at coordinates or another point, offset by dx, dy, dz, between two points at a ratio, or
        on a curve or edge with at=; numbered Vertex.1, its point "Vertex.1".

        A point given by id follows it when the part rebuilds.

        Args:
            a: a point: (x, y, z), a point's id ("Vertex.2", a body vertex "Pad.1.Vertex.3"), a curve's or any edge's
                point word ("Line.1.end", "Pocket.1.Edge.2.center"; .start, .end, .mid, .center, a spline's .p0, ...)
                or a vertex view; with at= a curve or edge.
            values: nothing; dx, dy, dz; or a second point and the ratio from a to it (default 0.5, the midpoint).
            at: the place on the curve a names: a fraction of its length from its start (0 to 1) or a point, whose
                nearest point it takes.
            id: the point's id, default Vertex and the next number.

        Raises:
            TypeError: another form of values.
            ValueError: an id the part does not have; .center on an edge that is not round.

        Examples:
            part.Vertex((0, 0, 50))
            part.Vertex("Vertex.1", 0, 0, 10)
            part.Line((0, 0, 20), (40, 0, 20)).Vertex("Line.1", at=0.25)
        """
        return self._add_step("Vertex", self.Vertex, dict(a=a, values=values, at=at), _vertex, "curve", id)

    def Line(self, a: Any, /, *values: Any, dir: Any = None, parallel: Any = None, perpendicular: Any = None,
             tangent: Any = None, through: Any = None, length2: float = 0.0, reverse: bool = False, until: Any = None,
             id: str | None = None) -> Any:
        """A straight line of the part: between two points, from a point by dx, dy, dz, or from a point along a direction
        by a length or until a face; numbered Line.1.

        Args:
            a: its start, a point as Vertex takes it.
            values: its end (a point); dx, dy, dz; or the length along the direction.
            dir: the direction (x, y, z).
            parallel: a line or straight edge whose direction it takes.
            perpendicular: a face (its normal at the point nearest a) or a plane.
            tangent: a curve or edge, its tangent at the point nearest a.
            through: a point the line runs towards; its length is its own.
            length2: the length on the other side of a.
            reverse: the direction turned round.
            until: a face, a plane or a shape the line ends at, the first one met, instead of a length.
            id: the line's id, default Line and the next number.

        Raises:
            TypeError: another form of values, two directions.
            ValueError: a length without a direction, a length not above 0, until= met nowhere.

        Examples:
            part.Line((0, 0, 0), (0, 0, 50))
            part.Line("Line.1.end", 10, 0, 0)
            part.Line((5, 5, 8), 40, perpendicular=part.faces.Max(px.z))
        """
        length = None
        directed = any(v is not None for v in (dir, parallel, perpendicular, tangent, through))
        if directed and len(values) == 1 and _is_number(values[0]):
            length, values = values[0], ()
        given = dict(a=a, values=values, length=length, dir=dir, parallel=parallel, perpendicular=perpendicular,
                     tangent=tangent, through=through, length2=length2, reverse=reverse, until=until)
        return self._add_step("Line", self.Line, given, _line, "curve", id)

    def Arc(self, a: Any, b: Any, r: float | None = None, /, *, through: Any = None, center: Any = None, tangent: Any = None,
            normal: Any = None, reverse: bool = False, id: str | None = None) -> Any:
        """An arc of the part from a to b: through a third point, around a center, leaving a along a tangent, or of a
        radius in the plane normal= sets; numbered Arc.1.

        Around a center and with a radius it runs the short way, reverse= the long way; a radius r > 0 runs
        counterclockwise about the normal, r < 0 clockwise.

        Args:
            a: its start, a point as Vertex takes it.
            b: its end; with center= on the ray from the center through b.
            r: its radius, with normal=.
            through: a point it passes.
            center: its center.
            tangent: its direction at a: (x, y, z), a line, a curve's tangent at a.
            normal: the normal of its plane, at right angles to a to b: (x, y, z), a line, px3.Normal(face).
            reverse: the long way.
            id: the arc's id, default Arc and the next number.

        Raises:
            TypeError: none or several of through=, center=, tangent=, a radius.
            ValueError: points on one line, which fix no plane; a radius below half the distance of its ends.

        Examples:
            part.Arc((0, 0, 0), (20, 0, 0), through=(10, 5, 5))
            part.Line((0, 0, 20), (0, 0, 30)).Arc("Line.1.end", (10, 0, 40), tangent="Line.1")
            part.Arc((0, 0, 0), (20, 0, 0), 15, normal=(0, 0, 1))
        """
        given = dict(a=a, b=b, r=r, through=through, center=center, tangent=tangent, normal=normal, reverse=reverse)
        return self._add_step("Arc", self.Arc, given, _arc, "curve", id)

    def Polyline(self, points: Any, /, closed: bool = False, radii: Any = None, *, id: str | None = None) -> Any:
        """A polyline of the part through the points, its corners rounded by radii; numbered Polyline.1, its edges
        Polyline.1.Edge.1, ... along it.

        Args:
            points: the points in order, each as Vertex takes it.
            closed: True joins the last point to the first.
            radii: one radius for every corner, or {point index: radius} (from 0).
            id: the polyline's id, default Polyline and the next number.

        Raises:
            ValueError: two points in one place; a radius at an end, at no corner, or one that does not fit on its
                lines.

        Examples:
            part.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 30)], radii=8)
            part.Polyline([(0, 0, 0), (50, 0, 0), (50, 40, 0), (0, 40, 0)], closed=True, radii={1: 5})
        """
        given = dict(points=list(points), closed=closed, radii=radii)
        return self._add_step("Polyline", self.Polyline, given, _polyline, "curve", id)

    def Spline(self, points: Any, /, *, periodic: bool = False, tol: float = 1e-8, tangents: Any = None, style: Any = None,
               tensions: Any = None, curvature_radii: Any = None, id: str | None = None) -> Any:
        """A spline of the part through the points, as the sketch's Spline in space; numbered Spline.1, its points
        Spline.1.p0, Spline.1.p1, ...

        A tangent given by a line, curve or face runs the way the points do there; a tuple gives its own sense. A
        curvature radius bends in the plane the spline bends in there without it, positive towards that side.

        Args:
            points: the points in order, each as Vertex takes it; a periodic spline lists its start once.
            periodic: True closes the spline smoothly through the first point.
            tol: points closer than this to the next count as the same point.
            tangents: {point index: its direction}: (x, y, z), a line (its direction), a curve or edge (its tangent at
                the point nearest), px3.Normal(face) (the face's normal there).
            style: 'quintic', 'averaged' or 'clamped'; None takes px.config.spline_style.
            tensions: {index of a point with a tangent: its tension}, 1 the tangent's own length.
            curvature_radii: {index of a point with a tangent: the radius of curvature there}, math.inf straight; style
                'quintic' only.
            id: the spline's id, default Spline and the next number.

        Raises:
            ValueError: as the sketch's Spline; a curvature radius where the spline runs straight without it.

        Examples:
            part.Spline([(0, 0, 0), (20, 10, 5), (40, 0, 20)])
            part.Line((40, 0, 20), (60, 0, 20)).Spline([(0, 0, 20), (20, 10, 25), "Line.1.start"], tangents={2: "Line.1"})
        """
        given = dict(points=list(points), periodic=periodic, tol=tol, tangents=tangents, style=style, tensions=tensions,
                     curvature_radii=curvature_radii)
        return self._add_step("Spline", self.Spline, given, _spline, "curve", id)

    def Connect(self, a: Any, b: Any, continuity: Any = px.Tangent, /, reverse: bool = False, *, tensions: Any = 1,
                id: str | None = None) -> Any:
        """A curve of the part that bridges the gap between an end of a and an end of b; a and b stay as they are;
        numbered Connect.1.

        The nearest pair of ends is joined, or the ends named ("Line.1.end"). px.Coincident gives the line between the
        ends, px.Tangent a cubic leaving a along a and arriving along b, px.Curvature a quintic that also takes up their
        curvature.

        Args:
            a: the curve or edge (or its end) the new curve leaves from.
            b: the curve or edge (or its end) it arrives at.
            continuity: px.Coincident, px.Tangent or px.Curvature.
            reverse: True joins the other end of each curve given whole.
            tensions: how far each end's direction reaches into the bridge, 1 the sketch's Connect's: one number for
                both ends or (a's, b's).
            id: the curve's id, default Connect and the next number.

        Raises:
            ValueError: a and b are one curve, the ends meet already, reverse= with two named ends, another continuity.

        Examples:
            part.Line((0, 0, 20), (10, 0, 20)).Spline([(30, 10, 25), (50, 0, 30)]).Connect("Line.1", "Spline.1")
            part.Connect("Line.1.end", "Spline.1.start", px.Curvature, tensions=(1, 2))
        """
        given = dict(a=a, b=b, continuity=continuity, reverse=reverse, tensions=tensions)
        return self._add_step("Connect", self.Connect, given, _connect, "curve", id)

    def Join(self, curves: Any, /, tol: float | None = None, *, id: str | None = None) -> Any:
        """A chain of the part's curves kept as one curve, Join.1; each piece keeps its id.

        Args:
            curves: the curves by id or view, which meet end to end.
            tol: the largest gap between ends taken as meeting; None 1e-7 of the curves' size.
            id: the chain's id, default Join and the next number.

        Raises:
            ValueError: fewer than two curves, a gap, or three ends at one point.

        Examples:
            part.Line((0, 0, 20), (10, 0, 20)).Line("Line.1.end", 0, 10, 0).Join(["Line.1", "Line.2"])
        """
        given = dict(curves=curves if isinstance(curves, str) else list(curves), tol=tol)
        return self._add_step("Join", self.Join, given, _join, "curve", id)

    def Split(self, curve: Any, cutter: Any, /, *, id: str | None = None) -> Any:
        """Cuts one of the part's curves where the cutter meets it: its pieces Spline.1.1, Spline.1.2 along it, Spline.1
        the chain of them; a piece of an edge of several (a polyline's) Polyline.1.Edge.2.1.

        Args:
            curve: the curve by id.
            cutter: a point, a curve or edge, a face, a plane, or the part (its body).
            id: the feature's id, default Split and the next number.

        Raises:
            ValueError: the cutter does not meet the curve.

        Examples:
            part.Line((10, 10, -5), (10, 10, 20)).Split("Line.1", part.faces.Max(px.z))
            part.Line((0, 0, 30), (40, 0, 30)).Split("Line.2", px.Plane(px.YZ, (20, 0, 0)))
        """
        return self._add_step("Split", self.Split, dict(curve=curve, cutter=cutter), _split, "curve", id)

    def Intersection(self, a: Any, b: Any, /, *, id: str | None = None) -> Any:
        """A curve of the part where two faces meet, or a plane and the body (the part itself), or its points where a
        curve meets a face; numbered Intersection.1.

        Args:
            a: a face, a curve or edge, a plane, the part (its body) or a shape.
            b: the same.
            id: the curve's id, default Intersection and the next number.

        Raises:
            ValueError: two planes; they do not meet.

        Examples:
            part.Intersection(part, px.Plane(px.XZ, (0, 10, 0)))
            part.Line((5, 5, -5), (5, 5, 20)).Intersection("Line.1", part.faces.Max(px.z))
        """
        return self._add_step("Intersection", self.Intersection, dict(a=a, b=b), _intersection, "curve", id)

    def Combine(self, a: Any, b: Any, /, directions: Any = None, *, id: str | None = None) -> Any:
        """The curve of the part that looks like a from one side and like b from another: two flat drawings, one curve
        in space; numbered Combine.1.

        Where the two views give several separate curves all of them are kept, with a warning.

        Args:
            a: a curve by id or view, a planex Wire or a sketch with one curve. The result runs along it.
            b: the same, seen from another side.
            directions: None sees each curve square to its own plane; else a pair, each (x, y, z), a line, or None. A
                straight curve of the part, or one in no plane, needs its own.
            id: the curve's id, default Combine and the next number.

        Raises:
            ValueError: parallel directions; views that do not meet or meet in a point; views that both run level at one
                height, where the curve between is not determined.

        Examples:
            part.Combine(px.Wire([px.Spline([(0, 0), (5, 2), (10, 0)])]),
                         px.Wire([px.Line((0, 0), (10, 4), plane=px.XZ)]))
        """
        return self._add_step("Combine", self.Combine, dict(a=a, b=b, directions=directions), _combine, "curve", id)

    def Projection(self, curve: Any, face: Any, /, direction: Any = None, nearest: bool = True, *,
                   id: str | None = None) -> Any:
        """A curve of the part projected onto a face, as px3.Projection; numbered Projection.1.

        Args:
            curve: the curve or edge by id or view.
            face: a face of the body by id or view.
            direction: (x, y, z), a line; None the normal of the curve's plane; px3.Normal the face's normals.
            nearest: True keeps where the face is hit nearest the curve; False every piece hit.
            id: the curve's id, default Projection and the next number.

        Raises:
            ValueError: a curve in no plane without direction=; a projection that misses the face.

        Examples:
            part.Spline([(5, 5, 20), (20, 15, 25), (35, 10, 20)]).Projection("Spline.1", part.faces.Max(px.z), direction=(0, 0, -1))
        """
        given = dict(curve=curve, face=face, direction=direction, nearest=nearest)
        return self._add_step("Projection", self.Projection, given, _projection, "curve", id)

    def Extend(self, a: Any, b: Any, /, continuity: Any = px.Curvature, *, id: str | None = None) -> Any:
        """Makes one of the part's curves longer at an end, by a length or until it meets a face, plane or curve; the
        curve keeps its id.

        px.Curvature keeps the end's curvature: a line along its line, an arc along its circle, any other curve along
        the circle that fits its end. px.Tangent goes on straight along the end's tangent. A curve on a curved face (an
        Intersection of two faces) stays on that face's surface, on one of the two faces.

        Args:
            a: the curve's end ("Spline.1.end"), or the curve, whose end nearer b moves.
            b: the length added (with a named end), or a face, a plane or a curve to extend to.
            continuity: px.Curvature or px.Tangent.
            id: the feature's id, default Extend and the next number.

        Raises:
            ValueError: a length without a named end or not above 0; a target it meets nowhere; an arc that would close;
                a curve that would leave its face's surface.

        Examples:
            part.Line((0, 0, 20), (10, 0, 20)).Extend("Line.1.end", 20)
            part.Line((5, 5, 20), (5, 5, 15)).Extend("Line.2", part.faces.Max(px.z))
        """
        return self._add_step("Extend", self.Extend, dict(a=a, b=b, continuity=continuity), _extend, "curve", id)
