# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""The Python side of px3 (planex's 3D parts, from the OCC module): selections of a part's faces, edges and vertices,
the n-ary operations, files and pictures."""
from __future__ import annotations

import math
from typing import Any

from . import _planex as px
from ._io import WriteBrep, WriteIges, WriteStep
from ._measurements import attach_measures
from ._select import Selection, size_hint

_m = px._px3
Shape = _m.Shape
FaceView = _m.FaceView
EdgeView = _m.EdgeView
VertexView = _m.VertexView
SolidView = _m.SolidView
TYPES = (Shape, SolidView, FaceView, EdgeView, VertexView)
for _cls in TYPES:
    _cls.__module__ = "planex.px3"


def _scope(id: str | None, kind: str) -> str:
    """the scope of a call: id=, or the kind and its next number"""
    if id is None:
        return px._NextId(kind)
    px._CheckUserId(id)
    return id


def _result(part: Shape) -> Any:
    """a part read from netgen's shape or a file: a planex Shape if it lies in one plane, else the px3.Shape"""
    return px._FromOCC(part) if part._IsPlanar() else part


def _selection(name: str, doc: str) -> property:
    return property(lambda self: Selection(getattr(self, name)), doc=doc)


# px3's classes on the own kernel, beside these until px3's calls move to them: the same attachments serve both
_own = px._px3own
OWN_TYPES = (_own.Shape, _own.SolidView, _own.FaceView, _own.EdgeView, _own.VertexView)


def _is_own(x):
    """a part, an element or a selection of elements on px3's own kernel"""
    return isinstance(x, OWN_TYPES) or (isinstance(x, Selection) and len(x) > 0 and isinstance(x[0], OWN_TYPES))


def _kernel(part):
    """the module of the kernel the part is on: the own for the own px3.Shape, else OCC's"""
    return _own if isinstance(part, _own.Shape) else _m

for _shape, _solid, _face, _edge, _vertex in (TYPES, OWN_TYPES):
    _shape.faces = _selection("_faces", "faces: Selection\n\nThe faces, each once, as views: a property set on them is "
                                        "the part's. Selecting takes propagate= as in 2D: part.faces(top, "
                                        "propagate=px.Tangent).")
    _shape.solids = _selection("_solids", "solids: Selection\n\nThe solids, each once, as views: a name set on one is the "
                                          "part's (netgen's material).")
    _shape.edges = _selection("_edges", "edges: Selection\n\nThe edges, each once, as views.")
    _shape.vertices = _selection("_vertices", "vertices: Selection\n\nThe vertices, each once, as views.")
    _solid.faces = _selection("_faces", "faces: Selection\n\nThe part's faces of this solid.")
    _solid.edges = _selection("_edges", "edges: Selection\n\nThe part's edges of this solid.")
    _solid.vertices = _selection("_vertices", "vertices: Selection\n\nThe part's vertices of this solid.")
    _face.edges = _selection("_edges", "edges: Selection\n\nThe shape's edges of this face.")
    _face.vertices = _selection("_vertices", "vertices: Selection\n\nThe shape's vertices of this face.")
    _edge.faces = _selection("_faces", "faces: Selection\n\nThe shape's faces that meet at this edge.")
    _edge.vertices = _selection("_vertices", "vertices: Selection\n\nThe edge's vertices.")
    _vertex.edges = _selection("_edges", "edges: Selection\n\nThe shape's edges that meet at this vertex.")


def _choose(self, *keys: Any, **options: Any) -> Selection:
    """part(...) chooses among the part's solids, faces, edges and vertices as a selection chooses: by id, by what lies
    under an id (part("Pad.1") is everything the pad still contributes), by glob, name, kind or nearness.

    Examples:
        part("Pad.1")
        part("**.Edge.*", kind="circle")
    """
    return Selection([*self._solids, *self._faces, *self._edges, *self._vertices])(*keys, **options)


for _shape in (Shape, _own.Shape):
    _shape.__call__ = _choose


def _chosen(part: Shape, what: Any) -> Any:
    """what Measure's name or to names in the part: a name, an id or a glob its elements, a selection its items"""
    if isinstance(what, str):
        named = [x for x in part() if x.name == what]
        what = Selection(named) if named else part(what)
    if isinstance(what, Selection):
        items = list(what)
        return items[0] if len(items) == 1 else items
    return what


def _target3(to: Any) -> Any:
    """what Measure's to= names, as the px3 call takes it"""
    if isinstance(to, Selection):
        to = list(to)
    if isinstance(to, list):
        return to[0] if len(to) == 1 else _m._Compound(to, None, "Measure")
    return _occ(to)


def _part_measure(self, name: Any = None, to: Any = None) -> dict:
    """Measure(name=None, to=None) -> dict

    The measures of the part, or of the solids, faces, edges and vertices name chooses, as a dict.

    Its keys: type (the kind: "solid", "compound", ...; of a face its surface, "plane", "cylinder", ...; of an edge its
    curve, "line", "arc", "circle", ...; of a vertex "point"), the counts solids (with solids), faces and edges, volume
    (with solids), area, length, center, inertia (the matrix about the center) and bounding_box; a line's direction; a
    circle's or arc's center, radius, angle and axis; a plane's normal and its section values Ih, Iv, Ihv, I1, I2 and
    principal_angle in the axes a sketch on it gets; a cylinder's, cone's, sphere's or torus's axis (a point on it and
    its direction) and radius (a torus also radius2, a cone half_angle). The center and inertia are of the volume,
    without solids of the area, without faces of the length. With to the measures between instead: distance, dx, dy,
    dz, the two nearest points, the angle between two directions (a line's, a plane's normal, an axis; 0 to 90 degrees;
    a line's to a plane is to the plane itself, 0 along it) and axis_distance between two axes.

    Args:
        name: None measures the whole part; an id, a glob or a name of its solids, faces, edges and vertices (as
            part(name) and part(name=name) choose), a view or a selection of them.
        to: a point (x, y, z), an id, a glob or a name of the part's elements, a part, a view or a selection, a
            planex object or netgen's shape.

    Raises:
        ValueError: name chooses nothing.

    Examples:
        part.Measure()["volume"]
        part.Measure("block.Face.1", to="block.Face.6")["distance"]
    """
    what = _chosen(self, self if name is None else name)
    if isinstance(self, _own.Shape):
        return _own._Measure(what, _chosen(self, to))
    return _m._Measure(what if isinstance(what, list) else _occ(what), _target3(_chosen(self, to)))


def _view_measure(self, to: Any = None) -> dict:
    """Measure(to=None) -> dict

    The measures of this solid, face, edge or vertex as a dict, as px3.Shape.Measure gives them; with to the measures
    between it and to.

    Args:
        to: a point (x, y, z), a part, a view or a selection, a planex object or netgen's shape.

    Examples:
        part.faces.Max(px.z)[0].Measure()["area"]
        part.faces[0].Measure(to=part.faces[-1])["angle"]
    """
    if isinstance(self, OWN_TYPES):
        return _own._Measure(self, to)
    return _m._Measure(self, _target3(to))


for _shape, *_views in (TYPES, OWN_TYPES):
    _shape.Measure = _part_measure
    for _cls in _views:
        _cls.Measure = _view_measure
for _cls in TYPES + OWN_TYPES:
    attach_measures(_cls)
for _cls in OWN_TYPES:
    _cls.__getattr__ = size_hint


def _copy(self, *, id: str | None = None):
    """Copy(*, id: str | None = None) -> px3.Shape

    The solid, face, edge or vertex on its own as a px3.Shape of its own (Shape.2), its ids in it as on the part
    (Shape.2.Box.1.Face.6); its properties come along; .ToPX() makes it a planex object.

    Args:
        id: the new part's id (part.id); default Shape and the next number.

    Examples:
        top = box.faces.Max(px.z)[0].Copy()
        lid = box.faces.Max(px.z)[0].Copy(id="lid")
    """
    return self._Copy(id)


for _view in (SolidView, FaceView, EdgeView, VertexView):
    _view.Copy = _copy


def Plot3d(self, **kwargs: Any) -> Any:
    """Draws the part in 3D, as px3.Plot3d(part, ...).

    Args:
        kwargs: px3.Plot3d's arguments (options, width, height, backend).

    Examples:
        part.Plot3d(options={"display": "faces"})
    """
    from ._plot3d import Plot3d as plot3d

    return plot3d(self, **kwargs)


def _repr_svg_(self):
    """a notebook shows the part as an isometric line drawing cropped to the part; a part without faces, or with more
    edges than px.config.max_preview_edges_3d, as text"""
    if not len(self._faces) or len(self._edges) > px.config.max_preview_edges_3d:
        return None
    from ._drawing import Drawing, Isometric

    return Drawing(self, Isometric, view_name="")._view_svg()


def Distance(self, target: Any, /) -> float:
    """The shortest distance to a point (x, y, z), another part or a face, edge or vertex of one, a planex object or
    netgen's shape.

    Args:
        target: what the distance is measured to.

    Examples:
        box.Distance((20, 0, 0))
        box.faces.Max(px.z)[0].Distance(other)
    """
    from netgen import occ

    if isinstance(target, (tuple, list)) and len(target) == 3 and all(isinstance(c, (int, float)) for c in target):
        target = occ.Vertex(occ.Pnt(*(float(c) for c in target)))
    elif hasattr(target, "ToOCCShape"):
        target = target.ToOCCShape()
    return self.ToOCCShape().Distance(target)


def ToPX(self) -> Any:
    """The part, or its solid, face, edge or vertex, as a planex object, read as px.FromOCC reads netgen's flat shape:
    its faces cleaned and glued, every edge with its properties.

    Returns:
        a planex Shape.

    Raises:
        ValueError: it does not lie in one plane.

    Examples:
        outline = part.faces.Max(px.z)[0].ToPX()
    """
    return px._FromOCC(self, call="ToPX")


for _cls in TYPES:
    _cls.Distance = Distance
    _cls.ToPX = ToPX
Shape.WriteStep = WriteStep
Shape.WriteBrep = WriteBrep
Shape.WriteIges = WriteIges
Shape.Plot3d = Plot3d
Shape._repr_svg_ = _repr_svg_


def _wrap(occ_shape: Any, kind: str = "OCC", id: str | None = None, merging: str | None = None) -> Shape:
    """netgen's OCC shape (or a list of them) as a px3.Shape, its parts' properties read from netgen's table, numbered
    under the reader's scope; with merging (the reading call's name) its faces on one surface merged"""
    scope = _scope(id, kind)
    part = _m._Part(occ_shape, scope)
    return part if merging is None else _m._MergedOnImport(part, scope, merging)


def _merging(merge_faces: bool | None, call: str) -> str | None:
    """the reading call's name where it merges the faces it reads: merge_faces=, else px.config.merge_faces_on_import"""
    return call if (px.config.merge_faces_on_import if merge_faces is None else merge_faces) else None


def FromOCC(source: Any, /, merge_faces: bool | None = None) -> Any:
    """px.FromOCC with planex2d-occ: netgen's shape or a px3.Shape, a planex Shape if it lies in one plane"""
    merging = _merging(merge_faces, "FromOCC")
    if not isinstance(source, Shape):
        return _result(_wrap(source, merging=merging))
    return _result(source if merging is None else _m._MergedOnImport(source, _scope(None, "OCC"), merging))


def Faces(faces: Any, /, tol: float | None = None, *, id: str | None = None) -> Any:
    """The faces joined: one shape per group of faces that share edges (one face stays a face, several make a shell);
    with tol, faces of several parts are sewn where their edges lie within tol. Names stay; the result stays a px3.Shape
    also when it lies in one plane (.ToPX() makes it a planex object).

    Args:
        faces: a selection of a shape's faces, a list of face views (also of several parts), or netgen's faces.
        tol: None joins only faces that share edges; a length sews edges that lie within it, the faces unchanged.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Faces.1).
    Raises:
        TypeError: an item is no face.
        ValueError: nothing to join, or tol is negative.

    Examples:
        px3.Faces(box.faces(top, propagate=px.Tangent))
        px3.Faces([*box.faces, *other.faces], tol=1e-6)
    """
    if any(isinstance(f, _own.FaceView) for f in faces):
        return _own._Faces(list(faces), tol, id)
    return _m._Faces([_occ(f) for f in faces] if isinstance(faces, list) else faces, tol, id)


def Wires(edges: Any, /, tol: float | None = None, *, id: str | None = None) -> Any:
    """The edges joined into wires where they meet at a vertex, or with tol where their ends lie within it; a compound
    of several wires if they do not all meet; a px3.Shape also when it lies in one plane (.ToPX() makes it a planex object).

    Args:
        edges: a selection of a shape's edges, a list of edge views (also of several parts), or netgen's edges.
        tol: None joins only edges that share vertices; a length joins ends that lie within it.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Wires.1).
    Raises:
        TypeError: an item is no edge.
        ValueError: nothing to join, or tol is negative.

    Examples:
        px3.Wires(box.faces.Max(px.z).edges)
    """
    if any(isinstance(e, _own.EdgeView) for e in edges):
        return _own._Wires(list(edges), tol, id)
    return _m._Wires(edges, tol, id)


def Join(parts: Any, /, tol: float | None = None, *, id: str | None = None) -> Any:
    """A join: surfaces sewn into one shell where their edges meet, or curves joined into wires where their ends meet.

    Nothing is cut and no surface changes: free edges that run along each other within tol become one edge. The faces
    and edges keep their properties.

    Args:
        parts: px3 parts, planar planex objects or netgen's shapes, as a list: surfaces or curves, not both.
        tol: the largest gap joined; None: the edges' own OpenCASCADE tolerance, at least 1e-7 of the parts' size.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Join.1).
    Raises:
        TypeError: an item is no px3.Shape or OCC shape.
        ValueError: a part is a solid, surfaces and curves mixed, or tol is negative.

    Examples:
        px3.Join([cap, tube])
        px3.Join([cap, tube], tol=1e-5)
    """
    if any(isinstance(p, _own.Shape) for p in parts):
        return _own._Join(parts, tol, id)
    return _m._Join([_occ(p) for p in parts], tol, id)



def Unify(parts: Any, /, multithreaded: bool = True, *, id: str | None = None) -> Any:
    """The union of the parts, one part; each face, edge and vertex keeps its properties; a px3.Shape also when it lies in
    one plane.

    Args:
        parts: px3 parts, their faces, or netgen's shapes, as a list.
        multithreaded: True runs OCC's boolean on several threads.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Unify.1).
    Examples:
        px3.Unify([box, px3.Cylinder((5, 10, 5), 2, 3)])
    """
    return _m._Unify(parts, multithreaded, id)


def Intersect(parts: Any, /, multithreaded: bool = True, *, id: str | None = None) -> Any:
    """What all the parts have in common, one part with their properties; a px3.Shape also when it lies in one plane.

    Args:
        parts: px3 parts or netgen's shapes, as a list.
        multithreaded: True runs OCC's boolean on several threads.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Intersect.1).
    Examples:
        px3.Intersect([box, px3.Sphere((5, 10, 2.5), 6)])
    """
    return _m._Intersect(parts, multithreaded, id)


def Subtract(parts: Any, /, multithreaded: bool = True, *, id: str | None = None) -> Any:
    """The first part without the others, with the properties of all; a px3.Shape also when it lies in one plane.

    Args:
        parts: px3 parts or netgen's shapes, as a list, the part to cut first.
        multithreaded: True runs OCC's boolean on several threads.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Subtract.1).
    Examples:
        px3.Subtract([box, px3.Cylinder((5, 10, 0), 2, 5), px3.Cylinder((2, 2, 0), 1, 5)])
    """
    return _m._Subtract(parts, multithreaded, id)


def Glue(parts: Any, /, multithreaded: bool = True, *, id: str | None = None) -> Any:
    """The parts as one part where they touch or overlap: every piece kept (an overlap a solid of its own), the faces
    they share shared, so a mesh is conforming there; each keeps its properties.

    A curve lying on a face splits the face along it and stays whole: its stretches off the faces are free edges.

    Args:
        parts: px3 parts or netgen's shapes, as a list.
        multithreaded: True runs OCC's boolean on several threads.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Glue.1).
    Examples:
        px3.Glue([box, px3.Box((10, 0, 0), 5, 20, 5)])
        px3.Glue([housing, px3.Develop(label, housing.faces(kind="cylinder")[0])])
    """
    return _m._Glue(parts, multithreaded, id)


def Compound(parts: Any, /, *, id: str | None = None) -> Any:
    """The parts together as one part, nothing cut or shared; each keeps its properties.

    Args:
        parts: px3 parts or netgen's shapes, as a list.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Compound.1).
    Examples:
        px3.Compound([box, px3.Box((20, 0, 0), 1, 1, 1)])
    """
    return _m._Compound(parts, id)


def _part_arg(part, call):
    """a px3.Shape as it is, a px3.Part as its body; a planar planex object or netgen's shape as a px3.Shape"""
    if isinstance(part, (Shape, _own.Shape)):
        return part
    if hasattr(part, "_shape3"):
        return part._shape3
    try:
        return _wrap(_occ(part))
    except TypeError:
        raise TypeError(f"{call}(part): {part!r} is no px3.Shape, planex object or OCC shape") from None


def _count(count, call, name):
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise ValueError(f"{call}: {name} = {count!r}; a count is a whole number of at least 1")
    return count


def _offsets(step, count, call, name):
    """the distances (or angles) of the instances from the part, its 0 first: one step, or a list of count - 1 steps"""
    steps = list(step) if isinstance(step, (list, tuple)) else [step] * (count - 1)
    if len(steps) != count - 1:
        raise ValueError(f"{call}({name}=): {len(steps)} steps for {count} instances; a list holds one step less than the "
                         "count")
    out = [0.0]
    for s in steps:
        if not math.isfinite(s) or s == 0:
            raise ValueError(f"{call}({name}=): a step of {s}; a step is finite and not 0")
        out.append(out[-1] + s)
    return out


def _unit(direction, call, name):
    """a unit direction from (dx, dy, dz), a straight edge of a px3.Shape or a straight px.Wire"""
    if isinstance(direction, (EdgeView, _own.EdgeView, px.Wire)):
        direction = _axis(direction, None, f"{call}({name})")[1]
    if not _is_point(direction):
        raise TypeError(f"{call}({name}): a direction (dx, dy, dz), a straight edge of a px3.Shape or a straight px.Wire")
    length = math.sqrt(sum(c * c for c in direction))
    if length == 0:
        raise ValueError(f"{call}({name}): the direction is (0, 0, 0)")
    return tuple(c / length for c in direction)


def _shifts(direction, count, spacing, reverse, call, n):
    """the moves of the instances along one direction, the part's (0, 0, 0) first"""
    d = _unit(direction, call, "dir" + n)
    sign = -1.0 if reverse else 1.0
    return [tuple(sign * s * c for c in d) for s in _offsets(spacing, _count(count, call, "count" + n), call, "spacing" + n)]


def _is_step(x, grid):
    return isinstance(x, int) if not grid else isinstance(x, (tuple, list)) and len(x) == 2 and all(isinstance(v, int) for v in x)


def _skipped(skip, sizes, call):
    """the instances left out as (i, j), j = 0 along one direction; the part itself (0, 0) stays"""
    if skip is None:
        return set()
    grid = len(sizes) == 2
    out = set()
    for step in [skip] if _is_step(skip, grid) else skip:
        if not _is_step(step, grid):
            raise TypeError(f"{call}(skip=): {step!r}; an instance is " + ("(i, j) in a grid" if grid else "its step i"))
        key = tuple(step) if grid else (step, 0)
        if not all(0 <= k < n for k, n in zip(key, sizes)):
            raise ValueError(f"{call}(skip=): {step!r} is no instance; the steps run from 0 to the count - 1")
        if key == (0, 0):
            raise ValueError(f"{call}(skip=): {step!r} is the part itself, which stays")
        out.add(key)
    return out


def LinearPattern(part: Any, dir: Any, count: int, spacing: Any, /, dir2: Any = None, count2: int | None = None,
                  spacing2: Any = None, reverse: bool = False, reverse2: bool = False, skip: Any = None,
                  unify: bool = True, id: str | None = None) -> Any:
    """A rectangular pattern: the part and its copies along dir, with dir2 a grid, united into one part.

    The count includes the part itself. The union is one boolean over all instances, so overlapping copies fuse at once.

    Args:
        part: a px3.Shape (a planar planex object or netgen's shape is taken as one).
        dir: the direction, (dx, dy, dz), a straight edge of a px3.Shape or a straight px.Wire.
        count: the number of instances along dir, the part included.
        spacing: the distance between neighbours along dir, or a list of count - 1 distances.
        dir2: a second direction for a grid; dir2, count2 and spacing2 go together.
        count2: the number of instances along dir2.
        spacing2: the distance along dir2, or a list of count2 - 1 distances.
        reverse: True runs the pattern against dir.
        reverse2: True runs it against dir2.
        skip: instances left out by their step, i along dir, (i, j) in a grid; one or a list; the part itself is 0
            or (0, 0) and stays.
        unify: True unites the instances into one part; False gives them as one compound part, nothing fused.

        id: the pattern's scope; the copy at step i has id.i in front of the part's ids, in a grid id.i.j, as a
            sketch's pattern names its copies (LinearPattern.1.2.Box.1.Face.6); the part itself keeps its ids; default
            the call's kind and a number, counted across the session.
    Raises:
        TypeError: dir2, count2 and spacing2 not given together, or an argument of another form.
        ValueError: a count below 1, a single instance, a list of steps of the wrong length, a step of 0, a direction of
            zero length, or a skip of the part itself or of no instance.

    Examples:
        px3.LinearPattern(boss, (1, 0, 0), 5, 20)
        px3.LinearPattern(pin, (1, 0, 0), 4, 10, (0, 1, 0), 3, 8, skip=[(1, 1), (2, 1)])
    """
    call = "LinearPattern"
    part = _part_arg(part, call)
    if (dir2 is None) != (count2 is None) or (dir2 is None) != (spacing2 is None):
        raise TypeError(f"{call}: dir2, count2 and spacing2 go together")
    rows = _shifts(dir, count, spacing, reverse, call, "")
    columns = [(0.0, 0.0, 0.0)] if dir2 is None else _shifts(dir2, count2, spacing2, reverse2, call, "2")
    if len(rows) * len(columns) < 2:
        raise ValueError(f"{call}: a single instance; a pattern has at least 2")
    left_out = _skipped(skip, (len(rows),) if dir2 is None else (len(rows), len(columns)), call)
    scope = _scope(id, call)
    copies = [part if (i, j) == (0, 0) else
              part._TranslatedInstance(f"{scope}.{i}" if dir2 is None else f"{scope}.{i}.{j}", tuple(a + b for a, b in zip(row, column)))
              for i, row in enumerate(rows) for j, column in enumerate(columns) if (i, j) not in left_out]
    return _kernel(part)._Unify(copies, True, None, scope) if unify else _kernel(part)._Compound(copies, None, scope)


def CircularPattern(part: Any, axis: Any, count: int, /, angle: Any = px.Auto, skip: Any = None,
                    unify: bool = True, id: str | None = None) -> Any:
    """A circular pattern: the part and its copies turned about the axis, united into one part.

    The count includes the part itself. The union is one boolean over all instances, so overlapping copies fuse at once.

    Args:
        part: a px3.Shape (a planar planex object or netgen's shape is taken as one).
        axis: a straight edge of a px3.Shape, a straight px.Wire, or a point and a direction ((x, y, z), (dx, dy, dz)).
        count: the number of instances, the part included.
        angle: the degrees between neighbours, right-handed about the axis direction (an edge runs from its start to its
            end), or a list of count - 1 steps; px.Auto spreads them evenly round the full circle.
        skip: instances left out by their step i, one or a list; the part itself is 0 and stays.
        unify: True unites the instances into one part; False gives them as one compound part, nothing fused.

        id: the pattern's scope; the copy at step i has id.i in front of the part's ids, as a sketch's pattern names
            its copies (CircularPattern.1.2.Box.1.Face.6); the part itself keeps its ids; default the call's kind and a
            number, counted across the session.
    Raises:
        TypeError: an argument of another form.
        ValueError: a count below 2, a list of steps of the wrong length, a step of 0, an axis direction of zero length,
            a curved axis edge, or a skip of the part itself or of no instance.

    Examples:
        px3.CircularPattern(bolt, ((0, 0, 0), (0, 0, 1)), 6)
        px3.CircularPattern(blade, ((0, 0, 0), (0, 0, 1)), 4, angle=30, skip=2)
    """
    import planex as pl

    call = "CircularPattern"
    part = _part_arg(part, call)
    if isinstance(axis, str) or (isinstance(axis, type(pl.H)) and axis in (pl.H, pl.V)):
        raise TypeError(f"{call}(axis): a straight edge of a px3.Shape, a straight px.Wire or a point and a direction, e.g. "
                        "((0, 0, 0), (0, 0, 1))")
    point, direction = _axis(axis, None, call)
    direction = _unit(direction, call, "axis")
    if _count(count, call, "count") < 2:
        raise ValueError(f"{call}: a single instance; a pattern has at least 2")
    turns = _offsets(360.0 / count if angle is px.Auto else angle, count, call, "angle")
    left_out = _skipped(skip, (count,), call)
    scope = _scope(id, call)
    copies = [part if i == 0 else part._RotatedInstance(f"{scope}.{i}", point, direction, a)
              for i, a in enumerate(turns) if (i, 0) not in left_out]
    return _kernel(part)._Unify(copies, True, None, scope) if unify else _kernel(part)._Compound(copies, None, scope)


def Split(self, cutter: Any, /, *, id: str | None = None) -> list:
    """Cuts the part by the cutter into one part per piece; each solid (or connected surface, or curve) splits on its own.

    What the cutter does not separate stays as it is; the pieces keep the part's properties, the cut faces the cutter's.
    Curves lying on the part's faces split those faces where they separate them: a surface part comes back as its
    pieces, a solid as one piece with its faces split (as Imprinted). Where the cutter separates nothing, a warning says
    so.

    Args:
        cutter: a plane (px.Plane, px.XY, ...) or a flat face (of a part, netgen's, or a px.Face), which cuts along its
            whole plane; a surface part, a curved face or netgen's shape, which cuts where it reaches; curves lying on
            the part's faces (px3.Develop, px3.Projection), which split those faces.
        id: the scope of the split: piece k is the part id.k; the faces, edges and vertices the cut makes are numbered
            under it; default the call's kind and a number, counted across the session (Split.1).

    Returns:
        a list of px3.Shape, also for a piece in one plane, in the order of the pieces' bounding box centres (x, then y,
        then z; a B-spline, fillet or offset face counts with the box of its edges); this part is not changed. A face
        split into pieces numbers them in the same order (Box.1.Face.6.1, Box.1.Face.6.2).

    Examples:
        bottom, top = part.Split(px.Plane(px.XY, (0, 0, 5)))
        pieces = part.Split(skin)
    """
    return list(_kernel(self)._Split(self, cutter if _kernel(self) is _own else _occ(cutter), id))


def Trim(self, cutter: Any, *, keep_closest_to: Any = None, remove_closest_to: Any = None, keep_largest: bool = False,
         keep_smallest: bool = False, keep_left: bool = False, keep_right: bool = False, id: str | None = None) -> Any:
    """Cuts the part by the cutter and keeps the pieces the one option given chooses, of each solid (or connected surface,
    or curve) on its own.

    What the cutter does not separate stays as it is; curves lying on a surface part's faces cut it where they separate
    it. Where the cutter separates nothing, a warning says so and the part comes back as it is.

    Args:
        cutter: a plane (px.Plane, px.XY, ...) or a flat face (of a part, netgen's, or a px.Face), which cuts along its
            whole plane; a surface part, a curved face or netgen's shape, which cuts where it reaches; curves lying on
            the part's faces (px3.Develop, px3.Projection), which split those faces.
        keep_closest_to: keeps the piece whose bounding box centre is closest to this point (x, y, z); a B-spline,
            fillet or offset face counts with the box of its edges.
        remove_closest_to: removes the piece whose bounding box centre is closest to this point and keeps the others.
        keep_largest: keeps the piece of the largest volume (area for a surface, length for a curve).
        keep_smallest: keeps the piece of the smallest volume, area or length.
        keep_left: keeps the pieces on the side the cutter's normal points to (a plane's normal, a face's outward normal).
        keep_right: keeps the pieces on the other side.

    Returns:
        a new px3.Shape, also when it lies in one plane; this one is not changed.

        id: the scope of the faces, edges and vertices the trim makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Trim.1); the faces it only changes keep their ids.
    Raises:
        ValueError: not exactly one option is given; keep_left or keep_right with no piece on that side, or with
            curves as the cutter.
        TypeError: the cutter or the point has the wrong form.

    Examples:
        part.Trim(px.Plane(px.XY, (0, 0, 5)), keep_left=True)
        part.Trim(skin, keep_closest_to=(0, 0, 10))
    """
    return _kernel(self)._Trim(self, cutter if _kernel(self) is _own else _occ(cutter), keep_closest_to, remove_closest_to,
                               keep_largest, keep_smallest, keep_left, keep_right, id)


def Imprinted(self, curves: Any, /, *, id: str | None = None) -> Any:
    """The part with its faces split along the curves lying on them, as one part.

    A face splits where a curve separates it (border to border, or a closed loop); a curve ending inside a face and the
    stretches of a curve off the faces leave nothing. The new edges take the curves' properties. Where the curves split
    no face, a warning says so and the part comes back as it is.

    Args:
        curves: a px3 shape of curves lying on the part's faces, e.g. from px3.Develop or px3.Projection.
        id: the scope of the faces, edges and vertices the imprint makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Imprint.1); the faces it does not split keep their ids.

    Returns:
        a new px3.Shape; this one is not changed.

    Raises:
        ValueError: the curves have faces (Split and Trim cut with those).

    Examples:
        labelled = can.Imprinted(px3.Develop(label, can.faces(kind="cylinder")[0]))
    """
    return _kernel(self)._Imprint(self, curves if _kernel(self) is _own else _occ(curves), id)


def Imprint(part: Any, curves: Any, /, *, id: str | None = None) -> Any:
    """The part with its faces split along the curves lying on them, as one part: part.Imprinted(curves).

    Args:
        part: the px3 part whose faces the curves split.
        curves: a px3 shape of curves lying on the part's faces, e.g. from px3.Develop or px3.Projection.
        id: the scope of the faces, edges and vertices the imprint makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Imprint.1).

    Returns:
        a new px3.Shape; the part is not changed.

    Examples:
        px3.Imprint(can, px3.Develop(label, can.faces(kind="cylinder")[0]))
    """
    return part.Imprinted(curves, id=id)


for _shape in (Shape, _own.Shape):
    _shape.Split = Split
    _shape.Trim = Trim
    _shape.Imprinted = Imprinted


def RemoveFaces(part: Any, faces: Any, /, keep: Any = None, *, id: str | None = None) -> Any:
    """Remove faces (defeaturing): the faces taken away and the gap closed by extending their neighbours until they meet.

    A fillet goes back to a sharp edge, a hole or a boss goes away. With keep=, the faces to remove grow from the given
    ones across edges up to the faces to keep, so one face of a boss and the face it stands on remove the whole boss.
    The faces that stay keep their properties.

    Args:
        part: a px3.Shape with solids.
        faces: faces of the part, a selection of them or a list.
        keep: faces of the part that stay and bound the growing; without them only the given faces go.

        id: the scope of the faces, edges and vertices the feature makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (RemoveFaces.1); the faces it only changes keep their ids.
    Raises:
        TypeError: a face of another kind.
        ValueError: a face of another part or both to remove and to keep, a part without solids, faces to remove that
            reach every face not kept, or faces whose neighbours do not meet when extended (named).

    Examples:
        px3.RemoveFaces(part, part.faces(kind="cylinder"))
        px3.RemoveFaces(part, boss_side, keep=floor)
    """
    return _kernel(part)._RemoveFaces(part, faces, [] if keep is None else keep, id)



def _faces_of(part, group):
    """a group as the part's faces: a face, a selection, an id or a name, or a list of them"""
    faces = []
    for g in [group] if isinstance(group, (str, FaceView, _own.FaceView)) else group:
        if not isinstance(g, str):
            faces.append(g)
        elif any(f.name == g for f in part.faces):
            faces.extend(part.faces(name=g))
        else:
            faces.extend(part.faces(g))
    return faces


def MergeFaces(part: Any, groups: Any = None, /, *, id: str | None = None) -> Any:
    """Merge faces that lie on one surface and touch into one face: a new part.

    OpenCASCADE's Boolean operations leave the faces of two parts on one surface apart, and parts read from other CAD
    often have them so; px3's Booleans, Split and Trim merge them themselves, MergeFaces does it on request. Each group
    becomes one face with the outline its faces had together: the edges around stay as they are, the merged face takes
    the first face's id and its faces' names, colors and settings (the first face's where several have one). Faces on
    one plane, cylinder, cone, sphere, torus or free-form surface (one surface object, as the pieces of a loft's side)
    merge; the result is checked (OpenCASCADE's check, no open edge, the same volume), and the part itself stays as it
    was.

    Args:
        part: a px3.Shape.
        groups: one group or a list of groups; a group is a selection of the part's faces, a list of faces, or their
            ids or names. None merges every set of touching faces on one surface, except across an edge where the part
            touches itself (an edge other faces hold too).

        id: the scope of the faces, edges and vertices the call makes; default MergeFaces.1, MergeFaces.2, ...
    Raises:
        ValueError: a group's faces do not lie on one surface or do not touch along an edge, hold an edge where the part
            touches itself, or seams that do not line up (named).

    Examples:
        px3.MergeFaces(px3.FromStep("bracket.step"))
        px3.MergeFaces(part, part.faces(kind="cylinder"))
    """
    if groups is not None:
        one = isinstance(groups, (str, FaceView, _own.FaceView, Selection)) or not any(isinstance(g, (list, tuple, Selection)) for g in groups)
        groups = [_faces_of(part, g) for g in ([groups] if one else groups)]
    if isinstance(part, _own.Shape):
        return _own._MergeFaces(part, groups, id)
    return _m._MergeFaces(part, groups, id)


class _Flag:
    """a typed flag of px3's calls, shown by its name"""

    def __init__(self, name):
        self._name = name

    def __repr__(self):
        return "px3." + self._name


DevelopH = _Flag("DevelopH")
DevelopV = _Flag("DevelopV")
DevelopHV = _Flag("DevelopHV")
DevelopVH = _Flag("DevelopVH")
class _NormalFlag(_Flag):
    """px3.Normal: a flag; called with a face, the face's normal at the point nearest where a direction is taken"""

    def __call__(self, face):
        from ._partcurves import _NormalOf

        return _NormalOf(face)


Normal = _NormalFlag("Normal")
Ratio = _Flag("Ratio")
Vertices = _Flag("Vertices")
_MODES = {DevelopH: "H", DevelopV: "V", DevelopHV: "HV", DevelopVH: "VH"}


def _planar(obj, call, vertices):
    """obj's edges (with vertices=True a sketch's construction vertices too) as netgen's OCC shape and its plane; faces
    raise"""
    from netgen import occ

    if isinstance(obj, px.EdgeView):
        obj = obj.Wire()
    if isinstance(obj, px.Face) or (isinstance(obj, px.Shape) and len(obj.faces)):
        done = {"Develop": "developed", "Projection": "projected"}[call]
        raise TypeError(f"{call}: faces are not {done}; pass their outlines as wires")
    if not hasattr(obj, "ToOCCWires"):
        raise TypeError(f"{call}: {obj!r} is no wire, edge, sketch or Shape of wires")
    plane = px.Plane(obj)
    if not vertices:
        return obj.ToOCCWires(), plane
    if not hasattr(obj, "points"):
        raise TypeError(f"{call}(vertices=True): a sketch's vertices; {obj!r} is no sketch")
    parts = [obj.ToOCCWires()] if obj.Wires() else []
    for point_id, hv in obj.points.items():
        vertex = occ.Vertex(occ.Pnt(*plane.ToXYZ(hv)))
        # a point without a name is named by its id, so that the developed vertex tells which point it is
        name = obj(point_id).name
        vertex.name = point_id if name is None else name
        parts.append(vertex)
    return occ.Compound(parts), plane


def _one_face(face, call):
    if isinstance(face, Selection):
        if len(face) != 1:
            raise ValueError(f"{call}: the selection has {len(face)} faces; give one")
        return face[0]
    return face


def Develop(obj: Any, face: Any, /, *flags: Any, origin: Any = None, vertices: bool = False, id: str | None = None) -> Any:
    """Develops a planar object onto a surface of revolution (a cylinder, cone, sphere, torus or revolved profile): its
    edges are laid onto the surface, lengths kept where the surface allows.

    The object's plane meets the surface at the point nearest its origin (origin= moves it); h and v follow the plane's
    axes as they lie on the surface there, and the object reads the right way round from the side the plane's normal
    points to. On a cylinder and a cone the development is exact. Other surfaces stretch: px3.DevelopHV (the default
    there) lays h along the origin's circle, then v along the profile; px3.DevelopVH v along the profile, then h along
    the circle at that height; px3.DevelopH h along the circle and v along the axis; px3.DevelopV v along the profile
    and h projected onto the circle. The result stays on the whole surface, also past the face's edges and around
    more than once, each edge with its name. On a cylinder the curves are exact (a line along the axis a line, around
    it an arc); elsewhere they lie within 1e-9 of the result's size of their exact form, at least 1e-9 and at most
    1e-7.

    Args:
        obj: a Wire, an edge, a Sketch or QuickSketch (its drawn edges), or a Shape of wires.
        face: the support: a face of a px3.Shape (or a selection of one), or netgen's face.
        flags: one of px3.DevelopH, px3.DevelopV, px3.DevelopHV, px3.DevelopVH.
        origin: the point (x, y, z) whose nearest point on the surface the plane's origin goes to; default the plane's
            origin.
        vertices: True develops a sketch's construction vertices too (its points with ids, sk.Vertex), each as a
            vertex named by its name, else its id: hole positions on a pipe (vertices(name="hole_1")).

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Develop.1).
    Raises:
        TypeError: a face or anything else that is no wire, edge, sketch or Shape of wires; a support that is no face.
        ValueError: a face that is no surface of revolution; an origin on the axis; the object running past a cone's
            apex, a sphere's pole or the end of a revolved profile.

    Examples:
        px3.Develop(sketch, pipe.faces(kind="cylinder"))
        px3.Develop(sketch, dome.faces(kind="sphere"), px3.DevelopVH)
    """
    if len(flags) > 1 or any(f not in _MODES for f in flags):
        raise TypeError("Develop: one flag of px3.DevelopH, px3.DevelopV, px3.DevelopHV, px3.DevelopVH")
    face = _one_face(face, "Develop")
    if isinstance(face, _own.FaceView):
        if flags or vertices:
            raise NotImplementedError("px3.Develop with a flag or vertices=True is not on px3's own kernel yet")
        return _own._Develop(_own_wires(obj, "Develop"), face, None if origin is None else tuple(origin), id)
    edges, plane = _planar(obj, "Develop", vertices)
    return _m._Develop(edges, plane, face, _MODES[flags[0]] if flags else "", origin, id)


def Projection(obj: Any, face: Any, /, direction: Any = None, nearest: bool = True, vertices: bool = False, *, id: str | None = None) -> Any:
    """Projects a planar object onto a face: along a direction, by default the normal of the object's plane, or along
    the face's own normals (direction=px3.Normal). The result lies on the face, each edge with its name; a px3.Shape
    also on a flat face (.ToPX() makes it a planex object).

    Args:
        obj: a Wire, an edge, a Sketch or QuickSketch (its drawn edges), or a Shape of wires.
        face: a face of a px3.Shape (or a selection of one), or netgen's face.
        direction: (x, y, z), any direction that leaves the object's plane; px3.Normal for the face's normals.
        nearest: True keeps where the face is hit nearest the object's plane (the front of a cylinder); False every
            piece hit.
        vertices: True projects a sketch's construction vertices too (its points with ids, sk.Vertex), each as a
            vertex named by its name, else its id.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Projection.1).
    Raises:
        TypeError: a face or anything else that is no wire, edge, sketch or Shape of wires.
        ValueError: a direction in the object's plane; a projection that misses the face.

    Examples:
        px3.Projection(sketch, pipe.faces(kind="cylinder"))
        px3.Projection(sketch, pipe.faces(kind="cylinder"), direction=px3.Normal)
    """
    face = _one_face(face, "Projection")
    if isinstance(face, _own.FaceView):
        return _own_projection(obj, face, direction, nearest, vertices, id)
    edges, plane = _planar(obj, "Projection", vertices)
    normals = direction is Normal
    return _m._Projection(edges, plane, face, None if normals else direction, normals, nearest, id)


def _own_projection(obj, face, direction, nearest, vertices, id):
    """px3.Projection onto a face of an own part: the object's planex wires projected on the own kernel"""
    if direction is Normal:
        raise NotImplementedError("px3.Projection along the face's normals (px3.Normal) is not on px3's own kernel yet; give "
                                  "direction=(x, y, z) or none (the object plane's normal)")
    if vertices:
        raise NotImplementedError("px3.Projection(vertices=True) is not on px3's own kernel yet")
    return _own._Projection(_own_wires(obj, "Projection"), face, None if direction is None else tuple(direction), bool(nearest), id)


def _own_wires(obj, call):
    """a planar object's planex wires, for the own Develop and Projection; faces raise"""
    if isinstance(obj, px.EdgeView):
        obj = obj.Wire()
    if isinstance(obj, px.Face) or (isinstance(obj, px.Shape) and len(obj.faces)):
        done = {"Develop": "developed", "Projection": "projected"}[call]
        raise TypeError(f"{call}: faces are not {done}; pass their outlines as wires")
    if isinstance(obj, px.Wire):
        return [obj]
    if hasattr(obj, "Wires"):
        return list(obj.Wires())
    raise TypeError(f"{call}: {obj!r} is no wire, edge, sketch or Shape of wires")



def _as_shape(x):
    return x if isinstance(x, px.Shape) else px.Glue([x])


def _direction(start, end):
    return tuple(b - a for a, b in zip(start, end))


def _axis(axis, profile, call):
    """the axis as a point and a direction in 3D"""
    import planex as pl

    if isinstance(axis, Selection):
        if len(axis) != 1:
            raise ValueError(f"{call}(axis): the selection has {len(axis)} elements; an axis is one straight edge")
        axis = axis[0]
    if isinstance(axis, type(pl.H)) and axis in (pl.H, pl.V):
        if not hasattr(profile, "ToXYZ"):
            raise TypeError(f"{call}(axis): px.H and px.V are the profile's plane's, and edges have none of their own; give a line or a "
                            "point and a direction")
        origin = profile.ToXYZ((0, 0))
        return origin, _direction(origin, profile.ToXYZ((1, 0) if axis == pl.H else (0, 1)))
    if isinstance(axis, str):
        if not isinstance(profile, (pl.Sketch, pl.QuickSketch)):
            raise TypeError(f"{call}(axis): an id names a line of a sketch, and the profile is no sketch; give the line itself")
        axis = profile(axis).Wire()
    if isinstance(axis, (EdgeView, _own.EdgeView)):
        if axis.kind != "line":
            raise ValueError(f"{call}(axis): the edge is a {axis.kind}, not a straight line")
        return axis.start, _direction(axis.start, axis.end)
    if isinstance(axis, pl.Wire):
        if len(axis.edges) != 1 or not isinstance(axis.edges[0].edge, pl.LineEdge):
            raise ValueError(f"{call}(axis): the axis wire is no single straight line")
        start, end = axis.ToXYZ([axis.edges[0].start, axis.edges[0].end])
        return start, _direction(start, end)
    if isinstance(axis, (tuple, list)) and len(axis) == 2:
        return axis[0], axis[1]
    raise TypeError(f"{call}(axis): the axis is a line (a sketch's line id, px.H, px.V, a straight px.Wire, a straight edge of "
                    "a px3.Shape) or a point and a direction, e.g. ((0, 0, 0), (0, 0, 1))")


def _has_faces(profile):
    if isinstance(profile, (_own.Shape, Selection)):
        return len(profile.faces if isinstance(profile, _own.Shape) else [f for f in profile if isinstance(f, _own.FaceView)]) > 0
    return isinstance(profile, (px.Face, _own.FaceView)) or (isinstance(profile, px.Shape) and len(profile.faces) > 0)


def Revolve(profile: Any, axis: Any, angle: float = 360, angle2: float = 0, solid: bool = True, *, id: str | None = None) -> Any:
    """A revolve: the profile turned about the axis into a solid, or a surface.

    The solid has the name, maxh and color of the profile's face; each side face the properties of its profile edge; the
    end faces of a turn below 360 degrees the color and maxh of the face. With solid=False a sketch or wire turns as it
    is into a surface (a face still gives a solid).

    Its faces are listed and numbered under its scope: start cap, the sides in the profile's edge order, end cap.

    Args:
        profile: edges of a px3.Shape end to end, in any order (closed and flat for a solid; for a surface also in no
            plane), or a planar profile: a Face, a Shape with faces, a Sketch or QuickSketch, or a flat px3.Shape, face or
            selection of one face (read exactly, as its ToPX() reads it); with solid=False also a Wire.
        axis: a line (a sketch's line id, px.H or px.V of the profile's plane, a straight px.Wire, a straight edge of a
            px3.Shape) or a point and a direction ((x, y, z), (dx, dy, dz)).
        angle: degrees one way about the axis, right-handed about its direction (a line runs from its start to its end,
            px.H and px.V along +h and +v).
        angle2: degrees the other way.
        solid: True makes a sketch's closed regions its faces first and gives a solid; False turns its wires into a
            surface.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Revolve.1).
    Raises:
        TypeError: profile or axis has another form.
        ValueError: a negative angle, angles together outside (0, 360], an axis direction of zero length, a curved axis
            edge, an axis along the profile's normal (the profile would turn within its own plane), or a profile on
            both sides of the line where it would turn along its own plane (the axis itself where the axis lies in it).

    Examples:
        px3.Revolve(sketch, px.V)
        px3.Revolve(face, ((0, 0, 0), (0, 1, 0)), 90, 45)
        px3.Revolve(sketch, px.V, solid=False)
    """
    return _revolve(_m, profile, axis, angle, angle2, solid, id=id)


def _revolve(kernel, profile, axis, angle=360, angle2=0, solid=True, *, id=None):
    """px3.Revolve on the kernel's module"""
    profile = _profile(kernel, profile, solid, "Revolve")
    point, direction = _axis(axis, profile, "Revolve")
    if solid or _has_faces(profile):
        return kernel._Revolve(profile, point, direction, angle, angle2, id)
    return kernel._RevolvedSurface(_occ_wires(profile) if kernel is _m else profile, point, direction, angle, angle2, id)


def _occ_wires(profile):
    return profile.ToOCCWires() if hasattr(profile, "ToOCCWires") else [profile.ToOCCShape()]


def _profile(kernel, profile, solid, call):
    """a revolve's or sweep's profile as planex shapes; edges of px3 shapes as one chain: closed and flat for a solid"""
    views = (EdgeView, _own.EdgeView)
    edges = [profile] if isinstance(profile, views) else profile if isinstance(profile, (list, tuple, Selection)) else ()
    if not len(edges) or not all(isinstance(e, views) for e in edges):
        return profile if kernel is not _m and _is_own(profile) else _m._Profile(profile, call)
    if kernel is not _m:
        return kernel._EdgesProfile(list(edges), solid, call)
    wire = _chained(list(edges)) if len(edges) > 1 else _m._Wires(edges[0])
    if not solid:
        return wire
    ends = [tuple(_m._PointAlong(e, t)[0]) for e in edges for t in (0.0, 1.0)]
    tol = _chain_tol([(ends[k], ends[k + 1]) for k in range(0, len(ends), 2)], None)
    if any(sum(math.dist(p, q) <= tol for q in ends) % 2 for p in ends):
        raise ValueError(f"{call}(profile): the edges do not close; give a closed chain, or solid=False")
    return _m._Profile(wire, call)


def RevolvedCut(target: Any, profile: Any, axis: Any, angle: float = 360, angle2: float = 0, *, id: str | None = None) -> Shape:
    """A revolved cut: the target solid minus the profile turned about the axis.

    The target's faces keep their properties; the cut's faces bring those of the profile as in px3.Revolve.

    Args:
        target: a px3.Shape or netgen's OCC solid.
        profile: a closed flat chain of edges of a px3.Shape, or a closed planar profile: a Face, a Shape with faces, a
            Sketch or QuickSketch, or a flat px3.Shape,
            face or selection of one face (read exactly, as its ToPX() reads it).
        axis: a line or a point and a direction, as px3.Revolve takes it.
        angle: degrees one way about the axis, right-handed about its direction.
        angle2: degrees the other way.

        id: the scope of the faces, edges and vertices the cut makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (RevolvedCut.1); the faces it only changes keep their ids.
    Raises:
        TypeError: target, profile or axis has another form.
        ValueError: as px3.Revolve; a target without a solid; a cut that removes nothing or everything.

    Examples:
        px3.RevolvedCut(shaft, ring_sketch, px.V)
    """
    profile = _profile(_kernel(target), profile, True, "RevolvedCut")
    point, direction = _axis(axis, profile, "RevolvedCut")
    return _kernel(target)._RevolvedCut(target, profile, point, direction, angle, angle2, id)




def Shell(part: Any, faces: Any, t: float, /, outside: float = 0.0, others: Any = None, corners: Any = px.Sharp, *,
          id: str | None = None) -> Shape:
    """A shell: the part hollowed out to walls of thickness t, the given faces removed.

    The walls go t into the material, so the outer size stays; outside= adds material outside as well. Faces that keep
    their properties keep them; the inner walls have none.

    Args:
        part: a px3.Shape.
        faces: the faces to remove (the openings), faces of the part, a selection or a list; none gives a closed hollow.
        t: the wall thickness inward.
        outside: the thickness added outside; default 0.
        others: (face, thickness) pairs, faces whose walls have a thickness of their own.
        corners: px.Sharp (the default) or px.Round, the outer corners where walls grow outward.

        id: the scope of the faces, edges and vertices the feature makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Shell.1); the faces it only changes keep their ids.
    Raises:
        TypeError: a face of another kind or part, corners neither px.Sharp nor px.Round.
        ValueError: a thickness not positive, OCC cannot make the walls.

    Examples:
        px3.Shell(box, box.faces.Max(px.z), 1)
        px3.Shell(box, box.faces.Max(px.z), 1, outside=0.5, others=[(box.faces.Min(px.z), 2)])
    """
    if others is not None:
        others = [(f[0] if isinstance(f, Selection) and len(f) == 1 else f, w) for f, w in others]
    return _kernel(part)._Shell(part, [] if faces is None else faces, t, outside, others, corners, id)


def Thickness(part: Any, faces: Any, t: float, /, corners: Any = px.Sharp, *, id: str | None = None) -> Shape:
    """A thickness: the given faces moved along their outward normals by t, the faces around them following.

    Args:
        part: a px3.Shape.
        faces: faces of the part, a selection or a list.
        t: the distance; positive adds material, negative removes it.
        corners: px.Sharp (the default) or px.Round.

        id: the scope of the faces, edges and vertices the feature makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Thickness.1); the faces it only changes keep their ids.
    Raises:
        TypeError: a face of another kind or part.
        ValueError: t is 0, OCC cannot move the faces.

    Examples:
        px3.Thickness(box, box.faces.Max(px.z), 2)
    """
    return _kernel(part)._Thickness(part, faces, t, corners, id)


def Draft(part: Any, faces: Any, angle: float, neutral: Any, /, direction: Any = None, *, id: str | None = None) -> Shape:
    """A draft: the faces tilted by angle about the neutral, for release from a mould.

    Each face keeps its line on the neutral (a plane or a flat face) and tilts against the pull direction; positive
    narrows the part along the pull direction, as px3.Pad's draft=.

    Args:
        part: a px3.Shape.
        faces: the faces to tilt, faces of the part, a selection or a list.
        angle: degrees, in (-90, 90).
        neutral: anything with axes (a px.Plane, px.XY) or a flat face.
        direction: the pull direction (x, y, z); default the neutral's normal, for a face of the part the one into the
            part.

        id: the scope of the faces, edges and vertices the feature makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Draft.1); the faces it only changes keep their ids.
    Raises:
        TypeError: a face of another kind or part, a neutral without a plane.
        ValueError: an angle outside (-90, 90) or 0, a curved neutral face, OCC cannot draft a face (named).

    Examples:
        sides = box.faces - box.faces.Max(px.z) - box.faces.Min(px.z)
        px3.Draft(box, sides, 3, box.faces.Min(px.z)[0])
    """
    neutral = _one_face(neutral, "Draft(neutral)")
    return _m._Draft(part, faces, angle, neutral, direction, id)


def _chain_tol(ends, tol):
    points = [p for pair in ends for p in pair]
    return 1e-7 * max(math.dist(a, b) for a in points for b in points) if tol is None else float(tol)


def _check_chain(ends, names, tol, call):
    """curves given by their ends meet end to end: a branch or a gap raises naming the ends"""
    for k, (a, b) in enumerate(ends):
        for p in (a, b):
            meets = [j for j, other in enumerate(ends) if j != k and any(math.dist(p, q) <= tol for q in other)]
            if len(meets) > 1:
                raise ValueError(f"{call}: {names[k]}, {', '.join(names[j] for j in meets)} meet at {p}; a chain does not branch")
    free = [(names[k], p) for k, pair in enumerate(ends) for p in pair
            if not any(math.dist(p, q) <= tol for j, other in enumerate(ends) if j != k for q in other)]
    if len(free) not in (0, 2):
        raise ValueError(f"{call}: a gap at {', '.join(f'{n} {p}' for n, p in free)}; the curves do not meet end to end "
                         f"within tol = {tol}")


def _chained(edges):
    """edges of several curves as one wire, their ends joined where they meet"""
    ends = [(tuple(_m._PointAlong(e, 0.0)[0]), tuple(_m._PointAlong(e, 1.0)[0])) for e in edges]
    tol = _chain_tol(ends, None)
    _check_chain(ends, [e.id for e in edges], tol, "a chain of curves")
    return _m._Wires(edges, tol)


def _curve(x, kernel=_m):
    """a spine or guide as netgen's wire: a planex wire or sketch, a px3 part's edges joined, or netgen's own; on the
    own kernel as given"""
    import planex as pl

    if kernel is not _m:
        return x

    if isinstance(x, (pl.Wire, pl.Sketch, pl.QuickSketch)):
        return x.ToOCCWire()
    if isinstance(x, EdgeView):
        return _m._Wires(x)
    if isinstance(x, (list, tuple, Selection)) and x and all(isinstance(e, EdgeView) for e in x):
        return _chained(list(x)) if len(x) > 1 else _m._Wires(x)
    return x


def _sweep_options(kernel, spine, direction, surface, fixed, angle, move_to_path, guides, corners):
    if isinstance(surface, Selection):
        surface = surface[0] if len(surface) == 1 else _m._Faces(surface)
    if isinstance(guides, (list, tuple)):
        guides = [_curve(g, kernel) for g in guides]
    elif guides is not None:
        guides = _curve(guides, kernel)
    return (_curve(spine, kernel), direction, surface, fixed, angle, move_to_path, guides, corners)


def Sweep(profile: Any, spine: Any, /, solid: bool = True, direction: Any = None, surface: Any = None, angle: Any = None,
          fixed: bool = False, move_to_path: bool = False, guides: Any = None, corners: Any = px.Sharp, *,
          id: str | None = None) -> Any:
    """A sweep: the profile moved along the spine into a solid, or a surface.

    The profile keeps its angle to the spine as it goes (the default), stays upright to a pull direction (direction=),
    keeps its angle to a reference surface the spine lies on (surface=, turned further by angle=), or stays parallel to
    itself (fixed=True); a guide keeps it on the guide. The solid has the name, maxh and color of the profile's face;
    each side face the properties of its profile edge.

    Its faces are listed and numbered under its scope: start cap, the sides in the profile's edge order, end cap.

    Args:
        profile: edges of a px3.Shape end to end, in any order (closed and flat for a solid; for a surface also in no
            plane), or a planar profile: a Face, a Shape with faces, a Sketch or QuickSketch, or a flat px3.Shape, face or
            selection of one face (read exactly, as its ToPX() reads it); with solid=False also a Wire.
        spine: one chain: a px.Wire, a sketch, edges of a px3.Shape, or netgen's wire.
        solid: True makes a sketch's closed regions its faces first and gives a solid; False sweeps its wires into a
            surface (a face still gives a solid).
        direction: the pull direction (x, y, z).
        surface: the reference surface, a face of a px3.Shape or a part, on which the spine lies.
        angle: with surface=, the profile's angle to the surface in degrees, a number or (fraction, degrees) pairs along
            the spine's length, a monotone cubic through them (between two pairs never past their angles); before the
            first and after the last pair the angle of that pair.
        fixed: True keeps every section parallel to the profile.
        move_to_path: True moves the profile's plane origin onto the spine's start, its plane turned square to the
            spine there.
        guides: one guide curve (a px.Wire or part curves) that the profile's point at the guide's start keeps to: the
            profile turns with the spine's frame and moves in its own plane so that this point lies on the guide at
            every station (it is not scaled; the stations are halved until the profile's point is within 5e-8 of the guide's
            exact crossing of the profile's plane); the guide's start must lie on the profile's edge. For two or more,
            px3.MultiSections with guides=.
            OCC approximates a guided sweep (about 1 % in volume on a simple rod).
        corners: px.Sharp (mitred, the default) or px.Round, where the spine turns sharply: Sharp meets the legs in the
            corner's bisector plane (a curved piece keeps its surface up to the corner and is extended along its end
            tangent); Round revolves the profile's part on the outer side of the corner about the corner's axis (a
            spine of lines and a polygon profile).

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Sweep.1).
    Raises:
        TypeError: profile, spine, surface or a guide has another form, corners neither px.Sharp nor px.Round.
        ValueError: two of direction=, surface=, fixed= at once; angle= without surface=; guides= with them; two or more
            guides; a guide that does not start on the profile or crosses the profile's plane other than once; a
            spine off the reference surface; OCC cannot sweep or close the profile.

    Examples:
        px3.Sweep(circle_face, path)
        px3.Sweep(sketch, path, solid=False, direction=(1, 0, 0))
    """
    return _sweep(_m, profile, spine, solid, direction, surface, angle, fixed, move_to_path, guides, corners, id=id)


def _sweep(kernel, profile, spine, solid=True, direction=None, surface=None, angle=None, fixed=False, move_to_path=False,
           guides=None, corners=px.Sharp, *, id=None):
    """px3.Sweep on the kernel's module"""
    profile = _profile(kernel, profile, solid, "Sweep")
    options = _sweep_options(kernel, spine, direction, surface, fixed, angle, move_to_path, guides, corners)
    if solid or _has_faces(profile):
        return kernel._Sweep(profile, *options, id)
    return kernel._SweptSurface(_occ_wires(profile) if kernel is _m else profile, *options, id)


def SweptCut(target: Any, profile: Any, spine: Any, /, direction: Any = None, surface: Any = None, angle: Any = None,
             fixed: bool = False, move_to_path: bool = False, guides: Any = None, corners: Any = px.Sharp, *,
             id: str | None = None) -> Shape:
    """A swept cut: the target solid minus the profile moved along the spine.

    The sweep is px3.Sweep's with the same options; the target's faces keep their properties.

    Args:
        target: a px3.Shape or netgen's OCC solid.
        profile: a closed flat chain of edges of a px3.Shape, or a closed planar profile: a Face, a Shape with faces, a
            Sketch or QuickSketch, or a flat px3.Shape,
            face or selection of one face (read exactly, as its ToPX() reads it).
        spine: one chain, as px3.Sweep's.
        direction: as px3.Sweep's.
        surface: as px3.Sweep's.
        angle: as px3.Sweep's.
        fixed: as px3.Sweep's.
        move_to_path: as px3.Sweep's.
        guides: as px3.Sweep's.
        corners: as px3.Sweep's.

        id: the scope of the faces, edges and vertices the cut makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (SweptCut.1); the faces it only changes keep their ids.
    Raises:
        TypeError: as px3.Sweep.
        ValueError: as px3.Sweep; a target without a solid; a cut that removes nothing or everything.

    Examples:
        px3.SweptCut(block, circle_face, path)
    """
    kernel = _kernel(target)
    return kernel._SweptCut(target, _profile(kernel, profile, True, "SweptCut"),
                            *_sweep_options(kernel, spine, direction, surface, fixed, angle, move_to_path, guides, corners), id)


def _section(x, solid, kernel=_m):
    """a section as netgen's face, wire or vertex; on the own kernel as given, a sketch its curve"""
    import numbers

    import planex as pl

    if kernel is not _m:
        return x.Wire() if isinstance(x, (pl.Sketch, pl.QuickSketch)) else x

    from netgen import occ

    if isinstance(x, (tuple, list)) and len(x) == 3 and all(isinstance(c, numbers.Real) for c in x):
        return occ.Vertex(occ.Pnt(*(float(c) for c in x)))
    if isinstance(x, (VertexView, FaceView)):
        return x.ToOCCShape()
    if _has_faces(x):
        return x.ToOCCFace()
    if isinstance(x, (pl.Wire, pl.Sketch, pl.QuickSketch)):
        return x.ToOCCFace() if solid else x.ToOCCWire()
    return _curve(x)


def MultiSections(sections: Any, /, solid: bool = False, ruled: bool = False, coupling: Any = px.Auto, starts: Any = None,
                  reverse: Any = None, spine: Any = None, guides: Any = None, *, id: str | None = None) -> Any:
    """A multi-sections surface or solid: a smooth skin through the sections in order (a loft).

    Faces as sections give a solid, sketches and wires a surface unless solid=True makes their closed regions faces
    first. A point may be the first or the last section. Without a spine the sections are joined directly; with one the
    skin follows it.

    Its faces are listed and numbered under its scope: start cap, the sides in the profile's edge order, end cap.

    Args:
        sections: the sections in order: Faces, Shapes with one face, Wires, sketches, faces or wires of a px3.Shape,
            netgen's faces or wires, a point (x, y, z) or a vertex view as the first or last.
        solid: True makes sketches and wires their faces first and gives a solid.
        ruled: True joins neighbouring sections with straight lines.
        coupling: how points of neighbouring sections are matched: px.Auto (OCC's own: vertex to vertex where the
            sections have as many, else by length), px3.Ratio (equal fractions of the length) or px3.Vertices (vertex
            to vertex; other counts raise).
        starts: a point per section (None for one left as it is) where its closed section starts, against a twist.
        reverse: True or False per section: the sections run as given, one with True the other way, against a skin
            pinched like an hourglass; left out, OCC's own matching decides.
        spine: a curve the skin follows, as px3.Sweep's spine.
        guides: two or more guide curves, each crossing every section; the skin runs through them. They need
            OpenCASCADE 8.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (MultiSections.1).
    Raises:
        TypeError: a section, the spine or a guide has another form; coupling of another kind.
        ValueError: fewer than two sections; a point between sections; faces and wires mixed; holes or vertex counts
            that differ; a start off its section or on an open one; reverse= not one flag per section; ruled= with
            spine=; one guide; guides with ruled=, spine=, coupling=, starts= or reverse=, or with a point section on
            OpenCASCADE; a guide that misses a section or a point; guides with OpenCASCADE 7;
            OCC cannot loft.
        RuntimeError: the skin through the guides misses a section or a guide beyond the tolerance.

    Examples:
        px3.MultiSections([bottom, top], solid=True)
        px3.MultiSections([bottom, top], ruled=True, coupling=px3.Vertices)
    """
    return _multi_sections(_m, sections, solid, ruled, coupling, starts, reverse, spine, guides, id=id)


def _multi_sections(kernel, sections, solid=False, ruled=False, coupling=px.Auto, starts=None, reverse=None, spine=None,
                    guides=None, *, id=None):
    """px3.MultiSections on the kernel's module"""
    if coupling is not px.Auto and coupling not in (Ratio, Vertices):
        raise TypeError(f"MultiSections(coupling=): px.Auto, px3.Ratio or px3.Vertices, not {coupling!r}")
    shapes = [_section(x, solid, kernel) for x in sections]
    if starts is None:
        starts = [None] * len(shapes)
    elif len(starts) != len(shapes):
        raise ValueError(f"MultiSections(starts=): one per section, {len(shapes)}, got {len(starts)}")
    if reverse is None:
        reverse = []
    elif len(reverse) != len(shapes) or not all(isinstance(r, bool) for r in reverse):
        raise ValueError(f"MultiSections(reverse=): True or False per section, {len(shapes)}, got {reverse!r}")
    kind = {Ratio: "ratio", Vertices: "vertices"}.get(coupling, "auto")
    if isinstance(guides, (list, tuple)):
        guides = [_curve(g, kernel) for g in guides]
    elif guides is not None:
        guides = _curve(guides, kernel)
    return kernel._MultiSections(shapes, [None if p is None else tuple(p) for p in starts], list(reverse), ruled, kind,
                                 None if spine is None else _curve(spine, kernel), guides, id, *((solid,) if kernel is not _m else ()))


def _is_point(x):
    import numbers

    return isinstance(x, (tuple, list)) and len(x) == 3 and all(isinstance(c, numbers.Real) for c in x)


def _occ(x):
    """a planar planex result (a Face, Shape, Wire or sketch) as netgen's shape, so the px3 calls take it back"""
    import planex as pl

    if isinstance(x, (pl.Face, pl.Shape)):
        return x.ToOCCShape()
    if isinstance(x, (pl.Wire, pl.Sketch, pl.QuickSketch)):
        return x.ToOCCWire()
    if isinstance(x, Selection) and len(x) == 1:
        return x[0]
    return x


def _piece_curve(x):
    """a boundary curve for the C++ side; edge views stay views, so a continuity without a face finds theirs; the
    edges of several of a part's curves, which bound no face, chained as one wire"""
    if isinstance(x, (list, tuple, Selection)) and len(x) > 1 and all(isinstance(e, EdgeView) and not len(e.faces) for e in x):
        return _chained(list(x))
    if isinstance(x, (EdgeView, Selection)):
        return x
    if isinstance(x, (list, tuple)) and x and all(isinstance(e, EdgeView) for e in x):
        return list(x)
    return _curve(x)


def _piece(x):
    """a curve, (curve, face) or (curve, face, continuity) as a tuple"""
    if isinstance(x, tuple):
        rest = tuple(_occ(f) for f in x[1:])
        return (_piece_curve(x[0]),) + rest
    return (_piece_curve(x),)


def _is_own_curve(x):
    """an edge of an own px3 part, or edges of one (a list or a selection)"""
    if isinstance(x, _own.EdgeView):
        return True
    return isinstance(x, (list, tuple, Selection)) and len(x) > 0 and all(isinstance(e, _own.EdgeView) for e in x)


def _own_curve(x):
    return list(x) if isinstance(x, Selection) else x


def _own_piece(x):
    """a boundary piece on the own kernel: a curve, (curve, face) or (curve, face, continuity); a selection of edges a list"""
    if isinstance(x, tuple) and not _is_own_curve(x):
        return (_own_curve(x[0]),) + x[1:]
    return _own_curve(x)


def _own_through(through, is_points):
    """the passing points (is_points) or the passing curves of a fill's through= on the own kernel"""
    if through is None:
        return []
    out = []
    for x in [through] if _is_point(through) or not isinstance(through, list) else through:
        if _is_point(x) == is_points:
            out.append(_own_curve(x))
    return out


def Face(boundary: Any, /, surface: Any = None, through: Any = None, tol: float | None = None, *, id: str | None = None) -> Any:
    """A face from its boundary: planar, a piece of a given surface, or a fill (a filling surface) through a 3D boundary.

    A planar boundary without supports gives the planar face, exact, holes included (back as a px.Face); with surface=
    the boundary lies on that face's surface and the face is the piece inside it, exact; any other boundary gives a
    filling surface, approximate: it meets the boundary within tol and the faces given with the pieces at their
    continuity, and a PlanexWarning names each piece it misses. A fill starts from a plane: a cap tangent to faces
    that stand square to it (a pipe's rim) needs a passing point (through=) to rise, and OCC's fill then meets the
    tangency to about 1e-3 rad (with the warning).

    Args:
        boundary: one curve, or a list of pieces in order around the face. A piece is a curve (a px.Wire, a sketch,
            edges of a px3.Shape, netgen's wire or edge), (curve, face) for a fill tangent to that face, or
            (curve, face, continuity) with px.Coincident or px.Tangent; an edge of a part that bounds one face may give
            (edge, px.Tangent) without its face. Several pieces that each close on their own are a face with holes
            (planar or with surface=).
        surface: a face of a px3.Shape, a part or planex Face of one face, or netgen's face, on whose surface the
            boundary lies.
        through: a fill's passing points ((x, y, z) or vertex views) and curves, one or a list.
        tol: a fill's largest distance from the boundary and passing elements; default 1e-4 of the boundary's size
            (the diagonal of its bounding box).

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Face.1).
    Raises:
        TypeError: a curve, face or continuity of another form.
        ValueError: pieces that do not meet end to end within tol, a boundary that does not close, px.Curvature (a
            fill does not reach it), a curve off its face, holes in a fill, supports or through= with surface=.

    Examples:
        px3.Face(rim)
        px3.Face([(e, px.Tangent) for e in skin.edges.Max(px.z)])
    """
    items = boundary if isinstance(boundary, list) else [boundary]
    if any(_is_own_curve(x[0] if isinstance(x, tuple) else x) or (isinstance(x, tuple) and len(x) > 1 and isinstance(x[1], _own.FaceView))
           for x in items):
        return _own._Face([_own_piece(x) for x in items], surface, _own_through(through, True), _own_through(through, False), tol, id)
    surface = _occ(surface)
    points, curves = [], []
    if through is not None:
        for x in [through] if _is_point(through) or not isinstance(through, list) else through:
            if _is_point(x) or isinstance(x, VertexView):
                points.append(x)
            else:
                curves.append(_piece_curve(x))
    return _m._Face([_piece(x) for x in items], surface, points, curves, tol, id)


def CloseSurface(surface: Any, /, *, id: str | None = None) -> Shape:
    """A closed surface made a solid: a closed shell as it is, or one whose openings are planar with a planar cap on each.

    Args:
        surface: a px3.Shape, a planex Face or Shape, or netgen's shape: one connected surface (join several with
            px3.Join first).

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (CloseSurface.1).
    Raises:
        ValueError: a solid already, several separate surfaces, an opening that is not planar (close it with px3.Face and
            px3.Join first).

    Examples:
        px3.CloseSurface(px3.Revolve(outline, px.V, solid=False))
    """
    if isinstance(surface, _own.Shape):
        return _own._CloseSurface(surface, id)
    return _m._CloseSurface(_occ(surface), id)


def ThickSurface(surface: Any, t: float, t2: float = 0.0, /, corners: Any = px.Sharp, *, id: str | None = None) -> Shape:
    """A thick surface: the surface made a solid of thickness t along its normals and t2 against them.

    The faces made from the surface keep its properties on both sides; the side walls have none.

    Args:
        surface: a px3.Shape, a planex Face or Shape (a plate), or netgen's shape, with faces and no solid.
        t: the thickness along the surface's normals.
        t2: the thickness against them; swap t and t2 to thicken the other side.
        corners: px.Sharp (the default) or px.Round, where faces of the surface meet at an angle.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (ThickSurface.1).
    Raises:
        TypeError: corners neither px.Sharp nor px.Round.
        ValueError: a thickness below 0 or both 0, a solid, OCC cannot thicken the surface.

    Examples:
        px3.ThickSurface(skin, 2)
        px3.ThickSurface(skin, 1, 1)
    """
    if isinstance(surface, _own.Shape):
        return _own._ThickSurface(surface, t, t2, corners, id)
    return _m._ThickSurface(_occ(surface), t, t2, corners, id)


def Blend(first: Any, second: Any, /, tensions: Any = 1, trim: Any = False, borders: Any = True, coupling: Any = px.Auto,
          starts: Any = None, reverse: Any = None, tol: float | None = None, *, id: str | None = None) -> Any:
    """A blend: a surface joining two curves, tangent to the faces given with them.

    Its cross sections are the 2D Connect's curves between matched points of the two curves, leaving each along its face
    and square to the curve; the surface is a skin through them (OCC's loft), checked against the curves and their
    faces as a fill is (see px3.Face). Where a curve has a corner the blend has a crease: a face per smooth stretch, each
    meeting its curves exactly.

    On B-spline and offset faces the angle to the face is proven along the curve (at most 1e-4 rad) at the face point that
    meets the curve within 5e-8; the proof passes a knot of the face at the last bits of its parameter, where the patches'
    polynomials differ by rounding only. A fillet's rolling-ball face is refused as a face to blend to.

    With px.Curvature on a plane, cylinder, sphere, cone, torus or B-spline face the normal curvature of the blend's cross
    curve at the curve is proven to differ from the face's by at most 1e-4 of the larger of the face's normal curvature
    there and 1 / the blend's length (the spans of the curve are halved up to nine times until it is proven). On a B-spline
    face the proof is made on the face point that meets the curve within 5e-8 (as for the tangent plane; the normal's turn
    over that gap is not added). An offset face is refused with px.Curvature: blend to it with px.Tangent.

    Args:
        first: a curve, (curve, face) or (curve, face, continuity), as a piece of px3.Face's boundary; one chain; the face
            may be several faces (a selection or a list), each edge of the curve then leaving the face it bounds; with
            px.Coincident the blend only meets the curve, as without a face.
        second: the same for the other curve.
        tensions: how far each face's direction reaches into the blend, 1 the 2D Connect's: a number for both curves or a
            pair (first, second), each a number or (fraction, tension) pairs along any curve, by fractions of its
            length, smooth in between (round a closed curve through its start).
        trim: True cuts each face along its curve and returns it joined with the blend; a pair per curve.
        borders: True makes the blend's side edges tangent to the faces' borders at the curves' ends, the direction
            turning into the square one over half the curve; a pair per curve, each True, False or (start, end).
        coupling: how points of the curves are matched: px.Auto, px3.Ratio or px3.Vertices, as px3.MultiSections.
        starts: for closed curves, a point on each (None for one left as it is) where the matching starts.
        reverse: True runs a curve the other way: one flag for both or a pair (first, second); left out, a closed second
            curve circles the way the first does (where the two lie at an angle, the way that keeps the matched points
            closest), an open one runs from the end nearer the first's start.
        tol: the largest distance from the curves; default 1e-6 of their size (the diagonal of their bounding box).

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (Blend.1).
    Raises:
        TypeError: a curve, face, continuity or option of another form.
        ValueError: px.Curvature (a blend does not reach it), one curve open and one closed, curves that meet, a start
            off its curve, vertex counts that differ with px3.Vertices, a curve's edge that bounds none of its faces or a
            face none of its edges bounds, trim= with several faces.

    Examples:
        px3.Blend((edge1, face1), (edge2, face2))
        px3.Blend(lower, upper, tensions=(1, 2))
    """
    if coupling is not px.Auto and coupling not in (Ratio, Vertices):
        raise TypeError(f"Blend(coupling=): px.Auto, px3.Ratio or px3.Vertices, not {coupling!r}")
    kind = {Ratio: "ratio", Vertices: "vertices"}.get(coupling, "auto")
    # an own part's curves: the own kernel, as px3.Face picks it by its pieces
    if any(_is_own_curve(x[0] if isinstance(x, tuple) else x) for x in (first, second)):
        own = [_own_piece(x) if isinstance(x, tuple) else (_own_curve(x),) for x in (first, second)]
        return _own._Blend(own[0], own[1], tensions, trim, borders, kind, starts, reverse, tol, id)
    return _m._Blend(_piece(first), _piece(second), tensions, trim, borders, kind, starts, reverse, tol, id)


def Hole(target: Any, sketch: Any, d: Any = None, length: float | None = None, dir: Any = px.Auto, reverse: bool = False,
         until: Any = None, offset: float = 0.0, point_angle: float | None = None, counterbore: Any = None,
         countersink: Any = None, *, id: str | None = None) -> Shape:
    """A hole: drilled into the target at the sketch's circles and named points, with a counterbore or countersink if asked.

    Each circle of the sketch is a hole at its centre with its diameter; the sketch's named points (sk.Vertex) are holes
    with the diameters d= gives. The holes go in from the sketch's plane, by default against its normal, as a Pocket's
    prism; all of them in one cut. The target's faces keep their properties; the holes' faces have none.

    Args:
        target: a px3.Shape or netgen's OCC solid.
        sketch: a Sketch or QuickSketch with circles and named points only.
        d: for the named points: one diameter for all, or (name, diameter) pairs, then only those points.
        length: the depth of a blind hole, measured to the end of the full diameter.
        dir: the direction into the target; px.Auto: against the sketch's normal.
        reverse: True turns dir around.
        until: instead of length, as px3.Pocket's: a px.Plane, a face, px.first or px.last. Neither length nor until: through
            the whole target.
        offset: with until=: the end this far past it, short of it if negative.
        point_angle: a drill point's angle in degrees (118 for a twist drill); default flat.
        counterbore: (d, depth), a wider step at the hole's start.
        countersink: (d, angle), a cone at the hole's start, angle its full opening in degrees.

        id: the scope of the faces, edges and vertices the cut makes (id.Face.1, ...); default the call's kind and a
            number, counted across the session (Hole.1); the faces it only changes keep their ids.
    Raises:
        TypeError: sketch or d has another form; counterbore and countersink both given.
        ValueError: a line or arc in the sketch; a name d= gives that the sketch does not have; no holes; sizes or angles
            out of range; a counterbore or countersink not wider than its hole or reaching past its end; holes that remove
            nothing or everything.

    Examples:
        px3.Hole(part, sketch, length=12)
        px3.Hole(part, sketch, d=[("h1", 5), ("h2", 8)], counterbore=(10, 5.5))
    """
    import numbers

    import planex as pl

    if not isinstance(sketch, (pl.Sketch, pl.QuickSketch)):
        raise TypeError(f"Hole(sketch): the holes' places are a Sketch or QuickSketch, not {sketch!r}")
    plane = px.Plane(sketch)
    centers, diameters = [], []
    for wire in sketch.Wires():
        edge = wire.edges[0].edge if len(wire.edges) == 1 else None
        if not isinstance(edge, pl.CircleEdge):
            raise ValueError("Hole(sketch): the sketch holds a line or an arc; a hole sketch has circles and named points only")
        centers.append(plane.ToXYZ(edge.center))
        diameters.append(2.0 * edge.radius)
    points = sketch.points
    if d is not None:
        pairs = [(name, d) for name in points] if isinstance(d, numbers.Real) else list(d)
        for name, size in pairs:
            if name not in points:
                raise ValueError(f"Hole(d=): the sketch has no point {name!r}")
            centers.append(plane.ToXYZ(points[name]))
            diameters.append(size)
    if not centers:
        raise ValueError("Hole(sketch): no holes: the sketch has no circles, and d= names no points")
    return _kernel(target)._Hole(target, centers, diameters, tuple(plane.normal), dir, reverse, length, until, offset, point_angle,
                                 counterbore, countersink, id)

def StackedPrisms(sections: Any, /, names: Any = None, region: Any = None, heights: Any = None, *, id: str | None = None,
                  **options: Any) -> Shape:
    """The prisms between planar sections stacked along their normal, as a board's layers: each prism fills the region
    between two neighbouring sections, and the faces of each section are the caps the two prisms there share, so a
    mesh is conforming across them. No OCC booleans: fast for many sections and faces.

    Each section fills the region (its faces cover the outline with holes through all sections), or region= is given
    and each section is cut to it and glued into it. The sections lie where they are in 3D, on parallel planes with the
    same h and v axes, in stack order up or down; heights= puts them along their normal instead.

    Args:
        sections: planar Shapes or Faces, one per section.
        names: the prisms' names (netgen's material), one per prism between neighbouring sections; default none.
        region: the outline the prisms fill; default the first section's.
        heights: one per section, the signed distance of its plane from the global origin along the normal.
        options: the export's cleanup and fit options, as ToOCCShape's.

        id: the scope of its solids', faces', edges' and vertices' ids (id.Face.1, ...); default the call's
            kind and a number, counted across the session (StackedPrisms.1).
    Raises:
        ValueError: fewer than two sections; names or heights of another count; planes that are not parallel or turned;
            sections out of order.

    Examples:
        px3.StackedPrisms([bottom, top], names=["core"], heights=[0, 1.6e-3])
        px3.StackedPrisms(sections, names=["prepreg", "core", "prepreg"], region=outline)
    """
    return _m._StackedPrismsOfSections([_as_shape(section) for section in sections], list(names or []),
                                       None if region is None else _as_shape(region), list(heights or []), id, **options)


Pad = _m.Pad
Pocket = _m.Pocket
Box = _m.Box
Cylinder = _m.Cylinder
Cone = _m.Cone
Sphere = _m.Sphere
Torus = _m.Torus
Wedge = _m.Wedge
Ellipsoid = _m.Ellipsoid
