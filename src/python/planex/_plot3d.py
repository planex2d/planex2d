# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

from __future__ import annotations

import os
from typing import Any

import numpy as np

from . import _planex as px
from ._sketches import sketch_types
from ._plot_style import _plottable


def _occ_shapes(obj, out, planes):
    """the OCC shapes of obj into out and its planes into planes: planex objects exported, of a Sketch its drawn edges,
    OCC shapes as they are, lists and tuples item by item"""
    from netgen import occ

    from ._compound import Compound

    px3 = getattr(px, "_px3", None)
    if isinstance(obj, occ.TopoDS_Shape):
        out.append(obj)
    elif px3 is not None and isinstance(obj, (px3.Shape, px3.FaceView, px3.EdgeView, px3.VertexView)):
        out.append(obj.ToOCCShape())
    elif isinstance(obj, px.Plane):
        planes.append(obj)
    elif isinstance(obj, sketch_types):
        obj = _plottable(obj)
        if obj.Wires():
            out.append(obj.ToOCCWires())
    elif isinstance(obj, (px.Face, px.Shape, px.Wire, Compound)):
        out.append(obj.ToOCCShape())
    elif isinstance(obj, (list, tuple)):
        for item in obj:
            _occ_shapes(item, out, planes)
    else:
        raise TypeError("px3.Plot3d: expected parts, Wires, Faces, Shapes, Compounds, Sketches, Planes or OCC shapes, got %s"
                        % type(obj).__name__)


def _plane_outline(plane, size):
    """a square of side size around the plane's origin and a line from the origin along u"""
    from netgen import occ

    h = size / 2
    corners = [occ.Pnt(*plane.ToXYZ((u, v))) for u, v in ((-h, -h), (h, -h), (h, h), (-h, h))]
    edges = [occ.Segment(corners[k], corners[(k + 1) % 4]) for k in range(4)]
    edges.append(occ.Segment(occ.Pnt(*plane.ToXYZ((0, 0))), occ.Pnt(*plane.ToXYZ((h, 0)))))
    return occ.Compound(edges)


def _plot3d_compound(objects, plane_size=None):
    """the one OCC compound Plot3d draws; plane_size None: worked out"""
    from netgen import occ

    shapes, planes = [], []
    _occ_shapes(objects, shapes, planes)
    if planes:
        if plane_size is None:
            plane_size = 1.0
            if shapes:
                pmin, pmax = occ.Compound(shapes).bounding_box
                plane_size = max(pmax[i] - pmin[i] for i in range(3)) or 1.0
        shapes += [_plane_outline(p, plane_size) for p in planes]
    if not shapes:
        raise ValueError("px3.Plot3d: nothing to draw")
    return occ.Compound(shapes)


def _split(objects):
    """the parts, at most one sketch, and the planes of what Plot3d is given"""
    items = list(objects) if isinstance(objects, (list, tuple)) else [objects]
    items = [x._shape3 if hasattr(x, "_shape3") else x for x in items]
    sketches = [x for x in items if isinstance(x, sketch_types)]
    if len(sketches) > 1:
        raise ValueError("px3.Plot3d: one sketch at a time, drawn over the part with its plane; give the others as their "
                         "wires: sketch.Wires()")
    planes = [x for x in items if isinstance(x, px.Plane)]
    return [x for x in items if not isinstance(x, sketch_types + (px.Plane,))], (sketches[0] if sketches else None), planes


def _part_of(parts, sketch):
    """one part as it is; several in one compound, which keeps each one's ids"""
    from . import px3

    if len(parts) == 1 and isinstance(parts[0], px3.Shape):
        return parts[0]
    own = (px3.Shape, px3.SolidView, px3.FaceView, px3.EdgeView, px3.VertexView)
    shapes = []
    _occ_shapes([x for x in parts if not isinstance(x, own)], shapes, [])
    shapes += [x for x in parts if isinstance(x, own)]
    if not shapes and sketch is not None:
        shapes = [_plottable(sketch).ToOCCWires()]
    if not shapes:
        raise ValueError("px3.Plot3d: nothing to draw; give a part, a shape or a sketch")
    return px3.Compound(shapes)


# #dde6f0: planex's grey for a face of a solid in netgen's webgui view
SOLID = (221 / 255, 230 / 255, 240 / 255, 1.0)


def _face_colors(part, solid):
    """each face's color: its own col, else a surface's pale yellow if it bounds none of the part's solids, else solid"""
    inside = {f._index for s in part.solids for f in s.faces}
    return [tuple(f.col) if f.col is not None else px._SURFACE if f._index not in inside else solid for f in part.faces]


class _Painted:
    """netgen's OCC shape for netgen.webgui's Draw, its faces in the colors given"""

    def __init__(self, shape, colors):
        self.shape, self.colors = shape, colors

    def _webgui_data(self):
        data = self.shape._webgui_data()
        data["colors"] = self.colors
        return data


def _webgui_painted(compound):
    """the compound with each face's color as planex's pictures draw it"""
    from ._part import _wrap

    px._PauseIds()
    try:
        part = _wrap(compound)
    finally:
        px._ResumeIds()
    return _Painted(compound, _face_colors(part, SOLID))


def _listed(v):
    return [float(x) for x in v]


def _plane_square(plane, center, half, u):
    corners = [_listed(plane.ToXYZ((center[0] + a * half, center[1] + b * half))) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    return {"corners": corners, "origin": _listed(plane.ToXYZ((0, 0))), "u": _listed(plane.ToXYZ((u, 0)))}


def _sketch_overlay(sketch):
    """the sketch's lines in 3D in the sketch look (free black, constrained green, contradicting red, projected gold,
    construction dashed and thinner), its lone points, and the square of its plane framing it"""
    from ._plot_sketch import _elements
    from ._svg import CURVES, _colour

    plane = px.Plane(sketch)
    _, drawn, paths = _elements(sketch)
    lines, points, hv = [], [], []
    for g in drawn:
        if g["kind"] in CURVES:
            path = paths[g["id"]]
            hv.extend(path)
            lines.append({"pts": [_listed(plane.ToXYZ(q)) for q in path], "color": _colour(g),
                          "width": 1.3 if g["construction"] else 2.4, "dash": bool(g["construction"]), "id": g["id"],
                          "name": g.get("name") or ""})
    ends = {tuple(np.round(q, 9)) for line in lines for q in (line["pts"][0], line["pts"][-1])}
    for g in drawn:
        if g["kind"] == "Point":
            hv.append(tuple(g["point"]))
            at = _listed(plane.ToXYZ(g["point"]))
            if tuple(np.round(at, 9)) not in ends:
                points.append({"p": at, "color": _colour(g), "id": g["id"], "name": g.get("name") or ""})
    lo, hi = (np.min(hv, axis=0), np.max(hv, axis=0)) if hv else (np.zeros(2), np.zeros(2))
    side = 1.2 * float(max(hi - lo)) or 1.0
    return {"lines": lines, "points": points, "plane": _plane_square(plane, 0.5 * (lo + hi), 0.5 * side, 0.15 * side)}


def _element(part, kind, index, point):
    """the part's face or edge at index in its list; a vertex by its point (the viewer numbers vertices its own way)"""
    if kind == "vertex":
        return min(part.vertices, key=lambda v: float(np.linalg.norm(np.subtract(v.center, point))))
    return getattr(part, kind + "s")[index]


def Plot3d(objects: Any, /, options: dict | str | None = None, width: int = 800, height: int = 600,
           backend: str = "webgpu") -> Any:
    """Draws parts, planex objects, a sketch and planes in one 3D view.

    A face is drawn in its own col; without one, a face of a solid in grey and a face that bounds no solid (a surface)
    in pale yellow. backend "webgpu" draws in planex2d-webgpu's viewer: the cursor shows a face's, edge's or vertex's name, its place in
    the part's list and its id; the toolbar has the views, the display, the projection, a clipping plane, Measure item
    and Measure between, a Show menu for the sketch and the planes, and saving as a picture or an HTML page. It needs
    planex2d-webgpu and a browser with WebGPU. backend "webgui" draws netgen's plain view (netgen.webgui), which needs
    only netgen.

    Args:
        objects: a px3.Shape or its solids, faces, edges and vertices, a Face, Wire, Shape or Compound, one sketch (drawn
            over the part on its plane), a Plane (a square), netgen's OCC shape, or a list of them.
        options: the view's settings, a dict or its text, as view.settings() gives them: camera, projection
            ("orthographic", "perspective"), display ("faces and edges", "faces", "edges"), clip, tessellation (its
            deflection and angle in degrees over px.config.tessellation), show (sketch, sketch plane, planes),
            toolbar and element_info (True or False); webgpu only.
        width: the view's width in pixels.
        height: the view's height in pixels.
        backend: "webgpu" or "webgui".

    Returns:
        webgpu: the view, whose settings() gives the options of what it shows and apply(options) sets them; webgui:
        netgen's scene.

    Raises:
        ValueError: an unknown backend or option, two sketches, or nothing to draw.
        TypeError: an object of another kind, or options with backend "webgui".
        ImportError: backend "webgpu" without planex2d-webgpu.

    Examples:
        px3.Plot3d(part)
        px3.Plot3d([part, sketch], options={"display": "faces", "toolbar": False})
    """
    if backend not in ("webgpu", "webgui"):
        raise ValueError(f"px3.Plot3d: unknown backend {backend!r}, use 'webgpu' or 'webgui'")
    if backend == "webgui":
        if options is not None:
            raise TypeError("px3.Plot3d(options=) is for backend 'webgpu'; netgen's webgui view has its own settings")
        from netgen.webgui import Draw

        return Draw(_webgui_painted(_plot3d_compound(objects)), width=width, height=height)
    try:
        import planex2d_webgpu
    except ImportError as e:
        raise ImportError("px3.Plot3d needs planex2d-webgpu (pip install planex2d-webgpu), or backend='webgui' for "
                          "netgen's plain view") from e
    shape, inputs = _viewer_inputs(objects)
    return planex2d_webgpu.plot3d(shape, options=options, width=width, height=height, **inputs)


def _viewer_inputs(objects):
    """what planex2d-webgpu's view is given besides its settings: the part's OCC shape, and what the cursor names, what
    the Measure tools give, the sketch and planes over the part, the tessellation and the faces' colors"""
    parts, sketch, planes = _split(objects)
    part = _part_of(parts, sketch)
    lo, hi = part.bounding_box
    extent = max(b - a for a, b in zip(lo, hi)) or 1.0
    overlay = {"sketch": _sketch_overlay(sketch) if sketch is not None else None,
               "planes": [_plane_square(p, (0.0, 0.0), extent / 8, extent / 8) for p in planes]}

    def info(kind, index, point):
        v = _element(part, kind, index, point)
        return {"name": v.name or "", "idx": v._index, "id": str(v.id)}

    def measure(picks):
        views = [_element(part, *p) for p in picks]
        return views[0].Measure() if len(views) == 1 else views[0].Measure(to=views[1])

    return part.ToOCCShape(), {"info": info, "measure": measure, "overlay": overlay,
                               "tessellation": dict(px.config.tessellation), "face_colors": _face_colors(part, None)}


def WriteHtml(objects: Any, path: str | os.PathLike, /, options: dict | str | None = None, width: int = 800,
              height: int = 600) -> None:
    """Writes the 3D view of px3.Plot3d as an HTML page, as its toolbar's Save > HTML page does, from a script too.

    The page needs no Python and no server: it turns, zooms and changes the display as the view does; the cursor shows a
    face's, edge's or vertex's name, its place in the part's list and its id, and Measure item gives one element's
    measures (Measure between needs Python and stays off). Making it needs planex2d-webgpu and, with no view open, Google
    Chrome with WebGPU, which planex2d-webgpu starts headless through playwright.

    Args:
        objects: what px3.Plot3d takes: parts, planex objects, one sketch, planes, or a list of them.
        path: the file to write; without an extension .html is added.
        options: the view's settings, as px3.Plot3d's options= (camera, projection, display, clip, show, toolbar,
            element_info, tessellation); a page has no clipping plane, so clip is left out, as Save > HTML page
            leaves it out.
        width: the page's view width in pixels.
        height: its height in pixels.

    Raises:
        ImportError: without planex2d-webgpu.
        RuntimeError: no browser with WebGPU could be started.

    Examples:
        px3.WriteHtml(part, "part.html")
        px3.WriteHtml([part, sketch], "part.html", options={"display": "faces"})
    """
    try:
        import planex2d_webgpu
    except ImportError as e:
        raise ImportError("px3.WriteHtml needs planex2d-webgpu (pip install planex2d-webgpu)") from e
    from ._paths import with_extension

    shape, inputs = _viewer_inputs(objects)
    planex2d_webgpu.write_html(shape, str(with_extension(path, ".html")), options=options, width=width, height=height,
                               **inputs)
