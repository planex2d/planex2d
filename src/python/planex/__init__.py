# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""planex: exact 2d geometry of lines, arcs and splines (sketches, constraint sketches, booleans, offsets) for netgen,
NGSolve and OCC.

Coordinates and sizes must lie below about 1e70: beyond that the tolerance tests, which square their values,
overflow and booleans become silently wrong. Lengths below about 1e-14 count as rounding: the tolerance is
relative to the coordinates above 1 and absolute (1e-14) below; OCC and netgen resolve only 1e-7."""
from importlib.metadata import PackageNotFoundError as _PackageNotFoundError, version as _version

try:
    __version__ = _version("planex2d")
except _PackageNotFoundError:
    __version__ = "unknown"
# on Windows the core's C++ runtime is not in the wheel: it comes with Microsoft's Visual C++ Redistributable
try:
    from . import _planex
except ImportError as _e:
    if "DLL load failed" not in str(_e):
        raise
    raise ImportError(f"{_e} planex needs the latest Microsoft Visual C++ Redistributable (x64): "
                      "https://aka.ms/vc14/vc_redist.x64.exe") from None
from . import _occ
from ._planex import (Arc, ArcEdge, Circle, CircleEdge, Constraint, Curve, EdgeView, EdgesView, Ellipse, Face, FaceView,
                      FacesView, FromNumpy, FromPolyline, GetTransformation, Glue, H, Intersect, Line, LineEdge, Move,
                      OCCGeometry, Offset, Plane, PlanexWarning, Project, QuickSketch, ResetIdCounters, Rotation,
                      Shape, Spline, SplineEdge, Subtract, SymmetricDifference, Translation, Unify, V, Vertex, VertexView,
                      VerticesView, Wire, Wires, XY, XZ, YZ, ZX, origin)
from ._planex import Bottom, Front, Left, Rear, Right, Top
# outside __all__, re-exported for type checkers by the alias
from ._planex import BSpline as BSpline, config as config, first as first, last as last
from ._planex import Auto as Auto
from ._planex import Minimal as Minimal
from ._planex import (Angle, Coincident, Concentric, Curvature, CurvatureRadius, Diameter, Distance, Equal, Fix, FixH, FixV,
                      Horizontal, Parallel, Perpendicular, Radius, RigidGroup, Symmetric, SymmetricCarriers, Tangent, Vertical)
from ._planex import Chamfer, Flat, OffsetForm, Round, Sharp, Square
from ._closing import ClosedOpenWires
from ._compound import Compound
from ._deformable import DeformableShape
from ._dxf import FromDXF, WriteDXF
from ._svgfile import FromSVG, WriteSVG
from ._drawing import Drawing, Isometric, Sheet
from ._gmsh import WriteGeo
from ._io import FromBrep, FromIges, FromOCC, FromStep, WriteBrep, WriteIges, WriteStep
from ._meshsection import Intersect3d
from ._kicad import FromKiCad
from ._catpart import FromCATPart
from ._kicadwrite import WriteKiCad
from . import _geom, debug, stackups, types
from ._levelset import FromLevelSet
from ._naca import FromNACA
from . import _plot
from ._plot import Plot, PlotField, PlotMesh
from ._workplane import WorkPlane
from . import _plot_sketch
from ._ocpio import FromBuild123d, FromCadQuery, ToBuild123d, ToCadQuery
from ._shapelyio import FromShapely, ToShapely
from . import _svg
from ._svg import ToSVG
from ._units import cm, inch, m, mil, mm, um
from . import _views
from ._views import Edge

for _cls in (Face, Shape, Wire, Compound):
    _cls.Plot = Plot
    _cls.WriteStep = WriteStep
    _cls.WriteBrep = WriteBrep
    _cls.WriteIges = WriteIges
    _cls.WriteDXF = WriteDXF
    _cls.WriteSVG = WriteSVG
    _cls.WriteGeo = WriteGeo
    _cls.ToShapely = ToShapely
    _cls.ToCadQuery = ToCadQuery
    _cls.ToBuild123d = ToBuild123d
    _cls.ToSVG = ToSVG
    _cls._repr_svg_ = _svg._repr_svg
del _cls

# the offset's flags print as their names, so that help shows a default as px.Sharp (as px.Auto prints px.Auto)
OffsetForm.__repr__ = lambda self: "px." + self.name

# the two kinds of sketch: with constraints (Sketch, a stand-in that raises when the build has none) and without
from ._sketches import Sketch, sketch_types as _sketch_types  # noqa: E402
for _cls in _sketch_types:
    _cls.ToSVG = ToSVG
    _cls.WriteStep = WriteStep
    _cls.WriteBrep = WriteBrep
    _cls.WriteIges = WriteIges
    _cls.WriteDXF = WriteDXF
    _cls.WriteSVG = WriteSVG
    _cls.WriteGeo = WriteGeo
    _cls.ToShapely = ToShapely
    _cls.ToCadQuery = ToCadQuery
    _cls.ToBuild123d = ToBuild123d
    _cls.Plot = _plot_sketch.Plot
    _cls._repr_svg_ = _svg._repr_svg
    _cls.Polylines = _geom.shape_polylines
del _cls
from ._parameters import Parameters, use as _use  # noqa: E402
Sketch.Use = _use
from ._animate import Animate as _animate  # noqa: E402
Sketch.Animate = _animate
from ._spreadsheet import AddToSpreadsheet as _add_to_spreadsheet, ReadSpreadsheet as _read_spreadsheet  # noqa: E402
Sketch.AddToSpreadsheet = _add_to_spreadsheet
Sketch.ReadSpreadsheet = _read_spreadsheet
DeformableShape.Plot = Plot
DeformableShape.ToSVG = ToSVG
DeformableShape._repr_svg_ = _svg._repr_svg
_views.complete_face_view()
_views.add_wire_operators(Sketch, EdgeView)
_views.add_wire_operators(QuickSketch, EdgeView)
from . import _ids, _select  # noqa: E402
from ._select import Find, Selection  # noqa: E402

from . import _measurements, measurements  # noqa: E402

_ids.add_id_arguments(globals())
_select.add_selectors()
_measurements.add_measures()
# coordinates of an element's centre (3d, and h, v in its plane) for conditions; the axes for Min, Max and Sorted
x, y, z, h, v = (_select.Coordinate(c) for c in "xyzhv")
# an element's measures for conditions and for Min, Max and Sorted
length, area, volume, radius, angle, half_angle = (_select.Quantity(m) for m in ("length", "area", "volume", "radius", "angle", "half_angle"))
# how an element points, for conditions
normal, direction, axis = (_select.Direction(d) for d in ("normal", "direction", "axis"))
X, Y, Z = (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)
for _sized in (Face, Shape, Wire, EdgeView, FaceView, Compound):
    if hasattr(_sized, "mass"):
        _sized.__getattr__ = _select.size_hint

# not x, y, z, h, v, X, Y, Z, the measures (length, ...) and directions (normal, ...), BSpline and config: a star import after NGSolve's or netgen.occ's keeps theirs
__all__ = ["Angle", "Arc", "ArcEdge", "Auto", "Bottom", "Chamfer", "Circle", "CircleEdge", "ClosedOpenWires", "Coincident", "Compound", "Concentric", "Constraint", "Curvature", "CurvatureRadius", "Curve",
           "DeformableShape", "Diameter", "Distance", "Drawing", "Edge", "EdgeView",
           "EdgesView", "Ellipse", "Equal", "Face", "FaceView", "FacesView", "Find", "Fix", "FixH", "FixV", "Flat", "FromBrep", "FromBuild123d", "FromCATPart", "FromCadQuery", "FromDXF", "FromIges", "FromKiCad", "FromLevelSet",
           "FromNACA", "FromNumpy", "FromOCC", "FromPolyline", "FromSVG", "FromShapely", "FromStep", "Front", "GetTransformation", "Glue", "H", "Horizontal", "Intersect",
           "Intersect3d", "Isometric", "Left", "Line", "LineEdge", "Minimal", "Move", "OCCGeometry", "Offset", "OffsetForm", "Parallel", "Parameters", "Perpendicular", "Plane",
           "PlanexWarning", "Plot", "PlotField", "PlotMesh", "Project", "QuickSketch", "Radius", "Rear", "ResetIdCounters",
           "Right", "RigidGroup", "Rotation", "Round", "Selection", "Shape", "Sharp", "Sheet", "Sketch", "Spline", "SplineEdge", "Square", "Subtract", "Symmetric", "SymmetricDifference",
           "SymmetricCarriers", "Tangent", "ToBuild123d", "ToCadQuery", "ToSVG", "ToShapely", "Top", "Translation", "Unify", "V", "Vertex", "VertexView",
           "Vertical", "VerticesView", "Wire", "Wires", "WorkPlane", "WriteBrep", "WriteDXF", "WriteGeo", "WriteIges", "WriteKiCad",
           "WriteSVG", "WriteStep", "XY", "XZ", "YZ", "ZX", "cm", "inch", "m", "mil", "mm", "origin", "um"]

types._unquote_annotations([globals()[name] for name in __all__] + [getattr(measurements, name) for name in measurements.__all__])
