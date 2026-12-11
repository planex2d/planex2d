# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""planex's 3D parts on OpenCASCADE (planex2d-occ): primitives, Pad and Pocket, booleans, joins, reading OCC shapes,
and the 3D view.

A result is a px3.Shape, also when it lies in one plane (.ToPX() makes it a planex object); its faces, edges and
vertices are views that know it, so a name set on a face is the part's. ToOCCShape() hands a part to netgen, with its
names, for meshing; px3.Plot3d draws it.

Examples:
    from planex import px3
    box = px3.Box((0, 0, 0), 10, 20, 5)
    box.faces.Max(px.z).name = "top"
"""
from ._occ import loaded as _loaded, why as _why

if not _loaded:
    raise ImportError(f"planex.px3 needs planex's OCC integration: {_why}")

from . import Auto, FromIges, FromOCC, WriteBrep, WriteIges, WriteStep
from ._io3 import FromBrep, FromStep
from . import _measurements3 as measurements
from ._partbody import Part
from ._assembly import Assembly, Instance
from ._plot3d import Plot3d, WriteHtml
from ._planex._px3 import Constraint, Orientation
from ._select import size_hint as _size_hint
from ._part import (Blend, Box, CircularPattern, CloseSurface, Compound, Cone, Cylinder, Develop, DevelopH, DevelopHV,
                    DevelopV, DevelopVH, Draft, EdgeView, Ellipsoid, Face, FaceView, Faces, Glue, Hole, Imprint, Intersect, Join,
                    LinearPattern, MergeFaces, MultiSections, Normal, Pad, Pocket, Shape, Projection, Ratio,
                    RemoveFaces, Revolve, RevolvedCut, Shell, SolidView, Sphere, StackedPrisms, Subtract, Sweep,
                    SweptCut, ThickSurface, Thickness, Torus, Unify, VertexView, Vertices, Wedge, Wires)

Concentric, Coincident, Contact, Distance = Constraint.Concentric, Constraint.Coincident, Constraint.Contact, Constraint.Distance
Angle, Parallel, Perpendicular, Fix = Constraint.Angle, Constraint.Parallel, Constraint.Perpendicular, Constraint.Fix
FixX, FixY, FixZ = Constraint.FixX, Constraint.FixY, Constraint.FixZ
Same, Opposite = Orientation.Same, Orientation.Opposite
for _sized in (Shape, SolidView, FaceView, EdgeView, VertexView):
    _sized.__getattr__ = _size_hint

__all__ = ["Angle", "Assembly", "Auto", "Blend", "Box", "CircularPattern", "CloseSurface", "Coincident", "Compound", "Concentric", "Cone", "Constraint", "Contact", "Cylinder", "Develop",
           "DevelopH", "DevelopHV", "DevelopV", "DevelopVH", "Distance", "Draft", "EdgeView", "Ellipsoid", "Face", "FaceView",
           "Faces", "Fix", "FixX", "FixY", "FixZ", "FromBrep", "FromIges", "FromOCC", "FromStep", "Glue", "Hole", "Imprint", "Instance", "Intersect", "Join",
           "LinearPattern", "measurements", "MergeFaces", "MultiSections", "Normal", "Opposite", "Orientation", "Pad", "Parallel", "Part", "Perpendicular", "Plot3d", "Pocket", "Projection", "Ratio", "RemoveFaces",
           "Revolve", "RevolvedCut", "Same", "Shell", "Shape", "SolidView", "Sphere", "StackedPrisms", "Subtract", "Sweep", "SweptCut",
           "ThickSurface", "Thickness", "Torus", "Unify", "VertexView", "Vertices", "Wedge", "Wires", "WriteBrep", "WriteHtml",
           "WriteIges", "WriteStep"]
