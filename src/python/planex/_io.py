# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

from __future__ import annotations

import os
from typing import TYPE_CHECKING, Any

from ._auto import Auto, is_auto
from ._fileunits import check_length, read_factor, write_factor
from ._paths import with_extension
from ._units import m

if TYPE_CHECKING:
    from . import px3
    from ._compound import Compound
    from ._planex import Face, QuickSketch, Shape, Sketch, Wire

_OCC_UNITS = ((1.0, "M"), (0.01, "CM"), (0.001, "MM"), (1e-6, "UM"), (1000.0, "KM"), (0.0254, "INCH"), (0.3048, "FT"),
              (2.54e-5, "MIL"))


def _occ_unit(unit, call):
    """the name OCC's writers give the length unit"""
    for length, name in _OCC_UNITS:
        if abs(unit - length) <= 1e-12 * length:
            return name
    raise ValueError(f"{call}(unit={unit!r}): the file names the meter with an SI prefix (px.m, px.cm, px.mm, px.um, "
                     "px.km), the inch, foot or mil, not this length")


def _is_part(obj):
    from . import _occ

    if not _occ.loaded:
        return False
    from ._part import Shape as Shape3

    return isinstance(obj, Shape3)


def _no_options(options, call):
    if options:
        raise TypeError(f"{call}: the export options ({', '.join(sorted(options))}) are for planex objects; a px3.Shape is "
                        "written as it is")


def _occ_needed(call):
    from . import _occ

    if not _occ.loaded:
        raise ImportError(f"{call} reads and writes through OCC and needs planex's OCC integration "
                          f"(pip install planex2d[occ]): {_occ.why}")


def WriteStep(obj: Face | Shape | Wire | Sketch | QuickSketch | Compound, path: str | os.PathLike, /, unit: float = m,
              scale: float | Auto = Auto, **options: Any) -> None:
    """Writes the object as a STEP file (AP214) that netgen and OCC read; a planex object without OCC.

    The export cleans the edges as obj.ToOCCShape does with the same options. The faces of each part share their edges;
    the names of faces, edges and vertices, the faces' col and netgen's maxh and hpref go into the file as netgen writes
    them; free wires are named curves. A Compound keeps its parts apart, so px.FromStep reads them back as they were.
    The file counts in unit and names it; the coordinates are multiplied by scale, by default converted from meters
    into unit. netgen reads every STEP file in millimeters (a 4 m wide face as 4000 mm wide); maxh and the
    identifications are written for that.

    Args:
        obj: the Face, Shape, Wire, sketch or Compound to write, or a px3.Shape (through OCC, with its names).
        path: the file to write; without an extension .step is added (.stp counts as STEP's own).
        unit: the length the file counts in, one STEP names: the meter with an SI prefix (px.m, px.cm, px.mm, px.um),
            the inch, foot or mil (px.inch, px.mil).
        scale: what the model's numbers are multiplied by; px.Auto converts them from meters into unit, 1 writes them
            as they are (a model drawn in millimeter numbers: unit=px.mm, scale=1).
        options: the export options (fit_splines, fit_arcs, remove_edges_smaller, ...), as for obj.ToOCCShape; not for a
            px3.Shape.

    Raises:
        TypeError: unit is a name, not a length; scale is None; options with a px3.Shape.
        ValueError: unit is not a positive length or one STEP does not name; scale is not a positive number.

    Examples:
        face.WriteStep("part.step")
        px.WriteStep(shape, "part.step", unit=px.mm, fit_arcs=True)
    """
    from ._planex import _StepText
    from ._sketches import sketch_types
    unit = check_length(unit, "WriteStep")
    factor = write_factor(unit, scale, "WriteStep")
    if _is_part(obj):
        _no_options(options, "WriteStep")
        from ._planex import _StepWriteScale, _StepWriteUnit

        scaled = obj.Scaled((0, 0, 0), factor * _StepWriteScale(unit), scale_maxh=True)
        before = _StepWriteUnit(_occ_unit(unit, "WriteStep"))
        try:
            scaled.ToOCCShape().WriteStep(str(with_extension(path, ".step")))
        finally:
            _StepWriteUnit(before)
        return
    text = _StepText(obj.Shape() if isinstance(obj, sketch_types) else obj, unit, factor, **options)
    with open(with_extension(path, ".step"), "w", encoding="ascii") as f:
        f.write(text)


def WriteBrep(obj: Face | Shape | Wire | Sketch | QuickSketch | Compound, path: str | os.PathLike, /,
              scale: float | Auto = Auto, **options: Any) -> None:
    """Writes the object as a BREP file in OCC's text format; a planex object without OCC.

    The export cleans the edges as obj.ToOCCShape does with the same options; the faces of each part share their edges.
    BREP keeps no names or other properties (WriteStep does). A Compound's parts stay apart, so px.FromBrep reads them
    back as they were. BREP names no unit: the numbers are written as they are, times scale.

    Args:
        obj: the Face, Shape, Wire, sketch or Compound to write, or a px3.Shape (through OCC).
        path: the file to write; without an extension .brep is added.
        scale: what the model's numbers are multiplied by; px.Auto is 1.
        options: the export options (fit_splines, fit_arcs, remove_edges_smaller, ...), as for obj.ToOCCShape; not for a
            px3.Shape.

    Raises:
        TypeError: scale is None; options with a px3.Shape.
        ValueError: scale is not a positive number.

    Examples:
        face.WriteBrep("part.brep")
        px.WriteBrep(shape, "part.brep", fit_arcs=True)
    """
    from ._planex import _BrepText
    from ._sketches import sketch_types
    factor = write_factor(1.0, scale, "WriteBrep")
    if _is_part(obj):
        _no_options(options, "WriteBrep")
        obj.Scaled((0, 0, 0), factor, scale_maxh=True).ToOCCShape().WriteBrep(str(with_extension(path, ".brep")))
        return
    text = _BrepText(obj.Shape() if isinstance(obj, sketch_types) else obj, factor, **options)
    with open(with_extension(path, ".brep"), "w", encoding="ascii") as f:
        f.write(text)


# id= is the id wrapper's (_ids.with_id), which names the result; declared here so that type checkers see it
def FromOCC(source: Any, /, *, merge_faces: bool | None = None, id: str | None = None) -> Shape | px3.Shape:
    """Reads netgen's OCC shape: a Shape on its plane if it lies in one plane, else a px3.Shape.

    A planar shape's faces come with their properties, glued as by px.Glue (an overlap becomes a face of its own); edges
    on no face become wires; every edge keeps its properties. A shape that does not lie in one plane comes back as a
    px3.Shape with the names of its parts. Files are read by px.FromStep, px.FromBrep and px.FromIges. px3.FromOCC is the
    same call.

    Args:
        source: netgen's OCC shape or a px3.Shape.
        merge_faces: True merges the faces that lie on one surface and touch into one face, as px3.MergeFaces (a
            px3.Shape given comes back as a new one); False keeps them as they are; None takes
            px.config.merge_faces_on_import (False by default). A merge its check refuses keeps the faces, with a warning.

    Raises:
        ImportError: merge_faces=True without planex2d-occ.
        TypeError: a file path; FromOCC reads netgen's objects.

    Examples:
        px.FromOCC(occ_face)
    """
    from . import _occ
    from . import _planex as px

    if isinstance(source, (str, os.PathLike)):
        raise TypeError("FromOCC: reads netgen's OCC objects; read a file with px.FromStep, px.FromBrep or px.FromIges")
    if not _occ.loaded:
        if merge_faces:
            _occ_needed("FromOCC with merge_faces=True")
        return px._FromOCC(source)
    from ._part import FromOCC as read

    return read(source, merge_faces)


def _reading(unit, scale, call):
    """a reader's unit= and scale= for the C++ readers: each None for px.Auto"""
    given = None if is_auto(unit, call, "unit") else check_length(unit, call)
    factor = None if is_auto(scale, call, "scale") else read_factor(1.0, scale, call)
    return given, factor


def _object(kind, shape):
    if kind == "Wire" and not shape.faces and len(shape.wires) == 1:
        return shape.wires[0]
    return shape


def FromStep(path: str | os.PathLike, /, unit: float | Auto = Auto,
             scale: float | Auto = Auto, *, id: str | None = None) -> Face | Shape | Wire | Compound | px3.Shape:
    """Reads a STEP file: its planar parts without OCC, anything else through OCC as a px3.Shape.

    A file whose parts each lie in one plane is read by planex itself: its faces are cleaned one by one and glued, its
    curves are exact (lines, arcs, circles, ellipses and b-splines), with the names, colors and netgen's maxh and hpref
    the file gives them; one part gives that object (a file px.WriteStep wrote: the Face, Wire or Shape it was), several
    a Compound of them, nothing glued across parts. A file with curved faces, parts off one plane, curves planex does not
    read or anything its reader cannot follow goes through OCC (with planex2d-occ): a px3.Shape with its names, or a
    planex Shape if it lies in one plane after all. px3.FromStep reads every file through OCC, always as a px3.Shape. The
    coordinates come in meters, converted from the unit the file names, or multiplied by scale.

    Args:
        path: the STEP file.
        unit: the length the file counts in; px.Auto takes the one it names.
        scale: what the file's numbers are multiplied by; px.Auto converts them from unit into meters, 1 keeps them.

        id: the id of what it reads; through OCC the px3.Shape's id and the scope of its ids (STEP.1.Face.12, ...);
            default the format and a number, counted across the session.
    Returns:
        the Face, Wire or Shape of a single part, else a Compound of the parts; a px3.Shape through OCC.

    Raises:
        TypeError: unit is a name; unit or scale is None.
        ValueError: the file is no STEP file; without planex2d-occ a face is curved or a part does not lie in one plane;
            unit is not a positive length, scale not a positive number.

    Examples:
        plate = px.FromStep("plate.step")
        bracket = px3.FromStep("bracket.step")
    """
    from ._planex import _FromStepText, _UnreadContent
    given, factor = _reading(unit, scale, "FromStep")
    with open(path, encoding="latin-1") as f:
        text = f.read()
    try:
        return _given_id(_assembled(_FromStepText(text, given, factor)), id)
    except ValueError as e:
        from . import _occ

        if not _occ.loaded:
            raise
        planar = e
    try:
        from ._part import _merging, _result

        return _result(_through_occ(path, _step_occ_factor(text, given, factor), (".step", ".stp"), "STEP", id,
                                    _merging(None, "FromStep")))
    except Exception:
        if isinstance(planar, _UnreadContent):
            raise
        raise planar from None


def _step_occ_factor(text, given, factor):
    """what netgen's OCC reading of a STEP file (in millimetres) is multiplied by: the scale, else the unit given or named,
    in meters"""
    from ._planex import _StepMillimetresPerUnit
    mm = _StepMillimetresPerUnit(text)
    return (factor if factor is not None else given if given is not None else mm * 1e-3) / mm


def _given_id(obj, id):
    """a planar file's object with id= set, as the 2D calls set it"""
    if id is not None:
        from ._ids import _named
        from ._planex import _CheckUserId

        _CheckUserId(id)
        _named(obj, id)
    return obj


def _assembled(parts):
    """the object of the parts a reader found: one part itself, else the Compounds their paths ("1.0") describe"""
    from ._compound import Compound
    if len(parts) == 1:
        return _object(parts[0][0], parts[0][2])
    tree = {}
    for kind, where, shape in parts:
        node = tree
        keys = [int(k) for k in where.split(".")] if where else [0]
        for k in keys[:-1]:
            node = node.setdefault(k, {})
        node[keys[-1]] = _object(kind, shape)

    def build(node):
        return Compound([build(node[k]) if isinstance(node[k], dict) else node[k] for k in sorted(node)])

    return build(tree)


def FromBrep(path: str | os.PathLike, /, scale: float | Auto = Auto, *,
             id: str | None = None) -> Face | Shape | Wire | Compound | px3.Shape:
    """Reads a BREP file (OCC's text format): its planar parts without OCC, anything else through OCC as a px3.Shape.

    Each part of the file lies in one plane; its faces are cleaned one by one and glued, its edges are exact (lines,
    arcs, circles, ellipses and b-splines). One part gives that object (a single face a Face, edges alone a Wire if they
    make one, else a Shape); several give a Compound of them, nothing glued across parts (a file px.WriteBrep wrote reads
    back with its Compounds as they were). A file with curved faces, parts off one plane, curves planex does not read or
    anything its reader cannot follow goes through OCC (with planex2d-occ): a px3.Shape, or a planex Shape if it lies in
    one plane after all. px3.FromBrep reads every file through OCC, always as a px3.Shape. BREP carries no names or other
    properties, and no unit: the numbers come as they are, times scale.

    Args:
        path: the BREP file.
        scale: what the file's numbers are multiplied by; px.Auto is 1.

        id: the id of what it reads; through OCC the px3.Shape's id and the scope of its ids (BREP.1.Face.12, ...);
            default the format and a number, counted across the session.
    Returns:
        the Face, Wire or Shape of a single part, else a Compound of the parts; a px3.Shape through OCC.

    Raises:
        TypeError: scale is None.
        ValueError: the file is no BREP file; without planex2d-occ a face is curved or a part does not lie in one plane;
            scale is not a positive number.

    Examples:
        plate = px.FromBrep("plate.brep")
    """
    from ._planex import _FromBrepText, _UnreadContent
    factor = read_factor(1.0, scale, "FromBrep")
    with open(path, encoding="latin-1") as f:
        text = f.read()
    try:
        return _given_id(_assembled(_FromBrepText(text, factor)), id)
    except ValueError as e:
        from . import _occ

        if not _occ.loaded:
            raise
        planar = e
    try:
        from ._part import _merging, _result

        return _result(_through_occ(path, factor, (".brep",), "BREP", id, _merging(None, "FromBrep")))
    except Exception:
        if isinstance(planar, _UnreadContent):
            raise
        raise planar from None


def _through_occ(path, factor, extensions, kind, id, merging=None):
    """the file read by netgen's OCC, its numbers (millimetres for STEP and IGES) times factor: a px3.Shape; with merging
    (the reading call's name) its faces on one surface merged"""
    import shutil
    import tempfile

    from netgen.occ import OCCGeometry

    from ._part import _wrap

    if os.path.splitext(str(path))[1].lower() in extensions:
        shape = OCCGeometry(str(path)).shape
    else:
        with tempfile.TemporaryDirectory() as folder:
            copy = os.path.join(folder, "file" + extensions[0])
            shutil.copyfile(path, copy)
            shape = OCCGeometry(copy).shape
    part = _wrap(shape, kind, id, merging)
    if factor != 1.0:
        part.Scale((0, 0, 0), factor, scale_maxh=True)
    return part


def FromIges(path: str | os.PathLike, /, unit: float | Auto = Auto, scale: float | Auto = Auto, *,
             merge_faces: bool | None = None, id: str | None = None) -> Face | Shape | Wire | px3.Shape:
    """Reads an IGES file through OCC (with planex2d-occ): a planex Shape if it lies in one plane, else a px3.Shape.

    netgen's OCC reads the file with its names. The coordinates come in meters, converted from the unit the file names,
    or multiplied by scale. px3.FromIges is the same call.

    Args:
        path: the IGES file.
        unit: the length the file counts in; px.Auto takes the one it names.
        scale: what the file's numbers are multiplied by; px.Auto converts them from unit into meters, 1 keeps them.
        merge_faces: True merges the faces that lie on one surface and touch into one face, as px3.MergeFaces (other CAD
            often writes a face in pieces); False keeps them as read; None takes px.config.merge_faces_on_import (False by
            default). A merge its check refuses keeps the faces as read, with a warning.

        id: the id of what it reads; through OCC the px3.Shape's id and the scope of its ids (IGES.1.Face.12, ...);
            default the format and a number, counted across the session.
    Raises:
        ImportError: planex2d-occ is not installed.
        TypeError: unit is a name; unit or scale is None.
        ValueError: OCC cannot read the file; unit is not a positive length, scale not a positive number.

    Examples:
        part = px3.FromIges("bracket.igs")
    """
    _occ_needed("FromIges")
    from ._planex import _IgesMillimetresPerUnit

    given, factor = _reading(unit, scale, "FromIges")
    mm = _IgesMillimetresPerUnit(str(path))
    millimetres = factor if factor is not None else given if given is not None else mm * 1e-3
    from ._part import _merging, _result

    return _result(_through_occ(path, millimetres / mm, (".iges",), "IGES", id, _merging(merge_faces, "FromIges")))


def WriteIges(obj: Face | Shape | Wire | Sketch | QuickSketch | Compound | px3.Shape, path: str | os.PathLike, /,
              unit: float = m, scale: float | Auto = Auto, **options: Any) -> None:
    """Writes the object as an IGES file through OCC (with planex2d-occ).

    A planex object goes as its export (obj.ToOCCShape with the options), a px3.Shape as it is. The file counts in unit;
    by default the model's numbers are taken as meters and converted into unit. IGES gets no names.

    Args:
        obj: the Face, Shape, Wire, sketch, Compound or px3.Shape to write.
        path: the file to write; without an extension .igs is added.
        unit: the length the file counts in: the meter with an SI prefix (px.m, px.cm, px.mm, px.um), the inch, foot or
            mil (px.inch, px.mil).
        scale: what the model's numbers are multiplied by; px.Auto converts them from meters into unit, 1 writes them
            as they are.
        options: the export options of a planex object, as for obj.ToOCCShape.

    Raises:
        ImportError: planex2d-occ is not installed.
        TypeError: unit is a name, not a length; scale is None; options with a px3.Shape.
        ValueError: unit is not a positive length or one IGES does not name; scale is not a positive number.

    Examples:
        px.WriteIges(face, "plate.igs", unit=px.mm)
        part.WriteIges("bracket.igs")
    """
    _occ_needed("WriteIges")
    from ._planex import _WriteIges
    from ._sketches import sketch_types

    unit = check_length(unit, "WriteIges")
    factor = write_factor(unit, scale, "WriteIges")
    name = _occ_unit(unit, "WriteIges").replace("INCH", "IN")
    if _is_part(obj):
        _no_options(options, "WriteIges")
        shape = obj.ToOCCShape()
    else:
        shape = (obj.Shape() if isinstance(obj, sketch_types) else obj).ToOCCShape(**options)
    _WriteIges(shape, str(with_extension(path, ".igs")), name, factor * unit * 1000.0)
