# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

from __future__ import annotations

import os
from typing import TYPE_CHECKING

from ._auto import Auto
from ._fileunits import read_factor
from ._io import _reading, _step_occ_factor, _through_occ
from ._part import _merging

if TYPE_CHECKING:
    from . import px3


def FromBrep(path: str | os.PathLike, /, scale: float | Auto = Auto, *, merge_faces: bool | None = None,
             id: str | None = None) -> px3.Shape:
    """Reads a BREP file (OCC's text format) through OCC: a px3.Shape, also where the file lies in one plane.

    BREP carries no names or other properties, and no unit: the numbers come as they are, times scale. px.FromBrep reads
    a planar file without OCC as a planex object.

    Args:
        path: the BREP file.
        scale: what the file's numbers are multiplied by; px.Auto is 1.
        merge_faces: True merges the faces that lie on one surface and touch into one face, as px3.MergeFaces (other CAD
            often writes a face in pieces); False keeps them as read; None takes px.config.merge_faces_on_import (False by
            default). A merge its check refuses keeps the faces as read, with a warning.

        id: the px3.Shape's id and the scope of its ids (BREP.1.Face.12, ...); default the format and a number, counted
            across the session.
    Returns:
        the px3.Shape.

    Raises:
        TypeError: scale is None.
        ValueError: scale is not a positive number.
        RuntimeError: OCC cannot read the file.

    Examples:
        bracket = px3.FromBrep("bracket.brep")
        plate = px3.FromBrep("plate.brep", scale=1e-3)
    """
    return _through_occ(path, read_factor(1.0, scale, "FromBrep"), (".brep",), "BREP", id, _merging(merge_faces, "FromBrep"))


def FromStep(path: str | os.PathLike, /, unit: float | Auto = Auto, scale: float | Auto = Auto, *,
             merge_faces: bool | None = None, id: str | None = None) -> px3.Shape:
    """Reads a STEP file through OCC: a px3.Shape with the file's names, also where the file lies in one plane.

    The coordinates come in meters, converted from the unit the file names, or multiplied by scale. px.FromStep reads a
    planar file without OCC as a planex object.

    Args:
        path: the STEP file.
        unit: the length the file counts in; px.Auto takes the one it names.
        scale: what the file's numbers are multiplied by; px.Auto converts them from unit into meters, 1 keeps them.
        merge_faces: True merges the faces that lie on one surface and touch into one face, as px3.MergeFaces (other CAD
            often writes a face in pieces); False keeps them as read; None takes px.config.merge_faces_on_import (False by
            default). A merge its check refuses keeps the faces as read, with a warning.

        id: the px3.Shape's id and the scope of its ids (STEP.1.Face.12, ...); default the format and a number, counted
            across the session.
    Returns:
        the px3.Shape.

    Raises:
        TypeError: unit is a name; unit or scale is None.
        ValueError: with unit or scale, the file names no length unit; unit is not a positive length, scale not a
            positive number.
        RuntimeError: OCC cannot read the file.

    Examples:
        bracket = px3.FromStep("bracket.step")
        plate = px3.FromStep("plate.step", unit=px.mm, scale=1)
    """
    given, factor = _reading(unit, scale, "FromStep")
    merging = _merging(merge_faces, "FromStep")
    # netgen's OCC reads a STEP file in millimetres: the file's own unit is needed only for unit= or scale=
    if given is None and factor is None:
        return _through_occ(path, 1e-3, (".step", ".stp"), "STEP", id, merging)
    with open(path, encoding="latin-1") as f:
        text = f.read()
    return _through_occ(path, _step_occ_factor(text, given, factor), (".step", ".stp"), "STEP", id, merging)
