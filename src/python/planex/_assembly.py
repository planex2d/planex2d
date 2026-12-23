# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.Assembly: parts placed as instances under constraints between their elements, kept by reference."""
from __future__ import annotations

from typing import Any

from . import _planex as px
from ._auto import Auto, is_auto
from ._caller import warn
from ._fileunits import check_length, write_factor
from ._io import _occ_unit
from ._paths import with_extension
from ._units import m

_m = px._px3


class Instance:
    """A part placed in an assembly: asm("pin1").

    Its id is its name in the assembly; part the object it was added from (kept by reference); placement where its
    part's own axes stand; shape the part placed there, its ids behind the instance's (pin1.Pad.1.Face.2).

    Examples:
        asm("pin1").placement.origin
    """

    def __init__(self, assembly: Assembly, index: int) -> None:
        self._assembly = assembly
        self._index = index

    @property
    def id(self) -> str:
        """id: str

        The instance's id in its assembly."""
        return self._assembly._asm._instances[self._index]

    @property
    def part(self) -> Any:
        """part: px3.Part | px3.Shape

        The object it was added from; Update reads it anew."""
        return self._assembly._parts[self._index]

    @property
    def placement(self) -> Any:
        """placement: px.Plane

        Where its part's own axes stand: the origin and the directions of its x, y and z."""
        return self._assembly._asm._PlacementOf(self._index)

    @property
    def shape(self) -> Any:
        """shape: px3.Shape

        Its part as last read, placed, the ids behind the instance's (pin1.Pad.1.Face.2)."""
        return self._assembly._asm._Placed(self._index)

    @property
    def faces(self) -> Any:
        """faces: Selection

        The placed part's faces; their ids name them in Constrain."""
        return self.shape.faces

    @property
    def edges(self) -> Any:
        """edges: Selection

        The placed part's edges."""
        return self.shape.edges

    @property
    def vertices(self) -> Any:
        """vertices: Selection

        The placed part's vertices."""
        return self.shape.vertices

    def __repr__(self) -> str:
        return f"<instance {self.id} of {self.part.id}>"


def _reference(r, call):
    """an element's id in the assembly: a string as it is, an instance's face, edge or vertex by its id, a selection of
    one as that element"""
    from ._select import Selection

    if isinstance(r, str):
        return r
    if isinstance(r, Selection):
        if len(r) != 1:
            raise TypeError(f"{call}: the selection holds {len(r)} elements; a constraint takes one: select it by its id "
                            "or name, or take one of them ([0])")
        r = r[0]
    local = getattr(r, "_local", None)
    if local is None:
        raise TypeError(f"{call}: {r!r} is no element: give its id in the assembly ('pin1.Pad.1.Face.2') or take it from the "
                        "instance (asm('pin1').faces...)")
    return local


class Assembly:
    """Parts placed as instances under constraints between their elements.

    Add places a part, kept by reference: Update reads every part anew, so a part changed after Add enters with the
    next Update. Constrain joins two instances' elements by their ids in the assembly (the instance's id, then the
    element's id in its part) and solves at once, moving the parts as little as the constraints let them. A face, edge or
    vertex stands for its plane, axis or point as the constraint needs: a circle edge for its axis (Concentric, Angle,
    Parallel, Perpendicular), its centre (Distance, Coincident) or its axis and radius (Contact); a line edge for its
    whole line. ToOCCShape hands the placed parts to netgen, the instances named in glue= glued.

    Args:
        id: the assembly's id; default Assembly and the next number, counted across the session (Assembly.1).

    Examples:
        asm = px3.Assembly().Add(plate).Add(pin, id="pin1", at=(0, 0, 20))
        asm.Constrain("pin1.shaft", "plate.bore", px3.Concentric).Constrain("pin1.collar", "plate.top", px3.Contact)
    """

    _kernel = _m

    def __init__(self, *, id: str | None = None) -> None:
        if id is not None:
            px._CheckUserId(id)
        self._asm = self._kernel._Assembly()
        self._asm.id = id if id is not None else px._NextId("Assembly")
        self._parts = []
        self._counts = []
        self._version = 0

    @property
    def id(self) -> str:
        """id: str

        The assembly's id: Assembly and a number, given when it is made (Assembly.1), or set."""
        return self._asm.id

    @id.setter
    def id(self, value: str) -> None:
        px._CheckUserId(value)
        self._asm.id = value

    @property
    def instances(self) -> list:
        """instances: list[Instance]

        The instances, in the order they were added."""
        return [Instance(self, k) for k in range(len(self._parts))]

    @property
    def constraints(self) -> list:
        """constraints: list[str]

        The constraints' ids, in the order they were made (Concentric.1, or the id= given)."""
        return list(self._asm._constraints)

    @property
    def dof(self) -> int:
        """dof: int

        How many ways the instances can still move: 6 per instance not fixed, less what the constraints hold."""
        return self._asm._dof

    @property
    def status(self) -> str:
        """status: str

        'full' when the constraints hold every instance, 'under' when some can still move; redundant constraints are in
        redundant."""
        return "full" if self._asm._dof == 0 else "under"

    @property
    def redundant(self) -> list:
        """redundant: list[str]

        The ids of the constraints that follow from the others (the assembly is solved, so consistently)."""
        return list(self._asm._redundant)

    def FreeMotions(self) -> list:
        """The ways the instances can still move, one per degree of freedom (dof of them).

        Each motion is a dict of the instances it moves, each with "slide", the direction its origin goes, and/or
        "turn", the axis it turns about ({"point": a point on the axis, the one nearest the instance's origin, "axis":
        the direction}); both for a screw. The motions that turn nothing come first, then the turns; each instance's in
        the order of the instances. A motion is scaled so that its first instance slides or turns at unit speed.

        Examples:
            asm.FreeMotions()
            [list(m) for m in asm.FreeMotions()]
        """
        return list(self._asm._FreeMotions())

    def __call__(self, instance: str, /) -> Instance:
        """The instance of this id.

        Examples:
            asm("pin1")
        """
        return Instance(self, self._index(instance, "asm(...)"))

    def __repr__(self) -> str:
        return f"px3.Assembly({self.id}, {len(self._parts)} instances, {len(self.constraints)} constraints)"

    def _index(self, instance, call):
        ids = self._asm._instances
        if instance not in ids:
            raise ValueError(f"{call}: no instance {instance!r} here; the instances: {', '.join(ids) or 'none'}")
        return ids.index(instance)

    def _indices(self, instances, call):
        return [self._index(i, call) for i in ([instances] if isinstance(instances, str) else instances)]

    @classmethod
    def _body(cls, part, call):
        if isinstance(part, Assembly):
            return part._asm
        body = part._exported if hasattr(type(part), "_exported") else getattr(part, "_shape3", part)
        if not isinstance(body, cls._kernel.Shape):
            raise TypeError(f"{call}: {part!r} is no px3.Part, px3.Shape or px3.Assembly")
        return body

    @staticmethod
    def _count(part):
        return part._changes

    @property
    def _changes(self):
        """raised by every change of its own and of its parts: a parent assembly's warning reads it"""
        return self._version + sum(self._count(p) for p in self._parts)

    def _placement(self, at, call):
        if at is None:
            return px.Plane(px.XY)
        if isinstance(at, px.Plane):
            return at
        if isinstance(at, str):
            raise TypeError(f"{call}: at= is a point (x, y, z) or a px.Plane, not {at!r}")
        point = tuple(float(c) for c in at)
        return px.Plane(px.XY, point, origin=point)

    def Add(self, part: Any, /, id: str | None = None, at: Any = None) -> Assembly:
        """Places a part as an instance, kept by reference.

        Args:
            part: a px3.Part or px3.Shape; Update reads it anew. A px3.Assembly is a rigid sub-assembly: its placed
                instances as one part, its elements named through it (axle.wheel1.Pad.1.Face.2).
            id: the instance's id; default the part's id, a further instance of the same part its place behind it
                (pin, pin.2, pin.3).
            at: where the part's own origin goes: a point (x, y, z), its axes parallel to the assembly's, or a px.Plane,
                its axes on the plane's; default the assembly's origin. The constraints start from there and move it as
                little as they need.

        Raises:
            ValueError: the id is taken in the assembly or breaks the id rule.
            TypeError: part is no px3.Part or px3.Shape.

        Examples:
            px3.Assembly().Add(plate).Add(pin, at=(0, 0, 20)).Add(pin, at=(10, 0, 20))
        """
        body = self._body(part, "Add")
        if id is not None:
            px._CheckUserId(id)
            instance = id
        else:
            same = sum(1 for p in self._parts if p is part)
            instance = part.id if same == 0 else f"{part.id}.{same + 1}"
        like = next((k for k, p in enumerate(self._parts) if p is part and self._counts[k] == self._count(part)), -1)
        self._asm._Add(instance, body, self._placement(at, "Add"), like)
        self._parts.append(part)
        self._counts.append(self._count(part))
        self._version += 1
        return self

    def Constrain(self, *args: Any, id: str | None = None, orientation: Any = Auto, dir: Any = None) -> Assembly:
        """Adds a constraint between two instances' elements and solves at once.

        Args:
            args: the two elements, by their ids in the assembly ("pin1.Pad.1.Face.2") or taken from an instance
                (asm("pin1").faces...), then the kind (px3.Concentric, px3.Coincident, px3.Contact, px3.Distance,
                px3.Angle, px3.Parallel, px3.Perpendicular), then a Distance's length or an Angle's degrees. px3.Fix takes
                one instance's id and holds it where it stands; px3.FixX, px3.FixY and px3.FixZ, and px3.Fix with dir=,
                hold only the coordinates of its points along that direction: it still slides across the direction and
                turns about it. Between a line (an axis) and a plane, Perpendicular stands
                the line along the plane's normal, Parallel lays it along the plane, and Angle is the line's angle to the
                plane itself.
            id: the constraint's id, for Update's values; default its kind and the next number (Distance.1).
            orientation: px3.Same or px3.Opposite for the two directions; px3.Auto, the default, as they stand at each
                solve. Contact always faces.
            dir: px3.Fix's direction (x, y, z) in the assembly's axes: the instance's points keep their coordinates
                along it.

        Raises:
            ValueError: an element or instance this assembly does not have, elements a kind does not take, a dir of no
                length, or no placement that satisfies the constraint with the others (then nothing changes).
            TypeError: no kind, a value a kind does not take, or dir= with a kind other than px3.Fix.

        Examples:
            asm.Constrain("pin1.shaft", "plate.bore", px3.Concentric)
            asm.Constrain("pin1.foot", "plate.top", px3.Distance, 2, id="lift")
            asm.Add(long_pin, id="rod", at=(0, 0, 20)).Constrain("rod", px3.FixZ)
        """
        kinds = [k for k, a in enumerate(args) if isinstance(a, _m.Constraint)]
        if len(kinds) != 1:
            raise TypeError("Constrain: give one kind (px3.Concentric, px3.Contact, px3.Distance, ...) after the elements")
        k = kinds[0]
        kind, refs, rest = args[k], args[:k], args[k + 1:]
        wants = 1 if kind in (_m.Constraint.Distance, _m.Constraint.Angle) else 0
        if len(rest) != wants:
            raise TypeError(f"Constrain: {kind.name} takes {'one value' if wants else 'no value'} after it")
        if dir is not None and kind != _m.Constraint.Fix:
            raise TypeError(f"Constrain(dir=): only px3.Fix takes a direction, not px3.{kind.name}")
        if kind in (_m.Constraint.Fix, _m.Constraint.FixX, _m.Constraint.FixY, _m.Constraint.FixZ):
            if len(refs) != 1 or not isinstance(refs[0], str):
                raise TypeError(f"Constrain: px3.{kind.name} takes one instance's id: asm.Constrain('plate', px3.{kind.name})")
            a = b = refs[0]
        else:
            if len(refs) != 2:
                raise TypeError(f"Constrain: {kind.name} takes two elements, then the kind")
            a, b = (_reference(r, "Constrain") for r in refs)
        if is_auto(orientation, "Constrain", "orientation"):
            orientation = _m.Orientation.Auto
        elif not isinstance(orientation, _m.Orientation):
            raise TypeError("Constrain(orientation=): px3.Same, px3.Opposite or px3.Auto")
        value = float(rest[0]) if rest else 0.0
        self._asm._Constrain(a, b, getattr(self._kernel.Constraint, kind.name), value, getattr(self._kernel.Orientation, orientation.name),
                             "" if id is None else id, dir)
        self._version += 1
        return self

    def Update(self, values: dict | None = None, steps: int = 1) -> Assembly:
        """Reads every part anew, looks every constraint's elements up in it by their ids, and solves with the values set.

        Args:
            values: new values, {constraint id: value}: a Distance's length, an Angle's degrees.
            steps: the fewest steps the values are walked in; the walk takes smaller ones where the parts would jump.

        Raises:
            ValueError: a constraint's element is gone from its part, an id is no constraint with a value, or no
                placement satisfies the constraints; then nothing changes.

        Examples:
            asm.Update()
            asm.Update({"height": 5}, steps=10)
        """
        parts = [self._body(p, "Update") for p in self._parts]
        self._asm._Update(parts, {str(k): float(v) for k, v in (values or {}).items()}, int(steps))
        self._counts = [self._count(p) for p in self._parts]
        self._version += 1
        return self

    def Replace(self, target: Any, new: Any, /) -> Assembly:
        """Puts another part in the place of one instance's, or of every instance of a part, and solves.

        Args:
            target: an instance's id, or a part: every instance of it.
            new: the px3.Part or px3.Shape that replaces it; every constraint's element is looked up in it by its id.

        Raises:
            ValueError: the new part lacks an element a constraint names, or no placement satisfies the constraints;
                then nothing changes.

        Examples:
            asm.Replace("pin1", long_pin)
        """
        if isinstance(target, str):
            replaced = [self._index(target, "Replace")]
        else:
            replaced = [k for k, p in enumerate(self._parts) if p is target]
            if not replaced:
                raise ValueError(f"Replace: {target!r} is placed in no instance here")
        self._asm._Replace(replaced, self._body(new, "Replace"))
        for k in replaced:
            self._parts[k] = new
            self._counts[k] = self._count(new)
        self._version += 1
        return self

    def _moved(self, args, call, count):
        """(instances, the rest): instance ids first, else every instance"""
        if args and (isinstance(args[0], str) or (isinstance(args[0], (list, tuple)) and args[0] and isinstance(args[0][0], str))):
            return self._indices(args[0], call), args[1:]
        if len(args) != count:
            raise TypeError(f"{call}: give the instances' ids first, or only the move for the whole assembly")
        return list(range(len(self._parts))), args

    def Translate(self, *args: Any, respect_constraints: bool = True) -> Assembly:
        """Moves instances by d, or the whole assembly.

        Args:
            args: the instances' ids (one or a list), then d (dx, dy, dz); d alone moves the whole assembly.
            respect_constraints: True: as far as their constraints let them go; False: exactly by d, the constraints
                solved again at the next Update.

        Examples:
            asm.Translate("pin1", (0, 0, 5))
            asm.Translate("pin1", (30, 0, 0), respect_constraints=False)
        """
        moved, rest = self._moved(args, "Translate", 1)
        respect = respect_constraints and len(moved) < len(self._parts)
        self._asm._Translate(moved, tuple(float(c) for c in rest[0]), respect)
        self._version += 1
        return self

    def Rotate(self, *args: Any, respect_constraints: bool = True) -> Assembly:
        """Turns instances about an axis, or the whole assembly.

        Args:
            args: the instances' ids (one or a list), then a point on the axis (x, y, z), its direction (dx, dy, dz)
                and the angle in degrees; without ids the whole assembly turns.
            respect_constraints: True: as far as their constraints let them turn; False: exactly, the constraints solved
                again at the next Update.

        Examples:
            asm.Rotate("pin1", (20, 20, 0), (0, 0, 1), 30)
        """
        moved, rest = self._moved(args, "Rotate", 3)
        if len(rest) != 3:
            raise TypeError("Rotate: give the point, the direction and the angle")
        respect = respect_constraints and len(moved) < len(self._parts)
        self._asm._Rotate(moved, tuple(float(c) for c in rest[0]), tuple(float(c) for c in rest[1]), float(rest[2]), respect)
        self._version += 1
        return self

    def Place(self, instances: Any, at: Any, /) -> Assembly:
        """Puts instances exactly at a place, the constraints solved again at the next Update.

        Args:
            instances: an instance's id or a list of them.
            at: where their part's origin goes: a point (x, y, z) or a px.Plane, as Add's at=.

        Examples:
            asm.Place("pin1", (40, 0, 20))
        """
        moved = self._indices(instances, "Place")
        self._asm._Place(moved, [self._placement(at, "Place")] * len(moved), False)
        self._version += 1
        return self

    def Drag(self, instances: Any, to: Any, /) -> Assembly:
        """Pulls instances towards a place, as a mouse drag does: as near as their constraints let them go.

        Args:
            instances: an instance's id or a list of them.
            to: where their part's origin goes: a point (x, y, z), its axes kept, or a px.Plane, its axes too.

        Examples:
            asm.Drag("pin1", (20, 20, 30))
        """
        moved = self._indices(instances, "Drag")
        if isinstance(to, px.Plane):
            places = [to] * len(moved)
        else:
            places = []
            for k in moved:
                p = self._asm._PlacementOf(k)
                point = tuple(float(c) for c in to)
                places.append(px.Plane(p, point, origin=point))
        self._asm._Place(moved, places, True)
        self._version += 1
        return self

    def _warn_changed(self, call):
        changed = [self._asm._instances[k] for k, p in enumerate(self._parts) if self._count(p) != self._counts[k]]
        if changed:
            warn(f"{call}: {', '.join(changed)} changed since the last Update: asm.Update() reads {'them' if len(changed) > 1 else 'it'}",
                 px.PlanexWarning)

    def _groups(self, glue):
        if glue is None or glue is False:
            return []
        if glue is True:
            return [list(range(len(self._parts)))]
        glue = list(glue)
        if glue and all(isinstance(g, str) for g in glue):
            return [self._indices(glue, "ToOCCShape(glue=)")]
        return [self._indices(g, "ToOCCShape(glue=)") for g in glue]

    def ToOCCShape(self, glue: Any = None) -> Any:
        """The placed parts as netgen's OCC shape, the instances named in glue= glued.

        Args:
            glue: instances whose touching faces become shared, so netgen's mesh is conforming there: a list of
                instance ids (one group), a list of lists (groups glued each on their own; groups that share an
                instance as one), or True for all; default none. The rest go in beside them.

        Raises:
            ValueError: two glued instances overlap (the glue would make their overlap a solid of its own).

        Examples:
            asm.ToOCCShape(glue=["pin1", "plate"])
        """
        self._warn_changed("ToOCCShape")
        return self._asm._Exported(self._groups(glue)).ToOCCShape()

    def WriteStep(self, path: Any, /, unit: float = m, scale: Any = Auto) -> None:
        """Writes the assembly as a STEP file with its structure: a part once, each instance a component at its placement
        named by its id; the parts' solid and face names go along.

        Args:
            path: the file; without an extension .step is added.
            unit: the length the file counts in (px.m, px.mm, ...), as px3.Shape's WriteStep.
            scale: what the numbers are multiplied by; px.Auto converts them from meters into unit.

        Examples:
            asm.WriteStep("rig", unit=px.mm, scale=1)
        """
        unit = check_length(unit, "WriteStep")
        factor = write_factor(unit, scale, "WriteStep") * px._StepWriteScale(unit)
        self._warn_changed("WriteStep")
        before = px._StepWriteUnit(_occ_unit(unit, "WriteStep"))
        try:
            self._asm._WriteStep(str(with_extension(path, ".step")), factor)
        finally:
            px._StepWriteUnit(before)

    def Measure(self, name: Any = None, to: Any = None) -> dict:
        """The measures of the placed instances, or of their elements, as px3.Shape.Measure gives them.

        Args:
            name: None measures the whole assembly (its volume, center, inertia, ...); an element's id in the assembly
                ("pin1.shaft"), a glob or a name, as px3.Shape.Measure takes them.
            to: an element's id in the assembly, a point (x, y, z), or what px3.Shape.Measure takes: the measures
                between instead (distance, angle, axis_distance, ...).

        Examples:
            asm.Measure()["volume"]
            asm.Measure("pin1.foot", to="plate.top")["distance"]
        """
        self._warn_changed("Measure")
        return self._asm._Exported([]).Measure(name, to)

    def Plot3d(self, **kwargs: Any) -> Any:
        """The placed parts drawn by px3.Plot3d (its options as keywords).

        Examples:
            asm.Plot3d()
        """
        from ._plot3d import Plot3d as _plot3d

        self._warn_changed("Plot3d")
        return _plot3d(self._asm._Exported([]), **kwargs)


class _OwnAssembly(Assembly):
    """test hook: px3.Assembly with its parts on the own kernel, until px3's calls move there"""

    _kernel = px._px3own
