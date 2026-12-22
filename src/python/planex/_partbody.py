# SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
# SPDX-License-Identifier: LGPL-2.1-or-later

"""px3.Part: one body built by its features in order, with the sketches they take; each feature keeps its inputs and
the body it made, and the part rebuilds from the first feature whose inputs changed."""
from __future__ import annotations

import functools
import inspect
import itertools
import math
import re
import weakref
from typing import Any, NamedTuple

from . import _planex as px
from . import _part
from ._partcurves import CurveMembers, _FACE_VIEWS, _Curves, _Run, _fillet_curves, _names_corner, _through_on, _trim_curve
from ._select import Selection
from ._auto import Auto
from ._caller import warn
from ._expressions import _Parse

# the scope a feature is made under before it takes its number in the part: without a dot, it passes the px3 calls' id
# check
_scopes = itertools.count(1)
_SKETCHES = ("profile", "spine", "sketch")
_FACES = ("faces", "keep")
_FACE = ("neutral", "face", "until")
_EDGES = ("edges",)
_CHAINS = ("spine", "guides", "sections")
_KINDS = ("solids", "faces", "edges", "vertices")
# the properties a part keeps on its body's elements through rebuilds, by kind
_KEPT = {"solids": ("name", "col", "maxh", "minh", "hpref", "layer"),
         "faces": ("name", "col", "maxh", "minh", "hpref", "layer", "quad_dominated"),
         "edges": ("name", "col", "maxh", "minh", "hpref", "layer"),
         "vertices": ("name", "maxh", "hpref")}


class Feature(NamedTuple):
    """a feature of a part: its kind, its full id (Part.1.Pad.1) and whether it is active"""
    kind: str
    id: str
    active: bool = True


class _Ids(tuple):
    """the ids within the part a feature's faces or edges resolved to when it was made or edited; one: a single face"""

    def __new__(cls, ids, one):
        self = super().__new__(cls, ids)
        self.one = one
        return self


class _Step:
    """a feature: its kind, its id in the part, its inputs by the px3 call's names, how it runs, the body it made and
    what it read then"""

    def __init__(self, kind, local, args, call, mode, keywords):
        self.kind, self.local, self.args, self.call, self.mode, self.keywords = kind, local, args, call, mode, keywords
        self.active = True
        self.body = None
        self.curves = _Curves()
        self.read = None


def _is_value(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _mentions(v, name):
    """whether an input names name or something under it, as an id"""
    if isinstance(v, str):
        return v == name or v.startswith(name + ".")
    if isinstance(v, dict):
        v = list(v.values())
    return isinstance(v, (list, tuple)) and any(_mentions(x, name) for x in v)


def _mirror_plane(args, call):
    """Mirror's arguments, a px.Plane, px.XZ, a flat face or a point and a normal, as the px.Plane they give"""
    if len(args) == 2:
        return px.Plane(*args)
    if len(args) != 1:
        raise TypeError(f"{call}: a plane (px.Plane, px.XY, a flat face of a part) or point, normal")
    if isinstance(args[0], _FACE_VIEWS):
        try:
            flat = args[0]._reference["primitive"] == "plane"
        except NotImplementedError:  # the own kernel's reference exists for planar faces only
            flat = False
        if not flat:
            raise ValueError(f"{call}(plane): the face is not flat; give a plane or a flat face")
        return _frame(args[0])
    return px.Plane(args[0])


def _frame(face):
    """the plane of a planar face in the frame its plane gives (the global origin and x projected onto it)"""
    r = face._reference
    if r["primitive"] != "plane":
        raise ValueError(f"{face.id} is no planar face: a sketch goes on a plane or a planar face")
    return px.Plane(r["point"], r["direction"])


def _in(frame, plane):
    """plane's origin and directions in frame's coordinates"""
    def coords(v, at):
        d = [v[k] - at[k] for k in range(3)]
        return tuple(sum(d[k] * axis[k] for k in range(3)) for axis in (frame.h, frame.v, frame.normal))
    zero = (0.0, 0.0, 0.0)
    return coords(plane.origin, frame.origin), coords(plane.normal, zero), coords(plane.h, zero)


def _out(frame, rel):
    """the plane whose origin and directions are rel in frame's coordinates"""
    def point(c, at):
        return tuple(at[k] + c[0] * frame.h[k] + c[1] * frame.v[k] + c[2] * frame.normal[k] for k in range(3))
    zero = (0.0, 0.0, 0.0)
    origin, normal, h = rel
    return px.Plane(origin=point(origin, frame.origin), normal=point(normal, zero), axis=point(h, zero))


class Part(CurveMembers):
    """A part: one body, built by its features in order, with the sketches they take.

    The adding features (Pad, Revolve, Sweep, MultiSections, Add) unite with the body, the first one starts it; the
    removing ones (Pocket, Hole, RevolvedCut, SweptCut, Remove) cut from it; the others change it (Fillet, Chamfer, Shell,
    Thickness, Draft, RemoveFaces, Trim, Intersect). Each runs at once and returns the part. Features and sketches are
    numbered within the part (Pad.1, Sketch.1), their full ids behind the part's own (Part.1.Pad.1.Face.6); a sketch or
    a face of the body can be given by its id ("Sketch.-1", "Pad.1.Face.-1").

    Each feature keeps its inputs: its sketch, its faces and edges by the ids they had when it was made, and its values
    by the call's names (Pad.1.length, Fillet.1.r). Update sets values and rebuilds from the first feature whose inputs
    changed, a sketch drawn on a face moving with it; Expression drives values by formulas of parameters (Use), other
    values and the sketches' dimensions; Edit, Delete, Activate and Deactivate change the features. A sketch changed
    directly enters with the next Update. Several bodies are several parts, combined by px3's booleans.

    Args:
        id: the part's id; default Part and the next number, counted across the session (Part.1).

    Examples:
        part = px3.Part()
        sk = part.Sketch(px.XY).Move((0, 0)).Rectangle(40, 30)
        part.Pad(sk, 8).Fillet("Pad.1.Edge.4", 1).Update({"Pad.1.length": 12})
    """

    _rebuilds_with_parameters = True
    _calls = _part

    def __init__(self, *, id: str | None = None) -> None:
        if id is not None:
            px._CheckUserId(id)
        self._id = id if id is not None else px._NextId("Part")
        self._shape = None
        self._numbers = {}
        self._steps = []
        self._changes = 0
        self.sketches: list = []
        self._supports = {}
        self._formulas = {}
        self._parameters = []
        self._own = {}
        self._made = {}
        self._kept = {}
        self._kept_all = {}
        self._made_kept = {}
        self._curves = _Curves()
        self._images = []
        self._mirrored = None

    @property
    def id(self) -> str:
        """id: str

        The part's id: Part and a number, given when it is made (Part.1), or set; its features', sketches' and body's
        ids follow it (Part.1.Pad.1.Face.6)."""
        return self._id

    @id.setter
    def id(self, value: str) -> None:
        px._CheckUserId(value)
        old = self.id
        self._id = value
        for st in self._steps:
            if st.body is not None:
                st.body._SetOwnId(value)
            for shape in st.curves.items.values():
                shape._SetOwnId(value)
        for sk in self.sketches:
            sk._SetId(value + "." + sk.id[len(old) + 1:])
            sk._RenameProjectionOwner(old, value)

    @property
    def features(self) -> list:
        """features: list[Feature]

        The features in order: their kind, full id and whether they are active."""
        return [Feature(st.kind, f"{self.id}.{st.local}", st.active) for st in self._steps]

    @property
    def values(self) -> dict:
        """values: dict[str, float]

        Every feature's values by their names (Pad.1.length, Fillet.1.r), those driven by a formula included."""
        return {f"{st.local}.{name}": v for st in self._steps for name, v in st.args.items() if _is_value(v)}

    @property
    def _shape3(self):
        """the body, for px3's calls that take a part"""
        if self._shape is None:
            raise ValueError(f"{self.id} has no body yet: start it with an adding feature (Pad, Revolve, Sweep, "
                             "MultiSections) or Add")
        return self._shape

    @property
    def _exported(self):
        """the body, with px.config.export_curves its curves and points too"""
        curves = list(self._curves.items.values()) if px.config.export_curves else []
        if not curves:
            if self._shape is None and self._curves.items:
                raise ValueError(f"{self.id} has no body: px.config.export_curves = True exports its curves")
            return self._shape3
        out = _part._m._Curves(([self._shape] if self._shape is not None else []) + curves)
        out._SetOwnId(self.id)
        return out

    @property
    def shape(self):
        """shape: px3.Shape

        The body as a shape of its own (Shape and the next number), the ids in it as in the part."""
        return self._shape3.Copy()

    @property
    def curves(self):
        """curves: Selection

        The edges of the part's curves (Line, Arc, Polyline, ...), as views; a point of the part is part("Vertex.1")."""
        return Selection([e for shape in self._curves.items.values() for e in shape.edges])

    @property
    def faces(self):
        """faces: Selection

        The body's faces, as views."""
        return self._shape3.faces

    @property
    def edges(self):
        """edges: Selection

        The body's edges, as views."""
        return self._shape3.edges

    @property
    def vertices(self):
        """vertices: Selection

        The body's vertices, as views."""
        return self._shape3.vertices

    @property
    def solids(self):
        """solids: Selection

        The body's solids, as views."""
        return self._shape3.solids

    def __call__(self, *keys: Any, **kwargs: Any) -> Any:
        """The body's solids, faces, edges and vertices the keys choose, as px3.Shape's call does; a curve's id chooses its
        edges, a Vertex's id its point.

        Examples:
            part("Pad.1")
            part("Line.1")
        """
        if keys and not kwargs and all(isinstance(k, str) for k in keys):
            run = _Run(self, self._curves, self._shape, "part(...)")
            views = [run.views(k) for k in keys]
            if all(views):
                return Selection([v for vs in views for v in vs])
        return self._shape3(*keys, **kwargs)

    def __repr__(self) -> str:
        return f"px3.Part({self.id}, {len(self._steps)} features, {len(self.sketches)} sketches)"

    def _named(self, kind):
        n = self._numbers[kind] = self._numbers.get(kind, 0) + 1
        return f"{kind}.{n}"

    def _local(self, name):
        head = self.id + "."
        return name[len(head):] if name.startswith(head) else name

    def _sketch_of(self, profile):
        """a sketch of the part by its id ("Sketch.-1", "Sketch.2" or the full id); anything else as it is"""
        if not isinstance(profile, str):
            return profile
        local = self._local(profile)
        kind, _, number = local.partition(".")
        if kind == "Sketch" and number.lstrip("-").isdigit() and self.sketches:
            k = int(number)
            if k < 0 and -k <= len(self.sketches):
                return self.sketches[k]
            for sk in self.sketches:
                if sk.id == f"{self.id}.{local}":
                    return sk
        raise ValueError(f"{self.id}: no sketch {profile!r} here; the part's sketches: "
                         f"{', '.join(sk.id for sk in self.sketches) or 'none'}")

    def _step_at(self, feature, call):
        local = self._local(feature)
        for k, st in enumerate(self._steps):
            if st.local == local:
                return k
        raise ValueError(f"{call}: no feature {feature!r} in {self.id}; its features: "
                         f"{', '.join(st.local for st in self._steps) or 'none'}")

    def _body_before(self, k):
        return self._steps[k - 1].body if k > 0 else None

    def _resolved_ids(self, items, body, one, name, call):
        """faces or edges given by id, glob, view or selection, as the ids they have in body now"""
        if body is None:
            raise ValueError(f"{self.id} has no body yet: start it with an adding feature (Pad, Revolve, Sweep, "
                             "MultiSections) or Add")
        select = body.edges if name in _EDGES else body.faces
        if isinstance(items, str) or (isinstance(items, (list, tuple)) and items and all(isinstance(x, str) for x in items)):
            views = list(select(*([items] if isinstance(items, str) else items)))
        else:
            views = list(items) if isinstance(items, (list, tuple)) or hasattr(items, "_items") else [items]
        if one and len(views) != 1:
            raise ValueError(f"{call}: {name} chooses {len(views)} faces; it takes one face")
        return _Ids([v._local for v in views], one)

    def _args(self, member, given, body, call):
        """the inputs by name: sketches by id as the sketch, faces and edges as the ids they resolve to now"""
        args = {}
        for name, v in given.items():
            if name == "sections":
                v = [x if self._names_curves(x) else self._sketch_of(x) for x in v]
            elif self._names_chains(name, v):
                pass
            elif name in _SKETCHES:
                v = self._sketch_of(v)
            elif name in _EDGES or name in _FACES or name in _FACE:
                linked = isinstance(v, str) or hasattr(v, "_local") or hasattr(v, "_items") or (
                    isinstance(v, (list, tuple)) and v and (isinstance(v[0], str) or hasattr(v[0], "_local")))
                if linked:
                    v = self._resolved_ids(v, body, name in _FACE, name, call)
            args[name] = v
        return args

    def _names_curves(self, v, curves=None):
        """whether v names the part's curves by id: one, a list of them, or (guides) a list of such"""
        if isinstance(v, str):
            return bool(_Run(self, self._curves if curves is None else curves, None, "").views(v))
        return isinstance(v, (list, tuple)) and bool(v) and all(self._names_curves(x, curves) for x in v)

    def _names_chains(self, name, v, curves=None):
        """whether the input name takes the part's curves by id: a spine, guides, or sections some of which are"""
        if name == "sections":
            return any(self._names_curves(x, curves) for x in v)
        return name in _CHAINS and self._names_curves(v, curves)

    def _through_of(self, x, run, only=None):
        """the points a section's or guide's curves run through between each curve's ends, where a guide may cross a section:
        those in only"""
        keys = [x] if isinstance(x, str) else [k for k in x if isinstance(k, str)] if isinstance(x, (list, tuple)) else []
        points = [p for key in keys for p in list(_through_on(run, self._local(key)))[1:-1]]
        return points if only is None else [p for p in points if p in only]

    def _chain_of(self, name, v, curves, body, call, guides=None):
        """a spine's, guide's or section's curve ids as the edges they name now; guides and sections lists of chains,
        a section that names no curve as it is, a section cut only at the points a guide of the part runs through"""
        run = _Run(self, curves, body, call)

        def edges(keys):
            return [e for k in ([keys] if isinstance(keys, str) else keys) for e in run.edges(k)]
        if name == "sections":
            ids = [i for g in (guides or []) for i in ([g] if isinstance(g, str) else g if isinstance(g, (list, tuple)) else [])]
            through = {p for i in ids if isinstance(i, str) for p in _through_on(run, self._local(i))}
            return [(edges(x), self._through_of(x, run, through)) if self._names_curves(x, curves) else x for x in v]
        if name == "guides" and isinstance(v, (list, tuple)):
            return [(edges(x), self._through_of(x, run)) if self._names_curves(x, curves) else x for x in v]
        return edges(v)

    def _found(self, select, i):
        """the elements of an id the part stored; under the own id that replaced it since, if one did"""
        for key in (i, self._renamed(i)):
            try:
                return list(select(key))
            except ValueError:
                pass
        return []

    def _renamed(self, i):
        for fid, (oid, _, _) in self._own.items():
            if i == fid or i.startswith(fid + "."):
                i = oid + i[len(fid):]
        return i

    def _ids_now(self):
        """the ids of the body's elements by kind"""
        if self._shape is None:
            return {}
        return {kind: [v._local for v in getattr(self._shape, kind)] for kind in _KINDS}

    def _properties_now(self):
        """the kept properties of the body's elements by kind, in the elements' order"""
        if self._shape is None:
            return {}
        return {kind: [tuple(getattr(v, p) for p in _KEPT[kind]) for v in getattr(self._shape, kind)] for kind in _KINDS}

    def _remember_made(self):
        self._made = self._ids_now()
        self._made_kept = self._properties_now()

    def _note_own_ids(self):
        """the own ids set on the body's elements since the part made it: each kept with the id it replaced and the
        feature that was last, and set in every body of the part that has that element; a name, color or mesh size set
        since, kept with the element's id and the feature that was last, or the part's own where every element of the
        kind has it now or was changed (all faces at once, single ones after it kept with their elements)"""
        now = self._ids_now()
        for kind, made in self._made.items():
            for old, new in zip(made, now[kind]):
                if old != new:
                    self._keep_own_id(kind, old, new)
                    for body in {id(st.body): st.body for st in self._steps if st.body is not None}.values():
                        for v in self._found(getattr(body, kind), old):
                            if v._local == old:
                                v.id = new
        properties = self._properties_now()
        for kind, made in self._made_kept.items():
            for f, name in enumerate(_KEPT[kind]):
                pairs = [(local, before[f], after[f]) for local, before, after in zip(now[kind], made, properties[kind])]
                changed = [(local, value) for local, was, value in pairs if was != value]
                if not changed:
                    continue
                values = [value for _, value in changed]
                common = max(values, key=values.count)
                if common is not None and all(value == common or was != value for _, was, value in pairs):
                    self._kept_all[(kind, name)] = common
                    self._forget_kept(kind, name)
                    changed = [(local, value) for local, value in changed if value != common]
                for local, value in changed:
                    fields, _ = self._kept.get((kind, local), ({}, None))
                    self._kept[(kind, local)] = ({**fields, name: value}, self._steps[-1])
        self._made = now
        self._made_kept = properties

    def _forget_kept(self, kind, name):
        """name no longer kept on single elements of the kind: a setting on all of them replaced it"""
        for key in [key for key in self._kept if key[0] == kind]:
            fields, at = self._kept[key]
            rest = {n: v for n, v in fields.items() if n != name}
            if rest:
                self._kept[key] = (rest, at)
            else:
                del self._kept[key]

    def _keep_own_id(self, kind, old, new):
        for fid, (oid, k, at) in self._own.items():
            if oid == old:
                self._own[fid] = (new, k, at)
                return
        self._own[old] = (new, kind, self._steps[-1])

    def _own_ids_onto(self, st, body):
        """each own id set again on the element of the id it replaced; one set while st was the last feature must be
        in st's body"""
        for fid, (oid, kind, at) in self._own.items():
            if body is not None:
                for v in self._found(getattr(body, kind), fid):
                    if v._local == fid:
                        v.id = oid
            if at is st and (body is None or not self._found(getattr(body, kind), oid)):
                raise ValueError(f"{self.id}.{oid} was set on {fid}, which is gone from {self.id}: the part keeps its "
                                 "own ids, so nothing changed")

    def _own_properties_onto(self, st, body):
        """the part's own names, colors and mesh sizes set on every element of their kind, new ones too; then each kept
        on a single element set again on it; one set while st was the last feature must be on an element of st's body"""
        if body is not None:
            for (kind, name), value in self._kept_all.items():
                for v in getattr(body, kind):
                    setattr(v, name, value)
        for (kind, key), (fields, at) in self._kept.items():
            found = [] if body is None else [v for v in self._found(getattr(body, kind), key) if v._local in (key, self._renamed(key))]
            for v in found:
                for name, value in fields.items():
                    setattr(v, name, value)
            if at is st and not found:
                raise ValueError(f"{self.id}.{key}'s {', '.join(fields)} cannot stay: {key} is gone from {self.id}; the part "
                                 "keeps the names, colors and mesh sizes set on its elements, so nothing changed")

    def _views(self, st, ids, body, name):
        select = body.edges if name in _EDGES else body.faces
        views = []
        for i in ids:
            found = self._found(select, i)
            if not found:
                raise ValueError(f"{st.local}: {i} is gone from {self.id}: Edit or Delete the feature")
            views += found
        return views[0] if ids.one else views

    def _run(self, st, body, curves):
        """the body after the feature: made under a scope of its own, then its ids take the feature's number"""
        if st.mode != "add" and body is None:
            raise ValueError(f"{self.id} has no body yet: start it with an adding feature (Pad, Revolve, Sweep, "
                             "MultiSections) or Add")
        scope = f"PartFeature{next(_scopes)}"
        px._PauseIds()
        try:
            target = body.Copy() if st.mode == "change" else body
            a = {name: self._views(st, v, target, name) if isinstance(v, _Ids) else
                 self._chain_of(name, v, curves, body, st.kind, st.args.get("guides")) if self._names_chains(name, v, curves) else v
                 for name, v in st.args.items()}
            positional = [a[n] for n in a if n not in st.keywords]
            keywords = {n: a[n] for n in st.keywords}
            if st.mode == "add":
                made = st.call(*positional, id=scope, **keywords)
                if body is not None:
                    made = self._calls.Unify([body, made], id=scope)
            else:
                made = st.call(target, *positional, id=scope, **keywords)
        finally:
            px._ResumeIds()
        made._RenameScope(scope, st.local)
        made._SetOwnId(self.id)
        return made

    def _run_mirror(self, st, body, curves):
        """the body and curves after a mirror feature: copies of the part's own, or of another part's for its image,
        mirrored in the plane, the ids kept"""
        plane, other = st.args["plane"], st.args.get("other")
        if other is not None:
            body, curves = self._mirrored or (other._shape, other._curves)
        px._PauseIds()
        try:
            if body is not None:
                body = body.Copy()
                body.Mirror(plane)
                body._SetOwnId(self.id)
            return body, curves.mirrored(plane, self.id)
        finally:
            px._ResumeIds()

    def _is_image_of(self, part):
        return any(st.mode == "mirror" and st.args.get("other") is part for st in self._steps)

    def _follow(self, body, curves):
        """an image made again from its part's body and curves as they are now"""
        self._mirrored = (body, curves)
        try:
            self._rebuild(0)
        finally:
            self._mirrored = None

    def _images_in(self, st):
        """the part's own images a feature takes: h.Add(h.Mirrored(px.XY))"""
        return [x for v in st.args.values() for x in (v if isinstance(v, (list, tuple)) else [v]) if isinstance(x, Part) and x._is_image_of(self)]

    def _images_follow(self):
        """the images no feature of the part takes, made again after its rebuild; one that cannot be keeps its old shape, with a warning"""
        taken = {id(x) for st in self._steps for x in self._images_in(st)}
        self._images = [r for r in self._images if r() is not None]
        for image in [r() for r in self._images]:
            if image is None or id(image) in taken or not image._is_image_of(self):
                continue
            try:
                image._rebuild(0)
            except Exception as e:
                warn(f"{image.id}, the image of {self.id}, stays at the shape before the rebuild: {e}", px.PlanexWarning)

    def _run_curve(self, st, body, curves):
        """the curves after a curve feature, made from the curves and the body before it"""
        run = _Run(self, curves, body, st.kind)
        px._PauseIds()
        try:
            st.call(run, st.local, **st.args)
        finally:
            px._ResumeIds()
        return run.curves

    def _read(self, st):
        """what the feature read that can change outside it: its values and flags, its sketches, other bodies"""
        out = []
        for name, v in st.args.items():
            for x in (v if name == "sections" else [v]):
                if hasattr(x, "_state"):
                    out.append(x._state)
                elif hasattr(x, "_changes"):
                    out.append((id(x), x._changes))
                else:
                    out.append(x)
        return (st.active, tuple(map(repr, out)))

    def _place(self, st, body):
        """the sketches drawn on a face of the body st made moved with their face"""
        for sk, (face_id, at, rel) in self._supports.items():
            if at is st:
                faces = self._found(body.faces, face_id)
                if not faces:
                    raise ValueError(f"{sk.id} was drawn on {face_id}, which is gone from {self.id}: Edit or Delete the "
                                     "features after it")
                sk._SetPlane(_out(_frame(faces[0]), rel))

    def _first_user(self, sk):
        for k, st in enumerate(self._steps):
            if any(x is sk for name, v in st.args.items() for x in (v if name == "sections" else [v])):
                return k
        return None

    def _reproject(self, sketches, body):
        """the part's own elements projected into the sketches again, from body"""
        for sk in sketches:
            shapes = []
            for scope, owner, ids in sk._projections:
                if owner != self.id:
                    continue
                shape = body
                if ids:
                    shape = []
                    for i in ids:
                        found = self._found(body, i)
                        if not found:
                            raise ValueError(f"{sk.id}: {scope} was projected from {i}, which is gone from {self.id}: "
                                             f"Edit or Delete the features before the sketch's use, or Remove {scope}")
                        shape += found
                shapes.append((scope, shape))
            sk._Reproject(shapes, sk.id)

    def _rebuild(self, start):
        """the features from start on run again, each reading its inputs anew; a sketch holding projections of the
        part's own elements takes them again from the body the first feature taking it is made from (the newest if none
        does); the own ids set on the body's elements are set again; on an error the part and its sketches stay as they
        were"""
        self._note_own_ids()
        saved = [(st.body, st.curves, st.read) for st in self._steps]
        planes = {id(sk): px.Plane(sk) for sk in self._supports}
        following = [sk for sk in self.sketches if any(owner == self.id for _, owner, _ in sk._projections)]
        kept = [sk.Copy() for sk in following]
        users = [self._first_user(sk) for sk in following]
        images = [(x, x._shape, x._curves, x._changes, [(st.body, st.curves, st.read) for st in x._steps]) for st in self._steps[start:] for x in self._images_in(st)]
        try:
            body = self._body_before(start)
            curves = self._steps[start - 1].curves if start > 0 else _Curves()
            for k in range(start, len(self._steps)):
                st = self._steps[k]
                if body is not None:
                    self._reproject([sk for sk, u in zip(following, users) if u == k], body)
                # an image of the part among its own features: of the body before this one
                for image in self._images_in(st) if st.active else []:
                    image._follow(body, curves)
                if st.active and st.mode == "curve":
                    curves = self._run_curve(st, body, curves)
                elif st.active and st.mode == "mirror":
                    body, curves = self._run_mirror(st, body, curves)
                elif st.active:
                    body = self._run(st, body, curves)
                self._own_ids_onto(st, body)
                self._own_properties_onto(st, body)
                st.body = body
                st.curves = curves
                st.read = self._read(st)
                if body is not None:
                    self._place(st, body)
            if body is not None:
                self._reproject([sk for sk, u in zip(following, users) if u is None], body)
        except Exception:
            for st, (b, c, r) in zip(self._steps, saved):
                st.body, st.curves, st.read = b, c, r
            for image, shape, own, changes, steps in images:
                image._shape, image._curves, image._changes = shape, own, changes
                for st, (b, c, r) in zip(image._steps, steps):
                    st.body, st.curves, st.read = b, c, r
            for sk in self._supports:
                sk._SetPlane(planes[id(sk)])
            for sk, copy in zip(following, kept):
                sk._Restore(copy)
            raise
        self._shape = self._steps[-1].body if self._steps else None
        self._curves = self._steps[-1].curves if self._steps else _Curves()
        self._remember_made()
        self._changes += 1
        self._images_follow()

    def _first_changed(self):
        for k, st in enumerate(self._steps):
            if st.read != self._read(st):
                return k
        return None

    def _add_step(self, kind, member, given, call, mode, id):
        """a new feature: its inputs taken now, then run; on an error the part stays as it was"""
        if id is not None:
            px._CheckUserId(id)
            if any(st.local == id for st in self._steps) or any(sk.id == f"{self.id}.{id}" for sk in self.sketches):
                raise ValueError(f"{kind}: {id!r} is taken in {self.id}")
        params = inspect.signature(member).parameters
        keywords = tuple(n for n, p in params.items() if p.kind == p.KEYWORD_ONLY and n != "id" and n in given)
        self._note_own_ids()
        body = self._steps[-1].body if self._steps else None
        args = given if mode == "curve" else self._args(member, given, body, kind)
        st = _Step(kind, id if id is not None else self._named(kind), args, call, mode, keywords)
        self._steps.append(st)
        try:
            self._rebuild(len(self._steps) - 1)
        except Exception:
            self._steps.pop()
            if id is None:
                self._numbers[kind] -= 1
            raise
        return self

    def Sketch(self, plane: Any = None, /, *args: Any, **kwargs: Any) -> Any:
        """A constraint sketch of the part on a plane, a face of the body, or a face's id ("Pad.1.Face.-1"), numbered
        within the part (Part.1.Sketch.2); as px.Sketch(plane, ...). A sketch on a face moves with it when the part
        rebuilds, keeping its own coordinates on it.

        Examples:
            sk = part.Sketch(px.XY)
            lid = part.Sketch("Pad.1.Face.-1")
        """
        return self._new_sketch(px.Sketch, plane, args, kwargs)

    def QuickSketch(self, plane: Any = None, /, *args: Any, **kwargs: Any) -> Any:
        """A sketch without constraints of the part, as Sketch; as px.QuickSketch(plane, ...).

        Examples:
            sk = part.QuickSketch("Pad.1.Face.-1")
        """
        return self._new_sketch(px.QuickSketch, plane, args, kwargs)

    def _new_sketch(self, kind, plane, args, kwargs):
        face = None
        if hasattr(plane, "_items") and len(plane) == 1:
            plane = plane[0]
        if isinstance(plane, str):
            faces = self._shape3.faces(plane)
            if len(faces) != 1:
                raise ValueError(f"{self.id}: {plane!r} chooses {len(faces)} faces; a sketch takes one face")
            face = plane = faces[0]
        elif hasattr(plane, "_local") and self._shape is not None and plane._body is self._shape:
            face = plane
        sk = kind(*([] if plane is None else [plane]), *args, id="PartSketch", **kwargs)
        sk._SetId(f"{self.id}.{self._named('Sketch')}")
        self.sketches.append(sk)
        if face is not None:
            self._supports[sk] = (face._local, self._steps[-1], _in(_frame(face), px.Plane(sk)))
        return sk

    def Pad(self, profile: Any, /, length: float | None = None, length2: float = 0.0, dir: Any = Auto, reverse: bool = False,
            until: Any = None, offset: float = 0.0, draft: float = 0.0, face: Any = None, *, id: str | None = None) -> Part:
        """A pad added to the body: the profile (a sketch of the part or its id, a planex face or shape, a flat px3 face or
        shape) extruded, as px3.Pad(profile, ...); its values Pad.1.length, Pad.1.length2, Pad.1.offset, Pad.1.draft.

        Examples:
            part.Pad(sk, 8)
            part.Pad("Sketch.-1", 2, length2=1, id="boss")
        """
        given = dict(profile=profile, length=length, length2=length2, dir=dir, reverse=reverse, until=until, offset=offset,
                     draft=draft, face=face)
        return self._add_step("Pad", self.Pad, given, self._calls.Pad, "add", id)

    def Revolve(self, profile: Any, axis: Any, /, angle: float = 360, angle2: float = 0, solid: bool = True, *,
                id: str | None = None) -> Part:
        """A revolve added to the body, as px3.Revolve(profile, axis, ...).

        Examples:
            part.Revolve(sk, px.V, 360)
        """
        given = dict(profile=profile, axis=axis, angle=angle, angle2=angle2, solid=solid)
        return self._add_step("Revolve", self.Revolve, given, self._calls.Revolve, "add", id)

    def Sweep(self, profile: Any, spine: Any, /, solid: bool = True, direction: Any = None, surface: Any = None,
              angle: Any = None, fixed: bool = False, move_to_path: bool = False, guides: Any = None, corners: Any = px.Sharp,
              *, id: str | None = None) -> Part:
        """A sweep added to the body, as px3.Sweep(profile, spine, ...).

        Examples:
            part.Sweep(sk, path)
        """
        given = dict(profile=profile, spine=spine, solid=solid, direction=direction, surface=surface, angle=angle,
                     fixed=fixed, move_to_path=move_to_path, guides=guides, corners=corners)
        return self._add_step("Sweep", self.Sweep, given, self._calls.Sweep, "add", id)

    def MultiSections(self, sections: Any, /, solid: bool = True, ruled: bool = False, coupling: Any = Auto,
                      starts: Any = None, reverse: Any = None, spine: Any = None, guides: Any = None, *,
                      id: str | None = None) -> Part:
        """A loft through the sections (sketches of the part or their ids, planex faces) added to the body, as
        px3.MultiSections(sections, solid=True, ...).

        Examples:
            part.MultiSections(["Sketch.1", "Sketch.2"])
        """
        given = dict(sections=list(sections), solid=solid, ruled=ruled, coupling=coupling, starts=starts, reverse=reverse,
                     spine=spine, guides=guides)
        return self._add_step("MultiSections", self.MultiSections, given, self._calls.MultiSections, "add", id)

    def Add(self, other: Any, /, *, id: str | None = None) -> Part:
        """Another body (a part or a shape) united with this one, read anew at each rebuild.

        Examples:
            part.Add(boss)
        """
        def add(other, id):
            return self._calls._part_arg(other, "Add").Copy()
        return self._add_step("Add", self.Add, dict(other=other), add, "add", id)

    def Mirror(self, *plane: Any) -> Part:
        """Mirrors the part in place in a plane, its body and its curves; every id stays. A feature of the part, so a
        later Update keeps the mirroring.

        Args:
            plane: a px.Plane (px.XY, px.XZ, ...), a flat face of a part, or a point and a normal, (x, y, z) and
                (dx, dy, dz).

        Raises:
            TypeError: an argument of another form.
            ValueError: a curved face, a normal of zero length.

        Examples:
            part.Mirror(px.Plane(px.XZ))
            part.Mirror((0, 0, 0), (0, 1, 0))
        """
        return self._add_step("Mirror", self.Mirror, dict(plane=_mirror_plane(plane, "Mirror")), None, "mirror", None)

    def Mirrored(self, *plane: Any, id: str | None = None) -> Part:
        """The mirror image of the part in a plane, alone: a new part with the mirrored body and curves, read anew at
        each rebuild of this part; this part is not changed. Added to the part itself, it is the image of the body before that feature.

        The part and its image as one body is px3.Unify([part, part.Mirrored(plane)]).

        Args:
            plane: a px.Plane (px.XY, px.XZ, ...), a flat face of a part, or a point and a normal, (x, y, z) and
                (dx, dy, dz).
            id: the image's id, default Part and the next number; the ids in it are the part's, behind the image's.

        Raises:
            TypeError: an argument of another form.
            ValueError: a curved face, a normal of zero length.

        Examples:
            part.Mirrored(px.Plane(px.XZ))
            whole = px3.Unify([part, part.Mirrored(px.XZ)])
        """
        image = type(self)(id=id)
        self._images.append(weakref.ref(image))
        return image._add_step("Mirrored", self.Mirrored, dict(plane=_mirror_plane(plane, "Mirrored"), other=self), None, "mirror", None)

    def Pocket(self, profile: Any, /, length: float | None = None, length2: float = 0.0, dir: Any = Auto, reverse: bool = False,
               until: Any = None, offset: float = 0.0, draft: float = 0.0, face: Any = None, *, id: str | None = None) -> Part:
        """A pocket cut from the body, as px3.Pocket(body, profile, ...).

        Examples:
            part.Pocket(top, 2)
            part.Pocket("Sketch.2", 2)
        """
        given = dict(profile=profile, length=length, length2=length2, dir=dir, reverse=reverse, until=until, offset=offset,
                     draft=draft, face=face)
        return self._add_step("Pocket", self.Pocket, given, self._calls.Pocket, "cut", id)

    def Hole(self, sketch: Any, /, d: Any = None, length: float | None = None, dir: Any = Auto, reverse: bool = False,
             until: Any = None, offset: float = 0.0, point_angle: float | None = None, counterbore: Any = None,
             countersink: Any = None, *, id: str | None = None) -> Part:
        """Holes at the sketch's points, as px3.Hole(body, sketch, ...).

        Examples:
            part.Hole(holes)
        """
        given = dict(sketch=sketch, d=d, length=length, dir=dir, reverse=reverse, until=until, offset=offset,
                     point_angle=point_angle, counterbore=counterbore, countersink=countersink)
        return self._add_step("Hole", self.Hole, given, _part.Hole, "cut", id)

    def RevolvedCut(self, profile: Any, axis: Any, /, angle: float = 360, angle2: float = 0, *, id: str | None = None) -> Part:
        """A revolved cut from the body, as px3.RevolvedCut(body, profile, axis, ...).

        Examples:
            part.RevolvedCut(groove, px.V)
        """
        given = dict(profile=profile, axis=axis, angle=angle, angle2=angle2)
        return self._add_step("RevolvedCut", self.RevolvedCut, given, _part.RevolvedCut, "cut", id)

    def SweptCut(self, profile: Any, spine: Any, /, direction: Any = None, surface: Any = None, angle: Any = None,
                 fixed: bool = False, move_to_path: bool = False, guides: Any = None, corners: Any = px.Sharp, *,
                 id: str | None = None) -> Part:
        """A swept cut from the body, as px3.SweptCut(body, profile, spine, ...).

        Examples:
            part.SweptCut(slot, path)
        """
        given = dict(profile=profile, spine=spine, direction=direction, surface=surface, angle=angle, fixed=fixed,
                     move_to_path=move_to_path, guides=guides, corners=corners)
        return self._add_step("SweptCut", self.SweptCut, given, _part.SweptCut, "cut", id)

    def Remove(self, other: Any, /, *, id: str | None = None) -> Part:
        """Another body (a part or a shape) cut from this one, read anew at each rebuild.

        Examples:
            part.Remove(px3.Cylinder((5, 5, -1), 2, 12))
        """
        def remove(body, other, id):
            return self._calls.Subtract([body, other], id=id)
        return self._add_step("Remove", self.Remove, dict(other=other), remove, "cut", id)

    def Intersect(self, other: Any, /, *, id: str | None = None) -> Part:
        """The body cut to what it shares with another body (a part or a shape), read anew at each rebuild.

        Examples:
            part.Intersect(envelope)
        """
        def intersect(body, other, id):
            return self._calls.Intersect([body, other], id=id)
        return self._add_step("Intersect", self.Intersect, dict(other=other), intersect, "cut", id)

    def Fillet(self, edges: Any, r: Any, continuity: Any = None, /, *, id: str | None = None) -> Part:
        """Rounds the body's edges (views, a selection, or their ids), as px3.Shape.Fillet; or the corners where two of
        the part's curves meet, as the sketch's Fillet; its value Fillet.1.r.

        At a corner of curves both are cut back, keeping their ids, and the arc Fillet.1 (several corners: Fillet.1.1,
        ...) touches both; with px.Curvature a quintic takes its place that also takes up their curvature.

        Args:
            edges: the body's edges; or the corners, points where two curves meet ("Line.1.end", a Vertex, (x, y, z)).
            r: the radius.
            continuity: px.Tangent (default) or px.Curvature. At corners as above. On the body's edges (the own kernel;
                px3 on OCC raises for px.Curvature) the circular fillet, or with px.Curvature a quintic section meeting
                each face with its normal curvature (G2), between the same contact lines as the circular fillet: it passes
                closer to the edge (0.33 r instead of 0.41 r at a right angle). Built for an edge, or a chain of edges between
                the same two faces, whose fillet face is a plane-plane, plane-cylinder or coaxial (torus) section.
            id: the feature's id, default Fillet and the next number.

        Raises:
            TypeError: corners and edges in one call; a continuity that is neither px.Tangent nor px.Curvature.
            ValueError: not two curves at a corner; a radius that does not fit; px.Tangent where the curves leave the
                corner's plane; with px.Curvature on edges: a corner of rounded edges, a tangent chain across faces, a face
                of another kind, each named.

        Examples:
            part.Fillet("Pad.1.Edge.4", 1)
            part.Fillet(part.edges.Max(px.z), 0.5)
            part.Line((0, 0, 20), (20, 0, 20)).Line("Line.1.end", 0, 20, 10).Fillet("Line.1.end", 5, px.Curvature)
        """
        if _names_corner(self, edges):
            given = dict(at=edges, r=r, continuity=px.Tangent if continuity is None else continuity)
            return self._add_step("Fillet", self.Fillet, given, _fillet_curves, "curve", id)
        if continuity is not None and continuity != px.Tangent and continuity != px.Curvature:
            raise TypeError("Fillet: continuity is px.Tangent or px.Curvature")
        curvature = continuity == px.Curvature

        def fillet(body, edges, r, id):
            return body.Fillet(edges, r, id=id, curvature=True) if curvature else body.Fillet(edges, r, id=id)
        return self._add_step("Fillet", self.Fillet, dict(edges=edges, r=r), fillet, "change", id)

    def Chamfer(self, edges: Any, d: float, /, d2: float | None = None, angle: float | None = None, reverse: bool = False, *,
                id: str | None = None) -> Part:
        """Bevels the body's edges (views, a selection, or their ids), as px3.Shape.Chamfer.

        Examples:
            part.Chamfer("Pad.1.Edge.4", 1)
        """
        def chamfer(body, edges, d, d2, angle, reverse, id):
            return body.Chamfer(edges, d, d2, angle, reverse, id=id)
        return self._add_step("Chamfer", self.Chamfer, dict(edges=edges, d=d, d2=d2, angle=angle, reverse=reverse), chamfer,
                              "change", id)

    def Shell(self, faces: Any, t: float, /, outside: float = 0.0, others: Any = None, corners: Any = px.Sharp, *,
              id: str | None = None) -> Part:
        """Hollows the body, the faces (views or ids) removed, as px3.Shell(body, faces, t, ...).

        Examples:
            part.Shell("Pad.1.Face.-1", 0.5)
        """
        given = dict(faces=faces, t=t, outside=outside, others=others, corners=corners)
        return self._add_step("Shell", self.Shell, given, _part.Shell, "cut", id)

    def Thickness(self, faces: Any, t: float, /, corners: Any = px.Sharp, *, id: str | None = None) -> Part:
        """Moves the faces (views or ids) out by t, as px3.Thickness(body, faces, t, ...).

        Examples:
            part.Thickness("Pad.1.Face.-1", 2)
        """
        return self._add_step("Thickness", self.Thickness, dict(faces=faces, t=t, corners=corners), _part.Thickness, "cut", id)

    def Draft(self, faces: Any, angle: float, neutral: Any, /, direction: Any = None, *, id: str | None = None) -> Part:
        """Tilts the faces (views or ids) about the neutral face, as px3.Draft(body, faces, angle, neutral, ...).

        Examples:
            part.Draft("Pad.1.Face.4", 5, "Pad.1.Face.1")
        """
        given = dict(faces=faces, angle=angle, neutral=neutral, direction=direction)
        return self._add_step("Draft", self.Draft, given, _part.Draft, "cut", id)

    def RemoveFaces(self, faces: Any, /, keep: Any = None, *, id: str | None = None) -> Part:
        """Removes the faces (views or ids) and heals the body, as px3.RemoveFaces(body, faces, ...).

        Examples:
            part.RemoveFaces("Fillet.1")
        """
        return self._add_step("RemoveFaces", self.RemoveFaces, dict(faces=faces, keep=keep), _part.RemoveFaces, "cut", id)

    def Trim(self, cutter: Any, b: Any = None, /, *, keep_closest_to: Any = None, remove_closest_to: Any = None,
             keep_largest: bool = False, keep_smallest: bool = False, keep_left: bool = False, keep_right: bool = False,
             reverse: bool = False, id: str | None = None) -> Part:
        """Cuts the body by the cutter and keeps the pieces the option chooses, as px3.Shape.Trim; or, given a curve with a
        point and what cuts it, takes the curve's piece nearest the point away, as the sketch's Trim.

        A curve left in one piece keeps its id; a cut out of its middle leaves Spline.1.1 and Spline.1.2.

        Args:
            cutter: what cuts the body; or (curve, point), the curve and a point on the piece to take away.
            b: with a curve, what cuts it: a point, a curve or edge, a face, a plane, or the part (its body).
            keep_closest_to: the body's piece whose bounding box centre is nearest this point stays, as px3.Shape.Trim.
            remove_closest_to: the body's piece whose bounding box centre is nearest this point goes.
            keep_largest: the body's largest piece stays.
            keep_smallest: the body's smallest piece stays.
            keep_left: the pieces on the side the cutter's normal points to stay.
            keep_right: the pieces on the other side stay.
            reverse: with a curve, the next nearest piece.
            id: the feature's id, default Trim and the next number.

        Examples:
            part.Trim(px.Plane(px.XY, (0, 0, 5)), keep_closest_to=(0, 0, 0))
            part.Line((0, 0, 30), (40, 0, 30)).Trim(("Line.1", (35, 0, 30)), px.Plane(px.YZ, (20, 0, 0)))
        """
        if b is not None:
            if keep_closest_to is not None or remove_closest_to is not None or keep_largest or keep_smallest or keep_left or keep_right:
                raise TypeError("Trim: a curve's trim takes a point on the piece to take away, not keep_... or remove_...")
            return self._add_step("Trim", self.Trim, dict(a=cutter, b=b, reverse=reverse), _trim_curve, "curve", id)
        if reverse:
            raise TypeError("Trim: reverse= goes with a curve's trim")

        def trim(body, cutter, id, **options):
            return body.Trim(cutter, id=id, **options)
        given = dict(cutter=cutter, keep_closest_to=keep_closest_to, remove_closest_to=remove_closest_to,
                     keep_largest=keep_largest, keep_smallest=keep_smallest, keep_left=keep_left, keep_right=keep_right)
        return self._add_step("Trim", self.Trim, given, trim, "change", id)

    def _driven_values(self, override=None):
        """the values the formulas drive, in an order where each formula reads only what is set before it"""
        values = self.values
        known = dict(values)
        for p in self._parameters:
            known.update({name: p[name] for name in p})
        known.update(override or {})
        for sk in self.sketches:
            for name, v in getattr(sk, "dimensions", {}).items():
                known[f"{self._local(sk.id)}.{name}"] = v
        driven = {}
        left = dict(self._formulas)
        while left:
            ready = [lhs for lhs, f in left.items() if all(n not in left or n == lhs for n in f["reads"])]
            if not ready:
                raise ValueError(f"the formulas of {self.id} read each other in a circle: {', '.join(left)}")
            for lhs in ready:
                f = left.pop(lhs)
                result = px._EvaluateExpression(f["nodes"], [0.0 if n == lhs else known[n] for n in f["reads"]])
                if result["error"] is not None or not math.isfinite(result["value"]):
                    raise ValueError(f"Expression '{f['text']}': {result['error'] or 'no finite value'}")
                known[lhs] = driven[lhs] = -result["value"]
        return driven

    def _set(self, values):
        for name, v in values.items():
            local = self._local(name)
            feature, _, arg = local.rpartition(".")
            st = self._steps[self._step_at(feature, "Update")]
            st.args[arg] = v

    def Update(self, values: dict | None = None) -> Part:
        """Sets values and rebuilds the body from the first feature whose inputs changed: a value, a sketch changed since
        the last Update, a parameter, another body; the formulas set their values first.

        Args:
            values: {value name: new value}, the names as values lists them (Pad.1.length, Fillet.1.r).

        Raises:
            ValueError: a name that is no value of the part, a value a formula drives, or a rebuild that fails (an id a
                feature links to is gone, OCC fails); then nothing changes.

        Examples:
            part.Update()
            part.Update({"Pad.1.length": 12, "Fillet.1.r": 2})
        """
        return self._update(values)

    def _update(self, values=None, override=None):
        values = dict(values or {})
        known = self.values
        for name in values:
            local = self._local(name)
            if local not in known:
                raise ValueError(f"Update: no value {name!r} in {self.id}; its values: {', '.join(known) or 'none'}")
            if local in self._formulas:
                raise ValueError(f"Update: {local} is driven by the formula '{self._formulas[local]['text']}'")
            if not (_is_value(values[name]) and math.isfinite(values[name])):
                raise ValueError(f"Update: {name} = {values[name]!r} is no finite number")
        old = {self._local(n): known[self._local(n)] for n in values}
        old.update({n: known[n] for n in self._formulas})
        self._set(values)
        try:
            self._set(self._driven_values(override))
            start = self._first_changed()
            if start is not None:
                self._rebuild(start)
        except Exception:
            self._set(old)
            raise
        return self

    def Use(self, parameters: Any, /) -> Part:
        """Lets the part's formulas read a px.Parameters set; its Update rebuilds the part.

        Examples:
            part.Use(px.Parameters(th=8))
        """
        if not hasattr(parameters, "_add"):
            raise TypeError("Use: a px.Parameters set")
        parameters._add(self)
        if all(p is not parameters for p in self._parameters):
            self._parameters.append(parameters)
        return self

    def _UpdateParameters(self, new):
        try:
            self._update(override=new)
        except ValueError as e:
            raise ValueError(str(e)) from None

    def Expression(self, text: str, /) -> Part:
        """A formula that drives one of the part's values, then rebuilds: the value on the left, on the right parameters
        of the sets the part uses, its other values and its sketches' dimensions (Sketch.1.w), with + - * / ^, brackets
        and the functions of a sketch's Expression.

        Raises:
            ValueError: the left side is no value of the part or driven already, a name the part does not have, formulas
                reading each other in a circle, or a rebuild that fails; then nothing changes.

        Examples:
            part.Expression("Pad.1.length = 2 * th")
            part.Expression("Fillet.1.r = Pad.1.length / 10")
        """
        names = dict.fromkeys(self.values, "length")
        for p in self._parameters:
            names.update(dict.fromkeys(p, "length"))
        for sk in self.sketches:
            names.update(dict.fromkeys((f"{self._local(sk.id)}.{n}" for n in getattr(sk, "dimensions", {})), "length"))
        parsed = _Parse(text, dimensions=names)
        lhs = parsed["drives"]
        if lhs is None or lhs not in self.values:
            raise ValueError(f"Expression '{text}': the left side is one of the part's values ({', '.join(self.values)})")
        if re.search(rf"(?<![\w.]){re.escape(lhs)}(?![\w.])", parsed["text"].split("=", 1)[1]):
            raise ValueError(f"Expression '{text}': {lhs} reads itself")
        if lhs in self._formulas:
            raise ValueError(f"Expression '{text}': {lhs} is driven by '{self._formulas[lhs]['text']}' already")
        reads = [name[1] for name in parsed["names"]]
        self._formulas[lhs] = {"text": parsed["text"], "nodes": parsed["nodes"], "reads": reads}
        try:
            self._update()
        except Exception:
            del self._formulas[lhs]
            raise
        return self

    def RemoveExpression(self, value: str, /) -> Part:
        """Removes the formula that drives a value; the value keeps what it has.

        Examples:
            part.Expression("Fillet.1.r = 1").RemoveExpression("Fillet.1.r")
        """
        local = self._local(value)
        if local not in self._formulas:
            raise ValueError(f"RemoveExpression: no formula drives {value!r} in {self.id}")
        del self._formulas[local]
        return self

    def Edit(self, feature: str, /, **inputs: Any) -> Part:
        """Gives a feature new inputs by the px3 call's names (a sketch, faces, edges or values) and rebuilds from it.

        Raises:
            ValueError: no such feature or input, or a rebuild that fails; then nothing changes.

        Examples:
            part.Edit("Fillet.1", edges="Pad.1.Edge.5", r=2)
        """
        k = self._step_at(feature, "Edit")
        self._note_own_ids()
        st = self._steps[k]
        unknown = [n for n in inputs if n not in st.args]
        if unknown:
            raise ValueError(f"Edit: {st.local} has no input {', '.join(map(repr, unknown))}; its inputs: {', '.join(st.args)}")
        driven = [f"{st.local}.{n}" for n in inputs if f"{st.local}.{n}" in self._formulas]
        if driven:
            raise ValueError(f"Edit: {', '.join(driven)} driven by a formula")
        old = dict(st.args)
        st.args.update(inputs if st.mode == "curve" else self._args(None, inputs, self._body_before(k), "Edit"))
        try:
            self._rebuild(k)
        except Exception:
            st.args = old
            raise
        return self

    def _users_of(self, k):
        """the features, sketches and formulas after feature k that link to what it made or read its values"""
        head = self._steps[k].local + "."
        users = []
        for st in self._steps[k + 1:]:
            if any(isinstance(v, _Ids) and any(i == head[:-1] or i.startswith(head) for i in v) for v in st.args.values()) or (
                    _mentions(st.args, head[:-1])):
                users.append(st.local)
        later = self._steps[k:]
        for sk, (face_id, at, _) in self._supports.items():
            if any(at is st for st in later) and face_id.startswith(head):
                users.append(self._local(sk.id))
        for sk in self.sketches:
            projected = any(owner == self.id and any(i.startswith(head) for i in ids) for _, owner, ids in sk._projections)
            if projected and self._local(sk.id) not in users:
                users.append(self._local(sk.id))
        for lhs, f in self._formulas.items():
            if lhs.startswith(head) or any(n.startswith(head) for n in f["reads"]):
                users.append(f"the formula '{f['text']}'")
        return users

    def Delete(self, feature: str, /) -> Part:
        """Deletes a feature and rebuilds from where it stood.

        Raises:
            ValueError: later features, sketches or formulas use what it made (named in the message); then nothing
                changes.

        Examples:
            part.Delete("Fillet.1")
        """
        k = self._step_at(feature, "Delete")
        users = self._users_of(k)
        if users:
            raise ValueError(f"Delete: {', '.join(users)} use {self._steps[k].local}; nothing changed")
        self._note_own_ids()
        st = self._steps.pop(k)
        try:
            if k < len(self._steps):
                self._rebuild(k)
            else:
                self._shape = self._body_before(k)
                self._curves = self._steps[k - 1].curves if k > 0 else _Curves()
                self._remember_made()
                self._changes += 1
        except Exception:
            self._steps.insert(k, st)
            raise
        return self

    def Activate(self, feature: str, /) -> Part:
        """Takes a deactivated feature into the body again and rebuilds from it.

        Examples:
            part.Activate("Fillet.1")
        """
        return self._activate(feature, True, "Activate")

    def Deactivate(self, feature: str, /) -> Part:
        """Leaves a feature out of the body, kept with its inputs, and rebuilds from it.

        Raises:
            ValueError: a later feature links to what it made; then nothing changes.

        Examples:
            part.Deactivate("Fillet.1")
        """
        return self._activate(feature, False, "Deactivate")

    def _activate(self, feature, active, call):
        k = self._step_at(feature, call)
        st = self._steps[k]
        if st.active == active:
            return self
        st.active = active
        try:
            self._rebuild(k)
        except Exception:
            st.active = not active
            raise
        return self

    def _warn_changed(self, call):
        changed = [st.local for st in self._steps if st.read != self._read(st)]
        if changed:
            warn(f"{call}: the inputs of {', '.join(changed)} changed since the last Update: part.Update() rebuilds it",
                 px.PlanexWarning)

    def Measure(self, *args: Any, **kwargs: Any) -> dict:
        """The body's measures, as px3.Shape.Measure.

        Examples:
            part.Measure()
        """
        self._warn_changed("Measure")
        return self._shape3.Measure(*args, **kwargs)

    def Plot3d(self, **kwargs: Any) -> Any:
        """Draws the body and the part's curves and points in 3D, as px3.Plot3d(part, ...).

        Examples:
            part.Plot3d()
        """
        from ._plot3d import Plot3d as plot3d

        self._warn_changed("Plot3d")
        curves = list(self._curves.items.values())
        return plot3d(([self._shape3] if self._shape is not None or not curves else []) + curves, **kwargs)

    def ToOCCShape(self) -> Any:
        """The body as netgen's OCC shape, as px3.Shape.ToOCCShape; with px.config.export_curves its curves and points too.

        Examples:
            occ.OCCGeometry(part.ToOCCShape())
        """
        self._warn_changed("ToOCCShape")
        return self._exported.ToOCCShape()

    def WriteStep(self, path: Any, /, *args: Any, **kwargs: Any) -> None:
        """Writes the body as a STEP file, as px3.Shape.WriteStep; with px.config.export_curves its curves and points too.

        Examples:
            part.WriteStep("bracket.step")
        """
        self._warn_changed("WriteStep")
        self._exported.WriteStep(path, *args, **kwargs)

    def WriteBrep(self, path: Any, /, *args: Any, **kwargs: Any) -> None:
        """Writes the body as a BREP file, as px3.Shape.WriteBrep; with px.config.export_curves its curves and points too.

        Examples:
            part.WriteBrep("bracket.brep")
        """
        self._warn_changed("WriteBrep")
        self._exported.WriteBrep(path, *args, **kwargs)

    def WriteIges(self, path: Any, /, *args: Any, **kwargs: Any) -> None:
        """Writes the body as an IGES file, as px3.Shape.WriteIges; with px.config.export_curves its curves and points too.

        Examples:
            part.WriteIges("bracket.igs")
        """
        self._warn_changed("WriteIges")
        self._exported.WriteIges(path, *args, **kwargs)


class _OwnCalls:
    """px3.Part's calls on the own kernel"""
    _m = px._px3own
    Pad = staticmethod(px._px3own.Pad)
    Pocket = staticmethod(px._px3own.Pocket)
    Revolve = staticmethod(functools.partial(_part._revolve, px._px3own))
    Sweep = staticmethod(functools.partial(_part._sweep, px._px3own))
    MultiSections = staticmethod(functools.partial(_part._multi_sections, px._px3own))
    @staticmethod
    def _part_arg(part, call):
        part = _part._part_arg(part, call)
        if not isinstance(part, px._px3own.Shape):
            raise NotImplementedError(f"px3.Part.{call} of anything but own px3 parts is not on px3's own kernel yet")
        return part

    @staticmethod
    def Unify(parts, *, id=None):
        return px._px3own._Unify(parts, True, id)

    @staticmethod
    def Subtract(parts, *, id=None):
        return px._px3own._Subtract(parts, True, id)

    @staticmethod
    def Intersect(parts, *, id=None):
        return px._px3own._Intersect(parts, True, id)


class _OwnPart(Part):
    """test hook: px3.Part with its body on the own kernel, until px3's calls move there"""

    _calls = _OwnCalls
    _not_own_yet = ("Draft", "RemoveFaces")

    def _add_step(self, kind, member, given, call, mode, id):
        if kind in self._not_own_yet:
            raise NotImplementedError(f"px3.Part.{kind} is not on px3's own kernel yet")
        return super()._add_step(kind, member, given, call, mode, id)

    def _new_sketch(self, kind, plane, args, kwargs):
        face = plane[0] if hasattr(plane, "_items") and len(plane) == 1 else plane
        if isinstance(face, str) and self._shape is not None:
            face = self._shape3.faces(face)[0]
        if isinstance(face, px._px3own.FaceView):
            face._axes
        return super()._new_sketch(kind, plane, args, kwargs)
