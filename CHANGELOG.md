# Changelog

## v0.5.0

### Added
- `merge_faces=` on `px3.FromStep`, `px3.FromBrep`, `FromIges` and `FromOCC`: True merges the faces of what they read
  that lie on one surface and touch into one face, as `px3.MergeFaces` does; `px.config.merge_faces_on_import`
  (default False) sets it for every read, `px.FromStep` and `px.FromBrep` included where they read through
  OpenCASCADE. A merge its check refuses keeps the faces as read, with a warning.
- `px3.Imprint(part, curves)` and `part.Imprinted(curves)`: the part with its faces split along curves lying on them
  (from `px3.Develop` or `px3.Projection`), as one part; a curve ending inside a face or running off the faces leaves
  nothing there, the new edges take the curves' names, and a warning says so where no face splits.
- `px.config.occ_planex_intersects_analytic_faces` (a prototype, False by default): px3's `Unify`, `Subtract` and
  `Intersect` of two solids that `px.config.occ_refuse_nearly_coincident_faces` refuses go through planex's own
  intersection of their faces instead: each pair of faces' cut traced in one face's (u, v), the faces split there, the
  pieces kept by the operation. Two spheres of radius 100, 1e-3 apart, then unite, meet and cut exactly (OpenCASCADE
  alone returns the cut empty). It takes planes, cylinders, cones, spheres and tori against planes, cylinders, cones and
  spheres; elsewhere the parts are refused as before.
- `px.config.occ_fuse_skip_edge_contacts` (default True): False lets OpenCASCADE intersect every pair of faces in px3's
  Booleans, `Glue`, `Split`, `Trim` and `Pocket`, to compare times or results.
- `px.config.occ_fuse_merge_faces` (default True): False keeps the faces of px3's unions, differences, common parts and
  of the pieces of Split and Trim as OpenCASCADE makes them, instead of merging the faces that lie on one surface and
  touch.
- `px3.WriteHtml(objects, path, options=None, width=800, height=600)` writes the 3D view as an HTML page, as the
  toolbar's Save > HTML page does, from a script too; the page answers the cursor (a face's, edge's or vertex's name,
  place and id) and Measure item without Python, picking on the GPU as the view in the notebook does, and a shift click
  turns the view about the point clicked. Its options are px3.Plot3d's (a clip is left out: a page has no clipping
  plane). It needs planex2d-webgpu and, with no view open, Google Chrome with WebGPU
  (started headless). A page saved from the toolbar answers the cursor and Measure item the same way.
- `px3.Plot3d`'s Save > PNG image includes the view cube and its axes, as the view shows them.
- `px3.Plot3d`'s vertex dots (shown by Measure) keep their size on the screen zooming in and shrink with the part when
  zoomed out past the fitted view, so they no longer cover a part seen from afar.
- Selections by how an element points: `px.normal` (a planar face's outward normal; `part.faces[px.normal == px.Z]` the
  faces facing up), `px.direction` (a line edge's) and `px.axis` (a cylinder's, cone's, arc's or circle's), the last
  two either sense (`edges[px.direction == px.X]`, `faces[px.axis == px.Z]`); 2D objects and px3 parts.
- `px.Face(wire)` and `px.Shape(wire)` take one wire as the list of that one wire (`px.Face(px.Circle((0, 0), 5))`).
- A plane's repr names where its h and v point, after the call that makes it (`Plane(origin=..., normal=..., axis=...)
  # h (1, 0, 0), v (0, 0, 1)`); `px.Plane`'s docstring lists the named planes' h, v and normal.
- An element's measures select and order: `px.length`, `px.area`, `px.volume`, `px.radius`, `px.angle` and
  `px.half_angle` compare like `px.x` (`edges(kind="circle")[px.radius == 22.5]` within the tolerance,
  `faces[px.area > 100]`, `edges.Max(px.length)`), in 2D and on px3 parts; an element without the measure does not
  meet the condition. An arc's or circle's edge reads its `radius` (2D and px3). `.length`, `.area` and `.volume`
  raise an AttributeError that names `.mass`, an object's size.
- `px3.Cylinder`, `px3.Cone` and `px3.Box` from one point to another: `px3.Cylinder((0, 0, 0), (40, 0, 0), 5)`,
  `px3.Cone(a, b, r1, r2)` and `px3.Box(a, b)` (corner to opposite corner), the points in `plane=`'s frame; the forms
  with a base point and sizes stay.
- Assemblies hold an instance along one direction: `asm.Constrain("slider", px3.FixZ)` (`px3.FixX`, `px3.FixY`), or
  `asm.Constrain("slider", px3.Fix, dir=(1, 1, 0))` for any other: every point of the instance keeps its coordinate
  along it, so it still slides across the direction and turns about it (three degrees of freedom left).
- `Fillet` and `Chamfer` round or cut every corner of what they are given by elements: in a sketch a wire's id
  (`sk.RectangleC(150, 56, id="plate").Fillet("plate", 8)`), an element's id or a selection of elements
  (`sk.Fillet(sk("plate"), 8)`), and a Wire or Face (its vertices); on `px.Wire`, `px.Face` and `px.Shape` (and
  `Filleted`, `Chamfered`) edges (`face.Fillet(face.edges, 2)`). A corner is where two of them meet and turn; tangent
  joints are left out quietly. Points work as before.

- `px3.Blend(reverse=)` and `px3.MultiSections(reverse=)`: a curve or section given reversed runs the other way, as a
  pinched (hourglass) skin needs; with `starts=` they give a closed curve's start and direction. `px3.Blend` takes a
  curve with several faces, `(tube.edges.Max(px.z), tube.faces)`, each edge of the curve leaving the face it bounds; a
  curve with corners gives the blend a crease there, a face per smooth stretch, so it meets the curve exactly; a square
  blends to a circle.
- Selections add: `a + b` takes the elements of both, each once, `a`'s first (in 2D and in px3:
  `block.Filleted(block.edges(near=p) + block.edges(near=q), 5)`), next to `a - b`.
- `px.Drawing(solid, px.Isometric, colors=True)`: a pictorial in the solid's colors, each face shaded in its `col`, each
  visible edge in its `col`; faces and edges without one stay grey and black (`colors=True` for a view that is no
  pictorial raises).
- `px3.Plot3d(objects, options=None, width=800, height=600, backend="webgpu")`: the 3D view, drawn by the new package
  planex2d-webgpu (a browser with WebGPU). The cursor shows a face's, edge's or vertex's name, its place in the part's
  list and its id; the toolbar has the views, the display, the projection, a clipping plane cut with a hatched face,
  Measure item and Measure between (what `Measure` gives, in a panel), a Show menu for the sketch and the planes, and
  saving as a picture or an HTML page. It draws parts, planex objects, one sketch over the part on its plane and planes
  as squares; `options=` sets the camera, projection, display, clip, tessellation, what is shown, the toolbar and the
  element info, and `view.settings()` gives them back. `backend="webgui"` draws netgen's plain view, which needs only
  netgen. `part.Plot3d(...)` is the same call.
- `px.config.tessellation`: the tessellation of the 3D view (`px3.Plot3d`) as a dict, `deflection` (the chord error,
  relative) and `angle` (the most an edge segment turns, in degrees: at most 360/angle segments per full circle);
  netgen's defaults 0.01 and 28.65. Set it as a dict, which changes only the values it names; coarser values draw
  large models faster.
- `px.config.pcb_simplify_options`: the defaults of the board readers (`px.FromKiCad`), a dict of `Simplify`'s
  options. Set it to change them for the session; a dict changes only the options it names.
- `remove_holes_smaller=` in `Simplify`, `Simplified` and the exports of a Shape: the holes of less area than it
  are filled, as `remove_faces_smaller=` removes faces; a hole with another face in it stays. Off by default
  (`px.config.remove_holes_smaller` is 0).
- `merge_slivers_thinner=` in `Simplify`, `Simplified` and the exports of a Shape: a part of a face no wider than it
  (a whole thin face, a slit, a strip along an edge, a neck) goes to the face beside it, thrown away when there is
  none, and a gap that narrow inside the faces' union is filled; a part or gap between faces of different
  properties stays, with a warning. Corners stay as they are. Off by default (`px.config.merge_slivers_thinner`
  is 0).
- The C++ core as libraries for C++ projects: CMake builds `planex2d` (and `planex2d_occ`, the OpenCASCADE part, with
  netgen) without Python. A project adds them with `add_subdirectory` and `target_link_libraries(<app> PRIVATE
  planex2d::planex2d)`, or installs them (`cmake --install`) and finds them with `find_package(planex2d)`; an installed
  planex needs Eigen 3.4 for the constraint sketch. `BUILD_SHARED_LIBS=ON` builds them shared on Linux and macOS. Only
  the Python API is kept stable: the C++ interface may change with any version.
- The CMake option `PLANEX_THREADS` (on by default): off, planex builds without Taskflow, and every call runs in the
  calling thread, `multithreaded=True` included.
- `ToCadQuery` and `ToBuild123d` on faces, shapes, wires, sketches and Compounds (also `px.ToCadQuery`,
  `px.ToBuild123d`): the object as a CadQuery or build123d shape on its plane in 3d (a Face as a Face, a Wire as a
  Wire, anything else as a Compound), handed over in memory through OCP, without names; `scale=` and the export
  options as for `WriteBrep`. `px.FromCadQuery` and `px.FromBuild123d` read their planar faces, wires and edges as
  planex objects on the plane a sketch on an OpenCASCADE face gets, so `px.QuickSketch(px.FromCadQuery(face))`
  sketches on a CadQuery face. CadQuery and build123d are imported only by these calls; neither is a dependency.
  With planex2d-occ installed, import build123d before planex: netgen's OpenCASCADE loaded before OCP 8 crashes the
  process.
- `planex.px3`, 3D parts on OpenCASCADE (with planex2d-occ): `from planex import px3`. A `px3.Shape` holds any 3D
  shape (a solid, several solids, a shell, wires off one plane). Its `faces`, `edges` and `vertices` are views that know
  the part, so a name, maxh or color set on a face is the part's and reaches netgen with `ToOCCShape()`; a name set
  on the part names its solids. The primitives `px3.Box`, `Cylinder`, `Cone`, `Sphere`, `Torus`, `Wedge` and
  `Ellipsoid` take their reference point (`corner` for Box and Wedge, `base`, the base's center, for Cylinder and
  Cone, `center` for the others), their sizes and `plane=` (anything with axes), and `angle=` in degrees for a sector:
  `px3.Cylinder(base, r, h)`, `px3.Wedge(corner, l, w, h, l_top)`. A part has `+`, `-` and `*` (each face keeps its
  properties), `Translate`, `Rotate`, `Mirror` (in a `px.Plane`, a flat face, or the plane through a point with a
  normal) and `Scale` (with `scale_maxh=` and `scale_minh=`) with their `-ed` copies, `mass`, `center`,
  `bounding_box`, `Distance`, `WriteStep`, `WriteBrep` and `Plot3d`; a notebook shows it as an isometric line
  drawing. `px3.Unify`, `Intersect`, `Subtract`, `Glue` and `Compound` combine lists of parts as the 2D calls do, on
  several threads by default; faces of the parts that lie on one surface stay separate faces, as OpenCASCADE's Boolean
  operations leave them, and a part made of several solids counts as their union.
- Selecting in 3D as in 2D: `part.faces(top, propagate=px.Tangent)` adds the faces that continue across tangent edges,
  `part.edges(e, propagate=px.Tangent)` the edges of a tangent chain (up to a branch, as in 2D), and `kind=` picks
  faces by surface ("plane", "cylinder", ...) and edges by curve ("line", "circle", "arc", ...). `px3.Faces` and
  `px3.Wires` join a selection's faces or edges into one part. A px3 result stays a `px3.Shape` also when it lies in
  one plane; `.ToPX()` on a part, solid, face, edge or vertex makes it a planex object, read as `px.FromOCC` reads
  netgen's flat shape (the file readers and `px.FromOCC` still give a planar file or shape as a planex object).
- Ids in 3D, as in a 2D sketch: every `px3.Shape` has its own id, `Shape.1`, `Shape.2`, ... (counted with the 2D
  shapes), given when the call that makes it hands it back (counted across the session, so the same script gives the
  same ids whatever is drawn or printed), or set with `part.id = "housing"`; every solid, face, edge and vertex has an
  id within it, under the call that made it, and its full id is the part's id in front: `px3.Box` makes `Shape.1` with
  the faces `Box.1.Face.1` (the bottom) to `Box.1.Face.6` (the top) in a pad's order, the top's full id
  `Shape.1.Box.1.Face.6` (Cylinder and Cone: bottom, side, top; a sector, `angle=`, its two cut faces first and last as
  a partial Revolve lists them); `px3.Pad`, `Revolve`, `Sweep` and `MultiSections`
  list the start cap, the sides in the profile's edge order (the outer loop from its start, then the holes) and the
  end cap, and number every face, edge and vertex (`Pad.1.Face.1` to `Pad.1.Face.-1`). On the part the id within it
  chooses (`part.faces("Box.1.Face.6")`, `part("Pad.1")` everything the pad still contributes), the full id too, by
  what lies under an id and by glob as in 2D. Ids are given once and travel through later calls as names do: a face
  split by a cut numbers its pieces under its id (`Box.1.Face.6.1`, in the order of their centres), a feature (`Fillet`, `Chamfer`, `Filleted`, `Chamfered`, `px3.Shell`, `px3.Pocket`, `px3.Hole`,
  ...) numbers only what it makes under its own scope (`Fillet.1.Face.1`, in the order the edges were given) while the
  faces it only changes keep their ids, call after call, and a boolean numbers the edges and vertices it makes
  (`Subtract.1.Edge.1`, the rim of a hole). Every call that returns a part returns a new part with the next number (a
  copy, `Translated`, `Filleted`, `px3.Pocket(part, ...)`, a boolean), the ids within it as before (a copy of
  `Shape.1` is `Shape.2` with `Shape.2.Box.1.Face.6`), and a copy's `id=` names it (`part.Translated((20, 0, 0),
  id="right")`: `right.Box.1.Face.6`); a call in place keeps the part's id. Where parts are combined (`px3.Unify`,
  `Subtract`, `Intersect`, `Glue`, `Compound`, `Join`, `Faces`, `Wires`, the operators) and an id of one operand is
  also an id of one before it, as for a part and its copy, the call's scope and the operand's place go in front of it
  (`Unify.1.2.Box.1.Face.6`). A pattern names its copies by their step, as a sketch's pattern does
  (`LinearPattern.1.2.Box.1.Face.6` the copy at step 2, in a grid `LinearPattern.1.2.1.Box.1.Face.6`, the part itself
  keeping its ids; a skipped step stays unused). A file or netgen's shape read through OCC is numbered under its format (`STEP.1.Face.12`, `OCC.1`,
  `KiCad.1`). The calls that make a part take `id=`, which names the call's scope: `px3.Box(..., id="block")` gives
  `block.Face.6`. A part's lists keep netgen's order: `Box.1.Face.6` is `part.faces[5]`, before and after
  `ToOCCShape()`, and netgen's mesh numbers the faces so. A string that is a name, not an id, raises an error that
  says so and points to `name=`.
- `px3.Assembly(id=None)`: parts placed as instances under constraints between their elements. `asm.Add(part, id=None,
  at=None)` places a `px3.Part` or `px3.Shape`, kept by reference (`at=` a point or a `px.Plane` for the part's
  origin; the instance id defaults to the part's id, further instances of it `pin.2`, `pin.3`).
  `asm.Constrain(a, b, kind, value, id=None, orientation=px3.Auto)` joins two instances' elements by their ids in the
  assembly (`"pin1.Pad.1.Face.2"`, or taken from `asm("pin1").faces`) and solves at once, the parts moving as little as
  the constraints let them: `px3.Concentric` (two axes), `px3.Coincident`, `px3.Contact` (planes, cylinders and circle
  edges, spheres, cones of one half angle; always facing), `px3.Distance` (a length), `px3.Angle` (degrees),
  `px3.Parallel`, `px3.Perpendicular`, and `px3.Fix` (one instance held where it stands). A face, edge or vertex stands
  for what the constraint needs: a circle edge for its axis, its centre in Distance and Coincident, its axis and radius in
  Contact; a line edge for its whole line. Between a line (an axis) and a plane, `Perpendicular` stands the line along
  the plane's normal, `Parallel` lays it along the plane, and `Angle` is the angle to the plane itself, as in CAD
  programs. `orientation=px3.Same` or `px3.Opposite` fixes how two directions stand;
  `px3.Auto` takes them as they stand at each solve. `asm.Update(values=None, steps=1)` reads every part anew, looks every
  element up in it by its id and walks to new values (`{"lift": 10}`); `asm.Replace(instance or part, new)` swaps a part;
  both raise and change nothing when an element is gone or no placement satisfies the constraints. `Translate`, `Rotate`
  (`respect_constraints=True`), `Drag` and `Place` move instances, given by their ids first, or the whole assembly.
  `asm.ToOCCShape(glue=None)` hands the placed parts to netgen, the instances named in `glue=` glued (a list of ids, a
  list of lists, or `True`; glued instances that overlap raise); `asm.Plot3d()` draws them; export, drawing and
  `Plot3d` warn when a part changed since the last `Update`. `asm("pin1")` is the instance (`part`, `placement`,
  `shape`, `faces`). `asm.WriteStep(path, unit=px.m, scale=px.Auto)` writes a STEP file with the assembly's structure: a
  part once, each instance a component at its placement named by its id, the parts' solid and face names along. A
  `px3.Assembly` added to another is a rigid sub-assembly, its elements named through it
  (`"axle.wheel1.Pad.1.Face.2"`) and kept as an assembly of its own in the STEP file. `asm.dof`, `asm.status` ('full' or
  'under') and `asm.redundant` (the constraints that follow from the others) tell how far the constraints hold the
  instances. `asm.Measure(name=None, to=None)` measures the placed instances or their elements, as
  `px3.Shape.Measure` does (`asm.Measure("pin1.foot", to="plate.top")["distance"]`). `asm.FreeMotions()` gives the ways the
  instances can still move, one dict per degree of freedom naming each moving instance's slide or turn (an axis and a
  point on it), slides before turns.
- An element of a px3 shape or part takes an id of its own: `part.faces.Max(px.z).id = "top"` gives the face the
  id `top` within its part (full id `Part.1.top`) for a solid, face, edge or vertex: an ASCII letter, then letters,
  digits and _, unique in the part and not the head of another id there (else `ValueError`). It travels through later
  calls as the ids given where an element was made do (a face cut in two becomes `top.1` and `top.2`), so a selection
  or a reference by it holds whatever made the part. A selection of one element passes `id` on to it (several raise:
  an id names one element).
- A sketch's `Project(x)` and `Constrain(..., x, ...)` with a px3 shape, part, face or edge name the projected edges
  and vertices by their px3 ids under the projection's scope (`Projection.1.Pad.1.Edge.4`, an own id
  `Projection.1.rim`); an OCC shape's keep netgen's numbers (`Projection.1.Edge.3`).
- `px3.Part(id=None)`: a part, one body built by its features in order, with the sketches they take; a feature tree
  that rebuilds. `part.Sketch(plane)` and `part.QuickSketch(plane)` start a sketch on a plane, a face of the body or a
  face's id (`"Pad.1.Face.-1"`); a sketch on a face moves with it when the part rebuilds. The features take a sketch, its
  id (`"Sketch.-1"` the last one) or a planex face or wire, with the px3 calls' arguments less the target and `id=`:
  `Pad`, `Revolve`, `Sweep`, `MultiSections` and `Add` unite with the body (the first one starts it), `Pocket`, `Hole`,
  `RevolvedCut`, `SweptCut` and `Remove` cut from it, `Fillet`, `Chamfer`, `Shell`, `Thickness`, `Draft`,
  `RemoveFaces`, `Trim` and `Intersect` change it; each returns the part, so they chain:
  `part.Pad(sk, 8).Fillet("Pad.1.Edge.4", 1)`. A part's id is `Part.1`, `Part.2`, ... (or `id=`, `part.id = ...`); its
  features and sketches are numbered within it (`Pad.1`, `Sketch.2`), their full ids behind the part's
  (`Part.1.Pad.1.Face.6`). Each feature keeps its inputs, its faces and edges by the ids they had when it was made, and
  its values by the call's names: `part.values` lists them (`Pad.1.length`, `Fillet.1.r`), `part.Update({"Pad.1.length":
  12})` sets them and rebuilds from the first feature whose inputs changed (a value, a sketch, a parameter, another
  body); a sketch changed directly enters with the next `part.Update()`, and exporting, drawing or measuring the part
  warns until then. `part.Use(px.Parameters(th=4))` and `part.Expression("Pad.1.length = 2 * th")` drive values by
  formulas of parameters, other values and the sketches' dimensions (`Sketch.1.w`); the set's `Update` rebuilds the
  parts that use it (`part.RemoveExpression(value)` frees a value again). A sketch of the part that projects the part's
  own faces and edges (`sk.Project(part("Pad.1.Edge.4"))`, or a constraint to one: `sk.Constrain("c.center", edge,
  px.Distance, 5)`) projects them again at each rebuild, from the body the first feature taking the sketch is made
  from, keeping their ids, so its constraints follow the edges; one gone, or projecting to another shape, raises and
  changes nothing. A silhouette and `Intersect3d` stay as they were drawn. `part.Edit("Fillet.1", edges=..., r=2)` gives
  a feature new inputs, `part.Delete`, `part.Deactivate` and `part.Activate` change the tree; an id a feature links to
  that is gone, or a feature others use, raises and changes nothing. `part.features` lists the features (kind, id,
  active), `part.sketches` the sketches; `faces`, `edges`, `vertices`, `solids`, `part("Pad.1")`, `Measure`, `Plot3d`,
  `ToOCCShape` and the writers work on the body, and `part.shape` hands it out as a `px3.Shape` with the same ids in it.
  Several bodies are several parts: px3's booleans take parts. Patterns and `Split` stay calls on shapes.
- Curves and points in space on a `px3.Part`, each a feature of the part that follows what it was given by id when the
  part rebuilds: `part.Vertex(point)` (at a point, offset by dx, dy, dz, between two points at a ratio, or on a curve
  with `at=`); `part.Line(a, b)` (between two points, by dx, dy, dz, or a length along `dir=`, `parallel=`,
  `perpendicular=`, `tangent=` or `through=`, with `length2=`, `reverse=` and `until=` a face); `part.Arc(a, b, ...)`
  (`through=`, `center=`, `tangent=`, or a radius with `normal=`); `part.Polyline(points, closed=False, radii=None)`
  with rounded corners; `part.Spline(points, ...)`, the sketch's Spline in space (tangents as a direction, a line, a
  curve or `px3.Normal(face)`, tensions, curvature radii); `part.Connect(a, b, continuity, reverse=, tensions=)`. A
  point is coordinates, a Vertex or a body vertex by id, or a point word on a curve or on any edge of the body
  (`.start`, `.end`, `.mid`, `.center`, a spline's `.p0`, ...: `"Pocket.1.Edge.2.center"`). The operations change the
  curves in place and keep their ids: `part.Join(curves)` (the chain `Join.1`), `part.Split(curve, cutter)` (the
  pieces `Spline.1.1`, `Spline.1.2`), `part.Trim((curve, point), cutter, reverse=)`, `part.Fillet(corner, r,
  continuity)` at a point where two curves meet, `part.Extend(end, length or target, continuity=px.Curvature)`;
  `part.Intersection(a, b)` and `part.Projection(curve, face, ...)` make new curves. `part("Spline.1")` chooses a
  curve's edges and `part.curves` lists them; the part's features and px3's calls take them, a list of curves chained
  end to end (a gap or a branch raises naming the ends); `part.Plot3d()` draws them; the exports hold them only with
  `px.config.export_curves = True`. A part may hold curves only. `px3.Normal(face)` is a face's normal as a direction.
- Measuring in 3D: `part.Measure(name=None, to=None)` and `Measure(to=None)` on a solid, face, edge or vertex give a
  dict as the 2D `Measure` does: the type (the kind; a face's surface, an edge's curve), the counts of solids, faces and
  edges, volume, area, length, center and inertia (of the volume, without solids of the area, without faces of the
  length) and the bounding box; a line's direction, a circle's or arc's center, radius, angle and axis, a plane's normal
  and its section values (`Ih`, `Iv`, `Ihv`, `I1`, `I2`, `principal_angle`) in the axes a sketch on it gets, and a
  cylinder's, cone's, sphere's or torus's axis and radius (a torus also `radius2`, a cone `half_angle`). `name=` takes
  an id, a glob, a name, a view or a selection; with `to=` (a point, an id, a part, a view, ...) the dict holds the
  distance, `dx`, `dy`, `dz`, the two nearest points, the angle between two directions (lines, plane normals, axes; 0
  to 90 degrees; a line's to a plane is the angle to the plane itself, 0 along it) and `axis_distance` between two
  axes, such as two holes' centre distance. Measurements attach as in
  2D: `part.Measure(f, id=...)` stores one, `part.measures` evaluates the standard and the stored ones, and
  `part.RemoveMeasure(id)` drops it; `px3.measurements.PrincipalMoments()` gives the principal moments of inertia and
  their axes.
- Volumes, areas and centers of parts with B-spline and other free-form faces (`mass`, `center`, `Measure`) are
  integrated by OCC's adaptive rule to a relative error of 1e-10; parts of planes, cylinders, cones, spheres and tori
  alone keep OCC's default rule, which is exact for them. An area counts each face once and a length each edge once,
  also where several solids share a face.
- `px3.Develop(obj, face)` lays a wire, edge, sketch or Shape of wires onto a surface of revolution (a cylinder, cone,
  sphere, torus or revolved profile), from the point nearest the object's plane origin (`origin=` moves it): exactly on
  a cylinder and a cone, elsewhere with `px3.DevelopHV` (the default), `px3.DevelopVH`, `px3.DevelopH` or
  `px3.DevelopV` choosing how h and v are laid along the circles and the profile; the result goes round as often as
  it needs, each edge with its name. `px3.Projection(obj, face)` projects it onto any face along the normal of its
  plane, a `direction=` or the face's normals (`px3.Normal`); `nearest=False` keeps every piece hit, not only the near
  side.
- `part.solids`: a part's solids as views (`px3.SolidView`), so each solid of a board stackup or a glued part takes its
  own name (netgen's material), maxh and color.
- `px3.StackedPrisms(sections, names=None, region=None, heights=None)`: the prisms between planar sections placed in
  3D (or put at `heights=`), each section's faces shared as the caps between two prisms; fast, without OCC booleans, as
  `px.FromKiCad` builds a board.
- `vertices=True` in `px3.Develop` and `px3.Projection` takes a sketch's named points (`sk.Vertex`) along as vertices.
- `px.config.max_preview_edges_3d` (200): a part with more edges shows as text in a notebook instead of its drawing.
- `-` between selections: `box.faces - box.faces(top, propagate=px.Tangent)`, also on a 2D shape's `edges`, `faces`
  and `vertices`; a selection call takes a selection as a key.
- `px.OCCGeometry`, `px.Project`, `px.Intersect3d`, `px.Drawing`, a sketch on a face and
  `px.debug.CheckShape` take a `px3.Shape` and its faces, edges and vertices, besides netgen's shapes.
- Fillets and chamfers on a part: `part.Fillet(edges, r)` rounds edges in place, `part.Filleted(edges, r)` returns a
  copy; each edge takes the chain of edges that continue it tangentially. A radius that changes along a chain is given
  at points, `[((0, 0, 5), 1), ((10, 0, 5), 3)]`, smooth between them. `part.Chamfer(edges, d, d2=None, angle=None,
  reverse=False)` and `part.Chamfered` cut one or two lengths or a length and an angle, the first length on the edge's
  face that comes first in `part.faces`. Where OCC cannot round or cut, the error names the chains that fail.
- `px3.Revolve(profile, axis, angle=360, angle2=0, solid=True)` turns a profile about an axis into a solid, or with
  `solid=False` a sketch or wire into a surface, and `px3.RevolvedCut(target, profile, axis, ...)` cuts the revolved
  profile from a part. The axis is a line (a sketch's line id, `px.H` or `px.V` of the profile's plane, a straight
  wire, a straight edge of a part) or a point and a direction.
- `px3.Sweep(profile, spine, solid=True, ...)` moves a profile along a spine into a solid or a surface, and
  `px3.SweptCut(target, profile, spine, ...)` cuts it from a part. The profile keeps its angle to the spine (the
  default), stays upright to a pull direction (`direction=`), keeps its angle to a surface the spine lies on
  (`surface=`, turned further by `angle=`, a number or values along the spine), stays parallel to itself
  (`fixed=True`) or follows a guide curve (`guides=`, one curve). `move_to_path=True` places the profile on the
  spine's start; `corners=px.Round` rounds where the spine turns sharply.
- `px3.MultiSections(sections, solid=False, ruled=False, coupling=px.Auto, starts=None, spine=None, guides=None)`
  makes a smooth skin through sections in order (a loft): faces give a solid, sketches and wires a surface unless
  `solid=True`; a point may close the first or last end. `coupling=px3.Ratio` or `px3.Vertices` matches the sections
  by length or vertex to vertex, `starts=` sets where each closed section starts, against a twist, and `spine=` makes
  the skin follow a curve. `guides=` (two or more curves, each crossing every section) makes the skin run through
  them; it needs OpenCASCADE 8 (netgen's builds on OpenCASCADE 7 raise).
- `px3.Shell(part, faces, t, outside=0.0, others=None, corners=px.Sharp)` hollows a part to walls of thickness `t`
  with the given faces open (none: a closed hollow), `outside=` adding material outside and `others=` giving faces a
  wall thickness of their own; `px3.Thickness(part, faces, t)` moves faces along their normals, adding or removing
  material; `px3.Draft(part, faces, angle, neutral, direction=None)` tilts faces about a neutral plane or face for
  release from a mould.
- `px3.Face(boundary, surface=None, through=None, tol=None)` makes a face from its boundary: a planar boundary gives the
  planar face, holes included (as a `px3.Shape`); with `surface=` a boundary lying on a face's surface gives that piece
  of the surface; any other closed 3D boundary gives a filling surface. A piece of the boundary given as
  `(curve, face)` makes the fill tangent to that face, and `through=` takes points and curves it passes through. A
  fill is approximate: a `PlanexWarning` names each piece it misses by more than `tol` (by default 1e-4 of the
  boundary's size) or where it is not tangent within 1e-4 rad.
- `px3.Blend(first, second, ...)` joins two curves with a surface, tangent to the faces given with them:
  `px3.Blend((edge1, face1), (edge2, face2))`. Its cross sections are the 2D `Connect`'s curves; `tensions=` stretches
  them (a number, or values along each curve), `trim=` cuts the faces along their curves and returns them joined with
  the blend, `borders=` makes its side edges tangent to the faces' borders, and `coupling=` and `starts=` match the
  curves as in `px3.MultiSections`.
- `px3.Join(parts, tol=None)` sews surfaces into one shell where their edges meet, or joins curves into wires, without
  cutting anything or changing a surface; `px3.Faces` and `px3.Wires` take `tol=` and join faces and edges of several
  parts within it.
- `px3.CloseSurface(surface)` makes a closed surface a solid, or one whose openings are planar, with a planar cap on
  each; `px3.ThickSurface(surface, t, t2=0.0)` makes a surface a solid of thickness `t` along its normals and `t2`
  against them.
- `px3.LinearPattern(part, dir, count, spacing, ...)` and `px3.CircularPattern(part, axis, count, angle=px.Auto, ...)`
  copy a part along one or two directions or round an axis, the part itself counted, and unite the instances in one
  boolean (`unify=False` gives them as one part, nothing fused); a spacing or an angle may be a list for uneven
  steps, and `skip=` leaves instances out. A part and its mirror image is `px3.Unify([part, part.Mirrored(plane)])`.
- `part.Split(cutter)` and `part.Trim(cutter, ...)` cut a part as the 2D calls do, by a plane or a flat face (along
  its whole plane), a surface or a curve; `keep_left=` keeps the side the cutter's normal points to.
- `px3.RemoveFaces(part, faces, keep=None)` removes faces and closes the gap by extending their neighbours: a fillet
  back to a sharp edge, a hole or a boss gone. With `keep=` the faces to remove grow from the given ones up to the
  faces to keep.
- `px3.Auto` is `px.Auto`.
- `px3.MergeFaces(part, groups=None)` merges faces that lie on one plane, cylinder, cone, sphere, torus or free-form
  surface (one surface object, as the pieces of a loft's side) and touch into one face, a
  new part: each group (a selection, a list of faces, or their ids or names) becomes one face with the outline its
  faces had together, the edges around unchanged, the first face's id and its faces' names, colors and settings (the
  first face's where several have one); without groups every set of touching
  faces on one surface merges. On a curved surface a merged face has a seam only where it goes all the way round.
  Groups that do not lie on one surface or do not touch, and bands round whose seams do not line up raise naming them;
  the result is checked (valid, closed, the same volume).
- px3's Boolean operations (unions, differences, common parts, `Glue`, `Split`, `Trim`, `Pocket`) first split the faces
  of the parts that lie on one plane, cylinder, cone, sphere, torus or free-form surface (one surface object, as a loft's
  side and the pieces a Split makes of it) against each other in planex, with the parts' own edges and corners kept, so
  that OpenCASCADE has almost nothing left to intersect there (`px.config.occ_fuse_pre_split`,
  default `True`; `False` leaves it all to OpenCASCADE). A board's two copper layers glued onto its slab:
  pic_programmer 2.1 s with OpenCASCADE alone, 0.65 s; larger boards 4.6-5.5 s, 0.9-1.3 s. A surface the split cannot
  take whole (a circle the pieces cut, an edge the reader refuses) is left to OpenCASCADE.
- `px.config.occ_fuse_pre_split_cleanup` (a dict of Simplify's cleanup options, as `px.config.pcb_simplify_options`):
  where px3's Booleans, Glue and Split split the faces on one plane in planex first, the cleanup the edges get that no
  other face holds (a sheet's edges, edges between two faces of that plane); edges a face off the plane holds stay as
  they are. Defaults: 1e-7 for edges, gaps and collinear points, the rest off.
- `px.config.non_destructive` (default `True`): px3's operations leave the parts they are given as they were:
  OpenCASCADE's Boolean operations (unions, differences, common parts, `Glue`, `Split`, `Trim`, sections, `Pad` and
  `Pocket` up to a face, `Shell`) work on a copy of the parts, in OpenCASCADE's normal mode. Its own safe mode loses
  faces where the parts share edges, and is slower (a board's slab glued to both copper layers: 2.2 s on the copy, 2.9 s
  in the safe mode). `False` lets OpenCASCADE work on the parts themselves, which may raise the tolerances of their
  edges and add curves to them, for batch work that never uses a part again.
- `px3.Hole(target, sketch, ...)` drills holes at a sketch's circles (their own diameters) and named points (`d=`, one
  diameter or `(name, diameter)` pairs): blind (`length=`), up to a plane or face, `px.first` or `px.last`
  (`until=`, `offset=`) or through the part; a flat bottom or a drill point (`point_angle=`), a counterbore
  (`counterbore=(d, depth)`) or countersink (`countersink=(d, angle)`).
- `px3.Pad` and `px3.Pocket`: `draft=` tapers the sides by an angle, narrowing away from the profile's plane, for
  moulded parts; `until=` takes curved faces, and `px.first` and `px.last` reach curved faces too; `dir=px3.Normal`
  with `face=` raises an outline lying on a curved face along its normals (embossing) or cuts it in (engraving), such
  as text laid onto a cylinder with `px3.Develop`.
- `px.FromIges` and `px.WriteIges` read and write IGES files through OCC (with planex2d-occ), with `unit=` and
  `scale=` as the STEP calls. `px.WriteStep` and `px.WriteBrep` write a `px3.Shape` too (through OCC, with its names),
  with the same `unit=` and `scale=`. The file calls are the same in `px3` (`px3.FromStep is px.FromStep`).

### Changed
- px3's areas (`Measure`, a face's or a surface part's `mass`) of faces whose own rule in OpenCASCADE is not exact (a
  cylinder or cone trimmed by a curve of intersection, a surface of revolution, a B-spline) come from planex's
  integrals over the face's (u, v) region; planes, cylinders, cones, spheres and tori bounded by lines, circles and
  ellipses keep OpenCASCADE's exact rule. Volumes of solids with such faces came from planex already.
- px3's `Fillet` and `Chamfer` check what OpenCASCADE makes: a result with a shell opened or a face OpenCASCADE's
  check refuses counts as a failure. Where OpenCASCADE fails, they try once more with the faces on one surface at the
  chains merged (a strip narrower than the size beside the edge: a box's top split 1.5 from the edge rounded by 2) and
  say so in a warning naming the merged faces.
- px3's `Fillet` and `Chamfer` round an edge near a feature themselves where the faces beside it are flat: where the
  strip the rounding takes on such a face reaches a hole, a boss, a slot or the face's far side (a face the rounding
  takes up), or meets another chain's strip on one face, the result is the edge rounded as if the feature came after
  it: a hole runs through the rounding's material, a boss stays whole down through what the rounding takes, a face
  taken up exactly is rounded to its far edge, and the rounding runs out where a face beside it ends at the chain's end.
  OpenCASCADE alone rounds such edges wrong without an error (its blend rests on the hole's wall), refuses them or
  crosses itself; elsewhere it rounds as before. A rounding wider than a face beside it (the line where it meets the
  face leaves the face) raises, as OpenCASCADE refuses it: every rounding stays tangent to the faces it was asked
  between. Where a face beside such a chain is curved the call raises too; both errors name the chains ("runs past the
  faces beside it", "reaches a feature beside it ... where a face beside it is curved"). Every rounding is checked for
  crossing itself (vertices on vertices, edges crossing, an edge through a face); such a result counts as a failure. A
  crash inside OpenCASCADE's rounding becomes a failure with its chains named instead of ending the process.
- px3's `Split` and `Trim` take curves lying on the part's faces as the cutter: those faces split in planex's (u, v)
  where the curves separate them; a surface part comes back as its pieces, a solid as one piece with its faces split.
  `px3.Glue` splits a face along a curve lying on it (planes, cylinders, cones, spheres, tori) in planex before
  OpenCASCADE, the whole curve kept.
- `Split` and `Trim` (of planex's faces, wires and shapes, and of px3's parts) warn where the cutter separates nothing;
  the input comes back as it is, as before.
- Raised and engraved outlines (`dir=px3.Normal`, `face=`) and `px3.Face(boundary, surface=)` cut their region out of
  the face in planex's (u, v), as px3's Booleans cut faces, instead of with OpenCASCADE's splitter.
- Where px3's Booleans, Glue, Split and Trim cut curved faces in planex, an edge that is a line along or a circle round
  a cylinder, cone, sphere or torus keeps an exact line as its curve on the face (was interpolated within the edge's
  tolerance), so OpenCASCADE's offsets and thickenings of those faces later stay exact.
- `px3.Develop`: on a cylinder a line along the axis becomes an exact line and one around it an exact arc; on cones,
  spheres, tori and revolved profiles (and with `px3.DevelopV`) the developed curves lie within 1e-9 of the result's
  size of their exact form (at least 1e-9, at most 1e-7), where OpenCASCADE interpolated a fixed number of points.
- `px3.StackedPrisms` (and `px.FromKiCad`'s boards in 3d) builds the walls of a region with many faces several times
  faster: 900 square prisms 0.31 s, was 1.56 s.
- px3's volumes, centres and inertia of solids with a face OpenCASCADE does not integrate exactly (B-spline, extrusion
  and revolution surfaces, or analytic ones trimmed by other curves) come from planex's own integrals over the faces'
  (u, v) regions: an extruded ellipse's prism and the ellipsoid exact to about 1e-15, where OpenCASCADE's rule was up
  to 1.5e-8 off. A merge on a part with very loose edges that OpenCASCADE's volume could not check (it moved by 0.08 %)
  is now checked and done.
- px3's unions, differences, common parts, `Glue`, `Split`, `Trim` and `Pocket` leave out of OpenCASCADE's
  intersections the pairs of faces that can meet only along an edge of one of them: a face on a plane against a face
  lying on one side of that plane that crosses it where it meets it (a plane at an angle to it, a cylinder whose axis
  is not parallel to it); OpenCASCADE finds where they meet from the edges; and on a plane planex split first, the
  pairs of pieces that only meet along their shared edges. The results are the same and come faster where many parts
  stand on one plane: 900 pads united with their plate in 1.4 s, more than ten times as long before
  (`px.config.occ_fuse_skip_edge_contacts`).
- px3's unions of many parts carry the parts' ids and properties to the result faster: 900 pads united with their
  plate in 0.85 s with `px.config.occ_fuse_pre_split` off (was 1.46 s). The ids and properties are the same.
- `px.debug.CheckShape` no longer counts a sphere's poles and a cone's apex as free edges: a closed sphere or cone has
  `free_edges` 0, as "closed" says (a sphere counted 2, one merged from two halves 4). An edge OpenCASCADE marks
  degenerated where the surface does not collapse to a point still counts.
- `px3.MergeFaces` on a part whose own edges are too loose for its size to be checked (OpenCASCADE's section of two
  tangent cylinders left edges of tolerance 29.75 on a tube 50 across, and OpenCASCADE's volume of the part moved
  0.08 % with a merge that changed no face) raises a ValueError naming the loosest edge and its tolerance; before, a
  RuntimeError blamed the merge. The merge after px3's Booleans leaves such faces as they were, as before.
- px3's unions, differences, common parts, `Glue`, `Split`, `Trim` and `Pocket` run once more on the parts as given,
  without planex's pre-split, where OpenCASCADE fails on the pre-split's pieces (it raises, or a union comes back
  without a solid); the reason is counted with the pre-split's others. Before, only such a union was done again.
- `px3.MergeFaces` and the merge after px3's Booleans merge a free-form face (a B-spline or other surface) that lies as
  a whole on the plane, cylinder, cone, sphere or torus of a face it meets, within planex's tolerance: the merged face
  lies on that surface (a loft's flat side and the box's side it continues, a ball's half stored as a B-spline and the
  other half); before, they stayed apart. A face lying on it only in part never merges. `px.config.occ_recognize_analytic_faces`
  (default `True`) turns this off, also in the pre-split.
- px3's Booleans split a free-form face of one part that lies as a whole on another part's plane, cylinder, cone,
  sphere or torus (a ring stored as a B-spline lying on a ball) on that surface in planex first, as faces of one
  description; before, OpenCASCADE alone intersected them.
- `px3.MergeFaces` and the merge after px3's Booleans no longer merge across an edge that faces outside the group hold
  too, where the part touches itself (two tori touching along a circle keep their four faces and the circle); a group
  given to `px3.MergeFaces` that would raises naming its faces.
- `px3.MergeFaces` and the merge after px3's Booleans accept a merge whose size differs by what the removed edges'
  tolerance allows (their tolerance times their length times the part's size): a file with loose edges between
  faces on one surface (tolerance 2.7e-4) merges; before, its blurred size counted as a change and the faces
  stayed apart.
- `px3.FromBrep` and `px3.FromStep` read every file through OpenCASCADE and always give a px3.Shape, a planar file
  too (`px.FromBrep` and `px.FromStep` still read planar files themselves, as planex objects). A STEP file's own
  unit is read only for `unit=` or `scale=`.
- `px.FromBrep` and `px.FromStep` hand a file to OpenCASCADE whenever planex's own reader cannot take it, not only
  where it holds curved faces; a file that is neither BREP nor STEP still raises the reader's error.
- px3's Booleans split faces on one free-form surface in planex also where the surface is described twice: B-spline and
  Bezier surfaces of one definition, also with u or v reversed, the range shifted or scaled, knots inserted or the degree
  raised (parts read from files, a surface built twice); extrusions also with their curve shifted along the direction,
  surfaces of revolution with it turned about the axis, offset surfaces by the surface they offset. The merge after the
  Booleans takes them as one surface too.
- `Fillet` and `Chamfer` of corners whose cuts would overlap on an edge they share leave both corners as they are,
  whatever order the corners come in, with one warning naming them and the largest size both fit; before, the first
  corner given took the edge and the second was skipped.
- A sketch's `Fillet` or `Chamfer` of several corners is one call with one id: its arcs or lines are `Fillet.1.1`,
  `Fillet.1.2`, ... (were `Fillet.1`, `Fillet.2`, ...), `sk("Fillet.1")` selects them all, and `id=` is a str, the
  call's id (no longer a list of one per corner). A call of one corner keeps `Fillet.k`. In a constraint sketch the call
  has one set of dimensions, `Fillet.1.r` (`Chamfer.1.d`, `d2`, `angle`, `reverse`), which drives every corner of it.
  The same on `px.Wire`, `px.Face` and `px.Shape`: `Fillet`, `Chamfer`, `Filleted` and `Chamfered` of several corners
  name the new edges `Fillet.1.1`, `Fillet.1.2`, ... (were `Fillet.1`, `Fillet.2`, ...); the next call is `Fillet.2`.

- A face that bounds no solid, a surface (from `px3.Fill`, `Blend`, a `Revolve` with `solid=False`, an imported
  surface model), is drawn in pale yellow `#fff2a8` in planex's pictures: `px.Drawing`'s pictorial views (with or
  without `colors=True`), a sketch plot's `show_parent`, and `px3.Plot3d` in both views; a face of a solid stays grey.
  A face's own `col` wins where the picture shows colors; `px3.Plot3d`'s webgpu view shows faces' own colors now. The
  shape itself and its exports (STEP, `ToOCCShape`) are unchanged.
- Auto ids are given when an object is made, not when its id is first asked for: a shape, face, wire or compound gets
  its number (`Shape.3`, `Face.2`, `Compound.1`) when the call that makes it hands it back, so the same script gives
  the same ids whatever is drawn, printed or selected; what a call makes on its way (a reader's pieces) takes no
  number. A compound's part keeps the id of what it holds. A plain string that is a name, not an id, raises an error
  that says so and points to `name=`.
- `px.Pad` and `px.Pocket` are now `px3.Pad` and `px3.Pocket` and return a `px3.Shape`; `ToOCCShape()` gives netgen's
  solid as they gave it before. They are no longer in `px`.
- `px3.Assembly.Update` after `Place`, or a `Translate` or `Rotate` with `respect_constraints=False`, keeps the instances
  placed that way where they were put whenever the others can follow, and moves them only as little as the constraints
  need otherwise; it shared the correction among all instances, so a crankshaft turned by 30 degrees came back up to
  2.6 degrees short while the rods and pistons could have followed it exactly.
- `px3.Draft` of a face with a recess cut into it, which OpenCASCADE cannot draft alone, names the recess's floor
  in its error: give the floor too (the recess then stays parallel to the drafted face), or draft before cutting the
  recess; it said only that OpenCASCADE could not draft the faces.
- `px3.Plot3d`: a view whose 3D engine has not started after 5 seconds says so in the view (another notebook open in the
  same browser tab may hold the engine: close it, or open the notebook in a tab of its own); it stayed empty.
- `px.FromOCC` closes a gap in a face's outline where two edges end on different OpenCASCADE vertices no farther apart
  than OpenCASCADE's tolerance of them: the later edge's end moves onto the earlier one's by the gap measured, without a
  message. Where the gap is longer than the edge it would move, it raises naming that edge.
- `px.FromOCC` reads netgen's OCC objects only: a file path raises a TypeError; read files with `px.FromStep`,
  `px.FromBrep` or `px.FromIges`. A shape that does not lie in one plane comes back as a `px3.Shape` with its names,
  where it raised before; a planar one comes back as before. `px3.FromOCC` is the same call.
- `px.FromStep` and `px.FromBrep` read a file with curved faces, parts off one plane or curves planex does not read
  through OCC (with planex2d-occ) and return a `px3.Shape`, where they raised before; planar files come back as
  before, without OCC.
- `px.FromKiCad` with a stackup returns the board in 3d as a `px3.Shape` (before netgen's shape; `ToOCCShape()` gives
  that).
- `px.FromKiCad` cleans with sizes no board is made with and fits arcs: its cleanup options default to None, which
  takes `px.config.pcb_simplify_options`. `remove_edges_smaller`, `close_gaps_smaller`, `merge_collinear_closer`
  and the new `merge_slivers_thinner` are 1e-5 there (10 um, before 1e-7 from `px.config`), the new
  `remove_holes_smaller` 2e-9 (a circle of 50 um, smaller than any drill), and arcs are fitted within 10 um to the
  polygons of the zone fills (KiCad draws them within 5 um of their arcs by default; before, `px.config.fit_arcs`,
  off by default). The file is read as it is; the cleanup then removes what cannot be etched, such as a slit a few
  nanometres wide where two zones of one net meet, or a strip of board half a micrometre wide between a zone fill
  and the board edge.
- `fit_arcs=` (in `Simplify`, the exports and `px.FromKiCad`) and `FitArcs` have no length limit by default: a chain
  of edges becomes an arc wherever it lies within `tol` of the arc and turns at most `max_edge_angle` at each vertex,
  so a tessellated half or quarter circle is fitted like the whole circle. A `max_edge_length` given stays a limit.
- A tessellated circle or arc is fitted by `fit_arcs=` and `FitArcs` only where its chords lie within `tol` of it:
  with a `tol` of 1e-5 a circle of radius 0.001 needs at least 23 sides, of radius 0.01 71. A coarser polygon needs
  a larger `tol`. The spline fit (`fit_splines=`) is unchanged.
- The default `tol` and `ignore_edges_smaller` of the arc and spline fits (`px.config.fit_arcs`,
  `px.config.fit_splines`) are 1e-4 of the diagonal of the bounding box of what is fitted, before an absolute 1e-5:
  a model drawn in millimetres is fitted as the same model in metres; a board of 100 x 80 mm gets 12.8 um.
- The default `max_edge_angle` of the arc fit is 60 degrees, before 30: a circle of 8 segments, the coarsest KiCad
  draws, can be fitted; the corners of squares and hexagons stay corners. The spline fit keeps 30 degrees.
- The arc fit (`fit_arcs`, `FitArcs`) makes arcs of lines only: an arc already there, drawn or fitted, joins no chain,
  so a cleanup run again leaves the arcs it fitted instead of fitting them once more and moving them by up to `tol`
  again. A curve drawn as many tiny arcs is no longer merged into fewer arcs.
- The edge cleanup fits arcs (`fit_arcs`) before it merges collinear lines (`merge_collinear_closer`): merged first,
  gently curved stretches of a zone fill became a few longer lines the fit no longer replaced. On one board's top
  copper (`fit_arcs` tol 2e-5, `merge_collinear_closer` 1e-5), 900 arcs and 2383 lines instead of 695 and 2800.
- `Simplify` and the exports of a Shape clean the edges first, then merge the slivers (`merge_slivers_thinner`),
  fill the small holes (`remove_holes_smaller`) and remove the small faces (`remove_faces_smaller`), in that order,
  and then clean the edges again: the specks a merge leaves at the inner corners of a thin stroke go with the small
  faces. Before, the small faces went first and the edges were cleaned last.
- The offset of a wire on both sides (`Wire.Offset`, `px.Offset`, and the band `Face.Offset` and `Shape.Offset` grow
  and shrink by) is the union of each edge's band and the pieces its corners and ends need, as in v0.2, with the end
  and corner forms of v0.3: the same results, and a stroke crossing itself 1000 times is offset in 0.08 s, before
  0.3 s.
- The C++ sources are split into headers and compiled code: the headers are in `include/planex/<topic>/`
  (`#include "planex/shape/shape.hpp"`), the definitions in `src/<topic>/*.cpp`, compiled into the static libraries
  the Python modules link. The Python API and its results are unchanged.
- px3's booleans (`Unify`, `Subtract`, `Intersect`, `+`, `-`, `*`), `Split` and `Trim` merge the faces of their result
  that lie on one surface (a plane, cylinder, cone, sphere, torus or free-form surface) and touch, as `px3.MergeFaces`
  does (planex, not OpenCASCADE's merge): two boxes side by side unite into 6 faces, not 10; a ball's two halves into
  one sphere face; a loft's halves into one side face. `Glue` keeps them apart. A merged face takes the first
  face's id and the names, colors and settings of its faces (the first face's where several have one); a merge the
  check refuses leaves those faces apart.
- Faces handed from planex to OpenCASCADE (`ToOCCShape`, the profiles of `Pad`, `Pocket` and the other features,
  the pre-split's pieces) are built faster: OpenCASCADE's check of which side of each face's outer wire is inside is
  no longer run, as planex orients that wire itself (a board's 383 faces in 0.006 s, were 0.09 s). The faces are
  the same.
- Conditions on an element's center (`px.x > 0`, `px.z <= 5`, ...) count a center within planex's tolerance of the
  number as lying on it: `[px.x > 0]` leaves out a px3 face centered on the plane x = 0, `[px.x >= 0]` keeps it. A px3
  element's center is OpenCASCADE's integration, which read an axis at x = 0 as 3.6e-15, so such faces fell on either
  side by rounding. 2D centers are exact, so 2D selections are as before.
- The pieces of a split face numbered under its id (`Face.6.1`, `Face.6.2`, ...) take a flat piece's center exactly
  from its outline, and centers within planex's tolerance of each other count as equal in a coordinate: pieces in a
  row along y with one x are numbered by y. Before, rounding in the integrated centers could decide between them, so
  such pieces may be numbered differently. Numbering is also faster: on a board's two copper layers glued onto its
  substrate, 0.04 s instead of 0.15 s.

### Removed

- `px.Plot3d` and the `.Plot3d()` of faces, wires, shapes, compounds and sketches: the 3D view is `px3.Plot3d(obj)`
  (planex2d-occ with planex2d-webgpu), which draws them too (`px.Plot3d(face)` becomes `px3.Plot3d(face)`).

### Fixed
- `part.Mirrored(...)` of a `px3.Part` follows the part: after `Update()` with changed parameters the image is made again
  from the rebuilt part (it stayed at the old shape). A part that takes its own image, `part.Add(part.Mirrored(...))`,
  rebuilds as the image of the body before that step. An image that cannot be made again keeps its shape, with a warning.
- A planex face with an edge inside it (a line ending in the face, kept by `px.Glue`) passes OpenCASCADE's check once
  in 3D: the edge is internal in a forward wire, as OpenCASCADE's own Booleans leave one (was an internal wire).
- `px3.StackedPrisms`: a wall on a circle whose cap edge was split elsewhere could get that edge's curve on the wall a
  full turn away from its seam, and a wall on a spline outline a curve that followed its edge only within a tolerance;
  both left the solid invalid for OpenCASCADE's check. The curves now lie on the wall's own range and match their edges.
- px3's Booleans of parts with faces on one curved surface (a loft's halves, cut lofts): the pieces planex splits on the
  surface end exactly at the parts' corners; before, up to 1.3e-8 off them, which put the results' volumes up to about
  1e-9 off (relative). On 80 cut lofts the volumes now lie within 6e-16 of the expected ones in the median.
- `px3.MergeFaces` and the merge after px3's Booleans merge flat faces whose corners OpenCASCADE computed with the much
  larger tools a part was cut with (a cylinder's cap cut twice through its axis by large boxes stayed in four pieces,
  depending on the order of the cuts): faces count as on one surface within planex's tolerance of the whole part, not of
  the two faces alone.
- `px3.MergeFaces` and the merge after px3's Booleans give a valid cone where a cut line becomes the merged face's seam
  (a cone's halves on frames turned apart): the seam's two sides lie exactly a turn apart on the surface.
- `px3.MergeFaces` no longer raises "does not lie on the plane" on a part whose flat faces it found itself (a fan of thin
  triangles), and the merge after a Boolean no longer leaves every face of such a part unmerged: a face off its group's
  plane stays apart and the others merge.
- `px3.MergeFaces`, the merge after px3's Booleans and their pre-split take faces on copies of one B-spline or Bezier
  surface as one surface where the faces cover different parts of it (a B-spline cylinder's cells cut through and
  across its axis stayed in up to four side faces): the surfaces' own corners are compared, not the faces'.
- `px3.MergeFaces` and the merge after px3's Booleans merge the faces of a body that touches another along a circle on
  each side of the contact, never across it (two touching tori, each cut into cells: all 8 faces stayed, now 4 as for
  the whole tori); before, nothing on such a surface merged. A band of a torus that ends on the torus's own seam circle
  merges too.
- px3's Booleans on parts cut apart from one solid (a cylinder's quarters, each cut by px3) no longer give an invalid
  solid of the wrong volume where the parts meet on the solid's seam: planex's copy of the parts for OpenCASCADE now
  copies their geometry too (the time unchanged).
- `px3.MergeFaces` and the merge after px3's Booleans merge faces on a free-form surface with faces on a copy of it turned
  over (flat B-spline caps of a part and of its flipped copy stayed apart: their faces' senses are now compared through
  the map between the two descriptions).
- px3's Booleans with the pre-split on, on a part on a free-form surface and a part on a copy of it turned over (a
  B-spline cylinder's wedge and its mirrored copy): the union and the common came out empty, the difference half the
  volume; the pre-split now turns a piece over where the face's surface is turned over against the first.
- `px3.Unify` and `+` of parts that are all empty (an empty common part, for one) return an empty part instead of raising
  OpenCASCADE's "NoSuchObject".
- A Part's `Pad` with `until=` a face, and px3's unions with the pre-split on, no longer leave the part empty: where
  a part's corner lies beside another part's edge in a plane, farther apart than planex's tolerance but within
  OpenCASCADE's (a second pin boss padded up to a cavity wall the first boss had split: its end's arc 1e-12 inside the
  wall's circle), the plane is left to OpenCASCADE, as two such corners already were; and a union of solids that
  comes back without a solid is done again without the pre-split.
- `px3.RemoveFaces` removes faces that OpenCASCADE 8's defeaturing refuses in the order given (a shelled housing's cast
  rounds: one left, "OCC cannot remove Face.N", while the same part read back from STEP lost them all): a refused
  order is tried once more reversed; the error, where that fails too, names the faces the given order left.
- `px3.MergeFaces` and the merge after px3's Booleans merge faces that meet only at one corner on their way round a
  surface (a slot's wall pinched where the slot touches the tube): the border's chaining there follows the face it came
  along; before, it refused the faces as meeting only at points.
- `px3.MergeFaces` and the merge after px3's Booleans: the check of the merged part's size allows a file's loose edges
  at most 1e-6 of the size (a file with edges of tolerance 2.7e-4 allowed several percent).
- `px3.MergeFaces` and the merge after px3's Booleans merge a cone's side whose apex piece is a B-spline cell next to a
  mirrored cell: the apex's span is read from the edges meeting there a tenth of the way along them (OpenCASCADE's edge
  there ran past the apex within its tolerance of 12); before, the side was refused.
- px3's Booleans on parts with many faces on one plane (a plate with 900 pads): the merge after the Boolean no longer
  measures a large face once per neighbour (7 s of a 12 s union, now none), and the pre-split leaves out the planes where
  the parts' faces do not meet (3.3 s, now 0.4 s); the results unchanged.
- `px3.MergeFaces` and the merge after px3's Booleans merge coplanar faces of a part far from the origin whose planes
  agree to rounding only (a part 2000 mm out: 25 merges were missed); the planes' tilt is weighed by the face's own size.
- px3's Booleans: two lofted parts whose caps share a plane and touch (a loft's sections are circles only within its
  approximation) gave an empty common and a wrong difference; such a plane is now left to OpenCASCADE, and a loft's
  closed section curves are read where before the plane was refused.
- `Measure()`'s area, centre and inertia, and a face's `mass`, of faces on surfaces of extrusion and B-spline surfaces
  are right: OpenCASCADE's adaptive integration was up to 0.7 % off there (an extruded ellipse) while reporting an error
  of 1e-16; planex integrates those faces itself.
- `px3.MergeFaces` and the merge after px3's Booleans lay out every seam they build on a cylinder, cone, sphere or torus
  as OpenCASCADE lays out its own; before, a cone merged from a flipped description (its axis reversed) got a seam
  OpenCASCADE's mesher could not mesh.
- `px3.MergeFaces` and the merge after px3's Booleans merge the halves of a cylinder, cone, sphere or torus cut
  exactly through the body's own seam; before, the merged face's seam had one 2D curve on both sides and the merge was
  refused.
- `px3.MergeFaces` and the merge after px3's Booleans merge faces of one cylinder, cone, sphere or torus that come
  from turned, mirrored or flipped descriptions of the surface and go round it (a band, or the whole surface), where no
  edge lies on the surface's own seam line or edges only part of the way; before, they were refused ("seams that do not
  line up"), and a cone described from its apex was mapped a turn off.
- `px3.MergeFaces` on a part OpenCASCADE's check refuses as given (a shell left open, as in parts sewn from a mesh)
  says so and names what fails; before, it blamed the merge.
- `px3.MergeFaces` names at most three faces of a group and three groups in its messages and counts the others;
  before, a refused merge on a part sewn from a mesh listed some 600 faces.
- `px3.MergeFaces` and the merge after px3's Booleans merge a torus groove that OpenCASCADE's cut leaves in two
  faces meeting at the torus's seam line (a ring cut by a torus): the merged face's loops did not close and the halves
  stayed apart.
- `px3.MergeFaces` and the merge after px3's Booleans merge faces that together cover a whole closed surface (a
  pipe's torus in four quarters, each on a trimmed copy of the torus) into one face with its two seams; before, the
  merged face had no edges, lay on the first quarter's trimmed patch and measured a negative volume.
- `px3.MergeFaces` and the merge after px3's Booleans merge two sets of faces at once where they share an edge and
  each set lies on surfaces described apart (a cylinder and a cone from two turned frames): each merge copied the
  shared edge for itself, the solid's shell came apart, and nothing was merged.
- `px3.MergeFaces` and the merge after px3's Booleans merge faces of a sphere that meet at its pole (a cap's halves,
  also from two turned frames of one sphere): the copied pole edge got an endless range on the merged face, which
  then failed OpenCASCADE's check and stayed apart.
- `px3.MergeFaces` and the merge after px3's Booleans merge faces of one sphere cut by circles (a box's spherical
  dent split and united again): their check compared the volumes by OpenCASCADE's default rule, which is a few
  1e-10 off on such faces, as if exact, and kept the faces apart.
- `px.Drawing` of a shape with a face OpenCASCADE's check refuses (OpenCASCADE's UnifySameDomain made such a face
  of a box with a spherical dent) drew nothing and ended the Python process; such faces are now left out of the
  drawing with a warning naming where they are.
- `px.FromBrep` reads OpenCASCADE's meshed BREP files (format V3, with triangulations): it took the flag before a
  stored mesh polygon's parameters for one of them and stopped one number short ("expected a count").
- `Simplified(merge_slivers_thinner=...)` gives a thin strip to its neighbor with sharp corners: where the strip met a
  wider part of its face, the neighbor got an arc of half the width there and reached that far past its own corner.
- A long px3 session no longer grows with every shape it made: px3's ids and netgen's shape properties keep a shape
  alive, and their entries for shapes nothing else holds are now dropped from time to time (a union of two boxes kept
  about 100 KB, now 0.4 KB).
- Two faces on one free-form surface that touch after a Boolean are merged into one: the merge's check compared their
  sizes, which OpenCASCADE integrates on such a face to a relative 1e-10, with planex's exact tolerance and refused.
- `px.config.occ_fuse_pre_split_cleanup` closing a gap between two parts' faces on one surface also closes a slit: a free
  edge whose ends it joined to another part's edge, and that lies within the gap of it along its length, becomes that
  edge.
- The halves of a body split by px3 (a loft between two equal circles cut through its axis) united with
  `px.config.occ_fuse_pre_split` off, or where planex leaves that surface to OpenCASCADE, gave a third of the body and an
  invalid solid: the merged face across the surface's seam held an edge's curve a turn away on the surface both halves
  share, which OpenCASCADE's fuse took for the other half. Such a face now lies on its own copy of the surface.
- px3's Booleans of faces made on one free-form surface (two patches projected onto a loft's side with `px3.Face(...,
  surface=face)`) split them in planex and merge the result into one face: a new corner of a piece took the face's
  tolerance, though a projected edge's 3D curve lies up to its own tolerance off the surface, so OpenCASCADE's check
  refused the piece and the faces stayed apart (three faces for one).
- A pictorial `px.Drawing` with `colors=True` of a small piece of a free-form surface draws each edge in its own color:
  the view's size came from netgen's bounding box, which reads a free-form face's whole surface until the face is
  meshed, so every line took the first colored edge's color.
- px3's Booleans with `px.config.occ_fuse_pre_split_cleanup` closing gaps on a free-form surface move the edges with a
  closed corner: an edge's curves end at the corner, where before only the corner's tolerance covered the gap and a cut
  near it reached past it.
- px3's Booleans keep a part's edge that planex cuts on a plane on its own curves: its new pieces were made anew from the
  plane's outline, and a curved face beside them took OpenCASCADE's projection of them, within the edge's tolerance (a
  cut loft's volumes up to 5e-9 of the body off OpenCASCADE alone's; now 1.3e-9 the most in 80 lofts).
- px3's Booleans no longer fail where planex's step before OpenCASCADE meets an error of its own outside a surface's
  split: the Boolean is then OpenCASCADE's alone, as for a surface planex leaves to it.
- px3's ids and the pre-split's counts no longer race when Split, Trim or other calls that release Python's lock run
  in several threads at once (the ids guarded as netgen guards its shape properties, the counts kept per thread).
- px3's Booleans of parts whose corners lie apart by less than OpenCASCADE's tolerance (two boxes side by side, one
  3e-8 taller) give the exact volume and the faces OpenCASCADE alone gives: the faces of such a plane are left to
  OpenCASCADE; joining the corners had cut a sliver off a face (the volume 2.5e-7 short, 10 faces for 7).
- `px.debug.CheckShape` reports `closed` True for a closed solid (a box, a cylinder, every px3 solid): it read
  a solid's own closed flag, which OpenCASCADE leaves unset; each shell is asked now (every edge used twice, in opposite
  directions).
- `px3.Pad`, `px3.Pocket`, `px3.Revolve`, `px3.RevolvedCut`, `px3.Sweep`, `px3.SweptCut` and a `px3.Part`'s `Pad`
  and `Pocket` take a flat px3.Shape, a face, or a selection of one face (`part.faces.Min(px.z)`) as the profile, read
  exactly as its `ToPX()` reads it; they raised a TypeError although the signature names px3.Shape. A px3.Shape that
  does not lie in one plane raises ValueError ("Pad(profile): the shape does not lie in one plane").
- `px.Sheet` warns when one of its own views runs over the drawing area at the scale given (`scale=`) or at the
  smallest scale, naming the view and the scale, as it did for a view placed in a zone: a landscape A4 at 1:2 put a
  front view's name onto the frame without a word. Without `scale=` the sheet still takes the largest scale at
  which every view fits.
- `px3.Thickness` moves curved faces whose neighbours have holes (a pipe's outside, with or without flanges) and a
  casting's whole outside (a flanged tee) instead of raising or returning a wrong solid: the moved faces are thickened
  into a slab that is united with the part (or cut from it for a negative thickness). Where a moved face leaves a
  neighbour that meets it at a tangent (a rounded neck against a flange), a band along its normal joins them, and a
  warning names both faces and the two ways to avoid the step: give the other face too (`propagate=px.Tangent` gives
  the whole tangent chain), or thicken without the fillet between them and adjust its radius afterwards.
- px3 booleans no longer change the parts they are given and no longer break faces on one cylinder: OpenCASCADE's
  merge of faces on one surface, run on every result, changed edges the result shares with the parts (a later boolean
  of the same parts could come out empty) and broke results where two parts' faces lie on one cylinder (a boss as large
  as a slab's round end, a cylinder on an outline's arcs: a seam inside a face, an open shell, a third of a common's
  volume). OpenCASCADE's merge no longer follows a boolean (planex merges instead, see Changed), and the Boolean
  operations work on a copy of the parts (`px.config.non_destructive`).
- `px.FromBrep` reads a circle edge that runs past a full turn (an arc of 380 degrees) as the whole circle, as
  `px.FromOCC` does; it read only the rest (the 20 degrees), and a face drawn with such arcs lost most of its area. A
  circle edge of no length (its range 0 to 0) is left out; it read as a whole circle.
- A px3 part's `mass`, `center` and `Measure` are exact on planes, cylinders, cones, spheres and tori trimmed by a
  curve of intersection (a cylinder's wall around a cross hole): OCC's default rule read such a volume about 1e-5 off;
  those faces now take the adaptive rule, as spline faces do.
- `px3.Assembly.Constrain` takes a selection of one element as that element (`asm("gear").faces(name="bore")`), as
  other calls do; a selection of several raises naming how many it holds.
- A drawing of a part too large for 1:10000 on its sheet (a part of a few kilometres in metres) takes the next scale
  of DIN ISO 5455's series, 1:20000, 1:50000, 1:100000, ..., and fits the sheet; it ran over the sheet and was
  clipped.
- The common part of px3 parts that do not overlap (`a * b` of parts that touch or stand apart) is an empty shape whose
  `mass` is 0 and whose `center`, `bounding_box` and `Measure()` read at the origin; they raised OCC's
  `Standard_TypeMismatch` or `Bnd_Box is void`.
- A `px3.Pad` of a profile with an arc or a circle keeps its face and edge names through `WriteStep` and
  `px3.FromStep` (they were left out of the file); `px3.Assembly.WriteStep` of such a part no longer crashes and
  writes its names.
- `px3.Blend` between curves that bend tightly (an airfoil's nose) kept to them only at its cross sections: it missed
  the curves by up to 0.08 and their faces' tangent by 4 degrees between them. Its skin now passes exactly through its
  cross sections, which are more (160 intervals, and more where a curve turns), so it keeps to the curves and their
  faces within tol. A curve whose spline has no derivative at its end (a NACA profile with a flat trailing edge) raised
  OpenCASCADE's `LProp_NotDefined`; it blends.
- `px3.Blend` between two closed curves with corners (airfoils with a sharp trailing edge) matched them from wherever
  the first one's wire began, so its corner could meet a smooth point of the other: mirror-image gaps gave different,
  twisted surfaces of two faces. A closed first curve now starts at a corner and the second at its corner nearest there;
  the skin's normal points the way the first curve's face's does, so `px3.ThickSurface` thickens it that way.

- `px3.Assembly`: a constraint between two directions (`Concentric`, `Parallel`, `Contact`, ...) found no placement when
  a part started exactly square to where it goes (a pin made upright, its bore lying along y), or exactly parallel
  where it goes square; the solve now leaves such a start.
- `px3.Develop` and `px3.Projection` with `vertices=True` left a point that has an id but no name unnamed, so nothing
  told which developed vertex it was; each is named by its point's name, else its id (`vertices(name="hole_1")`).
- On a px3 part, a point key (`"Box.1.Edge.1.end"`, `.mid`, `.center`) and `px.h`/`px.v` (a sketch's plane coordinates)
  chose nothing or raised a bare KeyError; they raise a ValueError naming what a px3 part takes (its vertices or
  near=; px.x, px.y, px.z).
- `ToPX()` of a px3 element that does not lie in one plane raised with "FromOCC:" in front; it names `ToPX`.
- A px3 selection's `outline` raised (it reached for 2D attributes); it gives the edges of the selected faces' outer
  loops. A px3 selection of edges gave the edges back from `faces`; it gives the faces they bound.
  A px3 id chose every element whose full id ended in it (after a part was united with its copy, `faces("top")` gave
  both tops); it chooses its own element only, as a sketch element's id does, and a glob (`"**.top"`) chooses it in
  every copy or pattern instance.
  `propagate=` on px3 elements counted a branch among all of the part's elements, so `px.Coincident` kept a top face's
  edge alone; it counts among the elements chosen from, as in 2D. `Measure(at=)` of several edges and `Hausdorff`, which measure along a 2D object's edges, raise a TypeError
  saying so on px3 elements.
- `sk.Plot(show_parent=...)` raised "'tuple' object has no attribute 'x'" for a px3 shape or part; both are drawn.
- A selection of one face (`box.faces.Max(px.z)`) is taken as that face where a plane is meant: `px.QuickSketch`,
  `px.Sketch`, `px.Plane`, a part's `Sketch` and `px3.Draft`'s neutral (it raised a TypeError reading it as a point); a
  selection of several raises a ValueError naming the count. The px3 calls that take one face or shape (`face=` of
  `Pad` and `Pocket`, ...) take a selection of one element too, and so does an axis (`CircularPattern`, `Revolve`,
  `RevolvedCut`, `LinearPattern`'s direction).
- `px3.Shell(..., corners=px.Round, outside=)` returned the grown part without a hollow, and `px3.Thickness(...,
  corners=px.Round)` raised OCC's raw "StdFail_NotDone" where moved faces meet; both raise a ValueError naming what
  works (px.Sharp, then `Filleted` for round outer edges).
- `px3.Sweep(..., guides=)` raised "OCC cannot sweep the profile along the spine" for a polygonal profile (a square, a
  diamond), even with a straight guide; the guide now only turns the profile it touches, as documented (it does not
  scale it).
- `px3.Sweep(..., move_to_path=True)` (and `SweptCut`) put a point of the profile on the spine, not its origin: the
  profile's plane origin now goes onto the spine's start, the plane turned square to the spine there, so a profile drawn
  about its origin sweeps along its centre line. A profile whose plane holds the spine's direction at its start raises a
  ValueError (it gave a solid of volume 0).
- `Filleted`/`Chamfered` (and a part's Fillet and Chamfer) of a seam, a pole or a smooth joint raised "each chain fits
  alone, but OCC cannot make them together": such edges have no corner and are left out with a warning naming them, or
  raise a ValueError saying so when nothing else is left.
- `px3.Blend` with `(curve, face, px.Coincident)` made the tangent blend; it meets the curve only, as without a face.
  `px3.Join` printed netgen's warning about properties where sewing gave a shell or wire; it prints nothing.
- `px3.Join` without `tol=` sewed nothing where a fitted curve (a blend's rim) meets another along its length within
  more than the edges' own tolerance; the default is now at least 1e-7 of the parts' size, a Join that joins nothing
  warns, and `tol=` no longer prints netgen's warning about a compound's properties.
- A sheet's scale went no smaller than 1:1000, so a large part (a plate of 200 m, as a part drawn in millimetre numbers
  is read by default) overflowed its sheet and was clipped (also a px3 shape's notebook preview); scales go on to
  1:2000, 1:5000 and 1:10000.
- `px3.MultiSections` of sections with holes: `starts=` leaked OCC's raw error and is now a ValueError (a start is for
  sections without holes), and `coupling=px3.Ratio` lofts whose holes cross the outer loft say so.
- `px3.Thickness` of a planar face with a hole left a shape without a solid and a wrong volume: the face moves and the
  part stays one solid; where OCC's offset still leaves no solid it raises. `px3.ThickSurface` raises where OCC gives
  no solid (it returned a shape without one). `px3.Shell(..., others=)` warns, naming them, where a face's own wall
  spreads over the faces tangent to it (OCC's thick solid gives a tangent chain one wall).
- A px3 Boolean (`-`, `Subtract`, `Unify`, ...) that leaves one solid reported `kind` "compound" (OCC wraps its result in
  a compound); it reports "solid" now, "compound" only for several pieces, and so does its `Measure()["type"]`.
- `px.Drawing`: an angle's value whose arc leans so that the value would read from the left (within 30° left of the
  vertical) is written horizontally beside its arc; a length's value goes beyond its arrow
  unless it fits between the extension lines with a millimetre to each, so a value that only just fits no longer
  touches them; a value's baseline sits 1.3 mm above its line (was 1.0 mm), so a decimal comma or a reference
  dimension's parentheses no longer reach the line.
- `px.FromDXF` read a SPLINE entity with its knots rounded to 10 decimals (ezdxf's knot tolerance) and the same
  spline as a hatch's boundary without, so a face written by `WriteDXF` with a curved edge read back as two curves a
  hair apart, which `px.Glue` cut into slivers; both are read alike now. An entity on DXF's default layer `0` reads
  back without a name (it was named "0"), so an edge written without a name comes back without one.
- Reading netgen's shapes (`px.FromOCC`, `px.Project`, a sketch on a face, and the px3 calls) kept a shape's name,
  maxh, hpref and color but dropped its `layer` and a face's `quad_dominated`; both now come along. (`minh` still
  cannot pass through netgen, which has no such property.)
- `fit_arcs=` (in `Simplify`, the exports and `px.FromKiCad`) and `FitArcs` fitted arcs farther than `tol` from the
  edges they replace where long edges counted as short and turned a little at each joint, as along a large copper
  zone's outline: by default an edge counts as short below 1/20 of its loop, and an arc could lie millimetres off.
  On a KiCad board read with `fit_arcs={"tol": 2e-5}` and `merge_collinear_closer=1e-10` a copper zone lost
  160 mm^2 (an arc 3.1 mm off its outline), and the board in 3d raised "StackedPrisms: a corner of the side walls
  is no vertex of the interface" or came out invalid. A fitted arc now lies within `tol` of every edge it replaces,
  as `tol` is documented.
- `px.FromKiCad` in 3d raised "StackedPrisms: a corner of the side walls is no vertex of the interface" where copper
  met the board outline nanometres from one of its corners: the export's removal of short edges moved the corner.
  Such copper vertices now move onto the corner.
- The board in 3d from `px.FromKiCad` could not be meshed where two zones of one net met along a line, the points
  of one lying on the other's edge only to within the file's nanometre (a slit nanometres wide in the copper),
  or where zone fills stopped half a micrometre short of the board edge (a strip of board that thin): the new
  defaults clean both away.
- `px.FromKiCad` read a board outline as empty where an Edge.Cuts line or arc ended on a slanted edge or an arc:
  the file keeps nanometres, so such an end lies a fraction of a nanometre off the edge, and the outline did not
  close. An end within 2 nm of another outline edge now lies on it, and lines drawn on past such an end are left
  out with FromKiCad's own warning, as on straight edges.
- Offsets raised "Offset: internal error, the raw offset path has a gap" where an arc's offset shrank to a point
  within the rounding, as `merge_slivers_thinner` could on a board drawn in millimetres.
- Scaling a sketch scaled the radius of curvature given to a spline point (`curvature_radii=`) the wrong way: after
  `sk.Scale((0, 0), 2)` a radius of 25 read 12.5, so the spline was not the scaled copy of the original. It reads 50
  now, in `px.QuickSketch` and `px.Sketch`.
- `px.Rotation` and `px.Translation` accepted an angle or a distance that is nan or infinite and returned a
  transformation holding it. They raise `ValueError` now, as the other calls do.
- `px.FromStep` and `px.FromBrep` read the words inf and nan, and a number too large for a double such as 1E999,
  as numbers. A file with such a number raises `ValueError` now.
- A vertex took any number as its mesh size: `vertex.maxh = -1` or `vertex.hpref = math.nan` was stored and went
  into the mesh. They raise `ValueError` now, as on an edge or a face (`maxh` positive and finite, `hpref` at least 0).
- `Contains` and `Relate` took a 3d point for off the plane where the plane lies far from the origin: the point's
  coordinates round by more than the tolerance they were tested with, so `face.Contains(plane.ToXYZ((0.5, 0.5)))`
  could be `False` and `Relate` raise "the point lies off the plane". A 3d point is on the plane within the rounding
  of its own coordinates now, as a sketch's point arguments test it.
- A boolean could lose nearly all of its area where an arc crossed an arc of a far smaller circle, such as a corner
  rounded with a radius of 1e-9 by a hair-wide offset: the crossing was not found, and the union of two faces of area
  2.7 came out with 0.1, without a warning. The crossing is found now.
- A boolean could return two identical edges that bound nothing where a corner of one face reached past an edge of
  the other by about the tolerance: the cut-off tip collapsed into them, and `px.Glue` of the result had two edges
  fewer. The tip stays a thin triangle now.
- `sk.Trim` and `sk.Split` of an open spline: when the search for the exact cut point stepped past the spline's end,
  it went on from the spline's start. It goes on along the curve continued past its end now. No sketch is known where
  this gave a wrong cut.
- An own id set on an element of a `px3.Part` (`pin.faces(kind="cylinder").id = "shaft"`) was lost when the part
  rebuilt, so an assembly constraining `pin.shaft` raised at its next update. The part keeps its own ids now: it sets
  each again on the same element after every rebuild, a feature that chose the element by its feature id still finds
  it, and a change that removes the element raises `ValueError` and changes nothing.
- `px3.Assembly.WriteStep` raised OCC's "A null Label has no attribute" for a part that is one solid with a name
  (`pin.solids.name = "brass"`), and it wrote no solid or face names into the file at all. The parts' solid and face
  names are in the file now (`MANIFOLD_SOLID_BREP('brass', ...)`). `px3.FromStep` reads the solids back without these
  names: netgen's STEP reader takes no names from the parts of an assembly file.
- `px3.Pocket` and `px3.Pad` with `dir=px3.Normal` raised "the outline encloses no part of the face" for an outline
  round a sphere's pole (a dimple at the top of a dome). A pole counted as an edge of the face's boundary, so the
  region round it was taken for outside. It is engraved or raised now, as anywhere else on the face.
- `px3.Face` warned that the fill is not tangent to the face of a piece given with `px.Coincident`, which asks only
  that the fill meet the face's edge. The tangency is checked for pieces given with `px.Tangent` only now.
- `px3.Join` warned "nothing is joined" for surfaces that already share their edges (a disc made from a pipe's rim with
  `px3.Face`), though the result is one shell. It warns only when the surfaces stay apart now.
- `px3.Face` over a smooth 3D boundary, such as the rim of a hole drilled into a pipe, could fold far past the boundary:
  the fill came out 37 % larger than the piece drilled out, with a tail at one side, and it changed with how the rim
  was cut into pieces. A fill that only has to meet a smooth boundary now minimizes a lower order of bending (as
  OpenCASCADE advises for such constraints): it stays within the rim, about 1 % flatter than the drilled piece, however
  the rim is given; a boundary with corners or a `px.Tangent` piece is filled as before. A fill that came out with its
  boundary the wrong way round (a negative area, a face netgen could not mesh) is the right way round now.
- `px3.Blend` with a tension that changes along a curve, `tensions=([(0, 1), (0.5, 3)], 1)`, gave a surface ten times
  too large: past the last fraction given the tension kept growing. Past the first and last given an open curve now
  keeps their values, and on a closed curve the tension runs on round to the first. Such a blend also missed its
  curves and faces slightly and warned; it takes twice as many cross sections now and meets them.
- `px3.Join` gave two edges the same id where sewing cut an edge in two (a blend's rim meeting a pipe's rim whose
  vertex lies elsewhere), so the id chose both. The pieces are numbered under the id now (`Blend.1.Edge.2.1`,
  `Blend.1.Edge.2.2`), as the pieces of a split face or edge are.
- `px.Drawing(..., colors=True)` gave a plain edge the color of a colored edge that only crossed its middle in the
  picture (an axis line drawn through a bore's circle). A line takes an edge's color now only where it lies on that
  edge's picture along its length.
- `px3.Blend` of two closed curves that run opposite ways and meet at corners (two squares) matched each point with its
  mirror image and gave a pinched sheet: the direction was judged at the start, where the squares' sides are square to
  each other. A closed curve now circles the way the other one does. The blend's corners are met exactly now, where its
  one smooth face missed them.
- `px3.Blend` with `borders=True` between faces whose borders slant folded its surface out past its side edges (a face
  netgen could not mesh): only the end cross sections turned along the borders. The direction now turns from the
  border's into the square one over half of each curve.
- `px3.Blend(coupling=px3.Vertices)` let a square and a triangle through: a closed curve's vertices were counted
  between where its matching started and ended, so a square could count 3. A closed curve counts all its vertices now;
  with as many on both, a curve starting at a corner meets the other's nearest vertex, and `px.Auto` blends curves with
  different counts by length. Messages say "1 vertex" (also `px3.MultiSections`'s).
- On a mirrored part (`Mirror`, `Mirrored`) a planar face's normal pointed into the part: `Measure()["normal"]` and the
  `px.normal` selector had it inward, an assembly's constraints on such a face and a sketch placed on it took it so, and
  `px3.MergeFaces` crashed on the faces. A mirror makes a plane's frame left-handed; the outward normal now takes that
  into account.
- `px3.Glue` of sheets and solids took several times longer with the sheets first (a board's copper sheets and its
  prism: 6 s against 0.6 s); the order no longer matters.
- px3's Booleans of parts with many faces on shared surfaces took longer than OpenCASCADE alone (a four-layer board's
  three dielectric prisms and four copper sheets: 36 s against 30 s): each step of the pre-split rebuilt and mapped
  the whole parts it changed. It now rebuilds only the faces it changes (11 s); the result is the same.
- px3's `Unify`, `Subtract`, `Intersect` and `Glue` (and `+`, `-`, `*`) raise where two parts' faces lie almost on one
  another over most of their area: closer than 1e-4 of their size, yet too far apart to be one surface (two spheres of
  radius 100, 1e-3 apart). OpenCASCADE's intersection fails there without an error (the cut came back empty, the common
  the whole sphere). The error names the two faces and the gap. `px.config.occ_refuse_nearly_coincident_faces = False`
  hands such parts to OpenCASCADE as they are.
- `Simplify` (and the board readers' cleanup, `px.FromKiCad` and the others, with `merge_small_faces_instead`) merged a
  small face into its neighbour so that a third face's corner was left on the merged face's edge without cutting it;
  a later Boolean of the layer could then turn a hole into a face (a four-layer board's copper cut by its outline
  covered four drill holes, and `px3.StackedPrisms` of it came out open, four wall faces missing). The merged face keeps
  the corners now.
- px3's `Unify`, `Subtract` and `Intersect` of solids (and `+`, `-`, `*`) no longer return OpenCASCADE's result where it
  found where the solids meet but did not cut their faces there (two cylinders tangent at a seam corner: the cut came back
  as the first cylinder unchanged; crossing cylinders of radii 1 and 1.00001: an invalid union): after a retry without
  the pre-split the call raises a ValueError naming it. A union of solids that comes back without a solid raises too.
- px3's `Intersect` of solids (and `*`) no longer returns an empty shape where OpenCASCADE's common of solids that
  overlap comes back empty without an error (two cylinders tangent at a seam corner: empty instead of 74.86; two lofts
  sharing an end section; a loft and a large cylinder): after a retry without the pre-split the call raises a ValueError
  naming a face of one part that lies inside the others. Solids that do not overlap still give an empty common.
- A px3 Boolean of two parts sharing a free-form edge on a plane (the boundary of one rounding reaching both) could
  leave a part's curved face invalid inside the pre-split, where OpenCASCADE's whole Boolean then took over; that plane
  is now left to OpenCASCADE from the start.
- `px3.Glue` of a sheet onto a solid measured more volume than the solid (a unit box with a 0.5 x 0.5 sheet on it:
  1.0278): the glued part holds the sheet's faces beside the solid, and they were counted as volume. A part with faces
  besides its solids measures its solids' volume, center and inertia.
- A `px3.Part` lost the names, colors and mesh sizes set on its elements at its next rebuild (`part.Update(...)`, a
  parameter set's `Update`, `Edit`): a rebuilt part was drawn without its colors and meshed without its boundary names
  and sizes. A part keeps them now as it keeps own ids: set again on the same element after every rebuild; a change
  after which the element is gone raises and changes nothing. A setting given to all of a part's faces (or edges,
  solids, vertices) at once, as `part.faces.col = ...`, belongs to the part: it goes on whatever elements the part has
  after each rebuild, new ones too, and never raises; one set on a single element after it still wins there.

## v0.4.2

### Added

- `px.FromKiCad` takes a list of layer names, `layer=["F.Cu", "B.Cu", "Edge.Cuts"]`, and returns a dict of those
  layers in the list's order. It builds only the layers asked for, also for one layer and for the board in 3d: on a
  board file of 4 MB one copper layer takes 1.2 s instead of 2.0 s, the board in 3d 5.6 s instead of 6.2 s.
- `px.FromKiCad` takes `fit_arcs=` and `fit_splines=`, as the exports do: arcs or splines fitted to chains of short
  edges, such as a zone fill's polygon around a round pad.

### Changed

- `px.FromKiCad` builds the board in 3d from the copper layers and the outline cleaned with its options (Simplify), as
  it returns them in 2d; before, the copper went in uncleaned and the options only to the export of the layers. With
  arcs fitted the layers have far fewer edges: a four-layer board with arcs fitted within 0.02 mm and edges below 5 um
  removed builds in 1.8 s, without the fit in 2.6 s.

### Fixed

- `px.FromKiCad` in 3d with `fit_arcs=` or `fit_splines=` given as a dict ended Python with a segmentation fault.
- The board in 3d (`px.FromKiCad` with a stackup) raised "StackedPrisms: a corner of the side walls is no vertex of
  the interface" where a layer's copper met part of a drill hole: on that layer the hole's circle was arcs, and none of
  them ended where the board outline's circle started. The outline and every copper layer now share their vertices on
  the outline and the holes.
- `px.Offset` and `wire.Offset` are faster where the offset has many loops: putting the offset's edges in order along
  their loops took time growing with the square of the number of edges for each loop. The offset of a curl of 1000
  lines that crosses itself (its 59 wires from `sk.Wires()`, 765 loops in the offset) takes 0.3 s, was 5.5 s; a zigzag
  of 1000 lines 15 ms, was 29 ms.
- Moving an end of an arc of more than half a turn could leave that end off the arc's circle, and the export then
  failed (`StdFail_NotDone`); since v0.3.4. It happened in `Simplified(remove_edges_smaller=...)`, `CloseGaps`,
  `px.Wire(edges, tol=)` and `w.Add(..., tol=)`: an arc of 321.5 degrees next to a line 0.00075 long, simplified with
  `remove_edges_smaller=5e-3`, kept its centre and its end lay 0.00036 off its circle. An arc whose end moves now keeps
  both ends on its circle: it keeps its centre only where the end moved within the rounding tolerance, otherwise it
  gets the centre both ends lie on. A warning says where that centre lies farther from the old one than the call's
  tolerance.
- `px.FromKiCad` lost the board outline when the lines and arcs on Edge.Cuts missed each other by a little, as they do
  in the file of many boards (by a few nanometres where KiCad rounds an arc's end, by micrometres where lines are
  written to the micrometre): Edge.Cuts came back empty, and its export and the board in 3d raised "no edges". Outline
  ends within 0.02 mm of each other are joined now, as KiCad joins them.
- `px.FromKiCad` is faster: finding the round copper parts (vias, round pads) went through every edge of every copper
  part. All layers of a board file of 4 MB take 2.5 s, were 2.9 s.

## v0.4.0

### Added

- Plotly plots of faces, shapes and wires show an edge's id and name when the mouse is over it, all along the edge
  (`Face.1.Line.3 (outline)`), as sketch plots show their elements' ids.

### Changed

- `px.FromSVG` reads an SVG as it looks: a fill is the face its path encloses by the path's fill rule (nonzero or
  evenodd), a stroke the band of its width with its caps and joins, later paint covers earlier, and the paint of one
  color and layer is one face. `painted=False` reads the paths as drawn: a filled path's faces and a stroked path's
  wires, each subpath one chain, nothing joined across paths. It returned wires chained from every segment as loose
  edges, so an outline drawn as separate lines came back open or closed by chance where other lines touched it, and
  fills, stroke widths and closed subpaths were not read. Both return a list of faces and wires; CAD, laser and plotter
  files and those `px.WriteSVG` writes read with `painted=False` (exactly, for `px.WriteSVG`'s). Text that is not
  converted to paths is left out with a warning; a stroke's miter limit, dashes and transparency are not read.
- `px.FromDXF` reads a drawing as the file draws it: each entity is one wire, closed where the file closes it;
  separate entities are joined where exactly two ends meet within `tol`, and nothing is cut against other entities, so
  a bore with its centre lines is a closed circle and two lines, and the result is the same in any entity order. It
  cut every entity against every other one and chained the pieces, so a circle or a closed polyline crossed by a
  centre line came back broken, outlines that touch were merged, and a drawing sheet read differently by entity
  order. Hatches (solid or patterned), SOLIDs and polylines drawn with a width are now read as faces; the result is a
  list of faces and wires in the file's order, and a file `px.WriteDXF` wrote reads back as its faces and its edges.
  Code that took the result for wires filters it (`[w for w in r if isinstance(w, px.Wire)]`).
- `Measure()` of a shape without faces (a Glue of wires) warns that its area is 0 and its center and moments are those
  of its edges' length, and names `px.Face(shape.wires)`; it gave these numbers without a word.

### Fixed

- `sk.Offset` on a sketch whose constraints contradict raises a `ValueError` that names the suspended constraints; it
  reported an internal error ("the offset's ties have no solution").
- `sk.Mirrored`, `sk.LinearPattern` and `sk.CircularPattern` with automatic constraints on: each copy got every
  coincidence of its joints twice (its own copy and an automatic one on the same points), and relations its original
  does not have (two arcs of a linear pattern's copy made concentric), which through the copy's tie held the original
  too. A copy now carries its original's constraints only; the automatic constraints relate it to what lies outside
  it (the original, the other copies, the rest of the sketch), and none is added where a constraint of its kind
  already holds the same places. Patterns get faster with it (six copies of six arcs and a circle: 2.0 s, was 5.5 s).

## v0.3.4

### Added

- `px.Offset(parts, d, both_sides=px.Auto, ends=px.Round, corners=px.Round)`: the offset of several wires as one, by
  default on both sides of every wire, open or closed; where their bands overlap they are one region, and the wires
  returned are its boundary. Of several faces or shapes: each grown or shrunk by d, all united, as a Shape.

### Changed

- `px.Face(wires)`, `wire.Face()`, `px.Shape(wires)` and the sketches' `Face()` raise `ValueError` when the wires bound
  no region because a wire is open; the message names the open ends, how far apart the closest two are, and
  `px.ClosedOpenWires(wires)`. They gave an empty face (or shape) and a warning. An open line beside a closed outline
  still gives the outline's face with the warning.

### Fixed

- The documented forms of `sk.Polygon` and `sk.Hexagon` take the center as one point, `sk.Polygon((0, 0), 5, 8)` and
  `sk.Hexagon((10, 5), 13)`, as Circle does; the examples of `Wire.Trim`, `EdgeView.Measure` and `Wire.Measure` run.
  So do those of `QuickSketch.Move` (without `px.Coincident`, which a QuickSketch has not), `Sketch.Expression` (`h` is
  a reserved id), `px.PlotField` and `px.Find`.
- `faceView.Filleted(...)` and `faceView.Chamfered(...)` take the view's own vertices as corners; they refused them as
  vertices of another object.
- A periodic `sk.BSpline` drawn with its first pole on another element's end raised "px.Tangent: no solution": the
  automatic relations took that pole for the curve's ends. A periodic B-spline has no ends; its poles are points.
- Booleans of two faces where a corner of one lies on an edge of the other within a few tolerances, or where a hole
  touches its outline at a point: every result could come out empty or nearly so (a triangle's corner 1e-13 inside
  another's side: a + b, a - b and a * b all empty). The sides of the pieces at such a point follow their directions.
- Booleans where two faces share a stretch only a few tolerances long, as near copies or a sliver a hair wide leave it:
  a result could lose a face or come out empty (`(a + b) + b` of a polygon and its copy with a corner moved 5e-8; the
  union of near copies of a face with a hole filled the hole; a face against its own offset by about the tolerance).
- A difference (and an intersection or difference taken face by face) is snapped at its end as the other booleans
  are: two ends within the tolerance of each other could stay two points (a rectangle minus its copy moved by about the
  tolerance).
- `Split` of a face with holes by a cutter that reaches into a hole: the piece around it came back as two faces, its
  outline without the hole and the hole itself. `Trim(..., keep_largest=True)` sizes such pieces the same way now.
- `Sketch.Mirror(slot, axis)` of a slot (or arc slot, keyhole) in a `px.Sketch` raised "the constraints hold the
  elements where they are": its spine goes along now, and an offset mirrored whole keeps its width on the other side.
- `Drawing.AutoDimension`: square (and other non-round) holes in a row or grid are dimensioned as one hole and a
  pattern, as round ones are.
- Booleans, `px.Glue` and `px.Wires` of two circles or arcs that overlap by more than rounding but no more than the
  tolerance (two circles touching, one moved into the other by about 1e-14 near the origin, 1e-11 at coordinates
  near 1000): one circle was lost (`a + b` gave one disc, `a - b` nothing). Such a lens is one shared stretch only
  where it lies on both edges; two arcs that share their ends the long way round keep both.
- Booleans of a small face touching a much larger one at a corner a hair inside it (a disc 0.8 across at a corner of
  a face 2000 across): the common part could run outside the small face, its arc swung onto another circle. An arc
  of more than half a turn whose end is moved within the tolerance keeps its circle.
- Booleans of a thin sliver along a hole's edge (a lune 1e-11 wide, thinner than the tolerance at its tips) with the
  face around that hole: the union came back empty. Two discs touching at a point united with a copy of one moved by
  about the tolerance kept only one disc.
- `face.Offset(d)` and `shape.Offset(d)` by about the tolerance: an internal error ("the raw offset path has a gap"),
  an empty result (an 8-corner star offset by -2e-14), or an extra face of 1e-28 at a corner. An offset within the
  tolerance now leaves the faces as they are; a little larger, it moves the outline by d.
- Booleans and `px.Unify` where two edges lie within the tolerance of each other only at the result's scale (rounded
  squares 1e-14 apart, a needle or slot about the tolerance wide at coordinates near 1000): a slit of no width stayed
  in the result, so a hole between four squares came out as a face of its own, a union with such a needle was
  empty, and `px.Glue` of a result removed edges the boolean kept. Such slits now go, and the edges they ended
  between join again.
- The offsets of several wires cover one region again (an unintended change of v0.3.0, when `wire.Offset` began to
  return a Wire): a face of the offset wires of a sketch's `sk.Wires()`, or of two crossing lines, made every overlap
  a hole. `px.Offset(wires, d)` gives the boundary of the region their bands cover, as the offsets returned as Shapes
  did before.
- Curves that meet almost tangentially (a disc against a small corner arc, two rounded faces, splines' pieces):
  the same crossing could come out twice, 1e-13 apart, so `px.Glue` kept tiny pieces, `a.Relate(b)` and
  `b.Relate(a)` disagreed, an outline ran several tolerances off a crossing, and `px.Wires` of its own pieces cut
  them again. Lines within the tolerance of each other (one split by a third line) gave `px.Wires` one stretch twice.
- `a + b` and `b + a` (and the other symmetric booleans and `Relate`) of a face and a copy turned or moved by about the
  tolerance give the same pieces; one more edge one way round was possible.
- The docstrings of `edge.PointAt`, `edge.TangentAt` and `edge.midpoint` say that on a spline they lie on the
  approximation planex cuts it with (within `config.spline_tol` of the curve); `Measure(at=...)` gives the curve's
  own point.
- A sketch's `Offset` of a chain that crosses or touches itself, whose offset falls into pieces, says that a sketch's
  offset cannot hold it and names `px.Offset(sketch.Wires(), d)` for the chain as wires (it said "cannot hold yet").
- A boolean's result kept two collinear edges where a piece shorter than the tolerance's reach sat between them (one
  operand's side passing about the tolerance beside the other's corner); `px.Glue` of it gave one edge.
- `sk.Diagnose()` reported ends that are already joined as missing coincidents when they lie within the gap of each
  other: a closed outline with an arc or line shorter than the gap (a fillet stretch 0.04 long, gap 0.44) gave three
  per short element. A missing coincident now needs at least one of the two ends to be open.
- `sk.Trim` of a circle held by `px.Fix` raised "px.Coincident: no solution" where it left one arc (a fixed circle cut
  by lines that end on it or run through it). The arc it leaves keeps the circle's id and stays fixed where it lies,
  its ends at the cut points, as a fixed line or arc trimmed at one end does.

## v0.3.3

### Added

- `sk.Drag(points, to)` on `px.Sketch`: moves points to new places as a mouse drag in a sketcher does. The point goes
  to its place, the elements that end at it stretch and turn, and the rest moves only where the constraints make it
  (a corner of a free polyline moves alone; a corner of a horizontal/vertical rectangle changes its width and height).
  Where the constraints keep a point from its place it goes as near as they let it, with no error. A drag adds no
  constraint; `Update` and `Constrain` still move drawn shapes along whole.
- `sk.LinearPattern(..., reverse=True)` places the copies the other way along `dir` (to the left of `px.H`, down
  `px.V`, from a line's end towards its start), `reverse2=True` the same along `dir2`; the spacing stays a length.
- `sk.Connect(a, b, px.Tangent)`, `px.Curvature` Connects and curvature fillets join offset curves as they join
  splines, following the offset when its distance changes.

### Changed

- Trimming an end off a fixed line or arc keeps the piece left fixed where it lies (the cut point too, so the cutter
  keeps running through it); the Fix used to go with a warning. A cut out of the middle keeps the Fix on the line as
  before.
- Removing the last piece of an offset removes the whole offset: its points, ties and distance, as a line takes its
  end points along. Before, the points stayed and only `Remove` of the offset took them.
- `sk.Drag` of a spline that has an offset takes about 1.3 ms a frame (was about 17 ms): while dragged, an offset is
  held to no cusp and no crossing of its curves; whether it keeps the shape it was made with is checked by the next
  change after the drag, which raises if it does not.
- Drawings: a pattern's step reads `6× 12`, `4× 51.43°`, without the total in parentheses (an auxiliary dimension
  only); the callouts are shorter and easier to place.
- `dw.AutoDimension()`: a turned part's diameters are given in the view along its axis, written `⌀25`, in place of the
  steps between neighbouring diameters, and the view where those circles are round does not repeat them; the axis is
  drawn as a center line. A disc or a flange counts as turned: its outer diameter moves to the front view.
- `dw.AutoDimension()`: silhouette lines of curved faces get dimensions where the face is a convex face of revolution
  (a shaft's outline, a fillet seen side-on) or is round about a center line the view draws; others (a flute, a
  blade) are drawn without dimensions, their sizes come from the view where they are seen round. In the view along a
  turned part's axis, a line along the axis gets dimensions only where it has a mirror image across the axis (a
  keyway's walls give its width; a flute's edge gives none).
- Sheets: of two views that show the same size, the one with a circular pattern seen round keeps it, then front, top,
  side views and sections as before.
- Drawings: `n×` counts circles and arcs that are mirror images about an axis the sketch is symmetric about, besides
  `px.Equal` partners and pattern copies: a plate's four symmetric corners read `4× R8`.
- `dw.AutoDimension()`: chamfers are found on the solid in 3D (a chain of narrow faces between two faces, the same legs
  all along, at most a tenth of the narrower face it cuts or 2 mm), seen end-on or side-on; their lines are drawn but
  not dimensioned, sizes go to the sharp corners, each chamfer gets one callout `1 × 45°` per sheet, and a size three
  or more chamfers share goes into a general note `Unspecified chamfers 0,4 × 45°` above the title block. A larger 45°
  bevel is dimensioned as geometry.

### Fixed

- `dw.AutoDimension()`: an end face between two 45° chamfers was taken for a chamfer of the corner they form
  (`12,728 × 45°` on a shaft's end, in place of its `1 × 45°`); a 45° angle now serves one chamfer.
- `dw.AutoDimension()`: a counterbored hole (two concentric circles) is one instance of its pattern; the pattern's
  step showed once per circle.
- `sk.AutoConstrain()`: a symmetry axis line or pitch circle it adds goes again when the relations kept tie no two
  elements together through it (it showed as a center line with a length of its own).
- `sk.AutoConstrain()`: where a line ends on another between that one's ends, the distance along it is a dimension it
  can give, so a round value comes before an angle there (a corner block's `25` in place of `26.565°`).
- `sk.Split` of a line where another line already ends on it, or at a cut point an earlier split left (both lines of
  an X split), left a redundant coincidence and warned about it; the older coincidence now goes, as with `sk.Trim`.
  The two cut points stay tied by a coincidence of their own, which can be removed to let them part.
- The drawn paths of a sketch's curves no longer get coarser after a far point was removed (the drawing tolerance
  counted the removed point).
- A `px.Symmetric` whose symmetry line was split kept working but lost its sign in plots.
- A selection's `propagate=px.Tangent` (and `px.Curvature`) stopped at every joint between the pieces of a spline in a
  shape (a self-crossing spline's loops, a spline cut by `px.Glue`).
- A closed spline crossing itself exactly where its approximation has joints on both passes (a symmetric figure eight)
  was taken for one wire by `px.Spline`, `sk.Wire` and `sk.Wires(unify=False)`; it now raises as any other crossing.
- An offset of a chain through a curvature Connect (`sk.Connect(a, b, px.Curvature)`) raised "internal error, the
  offset's ties are not independent"; it offsets as through a tangent Connect.

## v0.3.2

### Added

- The auto constraint relations `"midpoint"` and `"symmetric"` (both off by default): a point, an end or a circle's
  center at a line's middle is held at its midpoint (`sk.AutoConstrain(geometric={"midpoint": True})`); with
  `"symmetric"`, `sk.AutoConstrain` finds the axes the edges are symmetric about (at least two connected edges
  mirrored onto edges; the axis that mirrors the most first, each edge about one axis) and holds the geometry
  symmetric about them, mirrored circles and arcs with equal radii, on a construction line it adds where the sketch has
  no line on the axis (its id first in the list it returns); `sk.SuggestConstraints` suggests symmetry about the lines
  the sketch has; `"pitch_circle"` (off by default, `sk.AutoConstrain` only): three or more equal circles equally
  spaced about a center (all round it or on part of it) get a construction circle concentric with it through their
  centers and a construction
  line from the center to each, so that the pitch circle's diameter and the angles between neighbours dimension
  them; with `"horizontal"` and `"vertical"` two circle centers at one height are held level
  (`px.Horizontal` between them) and two at one h in line (`px.Vertical`)
- `px.Distance` of two points and a line: their distance across the line, `sk.Constrain("a.center", "b.center",
  px.V, px.Distance, 30)` their horizontal distance and with `px.H` their vertical one; drawn as a horizontal or
  vertical dimension in sketch plots, drawings and DXF
- `dw.AutoDimension()` dimensions a view of a solid as a drafter would (`px.Drawing(part, px.Front).AutoDimension()`):
  the view's visible lines, arcs and circles become a sketch of its own (id `"Auto"`; arcs on one circle as one, other
  curves such as an ellipse or a helix without dimensions), equal holes or groups of edges repeated about a
  center or in rows and grids as one instance and a pattern of it (a bolt circle on its pitch circle), the relations a
  drafter sees, then its dimensions in the auto constraints' order; positions are taken from the part's datum, never
  from the view plane's own axes where the part has no point on them (a section's plane through a part's middle), and
  an axis the part is symmetric about is drawn as a center line. The dimensions of the view's own sketches
  (`dw.Add(sk)`) come first and the generated ones complete them; on a `px.Sheet` each size is drawn once (front,
  top, the side views, then sections and other views; a diameter in the view where its circle is round). A 45°
  chamfer is one callout, its leg × 45° ("0,4 × 45°") on a leader, in place of its angle and a length (in DXF lines, a
  filled arrowhead and a text). `dw.Place` and `dw.Hide` take the generated dimensions as a sketch's, `dw.Place` a
  chamfer's leader direction
- `sh.Add(view, zone="B5")` places a view in a grid reference zone of the frame (a row's letter from the top, a
  column's number from the left, as the frame labels them; a span such as "B5:C6"): its middle, dimensions included,
  at the zone's middle, out of the projection, with or without the frame drawn; the other views keep their places
  beside the front view, centered as before or lined up with a front view placed in a zone; the scale is the largest
  at which every view fits (a placed view that fits at no scale, such as one wider than a field at the frame, is left
  out of that and drawn over the edge), and a placed view that runs over the drawing area, or overlaps another view, warns
  (`sh.Add(px.Drawing(part, px.Isometric), zone="A4")`)

### Changed

- A new sketch auto constrains by default: `px.config.auto_constraint` is True (was False), so `px.Sketch()` finds
  the relations of `px.config.auto_constraint_options` while it is drawn (coincident, tangent, concentric and
  point on curve by default), only where they hold to rounding, so nothing moves. `px.Sketch(auto_constraint=False)`
  or `px.config.auto_constraint = False` draws without them as before
- `sk.AutoConstrain` is no longer marked experimental
- A constraint of yours that auto constraints already found (the same kind on the same places) takes the auto one's
  place, with your references and id; before, yours was kept and reported redundant
- An auto constraint that your constraints make redundant goes quietly (three circles drawn at one point get
  Concentric, tying each centre to the origin then removes it); before, it stayed with a warning that it was
  redundant. Auto coincidences that join two points keep the warning
- `sk.SuggestConstraints`, `sk.AutoConstrain` and the free-motion plot give the dimensions a drafter gives, those with
  round values first (a length a multiple of 0.5 in the decade two below the sketch's largest extent, so 0.5 for a
  part 100 to 999 across and 0.0005 for one 0.1 to 0.999, the same in metres as in mm; an angle in whole degrees;
  then the rest in the same order): angles
  other than right angles first (between neighbouring lines that meet, a slanted line's own from `px.H`), then
  diameters and radii, then distances, the
  horizontal and vertical ones first (the overall extents, center to center, a center from the datum's edges,
  between parallel lines, the two sides of one connected outline before those of two, lengths; the largest first), then positions from the origin, the datum's first (a datum
  on the origin held there before all else); the datum
  is the origin where the geometry has a point or an edge on it, else the corner nearest the lower left, else the
  largest circle's center; a fillet's center is never dimensioned; before, line lengths, radii and angles came
  first, then every point's position (a rectangle: `sk.Constrain("left", "right", px.Distance, 4)`, not
  `sk.Constrain("bottom", px.Distance, 4)`)
- Where two relations found by auto constraints say the same, the one a drafter would give stays: joints, concentric,
  tangent, horizontal and vertical, perpendicular, parallel, the other coincidences, points on curves, midpoints,
  collinear lines, symmetry, then equal radii and lengths; before, coincidences and points on curves came before
  tangents
- Without planex2d-occ (in the browser, or the core alone) a sketch's offset of a spline or curve is one quintic
  spline through points of the exact offset, within `px.config.spline_tol` of it, in the sketch's wires, faces, plots
  and DXF; before, it was its arcs and lines, with a warning (`sk.Offset("pitch", -5, id="profile")` after
  `sk.Curve(f, (0, 360), id="pitch")`). With planex2d-occ it stays OCC's fitted B-spline

- Drawings show a pattern's step: a `LinearPattern`'s spacing (and spacing2) and a partial `CircularPattern`'s angle
  as one dimension between the first two instances with the number of steps and the total, `6× 12 (= 72)`,
  `4× 40° (= 160°)`; a pattern over the full circle keeps its step implied by the count; before, a pattern's own
  dimensions were left out of drawings
- A view on no standard plane (an isometric) that a sheet places itself goes into the free corner diagonal to the
  front view, between the side view and the top view (lower right in first-angle projection, upper right in
  third-angle), beside the one there is without the other; before, it went in a row beside the projection, which often
  cost the sheet a scale
- Dimension lines lie closer to the part: the first row 8 mm from it (was 10), the rows 7 mm apart (was 8); angle arcs
  start at 12 mm from their vertex (was 15). Sketch plots, whose lettering is drawn taller, keep their rows as far
  apart as their values need to stay as clear of each other as a drawing's

### Fixed

- A sheet places a second view on a standard plane (a section seen from the front) beside the other views; before, it
  lay on top of the first
- Auto constraints put a point within `tol` of an axis on it (`px.Coincident`); before, they could dimension it a
  distance of 0 from the axis (`sk.AutoConstrain(tol=1e-6)`)
- Drawings keep the radius values of concentric arcs apart: an arc's radius line turns up to 150 degrees from the
  arc's middle, staying on the arc, away from a concentric one's line and from what it would cross; before, two
  concentric arcs wrote their values on top of each other
- Drawings and drafted sketch plots keep their dimension values clear: each angle, radius, diameter, leader and
  inclined dimension takes the place where no value lies on another and no line or edge crosses a value (an angle's
  value beyond an arrow or its arc a row further out, a diameter's value further along its line, a radius or diameter
  on a leader where every place on its arc or in its circle is crossed); a value wider than the space between its
  extension lines goes beyond the arrow on its right or upper end; a center line has a gap where a value has to lie on
  it; a vertical dimension's value always reads from the right; before, values could lie on each other, across their
  extension lines or on edges (an angle on a hole's leader, two vertical values reading from opposite sides of their
  lines). Sheets draw several times faster
- Auto constraints that find many relations that repeat each other are fast: the repeated ones are found in one
  pass in their order instead of one analysis of the sketch each; a 48-line view with every relation on took
  minutes and takes well under a second (`sk.AutoConstrain(geometric={...})`, `auto_constraint=` with many
  relations on)
- A shaded pictorial of an open shell (`px.Drawing(shape, px.Isometric)` of faces that bound no solid) shades the
  faces seen from inside, lit as their outside; before, a face's inside seen through an opening stayed white, so the
  shell looked like a hole there. Solids draw as before
- A piece of a spline between two of its points that lie very close together (1e-6 apart on a spline 2000 long, as a
  view's hidden lines can cut it) keeps its curve; before, `edge.bspline` or `sk.Add` of such a piece crashed Python
- Auto constraints leave out a relation the solver cannot take, a tangent at the end of a spline of more than about 60
  points; the spline's end is still joined to what starts there. Before, `sk.AutoConstrain` and `auto_constraint=`
  raised "a constraint on more than about 60 points"
- Auto constraints relate no B-spline to its own legs and no two pieces of one spline to each other; before,
  `sk.BSpline(...)` with auto constraints on raised "contradicts the constraints there are"
- A Tangent at a cusp (a line turning back along the curve it meets, as a closing line at a parabola's vertex) keeps
  the cusp, from `sk.Constrain(..., px.Tangent)` and from auto constraints; before, the solve turned the line over to
  the other side of the joint
- Auto constraints no longer repeat an offset's own ties (a band's end cap centred on its source's end); before, the
  tie was reported redundant
- Hidden edges that fall on one line or one circle in a view of a solid (a pocket's rim and ceiling seen from above,
  a coil's front and back) are one dashed line, and a hidden stretch under a visible edge is left out; before, each
  edge was dashed on its own and together they read as a thin solid line
- `sk.ToSVG(show_constraints=True)` and the plots draw the constraints on a circle that `Trim` split into pieces (its
  Concentric at its centre, a point on it at the point); before, they raised "_Location('ring'): 'ring' is no point"
- A Tangent between two elements that meet at both ends (an airfoil's two surfaces: smooth at the leading edge, a
  sharp corner at the trailing edge) holds where they meet smoothly; before, it was taken at whichever shared point
  came first, and the sketch raised "contradicts the constraints there are" or came out over-defined

### Packaging

- planex2d-occ's build for Pyodide (Emscripten) needs only the target Python's headers, not its interpreter
- The development status on PyPI is now Beta (was Alpha)

## v0.3.1

### Fixed

- `px.FromCATPart` reads a sketch with a circle, an arc or a spline point made coincident with the sketch's origin:
  it lies on planex's `origin` and is held there by a coincidence; before, the file raised a `KeyError`
- `px.FromCATPart` keeps the sketch's coincidences when its dimensions change: a line or an arc that starts or ends
  on the sketch's origin, and two points made coincident in the .CATPart file (a line's end on a circle's center),
  stay together; before, they were drawn at the same place but came apart on `sk.Update`
- `px.FromCATPart` reads a spline made tangent to a curve where the .CATPart file gives it no tangent arrow with the
  tangent its points give it: the tangency fixes where the spline meets the curve, and the sketch reads as constrained
  as it was saved; before, the spline got a tangent of its own there and its end could slide along the curve
- `Trim` and `Split` leave no constraint redundant: where a cut ties a cut point to a cutter's end, the coincidence
  that put that point on the element cut (the user's or an earlier cut's) repeats the tie and is removed, and the
  sketch's degrees of freedom stay as they were; before, that coincidence stayed and was drawn as over-constrained
  (`sk.Trim(("bore", (0, 10)))` after `sk.Constrain("key.end", "bore", px.Coincident)`)
- `Mirrored` leaves no constraint redundant: a point on the mirror axis joins its copy, and the coincidence that put
  that point on the axis repeats the join and is removed; before, it stayed and was drawn as over-constrained
  (`sk.Mirrored(["base", "flank", "eye"], px.V)` after `sk.Constrain("eye.end", "V", px.Coincident)`)
- `Drawing.Center(id)` marks the center of a construction circle as asked, with lines across it or with `cross=True`
  a short cross; before, it drew nothing for one (`px.Drawing(hook).Center("throat").Center("back", cross=True)`)

### Changed

- The sketch plots tell a repeated constraint from a contradicting one: a constraint that repeats others (redundant,
  the sketch still solves) is drawn light pink, one that contradicts others and the elements of an over-constrained
  sketch red; before, both in one deep pink (`sk.Plot(show_constraints=True)`, `px.ToSVG(sk, show_constraints=True)`)

## v0.3.0

### Added

- `standard="ASME"` on `px.Sheet` and `px.Drawing`, and `px.config.drawing_standard` (`"DIN"` by default): the views
  in third-angle projection with its symbol, and a decimal point in the dimensions, tables, title block and DXF
  (a dimension style "ASME"); the dimension text along the line, the sheet sizes, the title block and millimeters
  stay as DIN's in this version (`px.Sheet(front, top, side, standard="ASME")`)
- `px.FixH` and `px.FixV` hold one coordinate as `px.Fix` holds both, as constraints and as drawing flags
  (`sk.Line(0, 5, px.FixH)`: a vertical line that keeps its h and may slide and stretch vertically)
- Selections propagate: every selection call and `sk.Wire(id)` take `propagate=px.Coincident`, `px.Tangent` or
  `px.Curvature`, which adds the edges that continue the chosen ones across their ends (meeting there, tangentially, or
  with equal curvature too) up to where two or more would; `px.Minimal`, the default, takes them alone
  (`face.edges(near=(2, 0), propagate=px.Tangent)`: a side and the fillets and sides tangent to it)
- `Measure(at=...)` on edges, wires, selections of edges and sketch elements or chains: the place at an arc length (a
  number) or nearest a point, on the exact curves: its point, tangent, normal, curvature (a left turn positive), arc
  length, distance from the point given and the edge it lies on (`wire.Measure(at=12.5)["point_hv"]`)
- `wire.Reverse()` and `wire.Reversed()`: the wire run the other way
- `px.FromCATPart(path, scale=px.Auto)`: the sketches of a .CATPart file (tested with V5R21 files) as planex
  sketches on their planes, with their constraints and dimensions, the part's parameters and formulas; its splines in
  style `'quintic'` with their tangents and curvature radii; what planex has no counterpart for is named in a
  warning: ellipses come as fixed curves, equidistant-point constraints, projected face outlines, constraints on a
  spline's tangent arrow and the part's 3D features are left out (`part = px.FromCATPart("bracket.CATPart");
  part["parameters"].Update(w=0.06)`)
- Spline style `'quintic'`: the quintic through the points with the least change of curvature, smooth to its fourth
  derivative at the points (`px.Spline(points, style="quintic")`); `px.Spline` takes
  `tensions=` ({index: tension}, scaling a given tangent's own length, every style) and `curvature_radii=` ({index:
  radius}, positive bending left of the tangent, `math.inf` straight; quintic only) at points with a tangent; a
  tangent is an arrow the quintic runs along; `sk.Spline` takes them too, a curvature radius a new dimension
  `px.CurvatureRadius` (`'CurvatureRadius.1'`, changed by `sk.Update`, `sk.Constrain("Spline.1.p1", px.CurvatureRadius,
  -30)` adds one, a mirror's copy bends the other way; not drawn in sketch plots and drawings yet); `px.Curvature`
  where a quintic meets another element gives the spline its curvature there when the constraints leave it free
- `sk.Animate(rows)`: a matplotlib animation of a constraint sketch through rows of its dimensions
  (`sk.Animate({"crank": np.linspace(0, 360, 73)})`), each frame solved; `steps=` frames in between with the rows'
  designs kept, `fps=`, `label=`; a row without a solution shows the last good geometry greyed; shown in Jupyter,
  `anim.save("x.gif")`
- `sk.AddToSpreadsheet(path, name=, values=)` appends the current solution as a row of a CSV or .xlsx file (every
  dimension, a header row first), and `sk.ReadSpreadsheet(path)` reads the rows back as driving dimensions for
  `sk.Update(row)` or `sk.Animate(rows)`; CSV with Python's csv module, .xlsx with openpyxl
- `px.measurements.ConvexHull()`, `EnclosingCircle()` and `EnclosingRectangle()`: the convex hull as a Face, exact
  with arcs; the smallest circle and the rectangle of least area around the edges, at any angle, with their center,
  radius or length, width and angle (`part.Measure(px.measurements.EnclosingRectangle())["length"]`)
- `sk.BSpline(poles, knots=None, degree=3, periodic=False)` in a `px.Sketch` and a `px.QuickSketch`: a spline by its
  control points, of its own kind `BSpline` (ids `'BSpline.1'`, `sk.elements["BSpline"]`), the poles point elements
  (`'s.p1'`) and the control polygon's legs construction lines (`'s.leg.0'` from the first pole), so constraints on them
  shape it and move only the poles they need (a leg held horizontal: the tangent at that end horizontal); `px.Tangent`
  joins it to the element before it, `periodic=True` closes it; copies get their own legs, and `Remove` takes the poles
  and legs along
- `silhouette=True` on `px.Project`, the Project of a face, shape or wire, and `sk.Project`: the outline of the shadow a
  solid casts on the plane instead of its edges, with the fold lines of curved faces where they bound it (a cylinder
  seen side-on: its two lines; a sphere: its circle) and the holes one sees through; `px.Shape(...)` of it is the
  region, and a sketch takes it as construction, the fold lines named `Projection.N.Fold.K`
  (`px.Shape(px.Project(shaft, plane=px.XZ, silhouette=True))`)
- Views of solids in drawings: `px.Drawing(part, px.Front)` draws an OCC solid seen along a plane (`px.Front`,
  `px.Top`, `px.Left`, `px.Right`, `px.Rear`, `px.Bottom` or any `px.Plane`): its visible edges and the fold lines of
  curved faces wide, hidden edges narrow and dashed (`hidden=False` leaves them out), smooth edges where faces meet
  tangentially narrow and short of the outline; `px.Drawing(part, px.Isometric)` is a shaded pictorial. Each view
  names itself ("Front view", "Top view", ..., "Isometric view"; `view_name=` replaces the name, `""`
  removes it), takes a sketch's dimensions with `dw.Add(sk)` and its place on a `px.Sheet` in first-angle projection
  like any drawing; exact edges in DXF. The lines come from OpenCASCADE's exact hidden-line algorithm; the fold lines it
  traces only approximately are refined onto the exact surface (`silhouette=True` takes the same), and the visibility
  of every line is checked by rays
- Sections: `px.Drawing(part, plane, section=True, view_name="Section view B-B")` cuts the solid at the plane, hatches
  the cut faces and leaves the hidden edges out; `dw.Section(section)` marks the cut on the view it is taken from (the
  cutting line, wide at its ends, and an arrow with the section's letter at each end)
- `sk.Extend`: a line along its line or an arc along its circle, to where it first meets a target
  (`sk.Extend("Line.3", "Arc.2")`, the end nearer it moves) or by a length (`sk.Extend("Line.3.end", 5)`); in a
  `px.Sketch` a constraint that keeps the end where it is raises, and with auto_constraint the new end stays on the target
- `tol=` on `px.Curve` and `sk.Curve` for a Python function: how closely the fitted cubic passes the curve, relative to
  its size (default 1e-10 as before); a curve with fine detail that 4096 samples do not fit to 1e-10 takes a looser one
  without the warning (`px.Curve(f, (0, 1), tol=1e-6)`)
- `sk.dependencies`: each redundant constraint with the constraints it follows from
  (`{"Horizontal.1": ["Fix.1", "Fix.2"]}`); a small set that makes it redundant, not always the smallest
- An angle measured from `px.H` or `px.V` (`sk.Constrain(px.H, "arm", px.Angle, 30)`) is drafted in sketch plots,
  drawings and DXF: a thin auxiliary line along the axis from the line's start, and the angle's arc and value between
  it and the line, placed with `dw.Place` as an angle between two lines; before, it kept its value label

### Fixed

- Two sketches in one drawing with equal ids (two `Circle.1`, two `Distance.1`) keep them apart: each circle gets its
  center lines, and a shared id is named by its full id (`dw.Place("Sketch.2.Distance.1", 10)`) or a selected
  element (`dw.Center(sk("Circle.1"), off=True)`); a plain shared id raises naming both ways (before, only the last
  sketch's circle got its center lines and a plain id placed both dimensions)
- A shaded isometric (`px.Drawing(part, px.Isometric)`) shows the nearest face at every point: before, a
  farther face's long triangles could be painted over a nearer face, as small mis-shaded slivers on a gear's tooth
  flanks; drawings with one are also written about four times faster
- A drawing draws a slot's width (`slot.w`) across the slot, and the center mark of an arc dimensioned by its
  diameter; before, it left the width out and marked only arcs dimensioned by their radius
- Angles in drawings and `sk.Plot` stay near their vertex: an angle whose edges start at the vertex is drawn at most
  three dimension-line spacings out (24 mm on paper), and the angles at one vertex stack a spacing apart, the
  smaller inside; before, long edges or a long name drew the arc out to the shorter edge's end, far past the part
- `sk.Animate` gives every frame the grid of the view all frames share; before, each frame took its own sketch's
  step and the tick labels changed between frames and ran together
- Sketch plots draw splines, curves and offset curves within 2e-4 of the sketch's size, not 16 pieces between two of
  their points: a B-spline of one span no longer looks faceted
- `Drawing.Add` of a sketch on another plane (a face of the solid in a view, another sketch on a parallel plane) puts
  its dimensions and center lines in the view, turned with its axes and mirrored when the view sees it from behind;
  before, its dimensions raised an IndexError or a ValueError
- `MinThickness` finds a thin wall between its samples: every sample thinner than its neighbours (within 1.5 times the
  thinnest) is refined along its edge, not only the thinnest sample. On spline faces, sampled evenly along their length,
  a thin neck whose samples fell beside it was missed (docs' auxetic sheet: 0.953 mm instead of 0.805 mm at 4000
  samples; now found already at 1000)
- A pattern's new count, angle or spacing leaves its original where nothing holds it: the copies re-spread round it
  (before, the original moved so that the copies moved less); a constraint on a copy still moves the original as far
  as it needs
- After a dimension change a sketch's free geometry stays where it was drawn: the solver's last phase, which takes
  back what the steps moved along free directions, failed whenever the change was large and the first solution was kept
  (a slot whose width went from 6.6 to 9 turned by 1.4e-4 rad, its area off in the 7th digit; a line after a changed
  arc radius turned slightly)
- `Simplified` (and the cleanup of an export) keeps a periodic cell's identified sides matched: a run of edges shorter
  than `remove_edges_smaller` goes to one point, the mean of its vertices, whichever way the wire walks it, and to the
  end of a side's piece where it reaches one, so a short edge inside the cell no longer pulls a side's vertex along
  (before, each edge went to its midpoint in turn, so the two sides of a cell, walked in opposite directions, ended at
  different points and `px.OCCGeometry` refused the identification)
- `sk.Plot(show_parent=solid)` fills the solid's shadow: a curved face seen side-on (a cylinder on top of a housing)
  has its outline and its fill
- planex's OCC bindings compile with OpenCASCADE 8 (netgen's nightly builds use it)
- A piece of a live offset in a `px.Sketch` can be trimmed, split, removed, filleted or chamfered alone; what is left
  keeps following its source (its ties and points still refuse: they hold the offset together). This includes the offset
  of a spline, whose pieces stay on its exact offset curve (a closed spline's offset also across its seam); before, Trim
  and Split refused it and changing the offset's distance after removing it raised an IndexError
- `Relate` of a face and a face of the same outline with a hole has the hole in the first face's interior and the
  second's exterior; before, the matrix left it out and `Equals`, `Covers` and the other named relations followed it
  (a square "equalled" the same square with a hole)
- `px.measurements.EnclosingCircle` holds an outline with arcs or splines whole and `EnclosingRectangle` is the least
  rectangle around it; before, the circle could leave a spline's outline out by about 1e-5 of its size and the rectangle
  come out larger than the least
- A spline whose approximation has a piece with nearly equal end tangents is built (or, crossing itself, refused with
  the wire's message); before, a closed spline with tangents through points on one line raised "Arc: a value is not
  finite (-nan)"
- `sk.Update` changes a `px.CurvatureRadius` to the other sign or from straight (`math.inf`); before, it found no
  solution
- A coordinate as small as 5e-324 (the least subnormal number) no longer runs a wire's build or an offset out of
  memory (`std::bad_alloc`)

### Changed

- OCC bindings that do not fit leave planex importable: a planex2d-occ without a module for the installed netgen (a
  netgen newer than its last build) or built for another planex2d, and a planex built from source under another netgen
  than it was compiled against, make `import planex` warn once with the pip command that fits (for the build from
  source: `pip install --no-build-isolation --force-reinstall planex2d`), and the OCC calls raise with it; before,
  `import planex` raised an ImportError, and a build from source under a changed netgen failed or crashed
- `px.config.spline_style` is `'quintic'` by default: `px.Spline`, `sk.Spline` and `px.QuickSketch`'s splines without
  `style=` are quintics, so existing code draws a slightly different curve through the same points (degree 5 in
  DXF and STEP); `style="averaged"` gives the cubic of before, `px.config.spline_style = "averaged"` for the whole
  session
- `sk.Plot(show_parent=solid)` draws the solid as `px.Drawing`'s isometric view draws one, seen along the sketch's
  normal: grey shaded faces, wide visible edges, thin smooth edges, no hidden edges (before: every edge projected flat
  over a lightly filled shadow)
- A write call's path whose file name has no extension gets the format's own: `face.WriteStep("face")` writes
  face.step (`WriteStep` .step, `WriteBrep` .brep, `WriteDXF` .dxf, `WriteSVG` .svg, `WriteGeo` .geo, `WriteKiCad`
  .kicad_pcb, a drawing's or sheet's `WriteSVG`, `WritePDF`, `WriteDXF` .svg, .pdf, .dxf); before, the file had no
  extension. A path with any extension is written as given
- The redundancy warning names what the constraint follows from: `Horizontal.1 ("l", px.Horizontal) follows from Fix.1,
  Fix.2; remove one of them` (was `... is redundant (consistent) with ...`, which listed every other redundant
  constraint), also when a new constraint makes older ones redundant (`r.Perpendicular.1, r.Perpendicular.2,
  r.Perpendicular.3 follow from G; remove them to keep the sketch minimal`, was `G makes ... redundant`)
- `sk.Update` without a solution names what contradicts the new values: `Update(dc = 10): no solution, nothing changed;
  dc contradicts da, db`
- `px.BSpline(poles)` takes clamped uniform knots and degree 3 when none are given (each end degree + 1 times, the
  inner knots evenly between; a periodic curve one period evenly)
- `wire.Offset(d)` returns a Wire, as the sketch's `Offset` makes it, instead of the band as a Shape: an open wire's
  band boundary (both sides by default; `both_sides=False` the run on one side, d > 0 left, d < 0 right), a closed
  wire's loop outside (d > 0) or inside (d < 0), both loops with `both_sides=True`. `.Face()` or `px.Shape([...])`
  makes the region: `wire.Offset(0.5).Face()` for the band of before
- `MinThickness` and `MaxThickness` measure walls: a disc counts where the sides it touches face each other (its
  touching points more than 90 degrees apart). At a convex corner or bend the disc grows along the medial axis to the
  wall it leads to, so a rectangle's corners measure its wall and an outline drawn as lines measures the same as its
  curves, at any resolution; only a knife edge sharper than 90 degrees stays thin, with the warning. A NACA 2412's
  `MinThickness(ignore_corners=30)` is now about 4.0 on chord 100 (where its leading edge's sides first face each
  other), not 3.13

## v0.2.4

### Fixed

- `MinThickness` and `MaxThickness` on faces with spline edges: no wall of about 1e-12 in the middle of a smooth side,
  and fast (a NACA profile in about 0.1 s instead of 4 s); the result lies on the exact curve
- Plotly sketch plots show an element's id all along it, not only near its middle

### Changed

- `ignore_corners` decides by geometry which samples a sharp corner holds: a disc whose touching points all lie in the
  corner's wedge (within 2.2 r / tan(angle / 2) of it), so splines and lines give the same result and a plate barely
  longer than it is wide still has its wall. On a tapered edge, such as an airfoil's trailing edge, the whole taper is
  the corner's: `MinThickness(ignore_corners=30)` of a NACA profile is its leading edge

## v0.2.3

### Packaging

- Wheels for Pyodide 0.29 and 314 (Python 3.13 and 3.14, wasm32): planex runs in the browser,
  `micropip.install("planex2d")`; the core without the OCC bindings, on one thread

## v0.2.2

### Packaging

- Wheels for Windows (x86-64), Python 3.11 to 3.14; planex2d-occ follows with Windows wheels for the same netgen
  releases, so that `pip install "planex2d[occ]"` works there as on Linux and macOS
- On Windows planex needs the latest Microsoft Visual C++ Redistributable (x64); the wheels do not bring Microsoft's
  runtime, and `import planex` says so where it is missing
- planex compiles with MSVC: a source build on Windows needs Visual Studio 2022

### Fixed

- `WriteGeo` writes UTF-8 on every platform (on Windows it wrote the system's code page)

## v0.2.1

### Fixed

- `Sketch.Update` is fast again where it moves geometry without changing a drawn shape (a circle moved by its position
  dimensions, any rigid move): it took thousands of smallest steps, about 0.4 s per update, now under a millisecond

### Changed

- `CloseGaps` joins ends at their midpoint, whatever the order of the edges (it kept the end that came first)

### Packaging

- Windows wheels follow in a later release (not in v0.2.1, as v0.2.0 said)

## v0.2.0

### Packaging

- Wheels for Linux (x86_64, aarch64) and macOS (universal2, macOS 13.3 or newer), Python 3.11 to 3.14; Windows
  follows in v0.2.1
- An OCC-free core: `import planex` works without netgen; a source build without netgen builds the core alone
- The OpenCASCADE bindings in their own package, planex2d-occ: `pip install planex2d[occ]` installs it with netgen
  (Linux x86_64, macOS 13.3 or newer); it holds bindings for the last netgen releases (6.2.2605 on) and loads the ones
  for the installed netgen
- The core is built with pybind11 3.1 from PyPI; building from source needs a C++20 compiler (Xcode 16 on macOS)

### Added

- `px.Ellipse`: exact ellipses and elliptical arcs; DXF ellipses read exactly
- Parametric curves `px.Curve((h, v), (t0, t1))` and `sk.Curve`, from expression strings or a Python function
- `exp`, `log`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh` and `atanh` in curve formulas and expressions
- Curvature-continuous blends: `Fillet(at, r, px.Curvature)`, `sk.Connect`, the `px.Curvature` constraint
- Offset ends and corners: `ends=` (`px.Round`, `px.Flat`, `px.Square`) on `Wire.Offset` and a sketch's `Offset`,
  `corners=` (`px.Round`, `px.Sharp`, `px.Chamfer`) on every offset
- `auto_constraint=` takes a dict of relations; auto constraints also find chain tangents, concentric circles and ends
  on curves
- `px.Auto` for computed defaults and as a drawing flag
- `sk.Add`, `sk.SuggestConstraints`, `sk.AutoConstrain`, `sk.FreeMotions` and `sk.Diagnose`
- Drafting dimensions, `show_diagnostics=` and `show_free_motions=` in sketch plots
- `px.Parameters` shared by sketches: `sk.Use(p)`, `p.Update(...)`
- Dimensioned drawings: `px.Drawing` and `px.Sheet`, written as SVG, PDF and DXF
- DE-9IM relations: `Relate` and its predicates (`Intersects`, `Touches`, `Crosses`, `Overlaps`, `Covers`, ...)
- The symmetric difference: `a ^ b`, `px.SymmetricDifference`
- `Wire.ToNumpy` and `px.FromNumpy`
- The front plane `px.XZ`; `px.Plane` from a plane and an offset or a point, two lines, three points, a line and a
  point, a point and a normal
- Planar STEP and BREP without OpenCASCADE: `px.FromStep`, `px.FromBrep`, `WriteStep`, `WriteBrep`
- `px.WriteSVG` and `px.FromSVG`; `WriteDXF` fills faces and takes lists
- Units for files: the writers take `unit=` (the file's unit) and `scale=`; `FromStep`, `FromDXF` and `FromSVG` return
  meters by default and take `unit=` and `scale=`
- Pad and Pocket: `offset=` with `until=`; `until=` takes a face selection
- A sketch's `Trim` cuts a whole chain or wire in one call
- `Intersect3d` takes a list of OCC shapes

### Changed

- `FromStep` returns meters (before: millimeter numbers); `WriteStep` names the file's unit meters by default (before:
  the numbers as millimeters)
- `FitArcs`, `FitSplines` and the `fit_arcs=` / `fit_splines=` options: `max_edge_length=None` takes the edges shorter
  than 1/20 of the length of their loop or open wire (before: shorter than 1e-4); a number stays an absolute length
- `px.FromNACA` builds the airfoil from parametric curves, one per side, split where the camber line's formula changes;
  `trailing_edge=` takes `px.Sharp` or `px.Flat`; `samples=` is gone
- Pad and Pocket: `until=` ends at the plane of the face given or found, wherever the profile lies; `px.first` and
  `px.last` pass side walls
- Splines are measured, integrated and cut on their exact curve; a closed spline is one edge; cutting splines is faster
- An offset of a spline is one spline per side (a derived curve)
- The solver keeps the drawn shape: a moved point drags its lines and arcs along
- `px.Angle` of two lines is the angle between the lines, not their directions
- A relation a drawing call implies is left out quietly when it follows from the others (`sk.Constrain` still warns
  about a redundant constraint)
- `near=` selects the element nearest to the point itself, not by its center (a circle by its center:
  `kind="circle", near=center`)
- The type stub gives one signature per input form, so type checkers see the precise return types
- Plot arcs are drawn to a tolerance of the object's size; warnings name the caller's line; messages use American
  spelling

### Fixed

- `MaxThickness` finds the largest disc inside, also where it touches only reflex corners
- A curve that crosses itself is cut at every crossing in a sketch's `Shape()` and `Wires()`
- An offset keeps its distance where a curve's parametrization comes to a stop (`FromNACA`'s trailing edge)
- An angle dimension's arc stays near its legs on small drawings
- `px.Fix` and rigid groups take any number of points
- `FromKiCad` fills the zones of converted boards; its docstring and messages name every board format KiCad reads
  (Allegro, EasyEDA, gEDA, ...)

### Removed and renamed

- `sk.Edge(element)` is `sk.Wire(element)`; `congruent=` is `coincident=`
- The ends of the two-point forms are named `start` and `end` in signatures and help (were `from_` and `to`)
- `sk.Circle(h, v, r)` is `sk.Circle((h, v), r)`
- The spline styles "px" and "occ" are "averaged" and "clamped"
- `Plane.Offset` is gone: use `px.Plane(plane, d)`
- `h`, `v` and `t` are reserved and no longer valid ids
