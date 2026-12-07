// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/presplit.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <typeinfo>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_History.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Surface.hxx>
#include <Precision.hxx>
#include <ShapeAnalysis_Curve.hxx>
#include <ShapeFix_Edge.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>

#ifdef PLANEX_THREADS
#include <taskflow/algorithm/for_each.hpp>
#include <taskflow/taskflow.hpp>
#endif

#include "planex/boolean/snap.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/config.hpp"
#include "planex/core/grid.hpp"
#include "planex/core/parallel.hpp"
#include "planex/curves/edge.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/fixededges.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/onanalytic.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/project.hpp"
#include "planex/integrations/netgenocc/shapecheck.hpp"
#include "planex/integrations/netgenocc/shapeexport.hpp"
#include "planex/integrations/netgenocc/stack.hpp"
#include "planex/shape/shape.hpp"
#include "planex/shape/shapeops.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    namespace {

        // the warnings of one task held while it runs
        struct HeldWarnings {
            explicit HeldWarnings(std::vector<std::string> &texts) { heldWarnings = &texts; }
            ~HeldWarnings() { heldWarnings = nullptr; }
        };

        // f(k) for each k < n on planex's threads where it runs on them and is not on one of them already, else in order; the
        // tasks' warnings passed on afterwards, in the order of k
        template <class F>
        void ForEachIndex(size_t n, F f) {
#ifdef PLANEX_THREADS
            if (n >= 2 && Executor().num_workers() >= 2 && Executor().this_worker_id() < 0) {
                std::vector<std::vector<std::string>> held(n);
                tf::Taskflow flow;
                flow.for_each_index(size_t{0}, n, size_t{1}, [&](size_t k) {
                    const HeldWarnings hold(held[k]);
                    f(k);
                });
                Executor().run(flow).get();
                for (const std::vector<std::string> &texts : held)
                    for (const std::string &text : texts)
                        Warning() << text;
                return;
            }
#endif
            for (size_t k = 0; k < n; ++k)
                f(k);
        }

        // either side; a tilt of the normal by an angle a moves a point at distance S by about a * S
        bool IsOnPlane(const TopoDS_Face &face, const gp_Pln &own, const gp_Pln &plane, double size, double tol) {
            if (own.Axis().Direction().XYZ().Crossed(plane.Axis().Direction().XYZ()).Modulus() * size > tol)
                return false;
            for (TopExp_Explorer v(face, TopAbs_VERTEX); v.More(); v.Next())
                if (plane.Distance(BRep_Tool::Pnt(TopoDS::Vertex(v.Current()))) > tol)
                    return false;
            return true;
        }

        // either side; maps: where each face's (u, v) lie in the first's, none for a free-form face lying on the first's analytic
        // surface
        struct OnSurface {
            TopoDS_Face first;
            std::optional<gp_Pln> plane;
            FacesOfParts faces;
            std::vector<std::optional<UVMap>> maps;

            bool HasSeveralParts() const {
                for (const auto &f : faces)
                    if (f.first != faces.front().first)
                        return true;
                return false;
            }
            // a face whose edges the step replaced is a new face
            void Follow(const std::vector<Handle(BRepTools_History)> &histories) {
                for (auto &[part, face] : faces)
                    if (const TopTools_ListOfShape &m = histories[part]->Modified(face); !m.IsEmpty())
                        face = TopoDS::Face(m.First().Oriented(face.Orientation()));
                first = faces.front().second;
            }
        };

        // a free-form face that shares its surface with no other part's face goes onto the plane, cylinder, cone, sphere or torus of
        // another part's face whose box meets its own, where it lies on it as a whole (its edges' curves are projected there);
        // firstOf: each surface's first face's adaptor, none on a plane
        void JoinAnalyticSurfaces(std::vector<OnSurface> &surfaces, const std::vector<Handle(BRepAdaptor_Surface)> &firstOf, double tol) {
            if (!config::state->occ_recognize_analytic_faces)
                return;
            const auto BoxOf = [&](const TopoDS_Face &f) {
                Bnd_Box box;
                BRepBndLib::Add(f, box);
                box.Enlarge(tol);
                return box;
            };
            const auto IsAnalyticSurface = [&](size_t n) { return surfaces[n].plane || IsAnalytic(*firstOf[n]); };
            for (size_t m = 0; m < surfaces.size(); ++m) {
                if (surfaces[m].HasSeveralParts() || IsAnalyticSurface(m))
                    continue;
                for (const auto &[part, face] : surfaces[m].faces) {
                    const Bnd_Box box = BoxOf(face);
                    for (size_t n = 0; n < surfaces.size(); ++n)
                        if (n != m && IsAnalyticSurface(n) &&
                            std::ranges::any_of(surfaces[n].faces, [&](const auto &g) { return g.first != part && !box.IsOut(BoxOf(g.second)); }) &&
                            IsOnSurfaceOf(face, surfaces[n].first, tol)) {
                            surfaces[n].faces.emplace_back(part, face);
                            surfaces[n].maps.push_back(std::nullopt);
                            break;
                        }
                }
            }
        }

        // each face's plane and surface read once, and each surface's first one: OCC's adaptor is costly to make (a board's
        // 392 drill walls, each compared with each, took 0.45 s)
        std::vector<OnSurface> SurfacesOf(const std::vector<TopoDS_Shape> &parts, double size, double tol) {
            std::vector<OnSurface> surfaces;
            std::vector<Handle(BRepAdaptor_Surface)> firstOf;
            for (size_t i = 0; i < parts.size(); ++i) {
                TopTools_IndexedMapOfShape faces;
                TopExp::MapShapes(parts[i], TopAbs_FACE, faces);
                for (int k = 1; k <= faces.Extent(); ++k) {
                    const TopoDS_Face &f = TopoDS::Face(faces(k));
                    const std::optional<gp_Pln> own = FlatPlaneOf(f);
                    if (!own && !PreSplitCurvedSurfaces())
                        continue;
                    const Handle(BRepAdaptor_Surface) s = own ? nullptr : new BRepAdaptor_Surface(f, false);
                    const auto MapOnto = [&](size_t n) -> std::optional<UVMap> {
                        if (surfaces[n].plane)
                            return own && IsOnPlane(f, *own, *surfaces[n].plane, size, tol) ? std::optional{UVMap{}} : std::nullopt;
                        return own ? std::nullopt : SurfaceMap(*s, *firstOf[n], size, tol);
                    };
                    size_t on = 0;
                    std::optional<UVMap> map;
                    while (on < surfaces.size() && !(map = MapOnto(on)))
                        ++on;
                    if (on == surfaces.size()) {
                        surfaces.push_back({f, own, {}, {}});
                        firstOf.push_back(s);
                        map = UVMap{};
                    }
                    surfaces[on].faces.emplace_back(i, f);
                    surfaces[on].maps.push_back(*map);
                }
            }
            JoinAnalyticSurfaces(surfaces, firstOf, tol);
            std::erase_if(surfaces, [](const OnSurface &o) { return !o.HasSeveralParts(); });
            return surfaces;
        }

        // the plane's point nearest the world origin: the plane's 2D coordinates keep the size of the 3D ones, so that planex's
        // tolerance, relative to the coordinates, covers the error the points bring from 3D (a part placed at x = 64 brings
        // 1e-14, ten times what coordinates about 1 allow, and two arcs of one circle came out apart)
        gp_XYZ OriginOf(const gp_Pln &plane) {
            const gp_XYZ n = plane.Axis().Direction().XYZ();
            return n * n.Dot(plane.Location().XYZ());
        }

        bool IsPinched(const Face &piece) {
            std::vector<Vertex> corners;
            for (const Wire &loop : piece.Loops())
                for (const Edge &e : loop)
                    corners.push_back(StartOf(e));
            std::ranges::sort(corners, [](const Vertex &a, const Vertex &b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
            return std::adjacent_find(corners.begin(), corners.end()) != corners.end();
        }

        // the glued edges cut at the fixed corners inside them, so that each part's corner comes back: coincident circles
        // become one in the glue, keeping one part's start (a circle's start is no corner of its own, so a circle is cut at
        // every fixed corner on it, its start among them, once another lies on it)
        void CutAtCorners(Wire &w, std::vector<Vertex> corners, double tol) {
            std::ranges::sort(corners, [](const Vertex &a, const Vertex &b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
            corners.erase(std::unique(corners.begin(), corners.end()), corners.end());
            Grid grid = Grid::Of(corners, tol);
            std::vector<uint32_t> nearby;
            std::vector<std::vector<Vertex>> at(w.Size());
            for (size_t i = 0; i < w.Size(); ++i) {
                nearby.clear();
                grid.InBox(BoxOf(w[i]).Grown(tol), nearby);
                std::visit([&](const auto &e) {
                    using E = std::decay_t<decltype(e)>;
                    if constexpr (IsCircle<E>) {
                        bool isApart = false;
                        for (uint32_t k : nearby)
                            if (e.OnCarrier(corners[k], tol)) {
                                at[i].push_back(corners[k]);
                                isApart = isApart || !corners[k].IsClose(e.Start(), tol);
                            }
                        if (!isApart)
                            at[i].clear();
                    } else if constexpr (!std::is_same_v<E, Spline>) {
                        for (uint32_t k : nearby)
                            if (e.Locate(corners[k], tol) == Location::Inside)
                                at[i].push_back(corners[k]);
                    }
                }, w[i]);
            }
            w.SplitAt(at, tol);
        }

        bool IsInPlane(const TopoDS_Edge &e, const gp_Pln &plane, double q) {
            TopoDS_Vertex a, b;
            TopExp::Vertices(e, a, b);
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            return !c.IsNull() && plane.Distance(BRep_Tool::Pnt(a)) <= q && plane.Distance(BRep_Tool::Pnt(b)) <= q &&
                   plane.Distance(c->Value(0.5 * (f + l))) <= q;
        }

        // a piece rebuilt with the parts' own edges is a new face: netgen's properties go with it (its id comes from the face it
        // replaces, through the history)
        void CarryProperties(const TopoDS_Shape &from, const TopoDS_Shape &to) {
            if (netgen::OCCGeometry::HaveProperties(from))
                netgen::OCCGeometry::GetProperties(to).Merge(netgen::OCCGeometry::GetProperties(from));
        }

        // the plane's faces read into planex 2D with each edge tagged: an edge a face off the plane holds too, or with a corner
        // an edge off the plane holds, is fixed. A part with no fixed edge in the plane gets occ_fuse_pre_split_cleanup; loose
        // corners close their gaps onto fixed corners or onto another part's. Glued and exported once, the pieces take the
        // fixed edges and corners (FixedEdges). None where the reader refuses a face or a fixed edge does not come back
        class PlaneSplit {
            private:
                const std::vector<TopoDS_Shape> &parts;
                gp_Pln plane;
                double q;
                AxisSystem axes;
                FixedEdges book;
                std::vector<Wire> regions;

                // a face off the plane holds e, or an edge off the plane holds one of its corners
                bool IsFixed(const TopoDS_Edge &e, const TopTools_IndexedDataMapOfShapeListOfShape &facesOf, const TopTools_MapOfShape &onPlane,
                             const TopTools_IndexedDataMapOfShapeListOfShape &edgesOf) const {
                    for (const TopoDS_Shape &f : facesOf.FindFromKey(e))
                        if (!onPlane.Contains(f))
                            return true;
                    for (TopoDS_Iterator v(e); v.More(); v.Next())
                        for (const TopoDS_Shape &x : edgesOf.FindFromKey(v.Value()))
                            if (!IsInPlane(TopoDS::Edge(x), plane, q))
                                return true;
                    return false;
                }

                // a face read into planex 2D: its outline, the OCC edges it came from, which of them are fixed; refused: why the
                // reader refused it
                struct FaceRead {
                    Wire outline;
                    std::vector<TopoDS_Edge> sources;
                    std::vector<bool> isFixed;
                    std::string refused;
                };

                // the regions in the order of the faces; the faces read side by side (reading only: the parts and their
                // properties stay as they are), tagged in order, cleaned side by side
                bool Read(const OnSurface &on) {
                    std::vector<TopTools_MapOfShape> onPlane(parts.size());
                    for (const auto &[part, face] : on.faces)
                        onPlane[part].Add(face);
                    std::vector<TopTools_IndexedDataMapOfShapeListOfShape> facesOf(parts.size()), edgesOf(parts.size());
                    for (size_t i = 0; i < parts.size(); ++i)
                        if (!onPlane[i].IsEmpty()) {
                            TopExp::MapShapesAndUniqueAncestors(parts[i], TopAbs_EDGE, TopAbs_FACE, facesOf[i]);
                            TopExp::MapShapesAndUniqueAncestors(parts[i], TopAbs_VERTEX, TopAbs_EDGE, edgesOf[i]);
                        }
                    std::vector<FaceRead> read(on.faces.size(), FaceRead{Wire(axes), {}, {}, {}});
                    ForEachIndex(on.faces.size(), [&](size_t k) {
                        const auto &[i, face] = on.faces[k];
                        try {
                            read[k].outline = ProjectedFaceEdges(face, axes, &read[k].sources);
                        } catch (const std::exception &x) {
                            read[k].refused = x.what();
                            return;
                        }
                        for (const TopoDS_Edge &e : read[k].sources)
                            read[k].isFixed.push_back(IsFixed(e, facesOf[i], onPlane[i], edgesOf[i]));
                    });
                    for (size_t k = 0; k < read.size(); ++k) {
                        if (!read[k].refused.empty()) {
                            PreSplitCounted().why = "the reader refused a face: " + read[k].refused;
                            return false;
                        }
                        book.Tag(on.faces[k].first, read[k].outline, read[k].sources, read[k].isFixed);
                    }
                    regions.assign(read.size(), Wire(axes));
                    ForEachIndex(read.size(), [&](size_t k) { regions[k] = InitialClean(read[k].outline); });
                    return true;
                }

                // a part with no fixed edge in the plane is a sheet
                void CleanSheets(const OnSurface &on) {
                    std::vector<bool> holdsFixed(parts.size(), false);
                    for (const FixedEdges::Fixed &f : book.fixed)
                        holdsFixed[f.part] = true;
                    for (size_t k = 0; k < on.faces.size(); ++k)
                        if (!holdsFixed[on.faces[k].first]) {
                            Shape s(regions[k], nullptr);
                            s.Simplify(ArcFit{}, SplineFit{}, config::state->occ_fuse_pre_split_cleanup);
                            regions[k] = s.Edges();
                        }
                }

                std::optional<Shape> GluedOutlines(const OnSurface &on) {
                    if (!Read(on))
                        return std::nullopt;
                    CleanSheets(on);
                    std::vector<size_t> partOf;
                    for (const auto &f : on.faces)
                        partOf.push_back(f.first);
                    if (!book.CloseGaps(regions, partOf, config::state->occ_fuse_pre_split_cleanup.close_gaps_smaller, true)) {
                        PreSplitCounted().why = "two parts' corners apart within OCC's tolerance";
                        return std::nullopt;
                    }
                    // where faces overlap, planex's glue keeps the first one's properties: the later part's first, as px3 carries
                    // a later part's properties over an earlier one's
                    ShapeList flats;
                    for (size_t k = on.faces.size(); k-- > 0;)
                        flats.emplace_back(regions[k], PropertiesOf(on.faces[k].second));
                    Shape glued = Glue(flats);
                    std::vector<Vertex> corners;
                    for (const FixedEdges::Fixed &f : book.fixed) {
                        corners.push_back(f.start);
                        corners.push_back(f.end);
                    }
                    CutAtCorners(glued.Edges(), std::move(corners), glued.Edges().Tol());
                    // a piece thinner than OCC's precision (two parts' curves near tangent crossing twice: a loft's sections are
                    // circles only within its approximation) is one OCC cannot hold apart: the plane is left to OCC, as corners
                    // apart within its reach are
                    for (const Face &piece : glued.Faces()) {
                        if (2.0 * std::abs(piece.Edges().Area()) <= Precision::Confusion() * piece.Edges().Length()) {
                            PreSplitCounted().why = "a piece thinner than OCC's precision";
                            return std::nullopt;
                        }
                        // a piece pinched at a corner (a part's curve touching another's from inside: two lofts' caps): OCC's
                        // Boolean then misses where the parts' sides touch (a union gave one part only), on its own it does not
                        if (IsPinched(piece)) {
                            PreSplitCounted().why = "a piece pinched where two parts' curves touch";
                            return std::nullopt;
                        }
                    }
                    return glued;
                }

                std::optional<std::vector<TopoDS_Face>> Exported(const Shape &glued) {
                    std::vector<TopoDS_Face> caps;
                    std::vector<MadeEdge> edgeOf;
                    // no fit and no cleanup: the export's edges are the glued shape's, one for one
                    for (const TopoDS_Shape &part : ToOCCParts(glued, ArcFit{}, SplineFit{},
                                                               Cleanup{.remove_edges_smaller = 0.0, .close_gaps_smaller = 0.0, .remove_free_edges = false,
                                                                       .merge_collinear_closer = 0.0},
                                                               false, &edgeOf))
                        for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next())
                            caps.push_back(TopoDS::Face(f.Current()));
                    if (edgeOf.size() != glued.Edges().Size()) {
                        PreSplitCounted().why = "the export's edges are not the pieces'";
                        return std::nullopt;
                    }
                    for (const TopoDS_Face &cap : caps)
                        ClearIdsOf(cap);
                    for (const Edge &e : glued.Edges())
                        book.endsOf.emplace_back(StartOf(e), EndOf(e));
                    for (const MadeEdge &m : edgeOf) {
                        book.edgeOf.emplace_back(m.edge, m.against);
                        if (!m.secondHalf.IsNull())
                            book.secondHalf.Bind(m.edge, m.secondHalf);
                    }
                    return caps;
                }

                // the pieces first, then the faces to rebuild
                std::vector<TopoDS_Shape> Rebuilt(const std::vector<TopoDS_Face> &caps) {
                    BRep_Builder builder;
                    TopoDS_Compound all;
                    builder.MakeCompound(all);
                    for (const TopoDS_Face &cap : caps)
                        builder.Add(all, cap);
                    for (const PreSplitSwap &s : book.toRebuild)
                        builder.Add(all, s.to);
                    std::vector<TopoDS_Shape> rebuilt;
                    for (TopoDS_Iterator it(book.toOwn->Apply(all)); it.More(); it.Next())
                        rebuilt.push_back(it.Value());
                    for (size_t c = 0; c < caps.size(); ++c)
                        CarryProperties(caps[c], rebuilt[c]);
                    return rebuilt;
                }

                std::optional<std::vector<TopoDS_Compound>> PiecesInFaces(const OnSurface &on, const Shape &glued, const std::vector<TopoDS_Face> &caps,
                                                                          const std::vector<TopoDS_Shape> &rebuilt) {
                    BRep_Builder builder;
                    std::vector<TopoDS_Compound> inside(on.faces.size());
                    for (TopoDS_Compound &c : inside)
                        builder.MakeCompound(c);
                    // the export makes the glued shape's faces in their order (FaceIndices), one OCC face each
                    const auto faceIndices = glued.FaceIndices();
                    if (faceIndices.size() != caps.size()) {
                        PreSplitCounted().why = "the export's faces are not the pieces'";
                        return std::nullopt;
                    }
                    // the export makes every piece on one plane the same way up: a part's face takes them as it faces
                    const gp_Dir out = caps.empty() ? gp_Dir() : OutwardNormalOf(BRepAdaptor_Surface(caps.front(), false).Plane(), caps.front());
                    std::vector<bool> isAlong;
                    // a free-form face lying on the plane: its own surface's normal
                    for (const auto &[part, face] : on.faces) {
                        const TopoDS_Face forward = TopoDS::Face(face.Oriented(TopAbs_FORWARD));
                        const std::optional<gp_Pln> own = FlatPlaneOf(forward);
                        isAlong.push_back(out.XYZ().Dot(own ? own->Axis().Direction().XYZ() : NormalAtMiddle(forward).XYZ()) > 0.0);
                    }
                    for (size_t c = 0; c < caps.size(); ++c) {
                        const std::optional<Vertex> inner = glued.FaceOf(faceIndices[c].first, faceIndices[c].second).Edges().InteriorPoint();
                        if (!inner) {
                            PreSplitCounted().why = "a piece without an inner point";
                            return std::nullopt;
                        }
                        const Vertex at = *inner;
                        bool takenBySolid = false;
                        for (size_t k = 0; k < on.faces.size(); ++k)
                            if (regions[k].Contains(at)) {
                                const bool solid = parts[on.faces[k].first].ShapeType() == TopAbs_SOLID;
                                const TopoDS_Shape piece = solid && takenBySolid ? PieceCopyOf(TopoDS::Face(rebuilt[c])) : rebuilt[c];
                                takenBySolid = takenBySolid || solid;
                                builder.Add(inside[k], isAlong[k] ? piece : piece.Reversed());
                            }
                    }
                    return inside;
                }

            public:
                PlaneSplit(const std::vector<TopoDS_Shape> &parts, const gp_Pln &plane, double q)
                    : parts(parts), plane(plane), q(q),
                      axes(AxesAlong(Vector3Of(OriginOf(plane)), Vector3Of(plane.Axis().Direction().XYZ()))),
                      book(parts, " in the plane of normal " + PointText(gp_Pnt(plane.Axis().Direction().XYZ()))) {}

                std::optional<std::vector<PreSplitSwap>> Swaps(const OnSurface &on, size_t &pieces) {
                    const std::optional<Shape> glued = GluedOutlines(on);
                    if (!glued)
                        return std::nullopt;
                    const std::optional<std::vector<TopoDS_Face>> caps = Exported(*glued);
                    if (!caps)
                        return std::nullopt;
                    book.Sources(glued->Edges(), regions);
                    if (!book.TakeFixed())
                        return std::nullopt;
                    book.KeepCurvesOfCutEdges();
                    const std::vector<TopoDS_Shape> rebuilt = Rebuilt(*caps);
                    std::vector<PreSplitSwap> swaps = std::move(book.swaps);
                    for (size_t k = 0; k < book.toRebuild.size(); ++k)
                        swaps.push_back({book.toRebuild[k].part, book.toRebuild[k].from, rebuilt[caps->size() + k]});
                    const std::optional<std::vector<TopoDS_Compound>> inside = PiecesInFaces(on, *glued, *caps, rebuilt);
                    if (!inside)
                        return std::nullopt;
                    for (size_t k = 0; k < on.faces.size(); ++k)
                        swaps.push_back({on.faces[k].first, on.faces[k].second.Oriented(TopAbs_FORWARD), (*inside)[k]});
                    pieces += caps->size();
                    return swaps;
                }
        };

        // where the face's curve of e starts (or ends) as the face runs e
        gp_Pnt2d EndOf2d(const TopoDS_Edge &e, const TopoDS_Face &face, bool end) {
            double first, last;
            const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, face, first, last);
            return c->Value((e.Orientation() == TopAbs_REVERSED) != end ? last : first);
        }

        // the wire walked from a curve placed already, corner to corner: at a corner the placed curve that starts where the walk
        // stands comes first, else an added one, moved by the whole periods pu, pv that put its start there (a corner on a seam
        // has two places in (u, v), and only the walk tells which)
        void AlignWireCurves(const TopoDS_Face &face, const TopoDS_Shape &wire, const std::vector<TopoDS_Edge> &added, double pu, double pv) {
            const double meets = 1e-6 * std::max(pu, pv);
            const auto Turns = [](double d, double turn) { return turn > 0.0 ? turn * std::round(d / turn) : 0.0; };
            std::vector<TopoDS_Edge> edges;
            std::vector<bool> isAdded;
            for (TopoDS_Iterator e(wire); e.More(); e.Next()) {
                edges.push_back(TopoDS::Edge(e.Value()));
                isAdded.push_back(std::any_of(added.begin(), added.end(), [&](const TopoDS_Edge &a) { return a.IsSame(e.Value()); }));
            }
            std::vector<bool> used(edges.size());
            size_t at = (size_t)(std::find(isAdded.begin(), isAdded.end(), false) - isAdded.begin());
            if (at == edges.size())
                at = 0;
            used[at] = true;
            gp_Pnt2d p = EndOf2d(edges[at], face, true);
            TopoDS_Vertex corner = TopExp::LastVertex(edges[at], true);
            for (size_t n = 1; n < edges.size(); ++n) {
                std::optional<size_t> placed, moved;
                for (size_t k = 0; k < edges.size(); ++k) {
                    if (used[k] || !TopExp::FirstVertex(edges[k], true).IsSame(corner))
                        continue;
                    if (!isAdded[k] && !placed && EndOf2d(edges[k], face, false).Distance(p) <= meets)
                        placed = k;
                    else if (isAdded[k] && !moved)
                        moved = k;
                }
                const std::optional<size_t> next = placed ? placed : moved;
                if (!next)
                    break;
                const TopoDS_Edge &e = edges[*next];
                if (!placed) {
                    const gp_Pnt2d s = EndOf2d(e, face, false);
                    const gp_Vec2d d(Turns(p.X() - s.X(), pu), Turns(p.Y() - s.Y(), pv));
                    if (d.SquareMagnitude() > 0.0) {
                        double first, last;
                        const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, face, first, last);
                        BRep_Builder().UpdateEdge(e, Handle(Geom2d_Curve)::DownCast(c->Translated(d)), face, BRep_Tool::Tolerance(e));
                    }
                }
                used[*next] = true;
                p = EndOf2d(e, face, true);
                corner = TopExp::LastVertex(e, true);
            }
        }

        // OCC's projection onto a periodic or closed surface may put an added curve whole periods off the face's others (its
        // wire then NotClosed in (u, v))
        void AlignAddedCurves(const TopoDS_Face &face, const std::vector<TopoDS_Edge> &added) {
            const Handle(Geom_Surface) surface = UntrimmedSurface(BRep_Tool::Surface(face));
            double u1, u2, v1, v2;
            surface->Bounds(u1, u2, v1, v2);
            const double pu = surface->IsUPeriodic() ? surface->UPeriod() : surface->IsUClosed() ? u2 - u1 : 0.0;
            const double pv = surface->IsVPeriodic() ? surface->VPeriod() : surface->IsVClosed() ? v2 - v1 : 0.0;
            if (added.empty() || (pu == 0.0 && pv == 0.0))
                return;
            for (TopExp_Explorer w(face, TopAbs_WIRE); w.More(); w.Next())
                AlignWireCurves(face, w.Current(), added, pu, pv);
        }

        // the interface's edges know their curves on the flat pieces only: a curved face that takes them needs them on its
        // surface too, added to the same edges so they stay shared
        TopoDS_Shape WithCurvesOnFaces(const TopoDS_Shape &part) {
            ShapeFix_Edge fix;
            for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next()) {
                const TopoDS_Face &face = TopoDS::Face(f.Current());
                std::vector<TopoDS_Edge> added;
                for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next()) {
                    double first, last;
                    if (BRep_Tool::CurveOnSurface(TopoDS::Edge(e.Current()), face, first, last).IsNull()) {
                        fix.FixAddPCurve(TopoDS::Edge(e.Current()), face, false);
                        added.push_back(TopoDS::Edge(e.Current()));
                    }
                }
                AlignAddedCurves(face, added);
            }
            return part;
        }

        // a step's histories as one: what each solid, face, edge and corner of a changed part became, a compound (a face's
        // pieces, an edge's chain) by what it holds, nothing where it was removed; a shape parts share, as the first part's
        TopTools_DataMapOfShapeListOfShape StepOf(const std::vector<TopoDS_Shape> &before, const std::vector<TopoDS_Shape> &after,
                                                  const std::vector<Handle(BRepTools_History)> &histories) {
            TopTools_DataMapOfShapeListOfShape step;
            for (size_t i = 0; i < before.size(); ++i) {
                if (after[i].IsSame(before[i]))
                    continue;
                TopTools_IndexedMapOfShape shapes;
                for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
                    TopExp::MapShapes(before[i], kind, shapes);
                for (int k = 1; k <= shapes.Extent(); ++k) {
                    if (step.IsBound(shapes(k)))
                        continue;
                    TopTools_ListOfShape now;
                    if (histories[i]->IsRemoved(shapes(k))) {
                        step.Bind(shapes(k), now);
                        continue;
                    }
                    for (const TopoDS_Shape &x : histories[i]->Modified(shapes(k))) {
                        if (x.ShapeType() != TopAbs_COMPOUND)
                            now.Append(x);
                        else
                            for (TopoDS_Iterator c(x); c.More(); c.Next())
                                now.Append(c.Value());
                    }
                    if (!now.IsEmpty())
                        step.Bind(shapes(k), now);
                }
            }
            return step;
        }

        void Follow(TopTools_DataMapOfShapeListOfShape &images, const TopTools_DataMapOfShapeListOfShape &step) {
            for (TopTools_DataMapOfShapeListOfShape::Iterator it(images); it.More(); it.Next()) {
                bool changed = false;
                for (const TopoDS_Shape &m : it.Value())
                    changed = changed || step.IsBound(m);
                if (!changed)
                    continue;
                TopTools_ListOfShape next;
                for (const TopoDS_Shape &m : it.Value()) {
                    const TopTools_ListOfShape *now = step.Seek(m);
                    if (!now)
                        next.Append(m);
                    else
                        for (const TopoDS_Shape &x : *now)
                            next.Append(x);
                }
                it.ChangeValue() = next;
            }
        }

        // with the curves added that curved faces need
        std::optional<size_t> FirstInvalidPart(const std::vector<TopoDS_Shape> &after, const std::vector<TopoDS_Shape> &before) {
            for (size_t i = 0; i < after.size(); ++i)
                if (!after[i].IsSame(before[i]) && !BRepCheck_Analyzer(WithCurvesOnFaces(after[i])).IsValid())
                    return i;
            return std::nullopt;
        }

        // OCC's check of each face a step made (a face whose edges it replaced is a new one too), with the curves added that
        // curved faces need, and each part's closed shells still closed: the whole part's check took 14 ms a step on a plate
        // with 100 holes
        bool IsEachChangedPartSound(const std::vector<TopoDS_Shape> &after, const std::vector<TopoDS_Shape> &before) {
            for (size_t i = 0; i < after.size(); ++i) {
                if (after[i].IsSame(before[i]))
                    continue;
                if (IsEachShellClosed(before[i]) && !IsEachShellClosed(after[i]))
                    return false;
                TopTools_IndexedMapOfShape old;
                TopExp::MapShapes(before[i], TopAbs_FACE, old);
                for (TopExp_Explorer f(after[i], TopAbs_FACE); f.More(); f.Next())
                    if (!old.Contains(f.Current()) && !BRepCheck_Analyzer(WithCurvesOnFaces(f.Current())).IsValid())
                        return false;
            }
            return true;
        }

        TopTools_DataMapOfShapeListOfShape SelfImagesOf(const std::vector<TopoDS_Shape> &parts) {
            TopTools_DataMapOfShapeListOfShape images;
            for (const TopoDS_Shape &p : parts)
                for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
                    for (TopExp_Explorer x(p, kind); x.More(); x.Next())
                        if (!images.IsBound(x.Current())) {
                            TopTools_ListOfShape self;
                            self.Append(x.Current());
                            images.Bind(x.Current(), self);
                        }
            return images;
        }

        std::optional<std::vector<PreSplitSwap>> SwapsOn(const OnSurface &on, const std::vector<TopoDS_Shape> &parts, double q, PreSplitCounts &counts) {
            // OCC's builders refuse what planex hands them now and then (an edge below OCC's precision): that surface is
            // left to OCC, the Boolean goes on
            try {
                return on.plane ? PlaneSplit(parts, *on.plane, q).Swaps(on, counts.pieces) : CurvedSwaps(parts, on.faces, on.maps, q, counts.pieces);
            } catch (const Standard_Failure &x) {
                counts.why = std::string("OCC refused a piece: ") + typeid(x).name() + " " + x.GetMessageString();
            } catch (const std::exception &x) {
                counts.why = std::string("planex could not split the surface: ") + x.what();
            }
            return std::nullopt;
        }

        struct Reshaped {
            std::vector<TopoDS_Shape> parts;
            std::vector<Handle(BRepTools_History)> histories;
        };

        Reshaped ReshapedBy(const std::vector<TopoDS_Shape> &parts, const std::vector<PreSplitSwap> &swaps) {
            std::vector<Handle(BRepTools_ReShape)> reshapes;
            for (size_t i = 0; i < parts.size(); ++i)
                reshapes.push_back(new BRepTools_ReShape);
            for (const PreSplitSwap &s : swaps)
                reshapes[s.part]->Replace(s.from, s.to);
            Reshaped out{parts, {}};
            for (size_t i = 0; i < parts.size(); ++i) {
                out.parts[i] = reshapes[i]->Apply(parts[i]);
                out.histories.push_back(reshapes[i]->History());
            }
            return out;
        }

        double LargestCoordinate(const std::vector<TopoDS_Shape> &parts) {
            double size = 1.0;
            for (const TopoDS_Shape &s : parts)
                for (TopExp_Explorer v(s, TopAbs_VERTEX); v.More(); v.Next()) {
                    const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(v.Current()));
                    size = std::max({size, std::abs(p.X()), std::abs(p.Y()), std::abs(p.Z())});
                }
            return size;
        }

    }

    // the edge x runs as e does where e is half way (a closed edge, a whole circle, starts and ends at one vertex)
    // OCC's ShapeAnalysis_Curve finds the nearest point at the curve's ends too (where e's middle is x's start, two closed
    // edges starting apart), which its extrema miss
    bool IsSameSense(const TopoDS_Edge &e, const TopoDS_Edge &x) {
        const BRepAdaptor_Curve a(e);
        gp_Pnt p;
        gp_Vec along, other;
        a.D1(0.5 * (a.FirstParameter() + a.LastParameter()), p, along);
        double f, l;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(x, f, l);
        gp_Pnt q;
        double t;
        ShapeAnalysis_Curve().Project(c, p, Precision::Confusion(), q, t, f, l);
        c->D1(t, q, other);
        return along.Dot(other) > 0.0;
    }

    // OCC's ShapeAnalysis_Curve finds the nearest point at the curve's ends too, which its extrema miss
    // a point a little beyond an end (a corner the cleanup moved) projects a rounding past it (-3e-9 on [0, 1]): outside
    // the curve, OCC's check refuses the edge's range
    double ParameterOn(const Handle(Geom_Curve) &c, double f, double l, const gp_Pnt &p) {
        gp_Pnt q;
        double t;
        ShapeAnalysis_Curve().Project(c, p, Precision::Confusion(), q, t, f, l);
        return std::clamp(t, f, l);
    }

    // a closed curve that is not periodic has its start and end at one point: an end there is either, the one that puts m
    // inside
    std::optional<CurveRange> RangeOn(const Handle(Geom_Curve) &c, double f, double l, double tolerance, const gp_Pnt &a, const gp_Pnt &b,
                                      const gp_Pnt &m) {
        double ta = ParameterOn(c, f, l, a), tb = ParameterOn(c, f, l, b);
        const double tm = ParameterOn(c, f, l, m);
        if (c->IsPeriodic()) {
            bool against = false;
            if (tb < ta) {
                std::swap(ta, tb);
                against = true;
            }
            if (!(ta < tm && tm < tb)) {
                std::swap(ta, tb);
                tb += c->Period();
                against = !against;
            }
            return CurveRange{ta, tb, against};
        }
        const bool closed = c->Value(f).Distance(c->Value(l)) <= tolerance;
        const double atEnd = 1e-9 * (l - f);
        const auto Choices = [&](double t) {
            return closed && (t - f <= atEnd || l - t <= atEnd) ? std::vector<double>{f, l} : std::vector<double>{t};
        };
        for (double x0 : Choices(ta))
            for (double y0 : Choices(tb))
                if (std::min(x0, y0) < tm && tm < std::max(x0, y0))
                    return x0 < y0 ? CurveRange{x0, y0, false} : CurveRange{y0, x0, true};
        return std::nullopt;
    }

    // a piece two solids share: each solid a face of its own on the same edges, its own wires too, as OCC's Booleans take two
    // coincident faces (one face, or one wire, in two solids they cannot take); a sheet keeps the solid's face itself, so OCC
    // does not intersect the two
    TopoDS_Shape PieceCopyOf(const TopoDS_Face &piece) {
        TopoDS_Face copy = TopoDS::Face(piece.EmptyCopied());
        BRep_Builder builder;
        for (TopoDS_Iterator w(piece, false); w.More(); w.Next()) {
            TopoDS_Wire wire;
            builder.MakeWire(wire);
            for (TopoDS_Iterator e(w.Value(), false); e.More(); e.Next())
                builder.Add(wire, e.Value());
            wire.Closed(true);
            builder.Add(copy, wire.Oriented(w.Value().Orientation()));
        }
        CarryProperties(piece, copy);
        return copy;
    }

    double SecondsSince(std::chrono::steady_clock::time_point since) {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count();
    }

    // each thread its own: Split and Trim run without Python's lock
    PreSplitCounts &PreSplitCounted() {
        thread_local PreSplitCounts counts;
        return counts;
    }

    bool &PreSplitCurvedSurfaces() {
        static bool on = true;
        return on;
    }

    bool &PreSplitCheckParts() {
        static bool on = false;
        return on;
    }

    namespace {

        // an error of planex's own outside a surface's split (a face OCC's adaptors refuse to read, say) leaves the whole
        // Boolean to OCC, as a surface the pre-split refuses: the result is right either way; the tests
        // raise it
        PreSplitParts PreSplitOrWhole(const std::vector<TopoDS_Shape> &parts) {
            PreSplitCounts &counts = PreSplitCounted();
            try {
                return PreSplit(parts);
            } catch (const Standard_Failure &x) {
                if (PreSplitCheckParts())
                    throw;
                counts.why = std::string("OCC refused a step of the pre-split: ") + typeid(x).name() + " " + x.GetMessageString();
            } catch (const std::exception &x) {
                if (PreSplitCheckParts())
                    throw;
                counts.why = std::string("the pre-split failed: ") + x.what();
            }
            counts.CountLeftToOCC();
            return {parts, SelfImagesOf(parts)};
        }

    }

    // each list given back in its order
    TopTools_DataMapOfShapeListOfShape PreSplitTogether(TopTools_ListOfShape &objects, TopTools_ListOfShape &tools) {
        std::vector<TopoDS_Shape> all;
        for (const TopoDS_Shape &s : objects)
            all.push_back(s);
        for (const TopoDS_Shape &s : tools)
            all.push_back(s);
        PreSplitParts split = PreSplitOrWhole(all);
        const size_t n = (size_t)objects.Extent();
        objects.Clear();
        tools.Clear();
        for (size_t k = 0; k < split.parts.size(); ++k)
            (k < n ? objects : tools).Append(split.parts[k]);
        return std::move(split.images);
    }

    // coordinates one rounding apart share a cell of q, distinct points of the geometry are far more than this apart (as in
    // StackedPrisms); a plane that does not come back whole is left to OCC. The surfaces are found once and go one after the
    // other, each into the parts before the next is split: an edge where two of them meet is the first one's, and the
    // second takes it
    PreSplitParts PreSplit(const std::vector<TopoDS_Shape> &parts) {
        PreSplitCounts &counts = PreSplitCounted();
        const auto start = std::chrono::steady_clock::now();
        TopTools_DataMapOfShapeListOfShape images = SelfImagesOf(parts);
        const double size = LargestCoordinate(parts);
        const double q = 1e-9 * size;
        std::vector<TopoDS_Shape> out = parts;
        auto t = std::chrono::steady_clock::now();
        std::vector<OnSurface> surfaces = SurfacesOf(out, size, q);
        counts.surfacesSeconds += SecondsSince(t);
        for (size_t n = 0; n < surfaces.size(); ++n) {
            const OnSurface *next = &surfaces[n];
            t = std::chrono::steady_clock::now();
            const std::optional<std::vector<PreSplitSwap>> swaps = SwapsOn(*next, out, q, counts);
            counts.splitSeconds += SecondsSince(t);
            if (!swaps) {
                counts.CountLeftToOCC();
                continue;
            }
            t = std::chrono::steady_clock::now();
            Reshaped after = ReshapedBy(out, *swaps);
            // a curved surface's pieces are checked: a part they leave invalid keeps its faces for OCC
            const bool isLeftValid = next->plane || IsEachChangedPartSound(after.parts, out);
            // tests only: a part left invalid that the step lets through is the pre-split's fault (a plane's pieces are exact by
            // construction, a curved surface's new faces checked)
            if (isLeftValid && PreSplitCheckParts())
                if (const std::optional<size_t> part = FirstInvalidPart(after.parts, out)) {
                    const TopExp_Explorer corner(next->first, TopAbs_VERTEX);
                    throw std::runtime_error("the pre-split left part " + std::to_string(*part + 1) + " invalid on the surface of the face at " +
                                             PointText(BRep_Tool::Pnt(TopoDS::Vertex(corner.Current()))));
                }
            if (!isLeftValid) {
                counts.why = "a part left invalid";
                counts.CountLeftToOCC();
                counts.reshapeSeconds += SecondsSince(t);
                continue;
            }
            ++counts.planes;
            counts.faces += next->faces.size();
            const TopTools_DataMapOfShapeListOfShape step = StepOf(out, after.parts, after.histories);
            out = std::move(after.parts);
            Follow(images, step);
            for (size_t m = n + 1; m < surfaces.size(); ++m)
                surfaces[m].Follow(after.histories);
            counts.reshapeSeconds += SecondsSince(t);
        }
        t = std::chrono::steady_clock::now();
        for (TopoDS_Shape &s : out)
            s = WithCurvesOnFaces(s);
        counts.curvesSeconds += SecondsSince(t);
        counts.seconds += SecondsSince(start);
        return {out, images};
    }
}
