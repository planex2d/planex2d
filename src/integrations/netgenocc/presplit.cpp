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
#include <taskflow/core/task_group.hpp>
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
        bool IsInPlane(const TopoDS_Edge &e, const gp_Pln &plane, double q) {
            TopoDS_Vertex a, b;
            TopExp::Vertices(e, a, b);
            double f, l;
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f, l);
            return !c.IsNull() && plane.Distance(BRep_Tool::Pnt(a)) <= q && plane.Distance(BRep_Tool::Pnt(b)) <= q &&
                   plane.Distance(c->Value(0.5 * (f + l))) <= q;
        }

        struct OnSurface {
            TopoDS_Face first;
            std::optional<gp_Pln> plane;
            FacesOfParts faces;
            std::vector<std::optional<UVMap>> maps;
            CurvesOfParts curves;

            bool HasSeveralParts() const {
                for (const auto &f : faces)
                    if (f.first != faces.front().first)
                        return true;
                return false;
            }
            // faces of several parts that meet there (their boxes within q): elsewhere nothing splits, and the parts were rebuilt
            // for nothing (the pads' sides on a row's planes)
            bool HasPartsMeeting(double q) const {
                std::vector<Bnd_Box> boxes(faces.size());
                for (size_t i = 0; i < faces.size(); ++i) {
                    BRepBndLib::Add(faces[i].second, boxes[i]);
                    boxes[i].Enlarge(q);
                }
                for (size_t i = 0; i < faces.size(); ++i)
                    for (size_t j = i + 1; j < faces.size(); ++j)
                        if (faces[i].first != faces[j].first && !boxes[i].IsOut(boxes[j]))
                            return true;
                for (const auto &[part, edge] : curves) {
                    Bnd_Box box;
                    BRepBndLib::Add(edge, box);
                    box.Enlarge(q);
                    for (size_t i = 0; i < faces.size(); ++i)
                        if (faces[i].first != part && !boxes[i].IsOut(box))
                            return true;
                }
                return false;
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
            for (size_t i = 0; i < parts.size(); ++i) {
                if (TopExp_Explorer(parts[i], TopAbs_FACE).More())
                    continue;
                TopTools_IndexedMapOfShape edges;
                TopExp::MapShapes(parts[i], TopAbs_EDGE, edges);
                for (int k = 1; k <= edges.Extent(); ++k) {
                    const TopoDS_Edge &e = TopoDS::Edge(edges(k));
                    for (size_t n = 0; n < surfaces.size(); ++n)
                        if (surfaces[n].plane ? IsInPlane(e, *surfaces[n].plane, tol)
                                              : IsAnalytic(*firstOf[n]) && !CurveOnAnalytic(e, *firstOf[n], std::max(tol, BRep_Tool::Tolerance(e))).IsNull()) {
                            surfaces[n].curves.emplace_back(i, e);
                            break;
                        }
                }
            }
            std::erase_if(surfaces, [&](const OnSurface &o) { return !o.HasPartsMeeting(tol); });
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
                const std::vector<AncestorMaps> &ancestors;
                gp_Pln plane;
                double q;
                bool isThinKept;
                AxisSystem axes;
                FixedEdges book;
                std::vector<Wire> regions;
                std::vector<Wire> curves;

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
                            read[k].isFixed.push_back(IsFixed(e, ancestors[i].facesOf, onPlane[i], ancestors[i].edgesOf));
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
                    // the curves projected side by side (their splines' fits most of the imprint: the docs' rod eye, 0.60
                    // of 0.68 s), tagged in order
                    std::vector<EdgeList> projected(on.curves.size());
                    ForEachIndex(on.curves.size(), [&](size_t k) {
                        const TopoDS_Edge forward = TopoDS::Edge(on.curves[k].second.Oriented(TopAbs_FORWARD));
                        projected[k] = ProjectEdge(forward, axes, PropertiesOf(forward)).edges;
                    });
                    for (size_t k = 0; k < on.curves.size(); ++k) {
                        const auto &[part, edge] = on.curves[k];
                        const TopoDS_Edge forward = TopoDS::Edge(edge.Oriented(TopAbs_FORWARD));
                        Wire w(axes);
                        for (Edge &e : projected[k])
                            w.Add(std::move(e));
                        if (w.Size() == 0)
                            continue;
                        book.Tag(part, w, std::vector<TopoDS_Edge>(w.Size(), forward), std::vector<bool>(w.Size(), true));
                        curves.push_back(std::move(w));
                    }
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
                    for (const Wire &w : curves)
                        flats.emplace_back(axes, FaceList{}, WireList{w});
                    Shape glued = Glue(flats);
                    std::vector<Vertex> corners;
                    for (const FixedEdges::Fixed &f : book.fixed) {
                        corners.push_back(f.start);
                        corners.push_back(f.end);
                    }
                    const std::vector<Vertex> fixedCorners = corners;
                    // each part's corner comes back: coincident circles become one in the glue, keeping one part's start
                    glued.Edges().CutAtCorners(std::move(corners), glued.Edges().Tol());
                    // OCC makes no edge shorter than its precision (it takes its two ends for one point): named here, not thrown
                    // by OCC's edge builder in the export
                    for (const Edge &e : glued.Edges()) {
                        const double length = LengthOf(e);
                        if (length > Precision::Confusion())
                            continue;
                        bool isAtCorner = false;
                        for (const Vertex &c : fixedCorners)
                            isAtCorner = isAtCorner || StartOf(e).IsClose(c, Precision::Confusion()) || EndOf(e).IsClose(c, Precision::Confusion());
                        const Vector3 at = axes.ToXYZ(StartOf(e));
                        PreSplitCounted().why = "an edge shorter than OCC's precision, " + NumberText(length, 3) + " long" +
                                                (isAtCorner ? ", at a part's corner" : ", between cuts") + " at " +
                                                PointText(gp_Pnt(at.x, at.y, at.z));
                        return std::nullopt;
                    }
                    // a piece thinner than OCC's precision (two parts' curves near tangent crossing twice: a loft's sections are
                    // circles only within its approximation) is one OCC cannot hold apart: the plane is left to OCC, as corners
                    // apart within its reach are. A face split alone keeps it: the geometry's own piece stays, and the check of
                    // the whole result decides (a cut along a cap's rim at a tiny angle, 1.1e-7 off it at most: fuzz seeds
                    // 4015, 6045)
                    for (const Face &piece : glued.Faces()) {
                        if (!isThinKept && 2.0 * std::abs(piece.Edges().Area()) <= Precision::Confusion() * piece.Edges().Length()) {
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
                                                               true, &edgeOf))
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
                PlaneSplit(const std::vector<TopoDS_Shape> &parts, const std::vector<AncestorMaps> &ancestors, const gp_Pln &plane, double q,
                           bool isThinKept)
                    : parts(parts), ancestors(ancestors), plane(plane), q(q), isThinKept(isThinKept),
                      axes(AxesAlong(Vector3Of(OriginOf(plane)), Vector3Of(plane.Axis().Direction().XYZ()))),
                      book(parts, " in the plane of normal " + PointText(gp_Pnt(plane.Axis().Direction().XYZ()))) {}

                // step: the stage it is in, for the reason where OCC throws
                std::optional<std::vector<PreSplitSwap>> Swaps(const OnSurface &on, size_t &pieces, const char *&step) {
                    step = "glue";
                    const std::optional<Shape> glued = GluedOutlines(on);
                    if (!glued)
                        return std::nullopt;
                    step = "export";
                    const std::optional<std::vector<TopoDS_Face>> caps = Exported(*glued);
                    if (!caps)
                        return std::nullopt;
                    std::vector<Wire> read = regions;
                    read.insert(read.end(), curves.begin(), curves.end());
                    step = "copies of the parts' edges";
                    book.Sources(glued->Edges(), read);
                    if (!book.TakeFixed())
                        return std::nullopt;
                    book.KeepCurvesOfCutEdges();
                    step = "rebuild";
                    const std::vector<TopoDS_Shape> rebuilt = Rebuilt(*caps);
                    std::vector<PreSplitSwap> swaps = std::move(book.swaps);
                    for (size_t k = 0; k < book.toRebuild.size(); ++k)
                        swaps.push_back({book.toRebuild[k].part, book.toRebuild[k].from, rebuilt[caps->size() + k]});
                    step = "pieces";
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

        struct Reshaped {
            std::vector<TopoDS_Shape> parts;
            std::vector<Handle(BRepTools_History)> histories;
            // what each part's solids became; each part's faces the step rebuilt and what each became
            std::vector<Handle(BRepTools_History)> ofSolids;
            std::vector<std::vector<TopoDS_Shape>> touched, rebuilt;
        };

        // a step's histories as one: what each solid, face, edge and corner of a changed part became, a compound (a face's
        // pieces, an edge's chain) by what it holds, nothing where it was removed; a shape parts share, as the first part's.
        // Of a part rebuilt by faces only those faces and their edges and corners can have changed, and its solids
        TopTools_DataMapOfShapeListOfShape StepOf(const std::vector<TopoDS_Shape> &before, const std::vector<AncestorMaps> &ancestors, const Reshaped &after) {
            TopTools_DataMapOfShapeListOfShape step;
            const auto Take = [&](const TopTools_IndexedMapOfShape &shapes, const Handle(BRepTools_History) &history) {
                for (int k = 1; k <= shapes.Extent(); ++k) {
                    if (step.IsBound(shapes(k)))
                        continue;
                    TopTools_ListOfShape now;
                    if (history->IsRemoved(shapes(k))) {
                        step.Bind(shapes(k), now);
                        continue;
                    }
                    for (const TopoDS_Shape &x : history->Modified(shapes(k))) {
                        if (x.ShapeType() != TopAbs_COMPOUND)
                            now.Append(x);
                        else
                            for (TopoDS_Iterator c(x); c.More(); c.Next())
                                now.Append(c.Value());
                    }
                    if (!now.IsEmpty())
                        step.Bind(shapes(k), now);
                }
            };
            for (size_t i = 0; i < before.size(); ++i) {
                if (after.parts[i].IsSame(before[i]))
                    continue;
                TopTools_IndexedMapOfShape shapes;
                if (!ancestors[i].byFaces) {
                    for (TopAbs_ShapeEnum kind : {TopAbs_SOLID, TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
                        TopExp::MapShapes(before[i], kind, shapes);
                    Take(shapes, after.histories[i]);
                    continue;
                }
                TopExp::MapShapes(before[i], TopAbs_SOLID, shapes);
                Take(shapes, after.ofSolids[i]);
                shapes.Clear();
                for (const TopoDS_Shape &f : after.touched[i])
                    for (TopAbs_ShapeEnum kind : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
                        TopExp::MapShapes(f, kind, shapes);
                Take(shapes, after.histories[i]);
            }
            return step;
        }

        // only the images the step changed, found through what each shape now is an image of (originsOf)
        void Follow(TopTools_DataMapOfShapeListOfShape &images, TopTools_DataMapOfShapeListOfShape &originsOf, const TopTools_DataMapOfShapeListOfShape &step) {
            TopTools_IndexedMapOfShape changed;
            for (TopTools_DataMapOfShapeListOfShape::Iterator it(step); it.More(); it.Next())
                if (const TopTools_ListOfShape *of = originsOf.Seek(it.Key()))
                    for (const TopoDS_Shape &o : *of)
                        changed.Add(o);
            for (int k = 1; k <= changed.Extent(); ++k) {
                TopTools_ListOfShape &now = images.ChangeFind(changed(k));
                TopTools_ListOfShape next;
                for (const TopoDS_Shape &m : now) {
                    TopTools_ListOfShape &of = originsOf.ChangeFind(m);
                    for (TopTools_ListIteratorOfListOfShape o(of); o.More(); o.Next())
                        if (o.Value().IsSame(changed(k))) {
                            of.Remove(o);
                            break;
                        }
                    if (of.IsEmpty())
                        originsOf.UnBind(m);
                    const TopTools_ListOfShape *by = step.Seek(m);
                    if (!by)
                        next.Append(m);
                    else
                        for (const TopoDS_Shape &x : *by)
                            next.Append(x);
                }
                for (const TopoDS_Shape &m : next) {
                    if (!originsOf.IsBound(m))
                        originsOf.Bind(m, TopTools_ListOfShape());
                    originsOf.ChangeFind(m).Append(changed(k));
                }
                now = next;
            }
        }

        // with the curves added that curved faces need
        std::optional<size_t> FirstInvalidPart(const std::vector<TopoDS_Shape> &after, const std::vector<TopoDS_Shape> &before) {
            for (size_t i = 0; i < after.size(); ++i)
                if (!after[i].IsSame(before[i]) && !BRepCheck_Analyzer(WithCurvesOnFaces(after[i])).IsValid())
                    return i;
            return std::nullopt;
        }

        void MapPart(const TopoDS_Shape &to, TopAbs_ShapeEnum kind, TopTools_MapOfShape &into) {
            for (TopExp_Explorer x(to, kind); x.More(); x.Next())
                into.Add(x.Current());
        }

        // a planar face that only took other parts' edges in place of its own: those edges' curves on its plane, within their
        // tolerance (its pcurves are the projections)
        bool AreTakenEdgesOnPlane(const TopoDS_Face &f, const gp_Pln &plane, const TopTools_MapOfShape &taken) {
            for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next()) {
                if (!taken.Contains(e.Current()))
                    continue;
                const TopoDS_Edge &edge = TopoDS::Edge(e.Current());
                const BRepAdaptor_Curve c(edge);
                const double tol = BRep_Tool::Tolerance(edge);
                for (int k = 0; k <= 8; ++k)
                    if (plane.Distance(c.Value(c.FirstParameter() + 0.125 * k * (c.LastParameter() - c.FirstParameter()))) > tol)
                        return false;
            }
            return true;
        }

        // OCC's check of each piece the step cut on its surface (with the curves added that curved faces need); of a planar
        // face off it that only took other parts' edges or corners, those edges on its plane: checked whole, a board's top
        // with hundreds of holes was checked at every hole's step, most of the pre-split's time. Each part closed as read
        // still closed (a step that opens one is refused, so wasClosed holds throughout)
        bool IsEachChangedPartSound(const Reshaped &after, const std::vector<TopoDS_Shape> &before, const std::vector<AncestorMaps> &ancestors,
                                    const std::vector<PreSplitSwap> &swaps, const std::vector<bool> &wasClosed) {
            TopTools_MapOfShape pieces, taken;
            for (const PreSplitSwap &w : swaps)
                if (w.from.ShapeType() == TopAbs_FACE)
                    MapPart(w.to, TopAbs_FACE, pieces);
                else
                    MapPart(w.to, TopAbs_EDGE, taken);
            const auto IsSound = [&](const TopoDS_Face &f) {
                const std::optional<gp_Pln> plane = pieces.Contains(f) ? std::nullopt : FlatPlaneOf(f);
                return plane ? AreTakenEdgesOnPlane(f, *plane, taken) : BRepCheck_Analyzer(WithCurvesOnFaces(f)).IsValid();
            };
            for (size_t i = 0; i < after.parts.size(); ++i) {
                if (after.parts[i].IsSame(before[i]))
                    continue;
                if (wasClosed[i] && !IsEachShellClosed(after.parts[i]))
                    return false;
                if (ancestors[i].byFaces) {
                    for (const TopoDS_Shape &r : after.rebuilt[i])
                        for (TopExp_Explorer x(r, TopAbs_FACE); x.More(); x.Next())
                            if (!ancestors[i].faces.Contains(x.Current()) && !IsSound(TopoDS::Face(x.Current())))
                                return false;
                    continue;
                }
                TopTools_IndexedMapOfShape old;
                TopExp::MapShapes(before[i], TopAbs_FACE, old);
                for (TopExp_Explorer x(after.parts[i], TopAbs_FACE); x.More(); x.Next())
                    if (!old.Contains(x.Current()) && !IsSound(TopoDS::Face(x.Current())))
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

        std::optional<std::vector<PreSplitSwap>> SwapsOn(const OnSurface &on, const std::vector<TopoDS_Shape> &parts, const std::vector<AncestorMaps> &ancestors,
                                                         double q, bool isThinKept, PreSplitCounts &counts) {
            // OCC's builders refuse what planex hands them now and then (an edge below OCC's precision): that surface is
            // left to OCC, the Boolean goes on
            const char *step = "split";
            try {
                return on.plane ? PlaneSplit(parts, ancestors, *on.plane, q, isThinKept).Swaps(on, counts.pieces, step)
                                : CurvedSwaps(parts, ancestors, on.faces, on.maps, on.curves, q, counts.pieces);
            } catch (const Standard_Failure &x) {
                const TopExp_Explorer corner(on.first, TopAbs_VERTEX);
                counts.why = std::string("OCC refused a piece ") + (on.plane ? std::string("on a plane, in its ") + step : std::string("on a curved surface")) +
                             " (its face at " + PointText(BRep_Tool::Pnt(TopoDS::Vertex(corner.Current()))) + "): " + typeid(x).name() + " " +
                             x.GetMessageString();
            } catch (const std::exception &x) {
                counts.why = std::string("planex could not split the surface: ") + x.what();
            }
            return std::nullopt;
        }

        // only the parts the step changes are rebuilt, and of a part rebuilt by faces only the faces holding what it swaps,
        // then put in place of the old ones: OCC's reshape of a whole part walks every face, edge and corner of it. One reshape
        // rebuilds all of a part's faces, so faces that shared an edge share its new one
        Reshaped ReshapedBy(const std::vector<TopoDS_Shape> &parts, const std::vector<AncestorMaps> &ancestors, const std::vector<PreSplitSwap> &swaps) {
            std::vector<Handle(BRepTools_ReShape)> reshapes(parts.size());
            std::vector<TopTools_IndexedMapOfShape> touched(parts.size());
            for (const PreSplitSwap &s : swaps) {
                if (reshapes[s.part].IsNull())
                    reshapes[s.part] = new BRepTools_ReShape;
                reshapes[s.part]->Replace(s.from, s.to);
                if (ancestors[s.part].byFaces)
                    ancestors[s.part].FacesHolding(s.from, touched[s.part]);
            }
            Reshaped out{parts, {}, {}, std::vector<std::vector<TopoDS_Shape>>(parts.size()), std::vector<std::vector<TopoDS_Shape>>(parts.size())};
            for (size_t i = 0; i < parts.size(); ++i) {
                Handle(BRepTools_ReShape) intoPart = new BRepTools_ReShape;
                if (!reshapes[i].IsNull() && !ancestors[i].byFaces) {
                    out.parts[i] = reshapes[i]->Apply(parts[i]);
                    for (TopExp_Explorer f(parts[i], TopAbs_FACE); f.More(); f.Next())
                        out.touched[i].push_back(f.Current());
                } else if (!reshapes[i].IsNull()) {
                    for (int k = 1; k <= touched[i].Extent(); ++k) {
                        out.touched[i].push_back(touched[i](k));
                        out.rebuilt[i].push_back(reshapes[i]->Apply(touched[i](k)));
                        if (out.rebuilt[i].back().IsNull())
                            intoPart->Remove(touched[i](k));
                        else
                            intoPart->Replace(touched[i](k), out.rebuilt[i].back());
                    }
                    out.parts[i] = intoPart->Apply(parts[i], TopAbs_FACE);
                }
                out.histories.push_back(reshapes[i].IsNull() ? Handle(BRepTools_History)(new BRepTools_History) : reshapes[i]->History());
                out.ofSolids.push_back(intoPart->History());
            }
            return out;
        }

        // where each face of the surfaces is: its surface and its place among that surface's faces; the faces of the surfaces
        // still to split that a step rebuilt follow it
        class SurfaceSlots {
            private:
                TopTools_DataMapOfShapeInteger slotsOf;
                std::vector<std::vector<std::pair<size_t, size_t>>> slots;

                void Bind(const TopoDS_Shape &face, std::pair<size_t, size_t> slot) {
                    if (const int *k = slotsOf.Seek(face)) {
                        slots[(size_t)*k].push_back(slot);
                        return;
                    }
                    slotsOf.Bind(face, (int)slots.size());
                    slots.push_back({slot});
                }

            public:
                explicit SurfaceSlots(const std::vector<OnSurface> &surfaces) {
                    for (size_t m = 0; m < surfaces.size(); ++m)
                        for (size_t j = 0; j < surfaces[m].faces.size(); ++j)
                            Bind(surfaces[m].faces[j].second, {m, j});
                }

                // a face whose edges the step replaced is a new face
                void Follow(std::vector<OnSurface> &surfaces, size_t done, const Reshaped &after) {
                    for (size_t i = 0; i < after.touched.size(); ++i)
                        for (const TopoDS_Shape &f : after.touched[i]) {
                            const int *k = slotsOf.Seek(f);
                            if (!k)
                                continue;
                            const std::vector<std::pair<size_t, size_t>> at = slots[(size_t)*k];
                            for (const auto &[m, j] : at) {
                                auto &[part, face] = surfaces[m].faces[j];
                                if (m <= done || part != i)
                                    continue;
                                const TopTools_ListOfShape &now = after.histories[i]->Modified(face);
                                if (now.IsEmpty())
                                    continue;
                                face = TopoDS::Face(now.First().Oriented(face.Orientation()));
                                if (j == 0)
                                    surfaces[m].first = face;
                                Bind(face, {m, j});
                            }
                        }
                }
        };

        // the faces lying on the planes the pre-split split, taken once all surfaces are done (a later surface's step may have
        // replaced a piece)
        TopTools_DataMapOfShapeInteger PlaneOfEachFace(const std::vector<TopoDS_Shape> &parts, const std::vector<gp_Pln> &planes, double size,
                                                       double q) {
            TopTools_DataMapOfShapeInteger planeOf;
            if (planes.empty())
                return planeOf;
            for (const TopoDS_Shape &part : parts)
                for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next()) {
                    const TopoDS_Face &face = TopoDS::Face(f.Current());
                    const std::optional<gp_Pln> own = FlatPlaneOf(face);
                    if (!own)
                        continue;
                    for (size_t n = 0; n < planes.size(); ++n)
                        if (IsOnPlane(face, *own, planes[n], size, q)) {
                            planeOf.Bind(face, (int)n);
                            break;
                        }
                }
            return planeOf;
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

    namespace {

        void RemoveOnce(TopTools_ListOfShape &list, const TopoDS_Shape &s) {
            for (TopTools_ListIteratorOfListOfShape it(list); it.More(); it.Next())
                if (it.Value().IsSame(s)) {
                    list.Remove(it);
                    return;
                }
        }

        void AddOnce(TopTools_ListOfShape &list, const TopoDS_Shape &s) {
            for (const TopoDS_Shape &x : list)
                if (x.IsSame(s))
                    return;
            list.Append(s);
        }

        void BindOne(TopTools_IndexedDataMapOfShapeListOfShape &map, const TopoDS_Shape &key, const TopoDS_Shape &value) {
            TopTools_ListOfShape one;
            one.Append(value);
            map.Add(key, one);
        }

    }

    void AncestorMaps::Map(const TopoDS_Shape &part) {
        facesOf.Clear();
        edgesOf.Clear();
        faces.Clear();
        TopExp::MapShapesAndUniqueAncestors(part, TopAbs_EDGE, TopAbs_FACE, facesOf);
        TopExp::MapShapesAndUniqueAncestors(part, TopAbs_VERTEX, TopAbs_EDGE, edgesOf);
        for (TopExp_Explorer f(part, TopAbs_FACE); f.More(); f.Next())
            faces.Add(f.Current());
        byFaces = !faces.IsEmpty();
        for (int k = 1; k <= facesOf.Extent() && byFaces; ++k)
            byFaces = !facesOf(k).IsEmpty();
        for (int k = 1; k <= edgesOf.Extent() && byFaces; ++k)
            byFaces = !edgesOf(k).IsEmpty();
    }

    void AncestorMaps::FacesHolding(const TopoDS_Shape &s, TopTools_IndexedMapOfShape &into) const {
        if (s.ShapeType() == TopAbs_FACE) {
            into.Add(s);
            return;
        }
        if (s.ShapeType() == TopAbs_EDGE) {
            for (const TopoDS_Shape &f : facesOf.FindFromKey(s))
                into.Add(f);
            return;
        }
        for (const TopoDS_Shape &e : edgesOf.FindFromKey(s))
            for (const TopoDS_Shape &f : facesOf.FindFromKey(e))
                into.Add(f);
    }

    void AncestorMaps::Drop(const TopoDS_Shape &face) {
        faces.Remove(face);
        TopTools_IndexedMapOfShape edges;
        TopExp::MapShapes(face, TopAbs_EDGE, edges);
        for (int k = 1; k <= edges.Extent(); ++k) {
            TopTools_ListOfShape &holders = facesOf.ChangeFromKey(edges(k));
            RemoveOnce(holders, face);
            if (!holders.IsEmpty())
                continue;
            TopTools_IndexedMapOfShape corners;
            TopExp::MapShapes(edges(k), TopAbs_VERTEX, corners);
            for (int c = 1; c <= corners.Extent(); ++c) {
                TopTools_ListOfShape &ofCorner = edgesOf.ChangeFromKey(corners(c));
                RemoveOnce(ofCorner, edges(k));
                if (ofCorner.IsEmpty())
                    edgesOf.RemoveKey(corners(c));
            }
            facesOf.RemoveKey(edges(k));
        }
    }

    void AncestorMaps::Add(const TopoDS_Shape &face) {
        faces.Add(face);
        TopTools_IndexedMapOfShape edges;
        TopExp::MapShapes(face, TopAbs_EDGE, edges);
        for (int k = 1; k <= edges.Extent(); ++k) {
            if (TopTools_ListOfShape *holders = facesOf.ChangeSeek(edges(k))) {
                AddOnce(*holders, face);
                continue;
            }
            BindOne(facesOf, edges(k), face);
            TopTools_IndexedMapOfShape corners;
            TopExp::MapShapes(edges(k), TopAbs_VERTEX, corners);
            for (int c = 1; c <= corners.Extent(); ++c)
                if (TopTools_ListOfShape *ofCorner = edgesOf.ChangeSeek(corners(c)))
                    ofCorner->Append(edges(k));
                else
                    BindOne(edgesOf, corners(c), edges(k));
        }
    }

    void AncestorMaps::Replace(const std::vector<TopoDS_Shape> &old, const std::vector<TopoDS_Shape> &now) {
        for (const TopoDS_Shape &f : old)
            Drop(f);
        for (const TopoDS_Shape &s : now)
            for (TopExp_Explorer f(s, TopAbs_FACE); f.More(); f.Next())
                Add(f.Current());
    }

    double SecondsSince(std::chrono::steady_clock::time_point since) {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count();
    }

    namespace {

        thread_local PreSplitCounts *heldCounts = nullptr;

        struct HeldCounts {
            PreSplitCounts *before;

            explicit HeldCounts(PreSplitCounts &counts) : before(heldCounts) { heldCounts = &counts; }
            ~HeldCounts() { heldCounts = before; }
        };

    }

    // each thread its own: Split and Trim run without Python's lock; a task of `ForEachIndex` its own
    PreSplitCounts &PreSplitCounted() {
        thread_local PreSplitCounts counts;
        return heldCounts ? *heldCounts : counts;
    }

    void ForEachIndexOf(size_t n, void (*f)(void *, size_t), void *of) {
#ifdef PLANEX_THREADS
        if (n >= 2 && Executor().num_workers() >= 2) {
            std::vector<std::vector<std::string>> held(n);
            std::vector<PreSplitCounts> counts(n);
            const auto task = [&](size_t k) {
                const HeldWarnings holdWarnings(held[k]);
                const HeldCounts holdCounts(counts[k]);
                f(of, k);
            };
            if (Executor().this_worker_id() < 0) {
                tf::Taskflow flow;
                flow.for_each_index(size_t{0}, n, size_t{1}, task);
                Executor().run(flow).get();
            } else {
                tf::TaskGroup group = Executor().task_group();
                for (size_t k = 0; k < n; ++k)
                    group.silent_async([&task, k] { task(k); });
                group.corun();
            }
            PreSplitCounts &into = PreSplitCounted();
            for (size_t k = 0; k < n; ++k) {
                for (const std::string &text : held[k])
                    Warning() << text;
                into.Add(counts[k]);
            }
            return;
        }
#endif
        for (size_t k = 0; k < n; ++k)
            f(of, k);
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
            return {parts, SelfImagesOf(parts), {}};
        }

    }

    // each list given back in its order
    PreSplitParts PreSplitTogether(TopTools_ListOfShape &objects, TopTools_ListOfShape &tools) {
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
        return split;
    }

    // coordinates one rounding apart share a cell of q, distinct points of the geometry are far more than this apart (as in
    // StackedPrisms); a plane that does not come back whole is left to OCC. The surfaces are found once and go one after the
    // other, each into the parts before the next is split: an edge where two of them meet is the first one's, and the
    // second takes it
    PreSplitParts PreSplit(const std::vector<TopoDS_Shape> &parts) {
        PreSplitCounts &counts = PreSplitCounted();
        const auto start = std::chrono::steady_clock::now();
        TopTools_DataMapOfShapeListOfShape images = SelfImagesOf(parts);
        TopTools_DataMapOfShapeListOfShape originsOf = images;
        const double size = LargestCoordinate(parts);
        const double q = 1e-9 * size;
        std::vector<TopoDS_Shape> out = parts;
        std::vector<bool> isClosed;
        for (const TopoDS_Shape &p : parts)
            isClosed.push_back(IsEachShellClosed(p));
        std::vector<gp_Pln> planes;
        auto t = std::chrono::steady_clock::now();
        std::vector<OnSurface> surfaces = SurfacesOf(out, size, q);
        SurfaceSlots slots(surfaces);
        std::vector<AncestorMaps> ancestors(parts.size());
        for (size_t i = 0; i < parts.size(); ++i)
            ancestors[i].Map(parts[i]);
        counts.surfacesSeconds += SecondsSince(t);
        for (size_t n = 0; n < surfaces.size(); ++n) {
            const OnSurface *next = &surfaces[n];
            t = std::chrono::steady_clock::now();
            const std::optional<std::vector<PreSplitSwap>> swaps = SwapsOn(*next, out, ancestors, q, false, counts);
            counts.splitSeconds += SecondsSince(t);
            if (!swaps) {
                counts.CountLeftToOCC();
                continue;
            }
            t = std::chrono::steady_clock::now();
            Reshaped after = ReshapedBy(out, ancestors, *swaps);
            counts.applySeconds += SecondsSince(t);
            // a curved surface's pieces are checked: a part they leave invalid keeps its faces for OCC
            const bool isLeftValid = next->plane || IsEachChangedPartSound(after, out, ancestors, *swaps, isClosed);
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
            if (next->plane)
                planes.push_back(*next->plane);
            auto u = std::chrono::steady_clock::now();
            const TopTools_DataMapOfShapeListOfShape step = StepOf(out, ancestors, after);
            counts.stepSeconds += SecondsSince(u);
            u = std::chrono::steady_clock::now();
            Follow(images, originsOf, step);
            slots.Follow(surfaces, n, after);
            for (size_t i = 0; i < out.size(); ++i)
                if (!after.parts[i].IsSame(out[i])) {
                    if (ancestors[i].byFaces)
                        ancestors[i].Replace(after.touched[i], after.rebuilt[i]);
                    else
                        ancestors[i].Map(after.parts[i]);
                }
            out = std::move(after.parts);
            counts.followSeconds += SecondsSince(u);
            counts.reshapeSeconds += SecondsSince(t);
        }
        t = std::chrono::steady_clock::now();
        for (TopoDS_Shape &s : out)
            s = WithCurvesOnFaces(s);
        counts.curvesSeconds += SecondsSince(t);
        counts.seconds += SecondsSince(start);
        return {out, images, PlaneOfEachFace(out, planes, size, q)};
    }

    // one face and the curves on it straight into the plane or curved split: no grouping by surface (which drops a curve it
    // cannot fit onto the surface), no reshape of parts and no part checks (OCC's Booleans need those, one face does not).
    // The face's own part goes in whole: its edges the faces beside it hold are fixed, so their corners come back (a
    // cylinder's cap alone joined its rim's arcs across the rim's corner at the seam, which the side's pieces keep: fuzz
    // seed 2028)
    std::optional<TopoDS_Shape> SplitFace(const TopoDS_Face &face, const TopoDS_Shape &part, const TopoDS_Compound &curves) {
        const std::vector<TopoDS_Shape> parts{part, curves};
        std::vector<AncestorMaps> ancestors(parts.size());
        for (size_t i = 0; i < parts.size(); ++i)
            ancestors[i].Map(parts[i]);
        OnSurface on{face, FlatPlaneOf(face), {{0, face}}, {UVMap{}}, {}};
        for (TopExp_Explorer e(curves, TopAbs_EDGE); e.More(); e.Next())
            on.curves.emplace_back(1, TopoDS::Edge(e.Current()));
        PreSplitCounts &counts = PreSplitCounted();
        const std::optional<std::vector<PreSplitSwap>> swaps = SwapsOn(on, parts, ancestors, 1e-9 * LargestCoordinate(parts), true, counts);
        if (!swaps) {
            counts.CountLeftToOCC();
            return std::nullopt;
        }
        for (const PreSplitSwap &s : *swaps)
            if (s.part == 0 && s.from.IsSame(face)) {
                const TopoDS_Shape pieces = WithCurvesOnFaces(s.to);
                return face.Orientation() == TopAbs_REVERSED ? pieces.Reversed() : pieces;
            }
        return face;
    }
}
