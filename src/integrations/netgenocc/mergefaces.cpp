// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/mergefaces.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_ListOfStatus.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepTools_History.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <ElCLib.hxx>
#include <ElSLib.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <NCollection_DataMap.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Dir2d.hxx>
#include <gp_Lin.hxx>
#include <gp_Vec2d.hxx>
#include <gp_XY.hxx>

#include "planex/core/config.hpp"
#include "planex/core/disjointsets.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/onanalytic.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/project.hpp"

namespace planex2d {

    double LargestCoordinate(const TopoDS_Shape &s) {
        double size = 0.0;
        for (TopExp_Explorer v(s, TopAbs_VERTEX); v.More(); v.Next()) {
            const gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(v.Current()));
            size = std::max({size, std::abs(p.X()), std::abs(p.Y()), std::abs(p.Z())});
        }
        return size;
    }

    namespace {

        std::string NameOf(const TopoDS_Shape &s, const char *kind) {
            const std::string id = IdOf(s);
            return id.empty() ? std::string("a ") + kind : id;
        }

        // the length a tilt by an angle acts over: a shape's points lie within it of its vertices
        double ExtentOf(const TopoDS_Shape &s) {
            Bnd_Box box;
            BRepBndLib::Add(s, box);
            return std::sqrt(box.SquareExtent());
        }

        // the face's points lie off the plane by a linear function of their place on the face's own plane, its gradient the
        // planes' tilt: a straight edge within tol where its ends are; a curved edge's points within its extent of its ends,
        // tilted by at most that times the tilt (wherever the face lies: a part far from the origin; a small triangle's own
        // plane, fixed by its corners less well, counts only where it reaches)
        bool IsCornerOff(const TopoDS_Face &face, const gp_Pln &plane, double tol) {
            for (TopExp_Explorer v(face, TopAbs_VERTEX); v.More(); v.Next())
                if (plane.Distance(BRep_Tool::Pnt(TopoDS::Vertex(v.Current()))) > tol)
                    return true;
            return false;
        }

        bool IsOnPlane(const TopoDS_Face &face, const gp_Pln &plane, double tol) {
            const std::optional<gp_Pln> own = FlatPlaneOf(face);
            if (!own || own->Axis().Direction().Dot(plane.Axis().Direction()) <= 0.0 || IsCornerOff(face, plane, tol))
                return false;
            const double tilt = own->Axis().Direction().XYZ().Crossed(plane.Axis().Direction().XYZ()).Modulus();
            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
                if (BRepAdaptor_Curve(TopoDS::Edge(e.Current())).GetType() != GeomAbs_Line && tilt * ExtentOf(e.Current()) > tol)
                    return false;
            return true;
        }

        // each edge of the group's faces with the faces of the group that hold it, each face once
        TopTools_IndexedDataMapOfShapeListOfShape HoldersOf(const std::vector<TopoDS_Face> &group) {
            TopTools_IndexedDataMapOfShapeListOfShape holders;
            for (const TopoDS_Face &f : group) {
                TopTools_IndexedMapOfShape edges;
                TopExp::MapShapes(f, TopAbs_EDGE, edges);
                for (int i = 1; i <= edges.Extent(); ++i) {
                    if (!holders.Contains(edges(i)))
                        holders.Add(edges(i), TopTools_ListOfShape());
                    holders.ChangeFromKey(edges(i)).Append(f);
                }
            }
            return holders;
        }

        // the solid's faces on one surface face the same way out
        bool IsOnSurfaceFacingAlike(const TopoDS_Face &freeForm, const TopoDS_Face &analytic, double tol) {
            return IsOnSurfaceOf(freeForm, analytic, tol) && IsSameSense(freeForm, analytic);
        }

        // an edge that faces outside the group hold too is where the part touches itself (two tori along a circle): a merged face
        // on both sides of it would leave the contact without an edge
        bool IsAcrossContact(const std::vector<TopoDS_Face> &group, const TopTools_IndexedDataMapOfShapeListOfShape &owners) {
            TopTools_MapOfShape faces;
            for (const TopoDS_Face &f : group)
                faces.Add(f);
            for (int i = 1; i <= owners.Extent(); ++i) {
                if (owners(i).Extent() <= 2)
                    continue;
                int inGroup = 0;
                for (const TopoDS_Shape &f : owners(i))
                    inGroup += faces.Contains(f) ? 1 : 0;
                if (inGroup >= 2 && inGroup < owners(i).Extent())
                    return true;
            }
            return false;
        }

        // the faces that hold an edge with other faces lie on the sides of where the part touches itself: no two end in one face
        std::vector<std::pair<size_t, size_t>> ApartAtContacts(const TopTools_IndexedMapOfShape &faces,
                                                               const TopTools_IndexedDataMapOfShapeListOfShape &owners) {
            std::vector<std::pair<size_t, size_t>> apart;
            for (int i = 1; i <= owners.Extent(); ++i) {
                if (owners(i).Extent() <= 2)
                    continue;
                std::vector<size_t> holders;
                for (const TopoDS_Shape &f : owners(i))
                    holders.push_back((size_t)faces.FindIndex(f) - 1);
                for (size_t a = 0; a < holders.size(); ++a)
                    for (size_t b = a + 1; b < holders.size(); ++b)
                        apart.push_back({holders[a], holders[b]});
            }
            return apart;
        }

        bool IsKeptApart(DisjointSets &sets, const std::vector<std::pair<size_t, size_t>> &apart, size_t a, size_t b) {
            const size_t ra = sets.Find(a), rb = sets.Find(b);
            for (const auto &[x, y] : apart) {
                const size_t rx = sets.Find(x), ry = sets.Find(y);
                if ((rx == ra && ry == rb) || (rx == rb && ry == ra))
                    return true;
            }
            return false;
        }

        void CheckTouching(const std::vector<TopoDS_Face> &group, const TopTools_IndexedDataMapOfShapeListOfShape &holders) {
            TopTools_IndexedMapOfShape faces;
            for (const TopoDS_Face &f : group)
                faces.Add(f);
            DisjointSets sets((size_t)faces.Extent());
            for (int i = 1; i <= holders.Extent(); ++i)
                if (holders(i).Extent() == 2)
                    sets.Join((size_t)faces.FindIndex(holders(i).First()) - 1, (size_t)faces.FindIndex(holders(i).Last()) - 1);
            for (size_t k = 1; k < group.size(); ++k)
                if (sets.Find(k) != sets.Find(0))
                    throw std::invalid_argument("MergeFaces: " + NameOf(group[k], "face") + " does not touch " + NameOf(group.front(), "face") +
                                                " along an edge of the group");
        }

        // the edges only one face of the group holds, oriented as their face runs them (counterclockwise about its outward normal)
        std::vector<TopoDS_Edge> BorderOf(const std::vector<TopoDS_Face> &group, const TopTools_IndexedDataMapOfShapeListOfShape &holders) {
            std::vector<TopoDS_Edge> border;
            for (const TopoDS_Face &f : group)
                for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next())
                    if (holders.FindFromKey(e.Current()).Extent() == 1)
                        border.push_back(TopoDS::Edge(e.Current()));
            return border;
        }

        std::vector<TopoDS_Wire> LoopsOf(const std::vector<TopoDS_Edge> &border) {
            TopTools_IndexedMapOfShape vertices;
            std::vector<std::vector<size_t>> leaving;
            for (size_t k = 0; k < border.size(); ++k) {
                const size_t v = (size_t)vertices.Add(TopExp::FirstVertex(border[k], true));
                leaving.resize(std::max(leaving.size(), v));
                leaving[v - 1].push_back(k);
            }
            BRep_Builder builder;
            std::vector<bool> used(border.size());
            std::vector<TopoDS_Wire> loops;
            for (size_t first = 0; first < border.size(); ++first) {
                if (used[first])
                    continue;
                TopoDS_Wire loop;
                builder.MakeWire(loop);
                const TopoDS_Vertex start = TopExp::FirstVertex(border[first], true);
                for (size_t k = first;;) {
                    used[k] = true;
                    builder.Add(loop, border[k]);
                    const TopoDS_Vertex end = TopExp::LastVertex(border[k], true);
                    if (end.IsSame(start))
                        break;
                    std::optional<size_t> next;
                    if (const int v = vertices.FindIndex(end); v > 0)
                        for (size_t j : leaving[(size_t)v - 1])
                            if (!used[j] && !next)
                                next = j;
                    if (!next)
                        throw std::runtime_error("MergeFaces: the border of the faces does not close");
                    k = *next;
                }
                loop.Closed(true);
                loops.push_back(loop);
            }
            return loops;
        }

        // the largest: a small face's plane is fixed less well by its corners (a triangle far from the origin)
        std::optional<TopoDS_Face> FlatOf(const std::vector<TopoDS_Face> &group) {
            std::optional<TopoDS_Face> flat;
            double largest = 0.0;
            for (const TopoDS_Face &f : group)
                if (BRepAdaptor_Surface(f, false).GetType() == GeomAbs_Plane)
                    if (const double extent = ExtentOf(f); !flat || extent > largest) {
                        flat = f;
                        largest = extent;
                    }
            return flat;
        }

        // a free-form face beside a plane face lies on its plane
        bool IsOnGroupPlane(const TopoDS_Face &f, const TopoDS_Face &flat, const gp_Pln &plane, double tol) {
            return IsOnPlane(f, plane, tol) || (!IsAnalytic(BRepAdaptor_Surface(f, false)) && IsOnSurfaceFacingAlike(f, flat, tol));
        }

        void CheckOnPlane(const std::vector<TopoDS_Face> &group, const TopoDS_Face &flat, double tol) {
            const gp_Pln plane = *FlatPlaneOf(flat);
            for (const TopoDS_Face &f : group)
                if (!IsOnGroupPlane(f, flat, plane, tol))
                    throw std::invalid_argument("MergeFaces: " + NameOf(f, "face") + " does not lie on the plane of " + NameOf(flat, "face"));
        }

        // a face its neighbour's plane holds may lie off the group's own (a fan of thin triangles): it stays apart, the rest
        // goes on as the parts the edges between them join; one part as it was where every face lies on the plane
        std::vector<std::vector<TopoDS_Face>> PartsOnGroupPlane(const std::vector<TopoDS_Face> &group,
                                                                const TopTools_IndexedDataMapOfShapeListOfShape &owners, double tol) {
            const std::optional<TopoDS_Face> flat = FlatOf(group);
            if (!flat)
                return {group};
            const gp_Pln plane = *FlatPlaneOf(*flat);
            TopTools_IndexedMapOfShape kept;
            for (const TopoDS_Face &f : group)
                if (IsOnGroupPlane(f, *flat, plane, tol))
                    kept.Add(f);
            if ((size_t)kept.Extent() == group.size())
                return {group};
            DisjointSets sets((size_t)kept.Extent());
            for (int i = 1; i <= owners.Extent(); ++i)
                if (owners(i).Extent() == 2 && kept.Contains(owners(i).First()) && kept.Contains(owners(i).Last()))
                    sets.Join((size_t)kept.FindIndex(owners(i).First()) - 1, (size_t)kept.FindIndex(owners(i).Last()) - 1);
            std::vector<std::vector<TopoDS_Face>> parts((size_t)kept.Extent());
            for (int i = 1; i <= kept.Extent(); ++i)
                parts[sets.Find((size_t)i - 1)].push_back(TopoDS::Face(kept(i)));
            return parts;
        }

        // a new plane with the outward normal carries the loops as the faces run them (counterclockwise about it)
        TopoDS_Face FaceOnPlane(const std::vector<TopoDS_Face> &group, const TopoDS_Face &flat, const std::vector<TopoDS_Edge> &border, double tol) {
            CheckOnPlane(group, flat, tol);
            const gp_Pln plane = *FlatPlaneOf(flat);
            const AxisSystem axes = AxesAlong(Vector3Of(plane.Location().XYZ()), Vector3Of(plane.Axis().Direction().XYZ()));
            BRep_Builder builder;
            TopoDS_Face face;
            builder.MakeFace(face, new Geom_Plane(plane), BRep_Tool::Tolerance(flat));
            TopoDS_Wire outer;
            std::vector<TopoDS_Wire> holes;
            for (const TopoDS_Wire &loop : LoopsOf(border)) {
                if (SignedAreaOf(loop, axes) < 0.0) {
                    holes.push_back(loop);
                    continue;
                }
                if (!outer.IsNull())
                    throw std::invalid_argument("MergeFaces: " + NamesOf(group) + " meet only at points: they make more than one face");
                outer = loop;
            }
            builder.Add(face, outer);
            for (const TopoDS_Wire &h : holes)
                builder.Add(face, h);
            return face;
        }

        // the outward normal points away from the axis or the center (a boss, a ball, a ring) or towards it (a bore, a cavity);
        // on one free-form surface object the faces' senses alone decide
        bool IsOutwardAway(const TopoDS_Face &f, const BRepAdaptor_Surface &s) {
            const GeomAbs_SurfaceType kind = s.GetType();
            bool direct = true;
            if (kind == GeomAbs_Cylinder)
                direct = s.Cylinder().Position().Direct();
            else if (kind == GeomAbs_Cone)
                direct = s.Cone().Position().Direct();
            else if (kind == GeomAbs_Sphere)
                direct = s.Sphere().Position().Direct();
            else if (kind == GeomAbs_Torus)
                direct = s.Torus().Position().Direct();
            return direct == (f.Orientation() != TopAbs_REVERSED);
        }

        // a border edge on the merged face's surface: oriented as the merged face runs it in its own frame
        struct Piece {
            TopoDS_Edge edge;
            TopoDS_Face holder;
            Handle(Geom2d_Curve) curve;
            double first = 0.0, last = 0.0;
            bool own = false;
            bool pinned = false;
            gp_Vec2d shift;

            gp_Pnt2d At(double t) const { return curve->Value(t).Translated(shift); }
            gp_Pnt2d Start() const { return At(edge.Orientation() == TopAbs_REVERSED ? last : first); }
            gp_Pnt2d End() const { return At(edge.Orientation() == TopAbs_REVERSED ? first : last); }
        };

        // the whole periods nearest to d (none where the surface does not go round)
        double Turns(double d, double turn) { return turn > 0.0 ? turn * std::round(d / turn) : 0.0; }

        // faces on one cylinder, cone, sphere, torus or free-form surface become one face on the surface of the first that holds
        // a seam (else the first): an edge of a face on another description of that surface is copied with its curve on this
        // one, never changed (the parts share it); the loops are chained where their (u, v) meet, an edge shifted by whole
        // periods where it must (copied then)
        class CurvedMerge {
            private:
                const std::vector<TopoDS_Face> &group;
                double tol;
                BRepTools_ReShape &reshape;
                TopoDS_Face base;
                BRepAdaptor_Surface surface;
                std::vector<Piece> pieces;
                bool round = false;
                // the surface's periods (a closed one goes round once over its range; 0 where it does not go round) and its seam
                // lines at its first u and v
                double turnU = 0.0, turnV = 0.0, u1 = 0.0, v1 = 0.0;
                // ends that meet agree in (u, v) to the precision of their curves (a free-form face's meet within about 1e-10 of a
                // period); far below any edge, and far below a period
                double meet = 0.0;
                NCollection_DataMap<TopoDS_Shape, UVMap, TopTools_ShapeMapHasher> maps;
                // free-form faces lying on the base's analytic surface, and their edges' curves there
                TopTools_MapOfShape projected;
                NCollection_DataMap<TopoDS_Shape, Handle(Geom2d_Curve), TopTools_ShapeMapHasher> onBase;

                static bool HoldsSeam(const TopoDS_Face &f) {
                    for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next())
                        if (BRep_Tool::IsClosed(TopoDS::Edge(e.Current()), f))
                            return true;
                    return false;
                }

                // the first face that holds a seam, else the first; of the analytic faces where the group holds any (the free-form
                // faces beside them are projected onto their surface)
                static TopoDS_Face BaseOf(const std::vector<TopoDS_Face> &group) {
                    std::vector<TopoDS_Face> analytic;
                    for (const TopoDS_Face &f : group)
                        if (IsAnalytic(BRepAdaptor_Surface(f, false)))
                            analytic.push_back(f);
                    const std::vector<TopoDS_Face> &from = analytic.empty() ? group : analytic;
                    for (const TopoDS_Face &f : from)
                        if (HoldsSeam(f))
                            return f;
                    return from.front();
                }

                void Project(const TopoDS_Face &f) {
                    projected.Add(f);
                    for (TopExp_Explorer x(f, TopAbs_EDGE); x.More(); x.Next()) {
                        const TopoDS_Edge &e = TopoDS::Edge(x.Current());
                        if (onBase.IsBound(e))
                            continue;
                        const Handle(Geom2d_Curve) c =
                            BRep_Tool::Degenerated(e) ? PoleCurveOnAnalytic(e, f, surface) : CurveOnAnalytic(e, surface, BRep_Tool::Tolerance(e));
                        if (c.IsNull())
                            throw std::invalid_argument("MergeFaces: an edge of " + NameOf(f, "face") + " has no curve on the surface of " +
                                                        NameOf(base, "face") + " within its tolerance");
                        onBase.Bind(e, c);
                    }
                }

                // where each face's (u, v) lie in the base's
                void MapOntoBase() {
                    const double size = LargestCoordinate(base);
                    for (const TopoDS_Face &f : group) {
                        const BRepAdaptor_Surface s(f);
                        const std::optional<UVMap> m = SurfaceMap(s, surface, std::max(size, LargestCoordinate(f)), tol);
                        if (m && (IsOutwardAway(f, s) == IsOutwardAway(base, surface)) != (!IsAnalytic(s) && m->IsTurnedOver())) {
                            maps.Bind(f, *m);
                            continue;
                        }
                        if (!m && !IsAnalytic(s) && IsAnalytic(surface) && IsOnSurfaceFacingAlike(f, base, tol)) {
                            Project(f);
                            continue;
                        }
                        throw std::invalid_argument("MergeFaces: " + NameOf(f, "face") + " does not lie on the surface of " + NameOf(base, "face"));
                    }
                }

                // the face that holds e in the group, e as that face runs it; faces on one free-form surface share its (u, v)
                Piece PieceOf(const TopoDS_Edge &e, const TopoDS_Face &holder) const {
                    Piece p;
                    p.edge = base.Orientation() == TopAbs_REVERSED ? TopoDS::Edge(e.Reversed()) : e;
                    p.holder = holder;
                    TopLoc_Location here, there;
                    p.own = BRep_Tool::Surface(holder, here) == BRep_Tool::Surface(base, there) && here == there;
                    const Handle(Geom2d_Curve) c = BRep_Tool::CurveOnSurface(e, holder, p.first, p.last);
                    if (projected.Contains(holder)) {
                        p.curve = onBase.Find(e);
                        return p;
                    }
                    p.curve = p.own ? c : maps.Find(holder).Mapped(c, p.first, p.last);
                    p.pinned = p.own && BRep_Tool::IsClosed(e, base);
                    return p;
                }

                static TopoDS_Edge AsIn(const TopoDS_Shape &edge, const TopoDS_Face &face) {
                    for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
                        if (e.Current().IsSame(edge))
                            return TopoDS::Edge(e.Current());
                    return TopoDS::Edge(edge);
                }

                // an edge between two faces of the group along one of the merged face's seam lines (u = 0 on a cylinder or a cone,
                // v = 0 round a torus' tube too): it stays as the merged face's seam where the faces go round (a seam of their own
                // surface, or one OCC's Boolean imprinted from another part's seam); a face that only crosses the line needs none:
                // its curves run on past a period
                bool IsKeptSeam(const TopoDS_Shape &edge, const TopoDS_Face &a) const {
                    const Piece p = PieceOf(AsIn(edge, a), a);
                    const gp_Pnt2d s = p.Start(), e = p.End();
                    return (turnU > 0.0 && std::abs(std::remainder(s.X() - u1, turnU)) <= meet && std::abs(s.X() - e.X()) <= meet) ||
                           (turnV > 0.0 && std::abs(std::remainder(s.Y() - v1, turnV)) <= meet && std::abs(s.Y() - e.Y()) <= meet);
                }

                // a kept seam that is no seam of the merged face's surface yet is copied with its two curves there
                Piece SeamPiece(const TopoDS_Shape &edge, const TopoDS_Face &holder) const {
                    Piece p = PieceOf(AsIn(edge, holder), holder);
                    p.own = p.pinned;
                    return p;
                }

                // a face round the surface lies between its seams' two sides: within one period from the seam line, in u and in
                // v where the surface goes round
                bool IsWithinOneTurn(const gp_Pnt2d &a, const gp_Pnt2d &b) const {
                    const auto Within = [&](double x, double y, double from, double turn) {
                        return turn == 0.0 || (std::min(x, y) >= from - meet && std::max(x, y) <= from + turn + meet);
                    };
                    return Within(a.X(), b.X(), u1, turnU) && Within(a.Y(), b.Y(), v1, turnV);
                }

                // the next piece from p's end: the one whose (u, v) start meets it, never p's edge back (a seam's other side); only a
                // copied edge may be shifted by periods, a seam of the surface only along itself. At a corner the border passes
                // twice (faces meeting only there) pieces meet the end alike: p's own face's goes on, as that face's border does
                std::optional<size_t> Next(const Piece &p, const std::vector<bool> &used) {
                    const TopoDS_Vertex at = TopExp::LastVertex(p.edge, true);
                    const gp_Pnt2d end = p.End();
                    std::optional<size_t> best;
                    double gap = 0.0;
                    bool bestSame = false;
                    gp_Vec2d bestShift;
                    for (size_t j = 0; j < pieces.size(); ++j) {
                        if (used[j] || !TopExp::FirstVertex(pieces[j].edge, true).IsSame(at) || pieces[j].edge.IsSame(p.edge))
                            continue;
                        const gp_Pnt2d start = pieces[j].At(pieces[j].edge.Orientation() == TopAbs_REVERSED ? pieces[j].last : pieces[j].first);
                        const bool alongV = std::abs(pieces[j].Start().X() - pieces[j].End().X()) <= meet;
                        const gp_Vec2d shift(pieces[j].pinned && alongV ? 0.0 : Turns(end.X() - start.X(), turnU),
                                             pieces[j].pinned && !alongV ? 0.0 : Turns(end.Y() - start.Y(), turnV));
                        if (round && !IsWithinOneTurn(start.Translated(shift), pieces[j].End().Translated(shift)))
                            continue;
                        const double g = std::abs(start.X() + shift.X() - end.X()) + std::abs(start.Y() + shift.Y() - end.Y());
                        const bool same = pieces[j].holder.IsSame(p.holder);
                        if (!best || (std::abs(g - gap) <= meet && same != bestSame ? same : g < gap)) {
                            best = j;
                            gap = g;
                            bestSame = same;
                            bestShift = shift;
                        }
                    }
                    if (best)
                        pieces[*best].shift = bestShift;
                    return best;
                }

                // none where a loop closes round the surface only (a band round needs a seam) or does not close
                std::optional<std::vector<std::vector<size_t>>> Loops() {
                    for (Piece &p : pieces)
                        p.shift = gp_Vec2d();
                    std::vector<bool> used(pieces.size());
                    std::vector<std::vector<size_t>> loops;
                    for (bool own : {true, false})
                        for (size_t first = 0; first < pieces.size(); ++first) {
                            if (used[first] || (own && !pieces[first].own))
                                continue;
                            const std::vector<bool> before = used;
                            std::optional<std::vector<size_t>> loop = LoopFrom(first, used, false);
                            if (!loop && round) {
                                for (size_t k = 0; k < pieces.size(); ++k)
                                    if (!before[k]) {
                                        used[k] = false;
                                        pieces[k].shift = gp_Vec2d();
                                    }
                                loop = LoopFrom(first, used, true);
                            }
                            if (!loop)
                                return std::nullopt;
                            loops.push_back(std::move(*loop));
                        }
                    return loops;
                }

                // a loop round the surface may start anywhere on the turn: its first piece goes between the seam lines too
                gp_Vec2d IntoWindow(const Piece &p) const {
                    const gp_Pnt2d s = p.Start(), e = p.End();
                    const bool alongV = std::abs(s.X() - e.X()) <= meet;
                    const auto Shift = [&](double a, double b, double from, double turn) {
                        return turn > 0.0 ? -turn * std::floor((std::min(a, b) - from + meet) / turn) : 0.0;
                    };
                    return gp_Vec2d(p.pinned && alongV ? 0.0 : Shift(s.X(), e.X(), u1, turnU), p.pinned && !alongV ? 0.0 : Shift(s.Y(), e.Y(), v1, turnV));
                }

                // a piece along a seam line lies on both edges of the window: put in at the near one, its loop may run at the far
                // one (the band above a torus's seam circle, whose one curve there the band below holds)
                gp_Vec2d ToFarEdge(const Piece &p) const {
                    const gp_Pnt2d s = p.Start(), e = p.End();
                    if (!p.pinned && turnV > 0.0 && std::abs(s.Y() - e.Y()) <= meet && std::abs(s.Y() - v1) <= meet)
                        return gp_Vec2d(0.0, turnV);
                    if (!p.pinned && turnU > 0.0 && std::abs(s.X() - e.X()) <= meet && std::abs(s.X() - u1) <= meet)
                        return gp_Vec2d(turnU, 0.0);
                    return gp_Vec2d();
                }

                std::optional<std::vector<size_t>> LoopFrom(size_t first, std::vector<bool> &used, bool far) {
                    std::vector<size_t> loop{first};
                    used[first] = true;
                    if (round) {
                        pieces[first].shift = IntoWindow(pieces[first]);
                        if (far)
                            pieces[first].shift += ToFarEdge(pieces[first]);
                    }
                    const gp_Pnt2d start = pieces[first].Start();
                    for (;;) {
                        const Piece &p = pieces[loop.back()];
                        if (TopExp::LastVertex(p.edge, true).IsSame(TopExp::FirstVertex(pieces[first].edge, true)) &&
                            std::abs(p.End().X() - start.X()) + std::abs(p.End().Y() - start.Y()) <= meet)
                            return loop;
                        const std::optional<size_t> next = Next(p, used);
                        if (!next)
                            return std::nullopt;
                        loop.push_back(*next);
                        used[*next] = true;
                    }
                }

                gp_XY Mean(const std::vector<size_t> &loop) const {
                    gp_XY sum(0.0, 0.0);
                    for (size_t k : loop)
                        sum += pieces[k].Start().XY();
                    return sum / (double)loop.size();
                }

                bool HasOwn(const std::vector<size_t> &loop) const {
                    return std::any_of(loop.begin(), loop.end(), [&](size_t k) { return pieces[k].own; });
                }

                // a loop of copied edges only (a hole from another face) lies where the outer loop is, not a period away
                void ShiftNextTo(const std::vector<size_t> &loop, const gp_XY &at) {
                    const gp_XY m = Mean(loop);
                    const gp_Vec2d shift(Turns(at.X() - m.X(), turnU), Turns(at.Y() - m.Y(), turnV));
                    for (size_t k : loop)
                        pieces[k].shift += shift;
                }

                // positive for the outer loop, negative for a hole, in the face's own (u, v)
                double SignedArea(const std::vector<size_t> &loop) const {
                    constexpr int n = 16;
                    double area = 0.0;
                    const gp_Pnt2d o = pieces[loop.front()].Start();
                    for (size_t k : loop) {
                        const Piece &p = pieces[k];
                        const bool back = p.edge.Orientation() == TopAbs_REVERSED;
                        gp_Pnt2d a = p.Start();
                        for (int i = 1; i <= n; ++i) {
                            const double t = (double)i / n;
                            const gp_Pnt2d b = p.At(back ? p.last + (p.first - p.last) * t : p.first + (p.last - p.first) * t);
                            area += 0.5 * ((a.X() - o.X()) * (b.Y() - o.Y()) - (a.Y() - o.Y()) * (b.X() - o.X()));
                            a = b;
                        }
                    }
                    return area;
                }

                Handle(Geom2d_Curve) ShiftedCurve(const Piece &p) const { return Handle(Geom2d_Curve)::DownCast(p.curve->Translated(p.shift)); }

                // a copied edge: the same curves and vertices, and its curve on the merged face's surface s (two for an edge the
                // face holds both ways, a seam); it replaces the edge everywhere in the result. On the base's own surface an own
                // edge in place stays as it is
                // a seam the merge places is laid out as OCC lays out its own (its mesher leaves a cone without triangles whose seam
                // runs the other way): the merged surface's line at the seam, the way the other parameter grows, the first 2D curve
                // where the face runs it that way; the u seam of a cylinder, cone, sphere or torus, the v seam of a torus
                std::optional<bool> IsSeamAlongV(const Piece &a, const Piece &b) const {
                    const GeomAbs_SurfaceType type = surface.GetType();
                    if (type != GeomAbs_Cylinder && type != GeomAbs_Cone && type != GeomAbs_Sphere && type != GeomAbs_Torus)
                        return std::nullopt;
                    if (turnU > 0.0 && std::abs(a.Start().X() - a.End().X()) <= meet && std::abs(b.Start().X() - b.End().X()) <= meet)
                        return true;
                    if (turnV > 0.0 && std::abs(a.Start().Y() - a.End().Y()) <= meet && std::abs(b.Start().Y() - b.End().Y()) <= meet)
                        return false;
                    return std::nullopt;
                }

                static bool IsRunGrowing(const Piece &p, bool alongV) { return alongV ? p.Start().Y() < p.End().Y() : p.Start().X() < p.End().X(); }

                // the seam line's parameter from its 3D curve: OCC's Boolean gives a section's 2D curve near a cone's apex up to 5e-6
                // off the line, and the seam's two sides must lie exactly one period apart
                double SeamLineOf(const TopoDS_Edge &edge, bool alongV) const {
                    const BRepAdaptor_Curve c(edge);
                    double u, v;
                    ParametersOn(surface, c.Value(0.5 * (c.FirstParameter() + c.LastParameter())), u, v);
                    return alongV ? u : v;
                }

                TopoDS_Edge SeamAsOccLaysOut(const Piece &a, const Piece &b, bool alongV, const Handle(Geom_Surface) &s, const TopLoc_Location &location,
                                             const TopoDS_Edge &old) const {
                    const Piece &forward = IsRunGrowing(a, alongV) ? a : b, &reversed = IsRunGrowing(a, alongV) ? b : a;
                    const gp_Pnt2d from = forward.Start(), to = forward.End(), other = reversed.Start();
                    const double line = SeamLineOf(old, alongV), turn = alongV ? turnU : turnV;
                    const double at = line + turn * std::round(((alongV ? from.X() : from.Y()) - line) / turn);
                    const double back = line + turn * std::round(((alongV ? other.X() : other.Y()) - line) / turn);
                    const double tol = BRep_Tool::Tolerance(old);
                    BRep_Builder builder;
                    TopoDS_Edge e;
                    builder.MakeEdge(e, alongV ? s->UIso(at) : s->VIso(at), location, tol);
                    builder.Add(e, TopExp::FirstVertex(forward.edge, true).Oriented(TopAbs_FORWARD));
                    builder.Add(e, TopExp::LastVertex(forward.edge, true).Oriented(TopAbs_REVERSED));
                    const gp_Dir2d along = alongV ? gp_Dir2d(0.0, 1.0) : gp_Dir2d(1.0, 0.0);
                    builder.UpdateEdge(e, new Geom2d_Line(alongV ? gp_Pnt2d(at, 0.0) : gp_Pnt2d(0.0, at), along),
                                       new Geom2d_Line(alongV ? gp_Pnt2d(back, 0.0) : gp_Pnt2d(0.0, back), along), s, location, tol);
                    builder.Range(e, alongV ? from.Y() : from.X(), alongV ? to.Y() : to.X());
                    builder.Continuity(e, s, s, location, location, GeomAbs_CN);
                    if (netgen::OCCGeometry::HaveProperties(old))
                        netgen::OCCGeometry::GetProperties(e).Merge(netgen::OCCGeometry::GetProperties(old));
                    return e;
                }

                std::vector<TopoDS_Edge> Placed(const Handle(Geom_Surface) &s, const TopLoc_Location &location) {
                    std::vector<TopoDS_Edge> placed(pieces.size());
                    TopLoc_Location here;
                    const bool isOwnSurface = s == BRep_Tool::Surface(base, here);
                    BRep_Builder builder;
                    const auto IsAsItIs = [&](const Piece &p) { return isOwnSurface && p.own && p.shift.SquareMagnitude() == 0.0; };
                    for (size_t k = 0; k < pieces.size(); ++k) {
                        if (!placed[k].IsNull())
                            continue;
                        // an edge both halves of a body share as its seam (cut through it) keeps both sides only as one copy
                        bool asItIs = IsAsItIs(pieces[k]);
                        for (size_t j = 0; asItIs && j < pieces.size(); ++j)
                            if (j != k && pieces[j].edge.IsSame(pieces[k].edge) && !IsAsItIs(pieces[j]))
                                asItIs = false;
                        if (asItIs) {
                            placed[k] = pieces[k].edge;
                            continue;
                        }
                        const TopoDS_Edge forward = TopoDS::Edge(pieces[k].edge.Oriented(TopAbs_FORWARD));
                        std::optional<size_t> twin;
                        for (size_t j = k + 1; j < pieces.size(); ++j)
                            if (pieces[j].edge.IsSame(forward))
                                twin = j;
                        if (const std::optional<bool> alongV = twin && !reshape.IsRecorded(forward) ? IsSeamAlongV(pieces[k], pieces[*twin]) : std::nullopt) {
                            const TopoDS_Edge seam = SeamAsOccLaysOut(pieces[k], pieces[*twin], *alongV, s, location, forward);
                            for (const size_t j : {k, *twin})
                                placed[j] = TopoDS::Edge(seam.Oriented(IsRunGrowing(pieces[j], *alongV) ? TopAbs_FORWARD : TopAbs_REVERSED));
                            const bool isSameWay = (pieces[k].edge.Orientation() == TopAbs_FORWARD) == IsRunGrowing(pieces[k], *alongV);
                            reshape.Replace(forward, isSameWay ? seam : TopoDS::Edge(seam.Reversed()));
                            continue;
                        }
                        // an edge another group copied already (between two merged faces) takes this surface's curves too: a second
                        // copy would leave each merged face an edge of its own
                        const bool isCopied = reshape.IsRecorded(forward);
                        TopoDS_Edge copy = TopoDS::Edge(isCopied ? reshape.Value(forward).Oriented(TopAbs_FORWARD) : forward.EmptyCopied());
                        if (!isCopied)
                            for (TopoDS_Iterator v(forward); v.More(); v.Next())
                                builder.Add(copy, v.Value());
                        const double edgeTol = BRep_Tool::Tolerance(forward);
                        if (twin) {
                            const bool first = pieces[k].edge.Orientation() == TopAbs_FORWARD;
                            builder.UpdateEdge(copy, ShiftedCurve(pieces[first ? k : *twin]), ShiftedCurve(pieces[first ? *twin : k]), s, location,
                                               edgeTol);
                            // a seam is smooth: without it OCC's hidden lines (the drawings) take it for a sharp edge
                            builder.Continuity(copy, s, s, location, location, GeomAbs_CN);
                            placed[*twin] = TopoDS::Edge(copy.Oriented(pieces[*twin].edge.Orientation()));
                        } else {
                            builder.UpdateEdge(copy, ShiftedCurve(pieces[k]), s, location, edgeTol);
                        }
                        // OCC gives a new 2D curve the range of the edge's 3D curve: a pole's degenerated edge has none, and its
                        // curve's range came out infinite (the merged face's wire not closed)
                        builder.Range(copy, s, location, pieces[k].first, pieces[k].last);
                        placed[k] = TopoDS::Edge(copy.Oriented(pieces[k].edge.Orientation()));
                        if (!isCopied)
                            reshape.Replace(forward, copy);
                    }
                    return placed;
                }

                // faces that cover the whole surface (a torus in quarters) leave no border: the merged face's seam lines go where
                // edges between them run, all the way round in a grid (the surface's own seam lines may hold none)
                void SeamLinesAlongEdges(const TopTools_IndexedDataMapOfShapeListOfShape &holders) {
                    for (int i = 1; i <= holders.Extent(); ++i) {
                        if (holders(i).Extent() != 2)
                            continue;
                        const TopoDS_Face a = TopoDS::Face(holders(i).First());
                        const Piece p = PieceOf(AsIn(holders.FindKey(i), a), a);
                        const gp_Pnt2d s = p.Start(), e = p.End();
                        if (turnU > 0.0 && std::abs(s.X() - e.X()) <= meet)
                            u1 = s.X();
                        if (turnV > 0.0 && std::abs(s.Y() - e.Y()) <= meet)
                            v1 = s.Y();
                    }
                }

                // faces from other descriptions of the surface: the seam lines go where edges between them run all the way across (the
                // surface's own seam line may hold none, or edges part of the way only); a whole surface takes a line each way
                std::optional<std::vector<std::vector<size_t>>> LoopsWithSeamLinesAlongEdges(const TopTools_IndexedDataMapOfShapeListOfShape &holders,
                                                                                            size_t border, bool whole) {
                    const double u0 = u1, v0 = v1;
                    std::vector<double> us{u0}, vs{v0};
                    const auto Add = [&](std::vector<double> &lines, double x) {
                        for (const double l : lines)
                            if (std::abs(l - x) <= meet)
                                return;
                        lines.push_back(x);
                    };
                    for (int i = 1; i <= holders.Extent(); ++i) {
                        if (holders(i).Extent() != 2)
                            continue;
                        const TopoDS_Face a = TopoDS::Face(holders(i).First());
                        const Piece p = PieceOf(AsIn(holders.FindKey(i), a), a);
                        const gp_Pnt2d s = p.Start(), e = p.End();
                        if (turnU > 0.0 && std::abs(s.X() - e.X()) <= meet)
                            Add(us, s.X());
                        if (turnV > 0.0 && std::abs(s.Y() - e.Y()) <= meet)
                            Add(vs, s.Y());
                    }
                    for (const double u : us)
                        for (const double v : vs) {
                            if (!whole && u != u0 && v != v0)
                                continue;
                            u1 = u;
                            v1 = v;
                            const std::vector<Piece> seams = KeptSeams(holders);
                            if (seams.empty())
                                continue;
                            pieces.resize(border);
                            pieces.insert(pieces.end(), seams.begin(), seams.end());
                            round = true;
                            if (whole)
                                StartAtCrossing();
                            if (std::optional<std::vector<std::vector<size_t>>> chained = Loops())
                                return chained;
                        }
                    u1 = u0;
                    v1 = v0;
                    pieces.resize(border);
                    return std::nullopt;
                }

                // a whole surface's one loop is the turn each way from its seam lines' crossing: it starts there, along v1 the way
                // u grows (else it may start a turn away, or go round the wrong way)
                void StartAtCrossing() {
                    for (size_t k = 0; k < pieces.size(); ++k) {
                        const gp_Pnt2d s = pieces[k].Start(), e = pieces[k].End();
                        if (std::abs(s.Y() - e.Y()) <= meet && e.X() > s.X() && std::abs(std::remainder(s.X() - u1, turnU)) <= meet &&
                            std::abs(std::remainder(s.Y() - v1, turnV)) <= meet) {
                            u1 = s.X();
                            v1 = s.Y();
                            std::swap(pieces[0], pieces[k]);
                            return;
                        }
                    }
                }

                std::vector<Piece> KeptSeams(const TopTools_IndexedDataMapOfShapeListOfShape &holders) const {
                    std::vector<Piece> seams;
                    for (int i = 1; i <= holders.Extent(); ++i) {
                        const TopTools_ListOfShape &two = holders(i);
                        if (two.Extent() != 2)
                            continue;
                        const TopoDS_Face a = TopoDS::Face(two.First()), b = TopoDS::Face(two.Last());
                        if (IsKeptSeam(holders.FindKey(i), a)) {
                            seams.push_back(SeamPiece(holders.FindKey(i), a));
                            seams.push_back(SeamPiece(holders.FindKey(i), b));
                        }
                    }
                    return seams;
                }

                // a face that holds an edge a turn away from its curve on the base's surface goes onto a copy of it: OCC keeps one
                // curve per edge and surface, and took that one for another part's face on the shared surface
                TopoDS_Face FaceOf(const std::vector<std::vector<size_t>> &loops) {
                    std::optional<size_t> outer;
                    for (size_t i = 0; i < loops.size(); ++i)
                        if (SignedArea(loops[i]) > 0.0) {
                            if (outer)
                                throw std::invalid_argument("MergeFaces: " + NamesOf(group) + " meet only at points: they make more than one face");
                            outer = i;
                        }
                    for (const std::vector<size_t> &loop : loops)
                        if (outer && !HasOwn(loop))
                            ShiftNextTo(loop, Mean(loops[*outer]));
                    TopLoc_Location location;
                    // the base face's surface may be trimmed to it (a pipe's torus in quarters): the merged face reaches past it
                    const Handle(Geom_Surface) shared = UntrimmedSurface(BRep_Tool::Surface(base, location));
                    const bool isTurned = std::any_of(pieces.begin(), pieces.end(), [](const Piece &p) { return p.shift.SquareMagnitude() > 0.0; });
                    const Handle(Geom_Surface) s = isTurned ? Handle(Geom_Surface)::DownCast(shared->Copy()) : shared;
                    BRep_Builder builder;
                    TopoDS_Face face;
                    builder.MakeFace(face, s, location, BRep_Tool::Tolerance(base));
                    const std::vector<TopoDS_Edge> placed = Placed(s, location);
                    for (const std::vector<size_t> &loop : loops) {
                        TopoDS_Wire wire;
                        builder.MakeWire(wire);
                        for (size_t k : loop)
                            builder.Add(wire, placed[k]);
                        wire.Closed(true);
                        builder.Add(face, wire);
                    }
                    return TopoDS::Face(face.Oriented(base.Orientation()));
                }

            public:
                CurvedMerge(const std::vector<TopoDS_Face> &group, double tol, BRepTools_ReShape &reshape)
                    : group(group), tol(tol), reshape(reshape), base(BaseOf(group)) {
                    surface.Initialize(base);
                    const Handle(Geom_Surface) s = UntrimmedSurface(BRep_Tool::Surface(base));
                    double u2, v2;
                    s->Bounds(u1, u2, v1, v2);
                    turnU = s->IsUPeriodic() ? s->UPeriod() : s->IsUClosed() ? u2 - u1 : 0.0;
                    turnV = s->IsVPeriodic() ? s->VPeriod() : s->IsVClosed() ? v2 - v1 : 0.0;
                    meet = 1e-6 * std::max({turnU, turnV, 1.0});
                    MapOntoBase();
                }

                TopoDS_Face Face(const TopTools_IndexedDataMapOfShapeListOfShape &holders) {
                    for (const TopoDS_Face &f : group)
                        for (TopExp_Explorer e(f, TopAbs_EDGE); e.More(); e.Next())
                            if (holders.FindFromKey(e.Current()).Extent() == 1)
                                pieces.push_back(PieceOf(TopoDS::Edge(e.Current()), f));
                    const size_t border = pieces.size();
                    const bool whole = border == 0;
                    if (whole)
                        SeamLinesAlongEdges(holders);
                    const std::vector<Piece> seams = KeptSeams(holders);
                    std::optional<std::vector<std::vector<size_t>>> chained = whole ? std::nullopt : Loops();
                    if (!chained && !seams.empty()) {
                        pieces.insert(pieces.end(), seams.begin(), seams.end());
                        round = true;
                        if (whole)
                            StartAtCrossing();
                        chained = Loops();
                    }
                    if (!chained)
                        chained = LoopsWithSeamLinesAlongEdges(holders, border, whole);
                    if (!chained)
                        throw std::invalid_argument("MergeFaces: the border of " + NamesOf(group) + " does not close on the surface (seams "
                                                    "that do not line up); this version merges faces whose seams line up");
                    return FaceOf(*chained);
                }
        };

        // the faces of a valid solid do not overlap, so their outline is the edges only one of them holds: the same OCC edges,
        // which the faces around keep (nothing moves); inner gets the vertices of the edges between two faces of the group
        TopoDS_Face MergedFace(const std::vector<TopoDS_Face> &group, double tol, TopTools_IndexedMapOfShape &inner, BRepTools_ReShape &reshape,
                               double &toleranceTimesLength) {
            const TopTools_IndexedDataMapOfShapeListOfShape holders = HoldersOf(group);
            CheckTouching(group, holders);
            for (int i = 1; i <= holders.Extent(); ++i)
                if (holders(i).Extent() == 2) {
                    TopExp::MapShapes(holders.FindKey(i), TopAbs_VERTEX, inner);
                    toleranceTimesLength += BRep_Tool::Tolerance(TopoDS::Edge(holders.FindKey(i))) * MassOf(holders.FindKey(i)).mass;
                }
            // on the group's plane where it holds one (a free-form face beside it lies on it)
            const std::optional<TopoDS_Face> flat = FlatOf(group);
            const TopoDS_Face face = flat ? FaceOnPlane(group, *flat, BorderOf(group, holders), tol) : CurvedMerge(group, tol, reshape).Face(holders);
            for (const TopoDS_Face &f : group)
                if (netgen::OCCGeometry::HaveProperties(f))
                    netgen::OCCGeometry::GetProperties(face).Merge(netgen::OCCGeometry::GetProperties(f));
            if (const std::string id = IdOf(group.front()); !id.empty())
                SetIdOf(face, id);
            return face;
        }

        bool IsOneLine(const TopoDS_Edge &a, const TopoDS_Edge &b, const TopoDS_Vertex &far, double tol) {
            const BRepAdaptor_Curve ca(a), cb(b);
            double t0, t1;
            if (ca.GetType() != GeomAbs_Line || cb.GetType() != GeomAbs_Line || !BRep_Tool::Curve(a, t0, t1)->IsKind(STANDARD_TYPE(Geom_Line)))
                return false;
            return ca.Line().Distance(BRep_Tool::Pnt(far)) <= tol &&
                   ca.Line().Direction().XYZ().Crossed(cb.Line().Direction().XYZ()).Modulus() * ExtentOf(b) <= tol;
        }

        bool IsSameFaces(const TopTools_ListOfShape &a, const TopTools_ListOfShape &b) {
            return a.Extent() == 2 && b.Extent() == 2 && (a.First().IsSame(b.First()) || a.First().IsSame(b.Last())) &&
                   (a.Last().IsSame(b.First()) || a.Last().IsSame(b.Last()));
        }

        // two pieces of one face's seam (the face on both their sides): a cylinder merged from pieces stacked along it kept a
        // seam of three edges, and OCC's chamfer of its rims left wires open
        bool IsOneSeam(const TopoDS_Edge &a, const TopTools_ListOfShape &facesOfA, const TopoDS_Edge &b, const TopTools_ListOfShape &facesOfB) {
            return facesOfA.Extent() == 1 && facesOfB.Extent() == 1 && facesOfA.First().IsSame(facesOfB.First()) &&
                   BRep_Tool::IsClosed(a, TopoDS::Face(facesOfA.First())) && BRep_Tool::IsClosed(b, TopoDS::Face(facesOfB.First()));
        }

        TopoDS_Vertex OtherEnd(const TopoDS_Edge &e, const TopoDS_Vertex &v) {
            TopoDS_Vertex first, last;
            TopExp::Vertices(e, first, last);
            return first.IsSame(v) ? last : first;
        }

        // a's line and its curves on its faces run on to b's far end: a copy of a, its range widened (a line's curves on a plane
        // or a cylinder are lines with the same parameter, so they run on as well)
        TopoDS_Edge JoinedEdge(const TopoDS_Edge &a, const TopoDS_Edge &b, const TopoDS_Vertex &at) {
            const TopoDS_Edge forward = TopoDS::Edge(a.Oriented(TopAbs_FORWARD));
            TopoDS_Vertex first, last;
            TopExp::Vertices(forward, first, last);
            const TopoDS_Vertex far = OtherEnd(b, at);
            double t0, t1;
            const Handle(Geom_Curve) line = BRep_Tool::Curve(forward, t0, t1);
            const double t = ElCLib::Parameter(Handle(Geom_Line)::DownCast(line)->Lin(), BRep_Tool::Pnt(far));
            TopoDS_Edge joined = TopoDS::Edge(forward.EmptyCopied());
            BRep_Builder builder;
            const bool atEnd = last.IsSame(at);
            builder.Add(joined, (atEnd ? first : far).Oriented(TopAbs_FORWARD));
            builder.Add(joined, (atEnd ? far : last).Oriented(TopAbs_REVERSED));
            builder.Range(joined, atEnd ? t0 : t, atEnd ? t : t1);
            if (netgen::OCCGeometry::HaveProperties(a))
                netgen::OCCGeometry::GetProperties(joined) = netgen::OCCGeometry::GetProperties(a);
            if (const std::string id = IdOf(a); !id.empty())
                SetIdOf(joined, id);
            return joined;
        }

        // the faces, shells and solids the reshape builds anew keep the ids and properties of those they replace
        TopoDS_Shape Reshaped(BRepTools_ReShape &reshape, const TopoDS_Shape &shape) {
            const TopoDS_Shape out = reshape.Apply(shape);
            PropagateProperties(*reshape.History(), shape);
            return out;
        }

        // at a vertex the merge left with two lines on one carrier between the same two faces, or two pieces of one seam, the
        // lines become one edge; only at the ends of the edges the merge removed, so the rest of the part keeps its edges
        TopoDS_Shape JoinedLines(const TopoDS_Shape &shape, const TopTools_IndexedMapOfShape &at, double tol) {
            TopTools_IndexedDataMapOfShapeListOfShape edgesAt, facesOf;
            TopExp::MapShapesAndUniqueAncestors(shape, TopAbs_VERTEX, TopAbs_EDGE, edgesAt);
            TopExp::MapShapesAndUniqueAncestors(shape, TopAbs_EDGE, TopAbs_FACE, facesOf);
            BRepTools_ReShape reshape;
            TopTools_MapOfShape joined;
            for (int i = 1; i <= at.Extent(); ++i) {
                if (!edgesAt.Contains(at(i)) || edgesAt.FindFromKey(at(i)).Extent() != 2)
                    continue;
                const TopoDS_Vertex v = TopoDS::Vertex(at(i));
                const TopoDS_Edge a = TopoDS::Edge(edgesAt.FindFromKey(v).First()), b = TopoDS::Edge(edgesAt.FindFromKey(v).Last());
                const TopTools_ListOfShape &facesOfA = facesOf.FindFromKey(a), &facesOfB = facesOf.FindFromKey(b);
                if (joined.Contains(a) || joined.Contains(b) || !IsOneLine(a, b, OtherEnd(b, v), tol) ||
                    !(IsSameFaces(facesOfA, facesOfB) || IsOneSeam(a, facesOfA, b, facesOfB)))
                    continue;
                reshape.Replace(a.Oriented(TopAbs_FORWARD), JoinedEdge(a, b, v));
                reshape.Remove(b);
                joined.Add(a);
                joined.Add(b);
            }
            if (joined.IsEmpty())
                return shape;
            return JoinedLines(Reshaped(reshape, shape), at, tol);
        }

        int BorderEdges(const TopoDS_Shape &s) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, owners);
            int border = 0;
            for (int i = 1; i <= owners.Extent(); ++i)
                border += owners(i).Extent() == 1 && !BRep_Tool::Degenerated(TopoDS::Edge(owners.FindKey(i)));
            return border;
        }

        std::string RefusedParts(const TopoDS_Shape &shape) {
            const BRepCheck_Analyzer analyzer(shape);
            const auto IsRefused = [](const BRepCheck_ListOfStatus &statuses) {
                for (const BRepCheck_Status s : statuses)
                    if (s != BRepCheck_NoError)
                        return true;
                return false;
            };
            const std::tuple<TopAbs_ShapeEnum, const char *, const char *> kinds[] = {
                {TopAbs_SOLID, "solid", "solids"}, {TopAbs_SHELL, "shell", "shells"}, {TopAbs_FACE, "face", "faces"},
                {TopAbs_WIRE, "wire", "wires"},    {TopAbs_EDGE, "edge", "edges"},     {TopAbs_VERTEX, "vertex", "vertices"}};
            std::string text;
            for (const auto &[kind, one, many] : kinds) {
                TopTools_IndexedMapOfShape parts;
                TopExp::MapShapes(shape, kind, parts);
                int refused = 0;
                for (int i = 1; i <= parts.Extent(); ++i) {
                    const Handle(BRepCheck_Result) &result = analyzer.Result(parts(i));
                    if (result.IsNull())
                        continue;
                    bool isRefused = IsRefused(result->Status());
                    for (result->InitContextIterator(); !isRefused && result->MoreShapeInContext(); result->NextShapeInContext())
                        isRefused = IsRefused(result->StatusOnShape());
                    refused += isRefused ? 1 : 0;
                }
                if (refused > 0)
                    text += (text.empty() ? "" : ", ") + std::to_string(refused) + " " + (refused == 1 ? one : many);
            }
            return text;
        }

        // slack: what the removed edges' tolerance lets the size differ by (each face may hold such an edge up to its
        // tolerance off the others: a loose file's B-spline edges of 2.7e-4), never more than 1e-6 of the size: a merge that
        // loses more is wrong however loose the file
        // the size of a part whose own edges are loose moves with any change of the faces round them (a crossed tube's
        // edges of tolerance 29.75 on a part 50 across: OCC's volume moved 0.08 % with a merge that left every face's share
        // on a fine mesh as it was), so a change within their blur says nothing about the merge
        std::optional<TopoDS_Edge> LoosestEdgeBlurring(const TopoDS_Shape &part, double change) {
            TopTools_IndexedMapOfShape edges;
            TopExp::MapShapes(part, TopAbs_EDGE, edges);
            const double size = LargestCoordinate(part);
            double blur = 0.0;
            std::optional<TopoDS_Edge> loosest;
            for (int i = 1; i <= edges.Extent(); ++i) {
                const TopoDS_Edge e = TopoDS::Edge(edges(i));
                blur += BRep_Tool::Tolerance(e) * MassOf(e).mass * size;
                if (!loosest || BRep_Tool::Tolerance(e) > BRep_Tool::Tolerance(*loosest))
                    loosest = e;
            }
            return blur >= change ? loosest : std::nullopt;
        }

        void CheckMerged(const TopoDS_Shape &before, const TopoDS_Shape &after, const std::string &faces, double loose) {
            const std::string what = "MergeFaces: merging " + faces;
            if (!BRepCheck_Analyzer(after).IsValid()) {
                if (!BRepCheck_Analyzer(before).IsValid())
                    throw std::runtime_error("MergeFaces: OCC's check refuses the shape as given (" + RefusedParts(before) +
                                             "), so no merge can pass it; the faces stay as they were");
                throw std::runtime_error(what + " gives a shape OCC's check finds invalid; the faces stay as they were");
            }
            if (BorderEdges(after) > BorderEdges(before))
                throw std::runtime_error(what + " opens the shell; the faces stay as they were");
            const double v0 = MassOf(before).mass, v1 = MassOf(after).mass;
            const double slack = std::min(loose, 1e-6 * std::abs(v0));
            // a free-form face's size is integrated to a relative error (OCC's adaptive rule), the merged one's as well
            const double error = 2.0 * std::max(MassRelativeError(before), MassRelativeError(after)) * std::abs(v0);
            if (std::abs(v1 - v0) <= Tol(std::abs(v0)) + error + slack || IsSameMassByAdaptiveRule(before, after, slack))
                return;
            if (const std::optional<TopoDS_Edge> e = LoosestEdgeBlurring(before, std::abs(v1 - v0)))
                throw std::invalid_argument(what + " changes OCC's size of the part from " + NumberText(v0) + " to " + NumberText(v1) +
                                            ", within what its loose edges blur (the loosest " + NameOf(*e, "edge") + " of tolerance " +
                                            NumberText(BRep_Tool::Tolerance(*e)) +
                                            "): the part's edges are too loose to check the merge; the faces stay as they were");
            throw std::runtime_error(what + " changes the size from " + NumberText(v0) + " to " + NumberText(v1) + "; the faces stay as they were");
        }

    }

    std::string NamesOf(const std::vector<TopoDS_Face> &group) {
        std::string names;
        for (size_t k = 0; k < std::min<size_t>(group.size(), 3); ++k)
            names += (names.empty() ? "" : ", ") + NameOf(group[k], "face");
        return group.size() > 3 ? names + " and " + std::to_string(group.size() - 3) + " more" : names;
    }

    // size: the whole part's largest coordinate; OCC computed the faces' corners with the part and the tools it was made with
    bool IsOnOneSurface(const TopoDS_Face &a, const TopoDS_Face &b, double size) {
        const double tol = Tol(size);
        // without the faces' (u, v) bounds, which nothing here reads: each would walk all its face's edges (a plate's top with
        // many holes, once per pad edge beside it)
        const BRepAdaptor_Surface sa(a, false), sb(b, false);
        if (IsAnalytic(sa) != IsAnalytic(sb))
            return IsAnalytic(sa) ? IsOnSurfaceFacingAlike(b, a, tol) : IsOnSurfaceFacingAlike(a, b, tol);
        // against the larger face's plane, the better fixed; faces facing apart, or each with a corner off the other's plane, pass
        // neither and are answered without measuring them (a plate's top with many holes beside every pad's side)
        if (sa.GetType() == GeomAbs_Plane && sb.GetType() == GeomAbs_Plane) {
            const gp_Pln pa = *FlatPlaneOf(a), pb = *FlatPlaneOf(b);
            if (pa.Axis().Direction().Dot(pb.Axis().Direction()) <= 0.0 || (IsCornerOff(a, pb, tol) && IsCornerOff(b, pa, tol)))
                return false;
            return ExtentOf(b) > ExtentOf(a) ? IsOnPlane(a, pb, tol) : IsOnPlane(b, pa, tol);
        }
        if (sa.GetType() == GeomAbs_Plane)
            return IsOnPlane(b, *FlatPlaneOf(a), tol);
        // a free-form surface's (u, v) set its normal: a copy mapped with one direction reversed (its body turned over) faces
        // the other way, so the faces' senses compare through the map
        if (!IsAnalytic(sa)) {
            const std::optional<UVMap> m = SurfaceMap(sa, sb, size, tol);
            return m && (IsOutwardAway(a, sa) == IsOutwardAway(b, sb)) != m->IsTurnedOver();
        }
        return IsSameSurface(sa, sb, size, tol) && IsOutwardAway(a, sa) == IsOutwardAway(b, sb);
    }

    std::vector<std::vector<TopoDS_Face>> FacesOnOneSurface(const TopoDS_Shape &shape) {
        TopTools_IndexedMapOfShape faces;
        TopExp::MapShapes(shape, TopAbs_FACE, faces);
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndUniqueAncestors(shape, TopAbs_EDGE, TopAbs_FACE, owners);
        DisjointSets sets((size_t)faces.Extent());
        const std::vector<std::pair<size_t, size_t>> apart = ApartAtContacts(faces, owners);
        const double size = LargestCoordinate(shape);
        for (int i = 1; i <= owners.Extent(); ++i) {
            if (owners(i).Extent() != 2)
                continue;
            const size_t a = (size_t)faces.FindIndex(owners(i).First()) - 1, b = (size_t)faces.FindIndex(owners(i).Last()) - 1;
            if (!IsKeptApart(sets, apart, a, b) && IsOnOneSurface(TopoDS::Face(owners(i).First()), TopoDS::Face(owners(i).Last()), size))
                sets.Join(a, b);
        }
        std::vector<std::vector<TopoDS_Face>> joined((size_t)faces.Extent()), groups;
        for (int i = 1; i <= faces.Extent(); ++i)
            joined[sets.Find((size_t)i - 1)].push_back(TopoDS::Face(faces(i)));
        const double tol = Tol(size);
        for (size_t k = 0; k < joined.size(); ++k) {
            if (joined[k].size() < 2)
                continue;
            std::vector<std::vector<TopoDS_Face>> parts = PartsOnGroupPlane(joined[k], owners, tol);
            if (parts.size() == 1 && parts.front().size() == joined[k].size())
                groups.push_back(std::move(joined[k]));
            else
                joined.insert(joined.end(), std::make_move_iterator(parts.begin()), std::make_move_iterator(parts.end()));
        }
        return groups;
    }

    // each group of faces on one surface becomes one face; nothing else changes. A new shape: the given one and its edges stay
    // as they were (OCC's merge changed shared edges in place)
    TopoDS_Shape MergedFaces(const TopoDS_Shape &shape, const std::vector<std::vector<TopoDS_Face>> &groups) {
        const double tol = Tol(LargestCoordinate(shape));
        TopTools_IndexedDataMapOfShapeListOfShape owners;
        TopExp::MapShapesAndUniqueAncestors(shape, TopAbs_EDGE, TopAbs_FACE, owners);
        BRepTools_ReShape reshape;
        TopTools_IndexedMapOfShape inner;
        double toleranceTimesLength = 0.0;
        std::string names;
        size_t merges = 0;
        for (const std::vector<TopoDS_Face> &group : groups) {
            if (group.size() < 2)
                continue;
            if (IsAcrossContact(group, owners))
                throw std::invalid_argument("MergeFaces: " + NamesOf(group) +
                                            " hold an edge that other faces hold too, where the part touches itself; merged, the contact would have "
                                            "no edge");
            reshape.Replace(group.front(), MergedFace(group, tol, inner, reshape, toleranceTimesLength));
            for (size_t k = 1; k < group.size(); ++k)
                reshape.Remove(group[k]);
            if (++merges <= 3)
                names += (names.empty() ? "" : "; ") + NamesOf(group);
        }
        if (merges == 0)
            return shape;
        if (merges > 3)
            names += "; and " + std::to_string(merges - 3) + " more groups";
        const TopoDS_Shape merged = JoinedLines(Reshaped(reshape, shape), inner, tol);
        CheckMerged(shape, merged, names, toleranceTimesLength * LargestCoordinate(shape));
        return merged;
    }

    // a merge its check refuses leaves the faces as they were (item 3): the shape is right either way
    TopoDS_Shape FacesMerged(const TopoDS_Shape &shape) {
        if (!config::state->occ_fuse_merge_faces)
            return shape;
        const std::vector<std::vector<TopoDS_Face>> groups = FacesOnOneSurface(shape);
        if (groups.empty())
            return shape;
        try {
            return MergedFaces(shape, groups);
        } catch (const std::exception &) {
            return shape;
        }
    }

    TopoDS_Shape FacesMergedOnImport(const TopoDS_Shape &shape, const std::string &call) {
        const std::vector<std::vector<TopoDS_Face>> groups = FacesOnOneSurface(shape);
        if (groups.empty())
            return shape;
        try {
            return MergedFaces(shape, groups);
        } catch (const std::exception &e) {
            Warning() << call << ": the faces stay as read; " << e.what();
            return shape;
        }
    }

}
