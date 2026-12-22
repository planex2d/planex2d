// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/slabs.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <exception>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Ax3.hxx>
#include <gp_Trsf.hxx>

#include "planex/boolean/snap.hpp"
#include "planex/core/axissystem.hpp"
#include "planex/core/config.hpp"
#include "planex/core/timer.hpp"
#include "planex/core/disjointsets.hpp"
#include "planex/curves/circle.hpp"
#include "planex/curves/line.hpp"
#include "planex/integrations/netgenocc/convert.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/plane.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"
#include "planex/integrations/netgenocc/project.hpp"
#include "planex/integrations/netgenocc/stack.hpp"
#include "planex/shape/shapeops.hpp"

namespace planex2d {

    namespace {

        struct SolidFaces {
            TopoDS_Shape solid;
            std::vector<TopoDS_Face> faces;
            std::vector<Handle(BRepAdaptor_Surface)> surfaces;
        };

        bool IsAlong(const gp_Dir &a, const gp_Dir &d) { return a.IsParallel(d, Precision::Angular()); }

        bool IsLevel(const BRepAdaptor_Surface &s, const gp_Dir &d) { return s.GetType() == GeomAbs_Plane && IsAlong(s.Plane().Axis().Direction(), d); }

        bool IsWall(const BRepAdaptor_Surface &s, const gp_Dir &d) {
            switch (s.GetType()) {
                case GeomAbs_Plane:
                    return s.Plane().Axis().Direction().IsNormal(d, Precision::Angular());
                case GeomAbs_Cylinder:
                    return IsAlong(s.Cylinder().Axis().Direction(), d);
                case GeomAbs_SurfaceOfExtrusion:
                    return IsAlong(s.Direction(), d);
                default:
                    return false;
            }
        }

        double HeightOf(const BRepAdaptor_Surface &level, const gp_Dir &d) { return level.Plane().Location().XYZ().Dot(d.XYZ()); }

        std::vector<double> Merged(std::vector<double> heights, double q) {
            std::sort(heights.begin(), heights.end());
            std::vector<double> out;
            for (double h : heights)
                if (out.empty() || h - out.back() > q)
                    out.push_back(h);
            return out;
        }

        size_t IndexOf(const std::vector<double> &z, double h, double q) {
            return (size_t)(std::lower_bound(z.begin(), z.end(), h - q) - z.begin());
        }

        std::optional<std::vector<double>> LevelsAlong(const std::vector<SolidFaces> &solids, const gp_Dir &d, double q) {
            std::vector<double> heights;
            for (const SolidFaces &s : solids)
                for (const Handle(BRepAdaptor_Surface) &f : s.surfaces) {
                    if (IsLevel(*f, d))
                        heights.push_back(HeightOf(*f, d));
                    else if (!IsWall(*f, d))
                        return std::nullopt;
                }
            return Merged(std::move(heights), q);
        }

        std::optional<std::pair<gp_Dir, std::vector<double>>> DirectionOf(const std::vector<SolidFaces> &solids, double q) {
            std::vector<gp_Dir> tried;
            std::optional<std::pair<gp_Dir, std::vector<double>>> best;
            for (const Handle(BRepAdaptor_Surface) &s : solids.front().surfaces) {
                if (s->GetType() != GeomAbs_Plane)
                    continue;
                const gp_Dir d = s->Plane().Axis().Direction();
                if (std::ranges::any_of(tried, [&](const gp_Dir &t) { return IsAlong(t, d); }))
                    continue;
                tried.push_back(d);
                std::optional<std::vector<double>> z = LevelsAlong(solids, d, q);
                if (z && (!best || z->size() < best->second.size()))
                    best = std::pair{d, std::move(*z)};
            }
            return best;
        }

        // a level's 2D edge's id holds the index of the wall it borders in the sources
        std::string WallTag(size_t source) { return "\x1f" + std::to_string(source); }
        std::optional<size_t> WallOf(const Edge &e) {
            const Properties &p = PropsOf(e);
            if (!p || !p->id || p->id->size() < 2 || (*p->id)[0] != '\x1f')
                return std::nullopt;
            return (size_t)std::stoul(p->id->substr(1));
        }

        bool IsSameRegion(const Shape &a, const Shape &b) {
            if (a.Empty() || b.Empty())
                return a.Empty() && b.Empty();
            return Subtract(ShapeList{a, b}).Empty() && Subtract(ShapeList{b, a}).Empty();
        }

        bool IsInside(const Bnd_Box &in, const Bnd_Box &out) {
            double a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, b5;
            in.Get(a0, a1, a2, a3, a4, a5);
            out.Get(b0, b1, b2, b3, b4, b5);
            return a0 >= b0 && a1 >= b1 && a2 >= b2 && a3 <= b3 && a4 <= b4 && a5 <= b5;
        }

        void Renumbered(const TopoDS_Shape &shape) {
            TopTools_IndexedMapOfShape faces;
            TopExp::MapShapes(shape, TopAbs_FACE, faces);
            std::map<std::string, TopTools_ListOfShape> byId;
            for (int k = 1; k <= faces.Extent(); ++k)
                if (const std::string id = IdOf(faces(k)); !id.empty())
                    byId[id].Append(faces(k));
            for (const auto &[id, list] : byId)
                if (list.Extent() > 1) {
                    for (const TopoDS_Shape &f : list)
                        ClearIdsOf(f);
                    PassId(id, list);
                }
        }

        // a seam counts twice in its one face
        bool IsEachShellClosed(const TopoDS_Shape &shape) {
            for (TopExp_Explorer s(shape, TopAbs_SHELL); s.More(); s.Next()) {
                TopTools_DataMapOfShapeInteger uses, balance;
                for (TopExp_Explorer e(s.Current(), TopAbs_EDGE); e.More(); e.Next()) {
                    const int way = e.Current().Orientation() == TopAbs_FORWARD ? 1 : -1;
                    if (int *n = uses.ChangeSeek(e.Current())) {
                        ++*n;
                        balance.ChangeFind(e.Current()) += way;
                    } else {
                        uses.Bind(e.Current(), 1);
                        balance.Bind(e.Current(), way);
                    }
                }
                for (TopTools_DataMapOfShapeInteger::Iterator u(uses); u.More(); u.Next())
                    if (u.Value() != 2 || balance.Find(u.Key()) != 0)
                        return false;
            }
            return true;
        }

        // the divergence theorem with the field (x . d) d, which the walls along d carry none of: a solid's volume integral over
        // curved walls cost more than OCC's full check
        double VolumeAlong(const TopoDS_Shape &shape, const gp_Dir &d) {
            double volume = 0.0;
            for (TopExp_Explorer f(shape, TopAbs_FACE); f.More(); f.Next()) {
                const TopoDS_Face &face = TopoDS::Face(f.Current());
                const BRepAdaptor_Surface s(face, false);
                if (IsLevel(s, d))
                    volume += HeightOf(s, d) * OutwardNormalOf(s.Plane(), face).XYZ().Dot(d.XYZ()) * MassOf(face).mass;
            }
            return volume;
        }

        Shape UnionOf(const ShapeList &l, const AxisSystem &axes) { return l.empty() ? Shape(axes) : l.size() == 1 ? l.front() : Unify(l); }
        Shape United(const Shape &a, const Shape &b) { return a.Empty() ? b : b.Empty() ? a : Unify(ShapeList{a, b}); }
        Shape Without(const Shape &a, const Shape &b) { return a.Empty() || b.Empty() ? a : Subtract(ShapeList{a, b}); }
        Shape Common(const Shape &a, const Shape &b) { return a.Empty() ? a : b.Empty() ? b : Intersect(ShapeList{a, b}); }

        bool AreApart(const std::vector<TopoDS_Face> &faces) {
            TopTools_MapOfShape seen;
            for (const TopoDS_Face &f : faces) {
                TopTools_IndexedMapOfShape edges;
                TopExp::MapShapes(f, TopAbs_EDGE, edges);
                for (int k = 1; k <= edges.Extent(); ++k)
                    if (!seen.Add(edges(k)))
                        return false;
            }
            return true;
        }

        class SlabBuild {
            private:
                struct LevelFace {
                    Shape region;
                    size_t source;
                };

                const std::vector<SolidFaces> &solids;
                const std::vector<size_t> &partOf;
                const size_t parts;
                const BooleanOp op;
                const gp_Dir d;
                const std::vector<double> &z;
                const double q;
                const AxisSystem axes;
                std::vector<TopoDS_Face> sources;
                std::vector<size_t> solidOf;
                TopTools_DataMapOfShapeInteger sourceIndex;
                std::vector<std::vector<LevelFace>> levelFaces;
                std::vector<ShapeList> sections;
                std::vector<TopoDS_Face> made;
                // SIZE_MAX: none
                std::vector<size_t> madeFrom;

                Shape LevelRegion(size_t source, const TopTools_IndexedDataMapOfShapeListOfShape &facesOf) const {
                    SlabCounts &counts = SlabCounted();
                    auto t = std::chrono::steady_clock::now();
                    std::vector<TopoDS_Edge> edges;
                    Wire w = ProjectedFaceEdges(sources[source], axes, &edges);
                    counts.projectSeconds += SecondsSince(t);
                    for (size_t j = 0; j < w.Size(); ++j)
                        for (const TopoDS_Shape &f : facesOf.FindFromKey(edges[j]))
                            if (!f.IsSame(sources[source])) {
                                const std::string tag = WallTag((size_t)sourceIndex.Find(f));
                                SetProps(w[j], ChangedProperties(PropsOf(w[j]), [&](ShapeProperties &x) { x.id = tag; }));
                                break;
                            }
                    t = std::chrono::steady_clock::now();
                    Shape region(InitialClean(w), nullptr);
                    counts.cleanSeconds += SecondsSince(t);
                    return region;
                }

                bool Read(size_t s) {
                    const SolidFaces &solid = solids[s];
                    TopTools_IndexedDataMapOfShapeListOfShape facesOf;
                    TopExp::MapShapesAndAncestors(solid.solid, TopAbs_EDGE, TopAbs_FACE, facesOf);
                    std::vector<ShapeList> up(z.size()), down(z.size());
                    const size_t first = (size_t)sourceIndex.Find(solid.faces.front());
                    for (size_t k = 0; k < solid.faces.size(); ++k)
                        if (IsLevel(*solid.surfaces[k], d)) {
                            const bool isUp = OutwardNormalOf(solid.surfaces[k]->Plane(), solid.faces[k]).XYZ().Dot(d.XYZ()) > 0.0;
                            const size_t j = IndexOf(z, HeightOf(*solid.surfaces[k], d), q);
                            Shape region = LevelRegion(first + k, facesOf);
                            (isUp ? up : down)[j].push_back(region);
                            levelFaces[j].push_back({std::move(region), first + k});
                        }
                    const auto t = std::chrono::steady_clock::now();
                    ShapeList of;
                    Shape r(axes);
                    for (size_t j = 0; j < z.size(); ++j) {
                        if (!up[j].empty()) {
                            if (r.Empty())
                                return false;
                            r = Subtract(ShapeList{r, Unify(up[j])});
                        }
                        if (!down[j].empty())
                            r = r.Empty() ? Unify(down[j]) : Unify(ShapeList{r, Unify(down[j])});
                        if (j + 1 < z.size())
                            of.push_back(r);
                    }
                    sections[s] = std::move(of);
                    SlabCounted().sectionsSeconds += SecondsSince(t);
                    return r.Empty();
                }

                Shape Combined(size_t j) const {
                    std::vector<ShapeList> of(parts);
                    for (size_t s = 0; s < sections.size(); ++s)
                        if (!sections[s][j].Empty())
                            of[partOf[s]].push_back(sections[s][j]);
                    const auto United = [&](const ShapeList &l) { return l.empty() ? Shape(axes) : l.size() == 1 ? l.front() : Unify(l); };
                    if (op == BooleanOp::Union) {
                        ShapeList all;
                        for (const ShapeList &l : of)
                            all.insert(all.end(), l.begin(), l.end());
                        return United(all);
                    }
                    if (op == BooleanOp::Difference) {
                        ShapeList cut{United(of[0])};
                        if (cut.front().Empty())
                            return cut.front();
                        for (size_t i = 1; i < parts; ++i)
                            cut.insert(cut.end(), of[i].begin(), of[i].end());
                        return cut.size() == 1 ? cut.front() : Subtract(cut);
                    }
                    ShapeList common;
                    for (const ShapeList &l : of) {
                        if (l.empty())
                            return Shape(axes);
                        common.push_back(United(l));
                    }
                    return Intersect(common);
                }

                std::pair<std::pair<double, double>, BBox> SpanOf(const TopoDS_Shape &shape) const {
                    Bnd_Box box;
                    BRepBndLib::Add(shape, box);
                    double x[2], y[2], w[2];
                    box.Get(x[0], y[0], w[0], x[1], y[1], w[1]);
                    std::pair<double, double> heights{INFINITY, -INFINITY};
                    BBox flat;
                    for (int k = 0; k < 8; ++k) {
                        const Vector3 p{x[k & 1], y[(k >> 1) & 1], w[(k >> 2) & 1]};
                        heights = {std::min(heights.first, axes.Height(p)), std::max(heights.second, axes.Height(p))};
                        flat.Grow(axes.ToHV(p));
                    }
                    return {heights, flat};
                }

                Shape Around(const TopoDS_Edge &e, double g) const {
                    const BRepAdaptor_Curve c(e);
                    if (c.GetType() == GeomAbs_Line) {
                        const Vertex a = axes.ToHV(Vector3Of(c.Value(c.FirstParameter()).XYZ())), b = axes.ToHV(Vector3Of(c.Value(c.LastParameter()).XYZ()));
                        if (Norm(b - a) > g) {
                            const Vertex u = Normalized(b - a) * g, n{-u.y, u.x};
                            const Vertex corners[4] = {a - u - n, b + u - n, b + u + n, a - u + n};
                            Wire w(axes);
                            for (size_t k = 0; k < 4; ++k)
                                w.Add(Line(corners[k], corners[(k + 1) % 4]));
                            return Shape(w, nullptr);
                        }
                    }
                    if (c.GetType() == GeomAbs_Circle && IsAlong(c.Circle().Axis().Direction(), d)) {
                        const Vertex o = axes.ToHV(Vector3Of(c.Circle().Location().XYZ()));
                        const double r = c.Circle().Radius();
                        const auto Disk = [&](double radius) {
                            Wire w(axes);
                            w.Add(Circle(o, radius));
                            return Shape(w, nullptr);
                        };
                        return r > g ? Subtract(ShapeList{Disk(r + g), Disk(r - g)}) : Disk(r + g);
                    }
                    return BoxShape(SpanOf(e).second.Grown(g), axes);
                }

                std::optional<TopoDS_Edge> EdgeAcross(const TopoDS_Face &wall) const {
                    for (TopExp_Explorer e(wall, TopAbs_EDGE); e.More(); e.Next()) {
                        const BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
                        if ((c.GetType() == GeomAbs_Line && c.Line().Direction().IsNormal(d, Precision::Angular())) ||
                            (c.GetType() == GeomAbs_Circle && IsAlong(c.Circle().Axis().Direction(), d)))
                            return TopoDS::Edge(e.Current());
                    }
                    return std::nullopt;
                }

                bool IsClearOfEdges(const SolidFaces &first, const Shape &f, double z0, double z1) const {
                    const double g = 1000.0 * q;
                    const BBox box = f.Box();
                    const auto Meets = [&](const BBox &b, const TopoDS_Edge &e) { return b.Overlaps(box, g) && !Intersect(ShapeList{f, Around(e, g)}).Empty(); };
                    for (size_t k = 0; k < first.faces.size(); ++k) {
                        const TopoDS_Face &face = first.faces[k];
                        if (IsLevel(*first.surfaces[k], d)) {
                            const double h = HeightOf(*first.surfaces[k], d);
                            if (h < z0 - q || h > z1 + q)
                                continue;
                            for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
                                if (Meets(SpanOf(e.Current()).second, TopoDS::Edge(e.Current())))
                                    return false;
                            continue;
                        }
                        const auto [heights, flat] = SpanOf(face);
                        if (heights.second <= z0 + q || heights.first >= z1 - q || !flat.Overlaps(box, g))
                            continue;
                        const std::optional<TopoDS_Edge> across = EdgeAcross(face);
                        if (across ? Meets(flat, *across) : !Intersect(ShapeList{f, BoxShape(flat.Grown(g), axes)}).Empty())
                            return false;
                    }
                    return true;
                }

                std::optional<size_t> FirstSolid() const {
                    if (op == BooleanOp::Intersection)
                        return std::nullopt;
                    std::vector<size_t> facesOf(parts, 0);
                    for (size_t s = 0; s < solids.size(); ++s)
                        facesOf[partOf[s]] += solids[s].faces.size();
                    const size_t first = op == BooleanOp::Union ? (size_t)(std::max_element(facesOf.begin(), facesOf.end()) - facesOf.begin()) : 0;
                    if (std::count(partOf.begin(), partOf.end(), first) != 1)
                        return std::nullopt;
                    return (size_t)(std::find(partOf.begin(), partOf.end(), first) - partOf.begin());
                }

                // the local path reads all but the first part; the whole way after it reads only what is left
                bool ReadAll(size_t skipped) {
                    if (sources.empty())
                        for (size_t s = 0; s < solids.size(); ++s)
                            for (const TopoDS_Face &f : solids[s].faces) {
                                sourceIndex.Bind(f, (int)sources.size());
                                sources.push_back(f);
                                solidOf.push_back(s);
                            }
                    for (size_t s = 0; s < solids.size(); ++s)
                        if (s != skipped && sections[s].empty() && !Read(s))
                            return false;
                    return true;
                }

                std::optional<size_t> LevelFaceAt(size_t first, size_t k, const Vertex &p) const {
                    const gp_Pnt at(ToOCC(axes.ToXYZ(p) + Vector3Of(d.XYZ()) * z[k]));
                    const SolidFaces &s = solids[first];
                    for (size_t f = 0; f < s.faces.size(); ++f)
                        if (IsLevel(*s.surfaces[f], d) && std::abs(HeightOf(*s.surfaces[f], d) - z[k]) <= q &&
                            BRepClass_FaceClassifier(s.faces[f], at, Precision::Confusion()).State() == TopAbs_IN)
                            return f;
                    return std::nullopt;
                }

                // lost: interface faces at its height, apart from each other
                std::vector<TopoDS_Face> LevelWithout(const TopoDS_Face &face, const std::vector<TopoDS_Face> &lost) const {
                    const gp_Ax3 frame = BRepAdaptor_Surface(face, false).Plane().Position();
                    // an interface piece's outer loop runs counterclockwise about d, its inner loops clockwise
                    const bool turned = (frame.Direct() ? frame.Direction() : frame.Direction().Reversed()).Dot(d) > 0.0;
                    const TopLoc_Location into = face.Location().Inverted();
                    // OCC's Add turns and moves a part into the face's own frame: the bare face takes the parts as they are stored
                    const auto Add = [](const TopoDS_Face &f, const TopoDS_Shape &part) {
                        TopoDS_Face bare = f;
                        bare.Orientation(TopAbs_FORWARD);
                        bare.Location(TopLoc_Location());
                        BRep_Builder().Add(bare, part);
                    };
                    std::vector<TopoDS_Face> out{TopoDS::Face(face.EmptyCopied())};
                    for (TopoDS_Iterator w(face, false, false); w.More(); w.Next())
                        Add(out.front(), w.Value());
                    for (const TopoDS_Face &piece : lost) {
                        const TopoDS_Wire outer = BRepTools::OuterWire(piece);
                        for (TopoDS_Iterator w(piece); w.More(); w.Next()) {
                            const TopoDS_Shape wire = (turned ? w.Value().Reversed() : w.Value()).Moved(into);
                            if (w.Value().IsSame(outer)) {
                                Add(out.front(), wire);
                                continue;
                            }
                            out.push_back(TopoDS::Face(face.EmptyCopied()));
                            Add(out.back(), wire);
                        }
                    }
                    return out;
                }

                size_t CapSource(double h, const Vertex &p) const {
                    size_t source = SIZE_MAX;
                    for (const LevelFace &f : levelFaces[IndexOf(z, h, q)])
                        if (f.source < source && f.region.Edges().Contains(p))
                            source = f.source;
                    return source;
                }

                // at: top first, as StackedPrisms stacks
                bool Stack(const std::vector<double> &at, std::vector<Shape> slabs) {
                    const size_t n = at.size();
                    static Timer levelsTimer("planex slabs levels"), capsTimer("planex slabs caps");
                    const Cleanup none{.remove_edges_smaller = 0.0, .close_gaps_smaller = 0.0, .remove_free_edges = false, .merge_collinear_closer = 0.0};
                    std::optional<Region> timed(std::in_place, levelsTimer);
                    ShapeList levels;
                    for (size_t i = 0; i < n; ++i) {
                        ShapeList both;
                        if (i > 0 && !slabs[i - 1].Empty())
                            both.push_back(slabs[i - 1]);
                        if (i + 1 < n && !slabs[i].Empty())
                            both.push_back(slabs[i]);
                        levels.push_back(both.empty() ? Shape() : both.size() == 1 ? both.front() : Glue(both));
                    }
                    for (size_t i = 0; i + 1 < n; ++i)
                        if (!slabs[i].Empty()) {
                            ShapeList ends{levels[i], levels[i + 1]};
                            ShareCorners(slabs[i], ends, q, 0.0);
                            levels[i] = std::move(ends[0]);
                            levels[i + 1] = std::move(ends[1]);
                        }
                    std::vector<Interface> interfaces;
                    std::vector<TopTools_DataMapOfShapeInteger> wallAt(n);
                    for (size_t i = 0; i < n; ++i) {
                        interfaces.push_back(InterfaceAt(levels[i], at[i], q, ArcFit{}, SplineFit{}, none));
                        const Wire &w = levels[i].Edges();
                        if (interfaces[i].edgeOf.size() == w.Size())
                            for (size_t k = 0; k < w.Size(); ++k)
                                if (const std::optional<size_t> wall = WallOf(w[k]))
                                    wallAt[i].Bind(interfaces[i].edgeOf[k].edge, (int)*wall);
                    }
                    timed.emplace(capsTimer);
                    for (size_t i = 0; i < n; ++i) {
                        const auto pieces = levels[i].FaceIndices();
                        if (pieces.size() != interfaces[i].caps.size())
                            return false;
                        for (size_t c = 0; c < pieces.size(); ++c) {
                            const std::optional<Vertex> p = levels[i].FaceOf(pieces[c].first, pieces[c].second).Edges().InteriorPoint();
                            if (!p)
                                return false;
                            const bool above = i > 0 && !slabs[i - 1].Empty() && slabs[i - 1].Edges().Contains(*p);
                            const bool below = i + 1 < n && !slabs[i].Empty() && slabs[i].Edges().Contains(*p);
                            if (above == below)
                                continue;
                            made.push_back(below ? interfaces[i].caps[c] : TopoDS::Face(interfaces[i].caps[c].Reversed()));
                            madeFrom.push_back(CapSource(at[i], *p));
                        }
                    }
                    timed.reset();
                    // a wall's bottom edge lies on the slab's own section: the first glued at the level below it
                    for (size_t i = 0; i + 1 < n; ++i)
                        if (!slabs[i].Empty())
                            for (const TopoDS_Face &w : WallsBetween(slabs[i], interfaces, i, at, q, ArcFit{}, SplineFit{}, none)) {
                                size_t from = SIZE_MAX;
                                for (TopExp_Explorer e(w, TopAbs_EDGE); e.More() && from == SIZE_MAX; e.Next())
                                    if (const int *wall = wallAt[i + 1].Seek(e.Current()))
                                        from = (size_t)*wall;
                                made.push_back(w);
                                madeFrom.push_back(from);
                            }
                    return true;
                }

                std::optional<std::vector<std::pair<TopoDS_Solid, size_t>>> Solids(const std::vector<TopoDS_Face> &made, const std::vector<size_t> &madeFrom) const {
                    DisjointSets sets(made.size());
                    TopTools_DataMapOfShapeInteger firstOf;
                    for (size_t k = 0; k < made.size(); ++k)
                        for (TopExp_Explorer e(made[k], TopAbs_EDGE); e.More(); e.Next()) {
                            if (const int *f = firstOf.Seek(e.Current()))
                                sets.Join(k, (size_t)*f);
                            else
                                firstOf.Bind(e.Current(), (int)k);
                        }
                    std::vector<size_t> shellOf(made.size(), SIZE_MAX);
                    std::vector<std::vector<size_t>> shells;
                    for (size_t k = 0; k < made.size(); ++k) {
                        size_t &s = shellOf[sets.Find(k)];
                        if (s == SIZE_MAX) {
                            s = shells.size();
                            shells.emplace_back();
                        }
                        shells[s].push_back(k);
                    }
                    std::vector<Bnd_Box> boxes(shells.size());
                    for (size_t s = 0; s < shells.size(); ++s)
                        for (size_t k : shells[s])
                            BRepBndLib::Add(made[k], boxes[s]);
                    // a cavity or a solid in another's hole goes OCC's way
                    for (size_t a = 0; a < shells.size(); ++a)
                        for (size_t b = 0; b < shells.size(); ++b)
                            if (a != b && IsInside(boxes[a], boxes[b]))
                                return std::nullopt;
                    BRep_Builder builder;
                    std::vector<std::pair<TopoDS_Solid, size_t>> out;
                    for (const std::vector<size_t> &s : shells) {
                        TopoDS_Shell shell;
                        builder.MakeShell(shell);
                        size_t from = SIZE_MAX;
                        for (size_t k : s) {
                            builder.Add(shell, made[k]);
                            if (madeFrom[k] != SIZE_MAX)
                                from = std::min(from, solidOf[madeFrom[k]]);
                        }
                        shell.Closed(true);
                        TopoDS_Solid solid;
                        builder.MakeSolid(solid);
                        builder.Add(solid, shell);
                        out.emplace_back(solid, from);
                    }
                    return out;
                }

                void NameMade() const {
                    for (size_t k = 0; k < made.size(); ++k) {
                        if (madeFrom[k] == SIZE_MAX)
                            continue;
                        const TopoDS_Shape &face = made[k], &source = sources[madeFrom[k]];
                        if (const std::string id = IdOf(source); !id.empty())
                            SetIdOf(face, id);
                        if (netgen::OCCGeometry::HaveProperties(source))
                            netgen::OCCGeometry::GetProperties(face).Merge(netgen::OCCGeometry::GetProperties(source));
                    }
                }

                void NameSolids(const std::vector<std::pair<TopoDS_Solid, size_t>> &built) const {
                    std::vector<TopTools_ListOfShape> of(solids.size());
                    for (const auto &[solid, from] : built)
                        if (from != SIZE_MAX)
                            of[from].Append(solid);
                    for (size_t s = 0; s < solids.size(); ++s) {
                        if (of[s].IsEmpty())
                            continue;
                        if (const std::string id = IdOf(solids[s].solid); !id.empty())
                            PassId(id, of[s]);
                        if (netgen::OCCGeometry::HaveProperties(solids[s].solid))
                            for (const TopoDS_Shape &solid : of[s])
                                netgen::OCCGeometry::GetProperties(solid).Merge(netgen::OCCGeometry::GetProperties(solids[s].solid));
                    }
                }

            public:
                std::string why;
                double volume = 0.0;

                SlabBuild(const std::vector<SolidFaces> &solids, const std::vector<size_t> &partOf, size_t parts, BooleanOp op, const gp_Dir &d,
                          const std::vector<double> &z, double q)
                    : solids(solids), partOf(partOf), parts(parts), op(op), d(d), z(z), q(q), axes(AxesAlong(Vector3{}, Vector3Of(d.XYZ()))),
                      levelFaces(z.size()), sections(solids.size()) {}

                // copies, not located faces: OCC's STEP writer loses the names of faces that carry a location
                template <class Each>
                TopoDS_Shape Placed(const TopoDS_Shape &holder, Each each) {
                    gp_Trsf move;
                    move.SetDisplacement(gp_Ax3(), ToOCC(axes));
                    if (move.Form() == gp_Identity)
                        return holder;
                    BRepBuilderAPI_Transform placed(holder, move, true);
                    const auto Copy = [&](const TopoDS_Shape &s) { return placed.ModifiedShape(s).Oriented(s.Orientation()); };
                    for (TopoDS_Face &f : made)
                        f = TopoDS::Face(Copy(f));
                    each(Copy);
                    return placed.Shape();
                }

                std::optional<TopoDS_Shape> Result() {
                    SlabCounts &counts = SlabCounted();
                    made.clear();
                    madeFrom.clear();
                    volume = 0.0;
                    auto t = std::chrono::steady_clock::now();
                    if (!ReadAll(SIZE_MAX)) {
                        why = "a solid not closed over its levels";
                        return std::nullopt;
                    }
                    counts.readSeconds += SecondsSince(t);
                    t = std::chrono::steady_clock::now();
                    std::vector<double> at{z.back()};
                    std::vector<Shape> slabs;
                    for (size_t j = z.size() - 1; j-- > 0;) {
                        Shape s = Combined(j);
                        if (!slabs.empty() && IsSameRegion(s, slabs.back())) {
                            at.back() = z[j];
                            continue;
                        }
                        slabs.push_back(std::move(s));
                        at.push_back(z[j]);
                    }
                    while (!slabs.empty() && slabs.back().Empty()) {
                        slabs.pop_back();
                        at.pop_back();
                    }
                    if (!slabs.empty() && slabs.front().Empty()) {
                        slabs.erase(slabs.begin());
                        at.erase(at.begin());
                    }
                    BRep_Builder builder;
                    TopoDS_Compound out;
                    builder.MakeCompound(out);
                    if (slabs.empty())
                        return out;
                    for (size_t i = 0; i < slabs.size(); ++i) {
                        volume += slabs[i].Area() * (at[i] - at[i + 1]);
                        slabs[i].Edges().SetAxes(AxisSystem());
                    }
                    counts.combineSeconds += SecondsSince(t);
                    t = std::chrono::steady_clock::now();
                    if (!Stack(at, std::move(slabs))) {
                        why = "a level's piece without an inner point";
                        return std::nullopt;
                    }
                    counts.stackSeconds += SecondsSince(t);
                    t = std::chrono::steady_clock::now();
                    std::optional<std::vector<std::pair<TopoDS_Solid, size_t>>> built = Solids(made, madeFrom);
                    if (!built) {
                        why = "a shell in another's box";
                        return std::nullopt;
                    }
                    for (const auto &[solid, from] : *built)
                        builder.Add(out, solid);
                    const TopoDS_Shape placed = Placed(out, [&](const auto &Copy) {
                        for (auto &[solid, from] : *built)
                            solid = TopoDS::Solid(Copy(solid));
                    });
                    NameMade();
                    NameSolids(*built);
                    counts.solidsSeconds += SecondsSince(t);
                    t = std::chrono::steady_clock::now();
                    const TopoDS_Shape merged = FacesMerged(placed);
                    Renumbered(merged);
                    counts.mergeSeconds += SecondsSince(t);
                    return merged;
                }

                // isIn, material, changed: per slab low - 1 + i, from below the window to above it
                std::optional<TopoDS_Shape> LocalResult() {
                    const std::optional<size_t> first = FirstSolid();
                    if (!first) {
                        why = "no single first part";
                        return std::nullopt;
                    }
                    if (!ReadAll(*first)) {
                        why = "a solid not closed over its levels";
                        return std::nullopt;
                    }
                    const size_t slabs = z.size() - 1;
                    std::vector<Shape> tools(slabs, Shape(axes));
                    size_t low = SIZE_MAX, high = 0;
                    ShapeList all;
                    for (size_t j = 0; j < slabs; ++j) {
                        ShapeList of;
                        for (size_t s = 0; s < solids.size(); ++s)
                            if (s != *first && !sections[s][j].Empty())
                                of.push_back(sections[s][j]);
                        tools[j] = UnionOf(of, axes);
                        if (!tools[j].Empty()) {
                            low = std::min(low, j);
                            high = j;
                            all.push_back(tools[j]);
                        }
                    }
                    if (all.empty()) {
                        why = "no tool";
                        return std::nullopt;
                    }
                    const Shape footprint = UnionOf(all, axes);
                    if (!IsClearOfEdges(solids[*first], footprint, z[low], z[high + 1])) {
                        why = "a tool near a wall or an edge of the first part";
                        return std::nullopt;
                    }
                    const FaceList pieces = footprint.Faces();
                    std::vector<Vertex> inside;
                    for (const Face &f : pieces) {
                        const std::optional<Vertex> p = f.Edges().InteriorPoint();
                        if (!p) {
                            why = "a footprint without an inner point";
                            return std::nullopt;
                        }
                        inside.push_back(*p);
                    }
                    BRepClass3d_SolidClassifier classify(solids[*first].solid);
                    std::vector<std::vector<bool>> isIn(high - low + 3, std::vector<bool>(pieces.size(), false));
                    for (size_t i = 0; i < isIn.size(); ++i) {
                        if (low + i == 0 || low + i > slabs)
                            continue;
                        const double h = 0.5 * (z[low + i - 1] + z[low + i]);
                        for (size_t c = 0; c < pieces.size(); ++c) {
                            classify.Perform(gp_Pnt(ToOCC(axes.ToXYZ(inside[c]) + Vector3Of(d.XYZ()) * h)), Precision::Confusion());
                            if (classify.State() != TopAbs_IN && classify.State() != TopAbs_OUT) {
                                why = "a footprint on the first part's boundary";
                                return std::nullopt;
                            }
                            isIn[i][c] = classify.State() == TopAbs_IN;
                        }
                    }
                    const bool adds = op == BooleanOp::Union;
                    std::vector<Shape> material, changed;
                    for (size_t i = 0; i < isIn.size(); ++i) {
                        ShapeList of;
                        for (size_t c = 0; c < pieces.size(); ++c)
                            if (isIn[i][c])
                                of.push_back(Shape(pieces[c]));
                        const Shape in = UnionOf(of, axes);
                        if (i == 0 || i == isIn.size() - 1) {
                            material.push_back(in);
                            changed.push_back(Shape(axes));
                            continue;
                        }
                        const Shape &t = tools[low + i - 1];
                        material.push_back(adds ? United(in, t) : Without(in, t));
                        changed.push_back(adds ? Without(t, in) : Common(t, in));
                    }
                    return LocalBuilt(*first, low, high, pieces, inside, isIn, material, changed);
                }

                std::optional<TopoDS_Shape> LocalBuilt(size_t first, size_t low, size_t high, const FaceList &pieces, const std::vector<Vertex> &inside,
                                                       const std::vector<std::vector<bool>> &isIn, const std::vector<Shape> &material,
                                                       const std::vector<Shape> &changed) {
                    struct Edit {
                        Shape up, down, lost;
                        std::vector<std::pair<size_t, size_t>> faceOf;
                    };
                    struct Run {
                        size_t top, bottom;
                        Shape region;
                    };
                    const size_t n = high - low + 2;
                    const bool adds = op == BooleanOp::Union;
                    std::vector<Edit> edits(n);
                    for (size_t k = 0; k < n; ++k) {
                        Edit &e = edits[k];
                        const Shape up = Without(material[k], material[k + 1]), down = Without(material[k + 1], material[k]);
                        ShapeList absorbedUp, absorbedDown, lost;
                        for (size_t c = 0; c < pieces.size(); ++c) {
                            if (isIn[k][c] == isIn[k + 1][c])
                                continue;
                            const std::optional<size_t> face = LevelFaceAt(first, low + k, inside[c]);
                            if (!face) {
                                why = "a footprint in no level face";
                                return std::nullopt;
                            }
                            const Shape piece(pieces[c]);
                            const bool isUp = isIn[k][c];
                            (isUp ? absorbedUp : absorbedDown).push_back(piece);
                            if (const Shape gone = Without(piece, Common(isUp ? up : down, piece)); !gone.Empty()) {
                                lost.push_back(gone);
                                e.faceOf.push_back({c, *face});
                            }
                        }
                        e.up = Without(up, UnionOf(absorbedUp, axes));
                        e.down = Without(down, UnionOf(absorbedDown, axes));
                        e.lost = UnionOf(lost, axes);
                    }
                    // each piece of the changed region its own run, so that a wall goes on where another piece starts or ends
                    std::vector<Run> runs;
                    for (size_t j = low; j <= high; ++j)
                        for (const Face &piece : changed[j - low + 1].Faces()) {
                            const Shape x(piece);
                            const BBox box = x.Box();
                            bool joined = false;
                            for (Run &r : runs)
                                if (r.top == j && r.region.Box().Overlaps(box, q) && IsSameRegion(r.region, x)) {
                                    r.top = j + 1;
                                    joined = true;
                                    break;
                                }
                            if (!joined)
                                runs.push_back({j + 1, j, x});
                        }
                    const auto Standard = [](Shape s) {
                        s.Edges().SetAxes(AxisSystem());
                        return s;
                    };
                    std::vector<ShapeList> at(n);
                    for (Run &r : runs) {
                        r.region = Standard(r.region);
                        at[r.top - low].push_back(r.region);
                        at[r.bottom - low].push_back(r.region);
                    }
                    for (size_t k = 0; k < n; ++k)
                        for (const Shape *x : {&edits[k].lost, &edits[k].up, &edits[k].down})
                            if (!x->Empty())
                                at[k].push_back(Standard(*x));
                    std::vector<Shape> levels;
                    for (const ShapeList &l : at)
                        levels.push_back(l.empty() ? Shape() : l.size() == 1 ? l.front() : Glue(l));
                    for (Run &r : runs) {
                        ShapeList ends{levels[r.top - low], levels[r.bottom - low]};
                        ShareCorners(r.region, ends, q, 0.0);
                        levels[r.top - low] = std::move(ends[0]);
                        levels[r.bottom - low] = std::move(ends[1]);
                    }
                    const Cleanup none{.remove_edges_smaller = 0.0, .close_gaps_smaller = 0.0, .remove_free_edges = false, .merge_collinear_closer = 0.0};
                    std::vector<Interface> interfaces(n);
                    std::vector<TopTools_DataMapOfShapeInteger> wallAt(n);
                    std::map<size_t, std::vector<TopoDS_Face>> lostOf;
                    for (size_t k = 0; k < n; ++k) {
                        if (levels[k].Empty())
                            continue;
                        interfaces[k] = InterfaceAt(levels[k], z[low + k], q, ArcFit{}, SplineFit{}, none);
                        const Wire &w = levels[k].Edges();
                        if (interfaces[k].edgeOf.size() == w.Size())
                            for (size_t e = 0; e < w.Size(); ++e)
                                if (const std::optional<size_t> wall = WallOf(w[e]))
                                    wallAt[k].Bind(interfaces[k].edgeOf[e].edge, (int)*wall);
                        const auto faces = levels[k].FaceIndices();
                        if (faces.size() != interfaces[k].caps.size()) {
                            why = "a level's pieces not its interface's faces";
                            return std::nullopt;
                        }
                        for (size_t c = 0; c < faces.size(); ++c) {
                            const std::optional<Vertex> p = levels[k].FaceOf(faces[c].first, faces[c].second).Edges().InteriorPoint();
                            if (!p) {
                                why = "a level's piece without an inner point";
                                return std::nullopt;
                            }
                            const Edit &e = edits[k];
                            if (!e.up.Empty() && e.up.Edges().Contains(*p)) {
                                made.push_back(interfaces[k].caps[c]);
                                madeFrom.push_back(CapSource(z[low + k], *p));
                            } else if (!e.down.Empty() && e.down.Edges().Contains(*p)) {
                                made.push_back(TopoDS::Face(interfaces[k].caps[c].Reversed()));
                                madeFrom.push_back(CapSource(z[low + k], *p));
                            } else if (!e.lost.Empty() && e.lost.Edges().Contains(*p))
                                for (const auto &[component, face] : e.faceOf)
                                    if (pieces[component].Edges().Contains(*p))
                                        lostOf[face].push_back(interfaces[k].caps[c]);
                        }
                    }
                    double expected = 0.0;
                    for (Run &r : runs) {
                        expected += (adds ? 1.0 : -1.0) * r.region.Area() * (z[r.top] - z[r.bottom]);
                        const std::vector<Interface> ends{interfaces[r.top - low], interfaces[r.bottom - low]};
                        for (const TopoDS_Face &w : WallsBetween(r.region, ends, 0, {z[r.top], z[r.bottom]}, q, ArcFit{}, SplineFit{}, none)) {
                            size_t from = SIZE_MAX;
                            for (TopExp_Explorer e(w, TopAbs_EDGE); e.More() && from == SIZE_MAX; e.Next())
                                if (const int *wall = wallAt[r.bottom - low].Seek(e.Current()))
                                    from = (size_t)*wall;
                            made.push_back(adds ? w : TopoDS::Face(w.Reversed()));
                            madeFrom.push_back(from);
                        }
                    }
                    return Spliced(first, std::move(lostOf), expected);
                }

                std::optional<TopoDS_Shape> Spliced(size_t first, std::map<size_t, std::vector<TopoDS_Face>> lostOf, double expected) {
                    const SolidFaces &part = solids[first];
                    const size_t base = (size_t)sourceIndex.Find(part.faces.front());
                    BRep_Builder builder;
                    TopoDS_Compound local;
                    builder.MakeCompound(local);
                    for (const TopoDS_Face &f : made)
                        builder.Add(local, f);
                    for (const auto &[f, lost] : lostOf)
                        for (const TopoDS_Face &piece : lost)
                            builder.Add(local, piece);
                    Placed(local, [&](const auto &Copy) {
                        for (auto &[f, lost] : lostOf)
                            for (TopoDS_Face &piece : lost)
                                piece = TopoDS::Face(Copy(piece));
                    });
                    TopoDS_Compound gained, gone;
                    builder.MakeCompound(gained);
                    builder.MakeCompound(gone);
                    TopTools_MapOfShape replaced;
                    std::vector<TopoDS_Face> rebuilt;
                    std::vector<size_t> rebuiltFrom;
                    for (const auto &[f, lost] : lostOf) {
                        if (!AreApart(lost)) {
                            why = "a level face losing pieces that touch";
                            return std::nullopt;
                        }
                        const TopoDS_Face &face = part.faces[f];
                        for (const TopoDS_Face &r : LevelWithout(face, lost)) {
                            rebuilt.push_back(r);
                            rebuiltFrom.push_back(base + f);
                            builder.Add(gained, r);
                            if (const std::string id = IdOf(face); !id.empty())
                                SetIdOf(r, id);
                            if (netgen::OCCGeometry::HaveProperties(face))
                                netgen::OCCGeometry::GetProperties(r).Merge(netgen::OCCGeometry::GetProperties(face));
                        }
                        replaced.Add(face);
                        builder.Add(gone, face);
                    }
                    std::vector<TopoDS_Face> faces;
                    std::vector<size_t> from;
                    for (size_t f = 0; f < part.faces.size(); ++f)
                        if (!replaced.Contains(part.faces[f])) {
                            faces.push_back(part.faces[f]);
                            from.push_back(base + f);
                        }
                    faces.insert(faces.end(), rebuilt.begin(), rebuilt.end());
                    from.insert(from.end(), rebuiltFrom.begin(), rebuiltFrom.end());
                    for (size_t k = 0; k < made.size(); ++k) {
                        faces.push_back(made[k]);
                        from.push_back(madeFrom[k]);
                        builder.Add(gained, faces.back());
                    }
                    const std::optional<std::vector<std::pair<TopoDS_Solid, size_t>>> built = Solids(faces, from);
                    if (!built) {
                        why = "a shell in another's box";
                        return std::nullopt;
                    }
                    TopoDS_Compound out;
                    builder.MakeCompound(out);
                    for (const auto &[solid, source] : *built)
                        builder.Add(out, solid);
                    Bnd_Box box;
                    BRepBndLib::Add(part.solid, box);
                    double x0, y0, z0, x1, y1, z1;
                    box.Get(x0, y0, z0, x1, y1, z1);
                    // a slip of the 2D's rounding stays far below 1e-9 of the part's box; a face missing or turned is far above it
                    const double change = VolumeAlong(gained, d) - VolumeAlong(gone, d);
                    if (!IsEachShellClosed(out)) {
                        why = "the local result's shells are not closed";
                        return std::nullopt;
                    }
                    if (std::abs(change - expected) > 1e-9 * (x1 - x0) * (y1 - y0) * (z1 - z0)) {
                        why = "the local result's volume changes by " + NumberText(change) + ", not " + NumberText(expected);
                        return std::nullopt;
                    }
                    NameMade();
                    NameSolids(*built);
                    // the new faces and the kept ones they touch, merged where they lie on one surface (a wall split at a level)
                    TopTools_IndexedDataMapOfShapeListOfShape facesOf;
                    TopExp::MapShapesAndAncestors(out, TopAbs_EDGE, TopAbs_FACE, facesOf);
                    TopTools_MapOfShape near;
                    TopoDS_Compound around;
                    builder.MakeCompound(around);
                    for (TopExp_Explorer f(gained, TopAbs_FACE); f.More(); f.Next())
                        for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next())
                            for (const TopoDS_Shape &g : facesOf.FindFromKey(e.Current()))
                                if (near.Add(g))
                                    builder.Add(around, g);
                    const std::vector<std::vector<TopoDS_Face>> groups = FacesOnOneSurface(around);
                    const TopoDS_Shape merged = groups.empty() ? TopoDS_Shape(out) : MergedFaces(out, groups);
                    Renumbered(merged);
                    return merged;
                }
        };

        std::nullopt_t Refused(const std::string &why) {
            SlabCounts &counts = SlabCounted();
            counts.why = why;
            ++counts.leftToOCC;
            return std::nullopt;
        }

        std::optional<TopoDS_Shape> LocalBoolean(SlabBuild &build) {
            SlabCounts &counts = SlabCounted();
            const auto t = std::chrono::steady_clock::now();
            std::optional<TopoDS_Shape> result;
            try {
                result = build.LocalResult();
                counts.localWhy = build.why;
            } catch (const Standard_Failure &x) {
                counts.localWhy = std::string("OCC refused a step: ") + x.GetMessageString();
            } catch (const std::exception &x) {
                counts.localWhy = std::string("planex refused a step: ") + x.what();
            }
            counts.localSeconds += SecondsSince(t);
            return result;
        }

        double LargestCoordinate(const Bnd_Box &box) {
            double x0, y0, z0, x1, y1, z1;
            box.Get(x0, y0, z0, x1, y1, z1);
            return std::max({std::abs(x0), std::abs(y0), std::abs(z0), std::abs(x1), std::abs(y1), std::abs(z1)});
        }

    }

    // tests only, until the slab path is timed on real parts
    bool &SlabBooleans() {
        static bool on = false;
        return on;
    }

    // tests only
    bool &SlabCheckFull() {
        static bool on = false;
        return on;
    }

    SlabCounts &SlabCounted() {
        static SlabCounts counts;
        return counts;
    }

    std::optional<TopoDS_Shape> SlabBoolean(const std::vector<TopoDS_Shape> &parts, BooleanOp op) {
        if (parts.size() < 2)
            return Refused("fewer than two parts");
        if (!config::state->occ_fuse_merge_faces)
            return Refused("the merge after Booleans is off");
        std::vector<SolidFaces> solids;
        std::vector<size_t> partOf;
        Bnd_Box box;
        for (size_t i = 0; i < parts.size(); ++i) {
            if (TopExp_Explorer(parts[i], TopAbs_FACE, TopAbs_SOLID).More())
                return Refused("a part holds a face outside its solids");
            const size_t before = solids.size();
            for (TopExp_Explorer s(parts[i], TopAbs_SOLID); s.More(); s.Next()) {
                SolidFaces f;
                f.solid = s.Current();
                for (TopExp_Explorer x(s.Current(), TopAbs_FACE); x.More(); x.Next()) {
                    f.faces.push_back(TopoDS::Face(x.Current()));
                    f.surfaces.push_back(new BRepAdaptor_Surface(f.faces.back(), false));
                }
                solids.push_back(std::move(f));
                partOf.push_back(i);
            }
            if (solids.size() == before)
                return Refused("a part without a solid");
            if (op == BooleanOp::Difference && i == 0 && solids.size() > 1)
                return Refused("the difference's first part is more than one solid");
            BRepBndLib::Add(parts[i], box);
        }
        // coordinates one rounding apart share a cell of q, distinct heights of the geometry are far more than this apart
        const double q = 1e-9 * std::max(1.0, LargestCoordinate(box));
        const std::optional<std::pair<gp_Dir, std::vector<double>>> along = DirectionOf(solids, q);
        if (!along)
            return Refused("not 2.5D along one direction");
        SlabBuild build(solids, partOf, parts.size(), op, along->first, along->second, q);
        std::optional<TopoDS_Shape> result = LocalBoolean(build);
        if (result)
            ++SlabCounted().local;
        else {
            try {
                result = build.Result();
                if (!result)
                    return Refused(build.why);
                // a slip of the 2D's rounding stays far below 1e-9 of the volume; a face missing or turned is far above it
                const auto t = std::chrono::steady_clock::now();
                const bool sound = IsEachShellClosed(*result) && std::abs(VolumeAlong(*result, along->first) - build.volume) <= 1e-9 * std::abs(build.volume);
                SlabCounted().checkSeconds += SecondsSince(t);
                if (!sound)
                    return Refused("the cheap check refuses the result");
            } catch (const Standard_Failure &x) {
                return Refused(std::string("OCC refused a step: ") + x.GetMessageString());
            } catch (const std::exception &x) {
                return Refused(std::string("planex refused a step: ") + x.what());
            }
        }
        if (SlabCheckFull()) {
            const auto t = std::chrono::steady_clock::now();
            const bool valid = BRepCheck_Analyzer(*result).IsValid();
            SlabCounted().checkSeconds += SecondsSince(t);
            if (!valid) {
                std::string names;
                for (const TopoDS_Shape &p : parts)
                    names += (names.empty() ? "" : ", ") + (IdOf(p).empty() ? std::string("a part without an id") : IdOf(p));
                const char *kind = op == BooleanOp::Union ? "union" : op == BooleanOp::Difference ? "difference" : "common part";
                throw std::runtime_error(std::string("the slab path left the ") + kind + " of " + names + " invalid (OCC's full check)");
            }
        }
        ++SlabCounted().built;
        return result;
    }

}
