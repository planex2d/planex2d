// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#include "planex/integrations/netgenocc/fixededges.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <BRepAdaptor_Curve.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <gp_Pnt.hxx>

#include "planex/boolean/snap.hpp"
#include "planex/core/bbox.hpp"
#include "planex/core/config.hpp"
#include "planex/core/grid.hpp"
#include "planex/core/properties.hpp"
#include "planex/integrations/netgenocc/measure.hpp"
#include "planex/integrations/netgenocc/stack.hpp"

namespace planex2d {

    namespace {

        std::string FixedTag(size_t k) { return "\x1f" + std::to_string(k); }
        std::string LooseTag(size_t source) { return "\x1f~" + std::to_string(source); }

        std::optional<size_t> TagNumber(const Edge &e, bool loose) {
            const Properties &p = PropsOf(e);
            if (!p || !p->id || p->id->size() < 2 || (*p->id)[0] != '\x1f' || ((*p->id)[1] == '~') != loose)
                return std::nullopt;
            return (size_t)std::stoul(p->id->substr(loose ? 2 : 1));
        }

    }

    std::optional<size_t> FixedEdges::FixedIndexOf(const Edge &e) { return TagNumber(e, false); }
    std::optional<size_t> FixedEdges::SourceIndexOf(const Edge &e) { return TagNumber(e, true); }

    // w's edges tagged in their properties' ids: a fixed one with its own index, a loose one with its OCC edge's (SameProperties
    // leaves ids out, so tags alone keep no edges apart: a fixed edge's ends are marked, so that no join takes its corner)
    void FixedEdges::Tag(size_t part, Wire &w, const std::vector<TopoDS_Edge> &edges, const std::vector<bool> &isFixed) {
        const Properties corner = ChangedProperties(nullptr, [](ShapeProperties &x) { x.name = "\x1f"; });
        for (size_t j = 0; j < w.Size(); ++j) {
            const TopoDS_Edge &e = edges[j];
            std::string tag = LooseTag((size_t)sources.Add(e) - 1);
            if (isFixed[j]) {
                int k;
                if (!fixedIndex.Find(e, k)) {
                    k = (int)fixed.size();
                    fixedIndex.Bind(e, k);
                    fixed.push_back({part, e, StartOf(w[j]), EndOf(w[j])});
                } else if (j > 0 && edges[j - 1].IsSame(e)) {
                    fixed[(size_t)k].end = EndOf(w[j]);
                }
                tag = FixedTag((size_t)k);
                if (j == 0 || !edges[j - 1].IsSame(e))
                    w.SetEndpointProps(2 * j, corner);
                if (j + 1 == w.Size() || !edges[j + 1].IsSame(e))
                    w.SetEndpointProps(2 * j + 1, corner);
            }
            SetProps(w[j], ChangedProperties(PropsOf(w[j]), [&](ShapeProperties &x) { x.id = tag; }));
        }
    }

    namespace {

        // the fixed corners first, then the loose ones
        class GapCloser {
            private:
                std::vector<FixedEdges::Fixed> &fixed;
                const std::vector<size_t> &partOf;
                const size_t anyPart;
                const double gap;
                const bool inLengths;
                double exact = 0.0;
                std::optional<Grid> grid;
                std::vector<Vertex> pts;
                std::vector<size_t> owner;
                std::vector<double> reach;
                std::vector<size_t> fixedOwner;

                double ReachOf(const Edge &e, const Vertex &p) const {
                    const FixedEdges::Fixed &f = fixed[*FixedEdges::FixedIndexOf(e)];
                    const double vertex = !inLengths ? 0.0
                                          : p == f.start ? BRep_Tool::Tolerance(TopExp::FirstVertex(f.edge))
                                          : p == f.end   ? BRep_Tool::Tolerance(TopExp::LastVertex(f.edge))
                                                         : 0.0;
                    return std::max(Precision::Confusion(), vertex);
                }
                void Insert(const Vertex &p, size_t part, double r) {
                    grid->Insert(pts.size(), p);
                    pts.push_back(p);
                    owner.push_back(part);
                    reach.push_back(r);
                }

            public:
                // the corners an edge's end was moved onto, and the loose edges moved (region, edge)
                std::vector<Vertex> movedTo;
                std::vector<std::pair<size_t, size_t>> movedLoose;

                GapCloser(std::vector<FixedEdges::Fixed> &fixed, const std::vector<size_t> &partOf, size_t parts, double gap, bool inLengths)
                    : fixed(fixed), partOf(partOf), anyPart(parts), gap(std::max(gap, Precision::Confusion())), inLengths(inLengths) {}

                // the grid's cells as large as the farthest reach
                bool CoverWithGrid(const std::vector<Wire> &regions) {
                    BBox all;
                    size_t ends = 0;
                    double farthest = gap;
                    for (const Wire &r : regions)
                        for (const Edge &e : r) {
                            all.Grow(BoxOf(e));
                            ends += 2;
                            if (FixedEdges::FixedIndexOf(e))
                                farthest = std::max({farthest, ReachOf(e, StartOf(e)), ReachOf(e, EndOf(e))});
                        }
                    if (all.IsEmpty())
                        return false;
                    exact = Tol(all.NormInf());
                    grid.emplace(all, Grid::CellSize(all, ends, farthest));
                    return true;
                }

                // where the regions measure lengths (a plane), two parts' corners farther apart than planex's tolerance but
                // within OCC's reach are refused: the exact piece between them would need an edge shorter than OCC takes, and
                // moving one onto the other cut a sliver off a face (two boxes a 3e-8 step apart)
                bool MoveFixedCorners(std::vector<Wire> &regions) {
                    for (size_t k = 0; k < regions.size(); ++k)
                        for (size_t j = 0; j < regions[k].Size(); ++j) {
                            Edge &e = regions[k][j];
                            if (!FixedEdges::FixedIndexOf(e))
                                continue;
                            for (bool end : {false, true}) {
                                const Vertex p = end ? EndOf(e) : StartOf(e);
                                const double r = ReachOf(e, p);
                                std::optional<size_t> to;
                                grid->ForNear(p, [&](uint32_t m) {
                                    const double d = Norm(pts[m] - p);
                                    if (fixedOwner[m] != partOf[k] && d <= std::max(reach[m], r) && (!to || d < Norm(pts[*to] - p)))
                                        to = m;
                                });
                                if (!to) {
                                    Insert(p, anyPart, r);
                                    fixedOwner.push_back(partOf[k]);
                                } else if (pts[*to] != p) {
                                    if (inLengths && Norm(pts[*to] - p) > exact)
                                        return false;
                                    FixedEdges::Fixed &f = fixed[*FixedEdges::FixedIndexOf(e)];
                                    f.start = f.start == p ? pts[*to] : f.start;
                                    f.end = f.end == p ? pts[*to] : f.end;
                                    Wire::MoveEnd(e, end, pts[*to]);
                                    movedTo.push_back(pts[*to]);
                                }
                            }
                        }
                    return true;
                }

                // a part's fixed corner beside another part's fixed edge, farther than planex's tolerance but within OCC's reach,
                // as two such corners: a boss's arc from OCC's splitter 1e-12 inside the cavity's circle kept the whole circle and
                // made the boss's outline a hole touching it
                bool IsAnyCornerBesideEdge(const std::vector<Wire> &regions) const {
                    Wire edges(regions.front().Axes());
                    std::vector<size_t> partOfEdge;
                    for (size_t k = 0; k < regions.size(); ++k)
                        for (const Edge &e : regions[k])
                            if (FixedEdges::FixedIndexOf(e)) {
                                edges.Add(e);
                                partOfEdge.push_back(partOf[k]);
                            }
                    if (edges.Size() == 0)
                        return false;
                    Grid edgeGrid = edges.EdgeGrid();
                    std::vector<uint32_t> nearby;
                    for (size_t k = 0; k < regions.size(); ++k)
                        for (const Edge &e : regions[k]) {
                            if (!FixedEdges::FixedIndexOf(e))
                                continue;
                            for (const Vertex &p : {StartOf(e), EndOf(e)}) {
                                const double r = ReachOf(e, p);
                                nearby.clear();
                                edgeGrid.InBox(BBox::Of(p, p).Grown(r), nearby);
                                for (uint32_t j : nearby)
                                    if (partOfEdge[j] != partOf[k])
                                        if (const double d = Distance(p, edges[j]); d > exact && d <= r)
                                            return true;
                            }
                        }
                    return false;
                }

                void MoveLooseCorners(std::vector<Wire> &regions) {
                    for (size_t k = 0; k < regions.size(); ++k) {
                        const size_t part = partOf[k];
                        for (size_t j = 0; j < regions[k].Size(); ++j) {
                            Edge &e = regions[k][j];
                            if (FixedEdges::FixedIndexOf(e))
                                continue;
                            for (bool end : {false, true}) {
                                const Vertex p = end ? EndOf(e) : StartOf(e);
                                std::optional<size_t> onFixed, onLoose;
                                grid->ForNear(p, [&](uint32_t m) {
                                    const double d = Norm(pts[m] - p);
                                    std::optional<size_t> &best = owner[m] == anyPart ? onFixed : onLoose;
                                    if (owner[m] != part && d <= gap && (!best || d < Norm(pts[*best] - p)))
                                        best = m;
                                });
                                const std::optional<size_t> to = onFixed ? onFixed : onLoose;
                                if (!to) {
                                    Insert(p, part, Precision::Confusion());
                                    fixedOwner.push_back(part);
                                } else if (pts[*to] != p) {
                                    Wire::MoveEnd(e, end, pts[*to]);
                                    movedTo.push_back(pts[*to]);
                                    movedLoose.emplace_back(k, j);
                                }
                            }
                        }
                    }
                }

                // a loose edge whose ends now meet another part's edge's and that lies within gap of it all along becomes that edge
                //; its middle, which the moved ends do not move, else
                // leaves a slit of the gap's width between them (two patches 1e-4 apart sideways). Two edges that already coincide
                // (lines with one pair of ends) stay as they are
                void SnapOntoNear(std::vector<Wire> &regions) const {
                    for (const auto &[k, j] : movedLoose) {
                        Edge &e = regions[k][j];
                        const Vertex a = StartOf(e), b = EndOf(e);
                        const auto IsWithinGap = [&](const Edge &x) {
                            double farthest = 0.0;
                            for (double t : {0.25, 0.5, 0.75})
                                farthest = std::max(farthest, Distance(PointAtFraction(e, t), x));
                            return farthest > exact && farthest <= gap;
                        };
                        const auto Near = [&]() -> std::optional<Edge> {
                            for (size_t m = 0; m < regions.size(); ++m)
                                if (partOf[m] != partOf[k])
                                    for (const Edge &x : regions[m]) {
                                        const bool along = StartOf(x) == a && EndOf(x) == b, against = StartOf(x) == b && EndOf(x) == a;
                                        if ((along || against) && IsWithinGap(x))
                                            return along ? x : ReversedOf(x);
                                    }
                            return std::nullopt;
                        };
                        if (const std::optional<Edge> x = Near())
                            e = *x;
                    }
                }
        };

    }

    // a fixed corner within OCC's precision of another part's becomes it in (u, v) (item 3: OCC takes no edge shorter); where
    // the regions measure lengths (a plane) one within planex's tolerance does, and one farther apart but within OCC's
    // precision or either part's vertex tolerance refuses the plane; loose corners within gap of a fixed
    // corner move onto the nearest, else onto the nearest of another part's loose corners
    bool FixedEdges::CloseGaps(std::vector<Wire> &regions, const std::vector<size_t> &partOf, double gap, bool inLengths) {
        GapCloser closer(fixed, partOf, parts.size(), gap, inLengths);
        if (!closer.CoverWithGrid(regions))
            return true;
        if (!closer.MoveFixedCorners(regions) || (inLengths && closer.IsAnyCornerBesideEdge(regions)))
            return false;
        closer.MoveLooseCorners(regions);
        closer.SnapOntoNear(regions);
        if (!closer.movedTo.empty())
            for (Wire &r : regions)
                r = InitialClean(r);
        movedTo.insert(movedTo.end(), closer.movedTo.begin(), closer.movedTo.end());
        return true;
    }

    // the fixed edges each glued edge lies on (two glued edges made into one OCC edge, as the seam line's two sides, one
    // piece), and the made corner at each glued edge's ends (endsOf and edgeOf given)
    void FixedEdges::Sources(const Wire &glued, const std::vector<Wire> &regions) {
        Wire raw(regions.front().Axes());
        std::vector<size_t> fixedOfRaw;
        for (const Wire &r : regions)
            for (const Edge &e : r)
                if (const std::optional<size_t> k = FixedIndexOf(e)) {
                    raw.Add(e);
                    fixedOfRaw.push_back(*k);
                }
        const double tol = raw.Tol();
        cornerTol = tol;
        Grid grid = raw.EdgeGrid();
        piecesOf.assign(fixed.size(), {});
        std::vector<uint32_t> nearby;
        for (size_t i = 0; i < glued.Size(); ++i) {
            const auto &[a, b] = endsOf[i];
            const auto &[x, against] = edgeOf[i];
            if (x.IsNull())
                continue;
            TopoDS_Vertex first, last;
            TopExp::Vertices(x, first, last);
            cornerAt.emplace(KeyOf2D(a), against ? last : first);
            cornerAt.emplace(KeyOf2D(b), against ? first : last);
            if (raw.Size() == 0)
                continue;
            const Vertex m = MidPointOf(glued[i]);
            nearby.clear();
            grid.InBox(BBox::Of(m, m).Grown(tol), nearby);
            for (uint32_t j : nearby) {
                std::vector<size_t> &pieces = piecesOf[fixedOfRaw[j]];
                if (Distance(m, raw[j]) <= tol && std::none_of(pieces.begin(), pieces.end(), [&](size_t p) { return edgeOf[p].first.IsSame(x); }))
                    pieces.push_back(i);
            }
        }
    }

    // the part's corner at p: the first part's own there, a later one taken in its place, the own's tolerance grown to cover
    // them both
    // a corner the glue moved by a rounding (a cut line passing next to it: up to 2e-13 seen) is found within the glued
    // edges' own tolerance; distinct points of the geometry lie far more than that apart
    std::map<std::pair<double, double>, TopoDS_Vertex>::const_iterator FixedEdges::CornerNear(const Vertex &p) const {
        const auto exact = cornerAt.find(KeyOf2D(p));
        if (exact != cornerAt.end())
            return exact;
        auto best = cornerAt.end();
        double nearest = cornerTol;
        for (auto it = cornerAt.begin(); it != cornerAt.end(); ++it)
            if (const double d = Norm(Vertex{it->first.first, it->first.second} - p); d <= nearest) {
                nearest = d;
                best = it;
            }
        return best;
    }

    bool FixedEdges::TakeCorner(size_t part, const TopoDS_Vertex &corner, const Vertex &p) {
        const auto it = CornerNear(p);
        if (it == cornerAt.end()) {
            double nearest = std::numeric_limits<double>::infinity();
            for (const auto &[key, v] : cornerAt)
                nearest = std::min(nearest, Norm(Vertex{key.first, key.second} - p));
            PreSplitCounted().why = "a part's corner the pieces do not have, at " + PointText(BRep_Tool::Pnt(corner)) + where +
                                    ", the pieces' nearest corner " + NumberText(nearest, 3) + " away";
            return false;
        }
        const TopoDS_Shape x = it->second.Oriented(TopAbs_FORWARD), v = corner.Oriented(TopAbs_FORWARD);
        const TopoDS_Shape *first = own.Seek(x);
        if (!first) {
            own.Bind(x, v);
            toOwn->Replace(x, v);
            return true;
        }
        if (first->IsSame(v))
            return true;
        swaps.push_back({part, v, *first});
        const TopoDS_Vertex &kept = TopoDS::Vertex(*first);
        const double d = BRep_Tool::Pnt(kept).Distance(BRep_Tool::Pnt(corner)) + BRep_Tool::Tolerance(corner);
        if (d > BRep_Tool::Tolerance(kept))
            BRep_Builder().UpdateVertex(kept, d);
        return true;
    }

    // f's own corners are the ones the pieces take at its ends, found as `TakeCorner` found them, a rounding off allowed (by
    // exact key a map lookup threw on 4 fuzz seeds)
    bool FixedEdges::HasOwnEnds(const Fixed &f) const {
        TopoDS_Vertex a, b;
        TopExp::Vertices(f.edge, a, b);
        const TopoDS_Shape *ca = own.Seek(CornerNear(f.start)->second.Oriented(TopAbs_FORWARD));
        const TopoDS_Shape *cb = own.Seek(CornerNear(f.end)->second.Oriented(TopAbs_FORWARD));
        return ca && cb && ((ca->IsSame(a) && cb->IsSame(b)) || (ca->IsSame(b) && cb->IsSame(a)));
    }

    // the made edge is the fixed edge f whole; a made closed spline's two halves are f together (f in place of the first,
    // the second gone). The sense is taken where the made edge is half way: f's middle may lie on the second half
    void FixedEdges::TakeWhole(const Fixed &f, const TopoDS_Edge &made) {
        const TopoDS_Edge x = TopoDS::Edge(made.Oriented(TopAbs_FORWARD));
        const TopoDS_Shape *second = secondHalf.Seek(x);
        const bool along = IsSameSense(x, f.edge);
        if (const TopoDS_Shape *first = own.Seek(x)) {
            if (!first->IsSame(f.edge))
                swaps.push_back({f.part, f.edge, along ? *first : first->Reversed()});
        } else if (HasOwnEnds(f)) {
            const TopoDS_Shape run = along ? TopoDS_Shape(f.edge) : f.edge.Reversed();
            own.Bind(x, run);
            toOwn->Replace(x, run);
            if (second)
                toOwn->Remove(*second);
        } else if (!second) {
            toRebuild.push_back({f.part, f.edge, x.Oriented(along ? TopAbs_FORWARD : TopAbs_REVERSED)});
        } else {
            BRep_Builder builder;
            TopoDS_Compound halves;
            builder.MakeCompound(halves);
            const TopoDS_Shape half = x, otherHalf = second->Oriented(TopAbs_FORWARD);
            builder.Add(halves, along ? half : otherHalf.Reversed());
            builder.Add(halves, along ? otherHalf : half.Reversed());
            toRebuild.push_back({f.part, f.edge, halves});
        }
    }

    // the fixed edge f cut: the chain of its pieces from its start to its end (a whole circle's round to its one corner);
    // none where they do not run so
    // the part's edge's ends come from its reading, its pieces' from the glue: they meet within the glued edges' own
    // tolerance (2.4e-13 apart seen, fuzz seeds 5, 3, 4, 41, 139, 25, 31, 39), as its corners do (`CornerNear`)
    std::optional<TopoDS_Compound> FixedEdges::ChainOf(const Fixed &f, std::vector<size_t> pieces) const {
        BRep_Builder builder;
        TopoDS_Compound chain;
        builder.MakeCompound(chain);
        Vertex at = f.start;
        // a closed f starts and ends at one corner: of the two pieces there, the one that runs from it as f runs
        const auto IsAway = [&](size_t i) {
            const bool forward = endsOf[i].first.IsClose(at, cornerTol);
            const auto &[x, against] = edgeOf[i];
            return (forward || endsOf[i].second.IsClose(at, cornerTol)) && (f.start != f.end || chain.NbChildren() > 0 || (forward != against) == IsSameSense(x, f.edge));
        };
        while (!pieces.empty()) {
            auto next = std::find_if(pieces.begin(), pieces.end(), IsAway);
            if (next == pieces.end())
                return std::nullopt;
            const bool forward = endsOf[*next].first.IsClose(at, cornerTol);
            const auto &[x, against] = edgeOf[*next];
            builder.Add(chain, x.Oriented(forward != against ? TopAbs_FORWARD : TopAbs_REVERSED));
            at = forward ? endsOf[*next].second : endsOf[*next].first;
            pieces.erase(next);
        }
        if (!at.IsClose(f.end, cornerTol))
            return std::nullopt;
        return chain;
    }

    // two parts' free-form edges in one place (the boundary of one rounding through two Booleans) each sit on their own
    // part's curved face within its tolerance only: the first's taken by the other leaves that face invalid
    bool FixedEdges::IsSharingAFreeFormEdge() const {
        for (size_t k = 0; k < fixed.size(); ++k)
            for (size_t m = k + 1; m < fixed.size(); ++m) {
                if (fixed[k].part == fixed[m].part || piecesOf[k].size() != 1 || piecesOf[m].size() != 1 ||
                    !edgeOf[piecesOf[k][0]].first.IsSame(edgeOf[piecesOf[m][0]].first))
                    continue;
                const GeomAbs_CurveType kind = BRepAdaptor_Curve(fixed[k].edge).GetType();
                if (kind != GeomAbs_Line && kind != GeomAbs_Circle)
                    return true;
            }
        return false;
    }

    // a fixed edge that comes back whole is the first such part's own, taken by the pieces and the
    // other parts alike; one cut is replaced by the chain of its pieces, a whole circle too (the curves its curved faces then
    // need are added and walked into place, AlignAddedCurves); none where a corner or an edge does not come back
    bool FixedEdges::TakeFixed() {
        if (IsSharingAFreeFormEdge()) {
            PreSplitCounted().why = "two parts' free-form edges in one place" + where;
            return false;
        }
        for (const Fixed &f : fixed)
            if (!TakeCorner(f.part, TopExp::FirstVertex(f.edge), f.start) || !TakeCorner(f.part, TopExp::LastVertex(f.edge), f.end))
                return false;
        for (size_t k = 0; k < fixed.size(); ++k) {
            const Fixed &f = fixed[k];
            const std::vector<size_t> &pieces = piecesOf[k];
            const auto IsWhole = [&](const std::pair<Vertex, Vertex> &e) {
                return (e.first.IsClose(f.start, cornerTol) && e.second.IsClose(f.end, cornerTol)) ||
                       (e.first.IsClose(f.end, cornerTol) && e.second.IsClose(f.start, cornerTol));
            };
            if (pieces.size() == 1 && IsWhole(endsOf[pieces[0]])) {
                TakeWhole(f, edgeOf[pieces[0]].first);
                continue;
            }
            const std::optional<TopoDS_Compound> chain = ChainOf(f, pieces);
            if (!chain) {
                const Mass3 m = MassOf(f.edge);
                PreSplitCounted().why = "a part's edge" + where + " that the pieces do not run along, " + NumberText(m.mass, 6) + " long at " +
                                        PointText(gp_Pnt(m.center.x, m.center.y, m.center.z));
                return false;
            }
            toRebuild.push_back({f.part, f.edge, *chain});
            cut.push_back(k);
        }
        return true;
    }

    // made from 2D, a curved face's curve of x would be OCC's projection, within the edge's tolerance (a loft's volume 5e-9
    // off OCC alone's)
    std::optional<TopoDS_Shape> FixedEdges::RangePiece(const TopoDS_Edge &edge, const TopoDS_Edge &x) const {
        const auto Corner = [&](const TopoDS_Vertex &v) {
            const TopoDS_Shape *o = own.Seek(v.Oriented(TopAbs_FORWARD));
            return o ? TopoDS::Vertex(*o) : v;
        };
        TopoDS_Vertex a, b;
        TopExp::Vertices(x, a, b);
        a = Corner(a);
        b = Corner(b);
        double f, l, xf, xl;
        const Handle(Geom_Curve) c = BRep_Tool::Curve(edge, f, l), cx = BRep_Tool::Curve(x, xf, xl);
        if (a.IsSame(b) || c.IsNull())
            return std::nullopt;
        const double tolerance = BRep_Tool::Tolerance(edge);
        const std::optional<CurveRange> r = RangeOn(c, f, l, tolerance, BRep_Tool::Pnt(a), BRep_Tool::Pnt(b), cx->Value(0.5 * (xf + xl)));
        if (!r)
            return std::nullopt;
        const TopoDS_Vertex start = r->against ? b : a, end = r->against ? a : b;
        const double off = std::max(c->Value(r->ta).Distance(BRep_Tool::Pnt(start)), c->Value(r->tb).Distance(BRep_Tool::Pnt(end)));
        // a corner off the curve: a gap the cleanup closed
        if (off > tolerance)
            return std::nullopt;
        BRep_Builder builder;
        TopoDS_Edge e = TopoDS::Edge(edge.EmptyCopied().Oriented(TopAbs_FORWARD));
        builder.Range(e, r->ta, r->tb);
        builder.Add(e, start.Oriented(TopAbs_FORWARD));
        builder.Add(e, end.Oriented(TopAbs_REVERSED));
        // a corner's tolerance covers its distance to the 3D curve, with OCC's precision on top (its check measures again)
        const double reach = std::max(tolerance, off + Precision::Confusion());
        builder.UpdateVertex(TopoDS::Vertex(start.Oriented(TopAbs_FORWARD)), r->ta, e, reach);
        builder.UpdateVertex(TopoDS::Vertex(end.Oriented(TopAbs_REVERSED)), r->tb, e, reach);
        return r->against ? e.Reversed() : TopoDS_Shape(e);
    }

    void FixedEdges::KeepCurvesOfCutEdges() {
        for (size_t k : cut)
            for (size_t i : piecesOf[k]) {
                const TopoDS_Edge x = TopoDS::Edge(edgeOf[i].first.Oriented(TopAbs_FORWARD));
                if (own.IsBound(x) || secondHalf.IsBound(x))
                    continue;
                if (const std::optional<TopoDS_Shape> piece = RangePiece(fixed[k].edge, x)) {
                    own.Bind(x, *piece);
                    toOwn->Replace(x, *piece);
                }
            }
    }

}
