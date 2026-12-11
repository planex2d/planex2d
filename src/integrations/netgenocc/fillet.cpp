// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

// OCC_CATCH_SIGNALS turns a signal into an exception only where this is defined before OCC's headers
#define OCC_CONVERT_SIGNALS

#include "planex/integrations/netgenocc/fillet.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <csignal>
#include <mutex>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>

#include <BOPAlgo_CheckerSI.hxx>
#include <BOPDS_DS.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Check.hxx>
#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_LocalOperation.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepLib.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <Message_ProgressIndicator.hxx>
#include <OSD.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <Precision.hxx>
#include <TColgp_Array1OfPnt2d.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Pnt2d.hxx>

#include "planex/core/config.hpp"
#include "planex/core/vertex.hpp"
#include "planex/integrations/netgenocc/booleans.hpp"
#include "planex/integrations/netgenocc/mergefaces.hpp"
#include "planex/integrations/netgenocc/occprops.hpp"
#include "planex/integrations/netgenocc/roundingband.hpp"
#include "planex/integrations/netgenocc/shapecheck.hpp"

namespace planex2d {

    namespace {

        std::string Ids(const std::vector<PickedEdge> &edges, const std::vector<size_t> &which) {
            std::string out;
            for (size_t k : which)
                out += (out.empty() ? "" : ", ") + edges[k].id;
            return "(" + out + ")";
        }

        template <class Builder>
        std::vector<std::vector<size_t>> ByContour(const Builder &b, const std::vector<PickedEdge> &edges) {
            std::vector<std::vector<size_t>> out((size_t)b.NbContours());
            for (size_t k = 0; k < edges.size(); ++k)
                if (const int ic = b.Contour(edges[k].edge); ic > 0)
                    out[(size_t)ic - 1].push_back(k);
            return out;
        }

#ifdef _WIN32
        struct SignalGuard {};
#else
        // OCC's own guards inside its fillet turn a crash (OCC 1822) into a failure only while its handlers are installed, and
        // OSD::SetSignal installs them for the whole process: here for the call only, Python's Ctrl+C kept throughout
        class SignalGuard {
            private:
                static constexpr std::array<int, 8> signals = {SIGINT, SIGTERM, SIGHUP, SIGQUIT, SIGSEGV, SIGBUS, SIGFPE, SIGILL};
                static constexpr size_t kept = 4;
                inline static std::mutex guard;
                inline static int depth = 0;
                inline static std::array<struct sigaction, signals.size()> saved;

            public:
                SignalGuard() {
                    const std::lock_guard<std::mutex> lock(guard);
                    if (depth++ > 0)
                        return;
                    for (size_t k = 0; k < signals.size(); ++k)
                        sigaction(signals[k], nullptr, &saved[k]);
                    OSD::SetSignal(Standard_False);
                    for (size_t k = 0; k < kept; ++k)
                        sigaction(signals[k], &saved[k], nullptr);
                }
                ~SignalGuard() {
                    const std::lock_guard<std::mutex> lock(guard);
                    if (--depth > 0)
                        return;
                    for (size_t k = kept; k < signals.size(); ++k)
                        sigaction(signals[k], &saved[k], nullptr);
                }
        };
#endif

        // OCC's check passes some roundings that cross themselves (OCC 1570: edges crossing, 1569: vertices on vertices); its
        // self-interference stages up to edge/face find them in milliseconds, its face/face stage takes seconds exactly then
        bool IsFreeOfCrossings(const TopoDS_Shape &after, const TopTools_IndexedMapOfShape &made) {
            std::vector<Bnd_Box> boxes(made.Extent());
            for (int i = 1; i <= made.Extent(); ++i)
                BRepBndLib::Add(made(i), boxes[(size_t)i - 1]);
            TopoDS_Compound near;
            BRep_Builder builder;
            builder.MakeCompound(near);
            for (TopExp_Explorer f(after, TopAbs_FACE); f.More(); f.Next()) {
                Bnd_Box box;
                BRepBndLib::Add(f.Current(), box);
                if (made.Contains(f.Current()) || std::ranges::any_of(boxes, [&](const Bnd_Box &b) { return !box.IsOut(b); }))
                    builder.Add(near, f.Current());
            }
            BOPAlgo_CheckerSI checker;
            TopTools_ListOfShape args;
            args.Append(near);
            checker.SetArguments(args);
            checker.SetNonDestructive(Standard_True);
            // 4: vertex/vertex up to edge/face, without face/face
            checker.SetLevelOfCheck(4);
            checker.Perform();
            BOPDS_DS &ds = *checker.PDS();
            return ds.InterfVV().IsEmpty() && ds.InterfVE().IsEmpty() && ds.InterfEE().IsEmpty() && ds.InterfVF().IsEmpty() &&
                   ds.InterfEF().IsEmpty();
        }

        // OCC reports some roundings done that leave a shell open, a face broken or the solid crossing itself; the faces the
        // call did not touch stay as they were. Other solids of the shape may overlap it: the
        // check looks at the rounded solid's faces near the new ones only
        bool IsSound(const TopoDS_Shape &after, const TopoDS_Shape &before) {
            if (IsEachShellClosed(before) && !IsEachShellClosed(after))
                return false;
            TopTools_IndexedMapOfShape old;
            TopExp::MapShapes(before, TopAbs_FACE, old);
            TopTools_IndexedMapOfShape made;
            for (TopExp_Explorer f(after, TopAbs_FACE); f.More(); f.Next())
                if (!old.Contains(f.Current())) {
                    if (!BRepCheck_Analyzer(f.Current()).IsValid())
                        return false;
                    made.Add(f.Current());
                }
            return made.IsEmpty() || IsFreeOfCrossings(after, made);
        }

        template <class Builder>
        bool Builds(Builder &b, const TopoDS_Shape &solid) {
            try {
                const SignalGuard guard;
                OCC_CATCH_SIGNALS
                b.Build();
            } catch (const Standard_Failure &) {
                return false;
            }
            return b.IsDone() && IsSound(b.Shape(), solid);
        }

        class Budget : public Message_ProgressIndicator {
            private:
                double limit;
                std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();

            public:
                explicit Budget(double seconds) : limit(seconds) {}
                double Seconds() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(); }
                Standard_Boolean UserBreak() override { return Seconds() > limit; }
                void Show(const Message_ProgressScope &, const Standard_Boolean) override {}
        };

        // the tests' check, face/face included: seconds where a rounding crosses itself, so a budget, and a check over it
        // fails the test (OCC's check, stopped, reports clean; it stops late)
        void CheckedInFull(const std::string &call, const TopoDS_Shape &result) {
            if (!RoundingCheckFull())
                return;
            constexpr double seconds = 5.0;
            Handle(Budget) budget = new Budget(seconds);
            BRepAlgoAPI_Check check(result, Standard_False, Standard_True, budget->Start());
            if (budget->Seconds() > seconds)
                throw std::runtime_error(call + ": OCC's full check of the rounding ran over " + NumberText(seconds) + " s");
            if (!check.IsValid())
                throw std::runtime_error(call + ": the rounding crosses itself where the quick check found nothing (OCC's full check)");
        }

        // the new faces in the order the edges were given, each chain along OCC's run of it; numbered on after n (px3's own
        // route rounds its groups after OCC's run)
        template <class Builder>
        void NumberRounds(Builder &b, const std::vector<PickedEdge> &edges, const std::vector<size_t> &which, const std::string &scope, int &n) {
            std::vector<int> chains;
            for (size_t k : which)
                if (const int ic = b.Contour(edges[k].edge); ic > 0 && std::ranges::find(chains, ic) == chains.end())
                    chains.push_back(ic);
            for (int ic : chains)
                for (int j = 1; j <= b.NbEdges(ic); ++j)
                    for (const TopoDS_Shape &f : b.Generated(b.Edge(ic, j)))
                        if (f.ShapeType() == TopAbs_FACE && IdOf(f).empty())
                            SetIdOf(f, scope + ".Face." + std::to_string(++n));
        }

        // a seam (where a face meets itself), a pole or a smooth joint (faces meeting tangentially) has no corner: left out
        // with a warning, an error when nothing else is left
        std::vector<PickedEdge> WithCorners(const std::string &call, const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_EDGE, TopAbs_FACE, owners);
            std::vector<PickedEdge> kept;
            std::string flat;
            for (const PickedEdge &e : edges) {
                const TopTools_ListOfShape &faces = owners.FindFromKey(e.edge);
                const bool smooth = faces.Extent() == 2 && BRepLib::ContinuityOfFaces(e.edge, TopoDS::Face(faces.First()), TopoDS::Face(faces.Last()),
                                                                                      Precision::Angular()) >= GeomAbs_G1;
                const char *why = BRep_Tool::Degenerated(e.edge) ? "a pole" : faces.Extent() == 1 ? "a seam" : smooth ? "a smooth joint" : nullptr;
                if (why)
                    flat += (flat.empty() ? "" : ", ") + e.id + " (" + why + ")";
                else
                    kept.push_back(e);
            }
            if (flat.empty())
                return kept;
            if (kept.empty())
                throw std::invalid_argument(call + ": " + flat + ": no corner there (a seam is where a face meets itself, a smooth "
                                                   "joint where faces meet tangentially)");
            Warning() << call << ": left out " << flat << ": no corner there";
            return kept;
        }

        double LengthOf(const TopoDS_Edge &e) { return GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e)); }

        std::optional<double> ParameterOn(const TopoDS_Edge &e, const gp_Pnt &p) {
            double t0, t1;
            const Handle(Geom_Curve) curve = BRep_Tool::Curve(e, t0, t1);
            if (curve.IsNull())
                return std::nullopt;
            GeomAPI_ProjectPointOnCurve on(p, curve, t0, t1);
            if (on.NbPoints() == 0 || on.LowerDistance() > std::max(BRep_Tool::Tolerance(e), 1e-9 * std::max(1.0, LengthOf(e))))
                return std::nullopt;
            return on.LowerDistanceParameter();
        }

        struct MergedCopy {
            TopoDS_Shape shape;
            std::vector<PickedEdge> edges;
            std::string faces;
        };

        // the merge keeps the edges it does not join: a joined one holds the middle of each of its pieces
        std::optional<TopoDS_Edge> EdgeThrough(const TopTools_IndexedDataMapOfShapeListOfShape &owners, const TopoDS_Edge &piece) {
            if (owners.Contains(piece))
                return piece;
            const BRepAdaptor_Curve c(piece);
            const gp_Pnt middle = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
            for (int i = 1; i <= owners.Extent(); ++i)
                if (ParameterOn(TopoDS::Edge(owners.FindKey(i)), middle))
                    return TopoDS::Edge(owners.FindKey(i));
            return std::nullopt;
        }

        std::optional<PickedEdge> FoundAgain(const PickedEdge &e, const TopTools_IndexedDataMapOfShapeListOfShape &owners, double size) {
            const std::optional<TopoDS_Edge> edge = EdgeThrough(owners, e.edge);
            if (!edge)
                return std::nullopt;
            if (e.first.IsNull())
                return PickedEdge{*edge, e.first, e.id};
            for (const TopoDS_Shape &f : owners.FindFromKey(*edge))
                if (f.IsSame(e.first) || IsOnOneSurface(TopoDS::Face(f), e.first, size))
                    return PickedEdge{*edge, TopoDS::Face(f), e.id};
            return std::nullopt;
        }

        // OCC fails where the rounding takes in a face on one surface with its neighbour (a strip narrower than the size); the
        // faces at the chains' corners count, as a rounding's end cuts them. None where none of them is split or the merge
        // is refused
        std::optional<MergedCopy> MergedBeside(const BRepFilletAPI_LocalOperation &b, const TopoDS_Shape &solid,
                                               const std::vector<PickedEdge> &edges) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(solid, TopAbs_VERTEX, TopAbs_FACE, owners);
            TopTools_MapOfShape beside;
            for (int ic = 1; ic <= b.NbContours(); ++ic)
                for (int j = 1; j <= b.NbEdges(ic); ++j)
                    for (TopExp_Explorer v(b.Edge(ic, j), TopAbs_VERTEX); v.More(); v.Next())
                        for (const TopoDS_Shape &f : owners.FindFromKey(v.Current()))
                            beside.Add(f);
            MergedCopy copy;
            std::vector<std::vector<TopoDS_Face>> groups;
            for (std::vector<TopoDS_Face> &group : FacesOnOneSurface(solid))
                if (std::ranges::any_of(group, [&](const TopoDS_Face &f) { return beside.Contains(f); })) {
                    copy.faces += (copy.faces.empty() ? "" : "; ") + NamesOf(group);
                    groups.push_back(std::move(group));
                }
            if (groups.empty())
                return std::nullopt;
            try {
                copy.shape = MergedFaces(solid, groups);
            } catch (const std::exception &) {
                return std::nullopt;
            }
            TopTools_IndexedDataMapOfShapeListOfShape merged;
            TopExp::MapShapesAndUniqueAncestors(copy.shape, TopAbs_EDGE, TopAbs_FACE, merged);
            const double size = LargestCoordinate(solid);
            for (const PickedEdge &e : edges) {
                const std::optional<PickedEdge> again = FoundAgain(e, merged, size);
                if (!again)
                    return std::nullopt;
                copy.edges.push_back(*again);
            }
            return copy;
        }

        template <class Builder, class Add>
        std::optional<TopoDS_Shape> BuiltOnMerged(const std::string &call, const MergedCopy &copy, const std::vector<size_t> &which,
                                                  const std::string &scope, Add add, int &numbered) {
            Builder b(copy.shape);
            try {
                add(b, copy.edges, which);
            } catch (const Standard_Failure &) {
                return std::nullopt;
            }
            if (!Builds(b, copy.shape))
                return std::nullopt;
            CheckedInFull(call, b.Shape());
            Warning() << call << ": OCC makes it only with the faces on one surface beside the edges merged: " << copy.faces;
            PropagateProperties(b, copy.shape);
            NumberRounds(b, copy.edges, which, scope, numbered);
            return b.Shape();
        }

        // OCC makes every chain or none: after a failure once more with the faces beside the chains merged, then each chain
        // alone, one more run each
        template <class Builder, class Add>
        TopoDS_Shape ByOCC(const std::string &call, const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, const std::vector<size_t> &which,
                           const std::string &scope, Add add, int &numbered) {
            Builder b(solid);
            try {
                add(b, edges, which);
            } catch (const Standard_Failure &e) {
                throw std::invalid_argument(call + ": OCC cannot take the edges " + Ids(edges, which) + ": " + e.GetMessageString());
            }
            if (Builds(b, solid)) {
                CheckedInFull(call, b.Shape());
                PropagateProperties(b, solid);
                NumberRounds(b, edges, which, scope, numbered);
                return b.Shape();
            }
            if (const std::optional<MergedCopy> copy = MergedBeside(b, solid, edges))
                if (const std::optional<TopoDS_Shape> merged = BuiltOnMerged<Builder>(call, *copy, which, scope, add, numbered))
                    return *merged;
            std::string failing;
            for (const std::vector<size_t> &chain : ByContour(b, edges)) {
                Builder alone(solid);
                add(alone, edges, chain);
                if (!Builds(alone, solid))
                    failing += (failing.empty() ? "" : ", ") + Ids(edges, chain);
            }
            if (failing.empty())
                throw std::invalid_argument(call + ": each chain fits alone, but OCC cannot make them together (they cross each other or "
                                                   "themselves); make them in separate calls");
            throw std::invalid_argument(call + ": OCC cannot make the chains through " + failing + "; a smaller size may fit");
        }

        struct Group {
            std::vector<size_t> picked;
            std::vector<TopoDS_Edge> chain;
        };

        std::vector<TopoDS_Edge> ChainsOf(const BRepFilletAPI_LocalOperation &b, const std::vector<int> &contours) {
            std::vector<TopoDS_Edge> out;
            for (int ic : contours)
                for (int j = 1; j <= b.NbEdges(ic); ++j)
                    out.push_back(b.Edge(ic, j));
            return out;
        }

        bool IsSharingACorner(const TopTools_IndexedMapOfShape &a, const TopTools_IndexedMapOfShape &b) {
            for (int i = 1; i <= a.Extent(); ++i)
                if (b.Contains(a(i)))
                    return true;
            return false;
        }

        // the chains that meet at a corner, together: OCC blends their corner, so one way rounds them all
        std::vector<Group> GroupsOf(const BRepFilletAPI_LocalOperation &b, const std::vector<PickedEdge> &edges) {
            std::vector<std::vector<int>> contours;
            std::vector<TopTools_IndexedMapOfShape> corners;
            for (int ic = 1; ic <= b.NbContours(); ++ic) {
                std::vector<int> joined{ic};
                TopTools_IndexedMapOfShape mine;
                for (int j = 1; j <= b.NbEdges(ic); ++j)
                    TopExp::MapShapes(b.Edge(ic, j), TopAbs_VERTEX, mine);
                for (size_t g = contours.size(); g-- > 0;)
                    if (IsSharingACorner(corners[g], mine)) {
                        joined.insert(joined.end(), contours[g].begin(), contours[g].end());
                        for (int i = 1; i <= corners[g].Extent(); ++i)
                            mine.Add(corners[g](i));
                        contours.erase(contours.begin() + (std::ptrdiff_t)g);
                        corners.erase(corners.begin() + (std::ptrdiff_t)g);
                    }
                contours.push_back(std::move(joined));
                corners.push_back(std::move(mine));
            }
            std::vector<Group> groups(contours.size());
            for (size_t g = 0; g < contours.size(); ++g) {
                groups[g].chain = ChainsOf(b, contours[g]);
                for (size_t k = 0; k < edges.size(); ++k)
                    if (std::ranges::find(contours[g], b.Contour(edges[k].edge)) != contours[g].end())
                        groups[g].picked.push_back(k);
            }
            return groups;
        }

        // a face on a surface the solid had (a feature's wall run through the rounding) is that face's: the copy's rounding
        // may number one there (the filled feature), and a merge keeps the first face's id; only faces without an id or with
        // this call's are named so, the solid's own keep theirs (two faces on one plane)
        void NamedAfterTheSolid(const TopoDS_Shape &result, const TopoDS_Shape &solid, const std::string &scope, double size) {
            for (TopExp_Explorer f(result, TopAbs_FACE); f.More(); f.Next()) {
                const std::string id = IdOf(f.Current());
                if (!id.empty() && !id.starts_with(scope + "."))
                    continue;
                for (TopExp_Explorer g(solid, TopAbs_FACE); g.More(); g.Next())
                    if (!IdOf(g.Current()).empty() && IsOnOneSurface(TopoDS::Face(f.Current()), TopoDS::Face(g.Current()), size)) {
                        SetIdOf(f.Current(), IdOf(g.Current()));
                        if (netgen::OCCGeometry::HaveProperties(g.Current()))
                            netgen::OCCGeometry::GetProperties(f.Current()).Merge(netgen::OCCGeometry::GetProperties(g.Current()));
                        break;
                    }
            }
        }

        // an edge the copy near the features does not hold as it was (OCC 1808: every edge of a thin-walled box, the strips
        // running past the walls) cannot be rounded there: an error naming it
        std::vector<PickedEdge> FoundOn(const std::string &call, const TopoDS_Shape &shape, const std::vector<PickedEdge> &edges,
                                        const std::vector<size_t> &which, double size) {
            TopTools_IndexedDataMapOfShapeListOfShape owners;
            TopExp::MapShapesAndUniqueAncestors(shape, TopAbs_EDGE, TopAbs_FACE, owners);
            std::vector<PickedEdge> out(edges.size());
            for (size_t k : which) {
                const std::optional<PickedEdge> again = FoundAgain(edges[k], owners, size);
                if (!again)
                    throw std::invalid_argument(call + ": px3 cannot round " + edges[k].id + " near the features beside it (the faces "
                                                "filled in around it no longer hold it); a smaller size may fit");
                out[k] = *again;
            }
            return out;
        }

        // the user's idea: OCC rounds a copy of the solid near the group with the features in its strip filled in (the faces
        // extended); what it took away and added, less the features' columns, is cut from and fused to the solid: holes run
        // through the rounding, bosses stay whole, a face run past is rounded as if it went on
        template <class Builder, class Add>
        TopoDS_Shape RoundedNearFeatures(const std::string &call, const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges,
                                         const std::vector<size_t> &which, const std::string &scope, const Reach &reach, Add add, int &numbered) {
            const double size = LargestCoordinate(solid);
            const std::vector<PickedEdge> here = FoundOn(call, solid, edges, which, size);
            Builder probe(solid);
            add(probe, here, which);
            std::vector<int> contours(probe.NbContours());
            std::iota(contours.begin(), contours.end(), 1);
            const std::vector<TopoDS_Edge> chain = ChainsOf(probe, contours);
            const Band band = BandsOf(solid, {chain}, reach, true).front();
            const TopoDS_Shape copy = NearCopy(solid, chain, reach.size, band);
            const std::vector<PickedEdge> onCopy = FoundOn(call, copy, here, which, size);
            Builder b(copy);
            add(b, onCopy, which);
            if (!Builds(b, copy))
                throw std::invalid_argument(call + ": OCC cannot make the chains through " + Ids(edges, which) +
                                            ", not even with the features beside them filled in; a smaller size may fit");
            PropagateProperties(b, copy);
            NumberRounds(b, onCopy, which, scope, numbered);
            const TopoDS_Shape took = Without(Subtract({copy, b.Shape()}, false), band);
            const TopoDS_Shape added = Without(Subtract({b.Shape(), copy}, false), band);
            TopoDS_Shape result = solid;
            if (TopExp_Explorer(took, TopAbs_SOLID).More())
                result = Subtract({result, took}, false);
            if (TopExp_Explorer(added, TopAbs_SOLID).More())
                result = Unify({result, added}, false);
            if (!TopExp_Explorer(result, TopAbs_SOLID).More())
                throw std::invalid_argument(call + ": the rounding of " + Ids(edges, which) + " takes the whole part; a smaller size may fit");
            NamedAfterTheSolid(result, solid, scope, size);
            if (!IsSound(result, solid))
                throw std::invalid_argument(call + ": the rounding of " + Ids(edges, which) + " near the features beside it leaves the solid broken");
            return result;
        }

        // a group whose strip runs off a plane beside it (a hole, a boss, a slot, a face run past) or meets another group's is
        // rounded by px3's own way where every face beside it is a plane (OCC rounds it wrong or not at all: OCC 1177,
        // 1569), else it raises; the rest is OCC's, in one run
        template <class Builder, class Add>
        TopoDS_Shape Built(const std::string &call, const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, const std::string &scope,
                           const Reach &reach, Add add) {
            std::vector<size_t> all(edges.size());
            std::iota(all.begin(), all.end(), 0);
            Builder b(solid);
            try {
                add(b, edges, all);
            } catch (const Standard_Failure &e) {
                throw std::invalid_argument(call + ": OCC cannot take the edges " + Ids(edges, all) + ": " + e.GetMessageString());
            }
            const std::vector<Group> groups = GroupsOf(b, edges);
            std::vector<std::vector<TopoDS_Edge>> chains;
            for (const Group &g : groups)
                chains.push_back(g.chain);
            const std::vector<Band> bands = BandsOf(solid, chains, reach, false);
            std::vector<size_t> plain;
            for (size_t g = 0; g < groups.size(); ++g) {
                if (bands[g].isFlagged && bands[g].isOverrun)
                    throw std::invalid_argument(call + ": the rounding of " + Ids(edges, groups[g].picked) +
                                                " runs past the faces beside it; a smaller size may fit");
                if (bands[g].isFlagged && !bands[g].isFlat)
                    throw std::invalid_argument(call + ": the rounding of " + Ids(edges, groups[g].picked) +
                                                " reaches a feature beside it (a hole, a boss, a slot) where a face beside it is curved; px3 "
                                                "rounds edges near features only between flat faces");
                if (!bands[g].isFlagged)
                    plain.insert(plain.end(), groups[g].picked.begin(), groups[g].picked.end());
            }
            int numbered = 0;
            if (plain.size() == edges.size())
                return ByOCC<Builder>(call, solid, edges, all, scope, add, numbered);
            std::ranges::sort(plain);
            TopoDS_Shape result = plain.empty() ? solid : ByOCC<Builder>(call, solid, edges, plain, scope, add, numbered);
            for (size_t g = 0; g < groups.size(); ++g)
                if (bands[g].isFlagged)
                    result = RoundedNearFeatures<Builder>(call, result, edges, groups[g].picked, scope, reach, add, numbered);
            CheckedInFull(call, result);
            return result;
        }

        TopoDS_Vertex StartOf(const BRepFilletAPI_MakeFillet &b, int ic, int j) {
            if (j == 1)
                return b.FirstVertex(ic);
            TopoDS_Vertex shared;
            TopExp::CommonVertex(b.Edge(ic, j - 1), b.Edge(ic, j), shared);
            return shared;
        }

        // the point's place along the chain from its first vertex, as a fraction of the chain's length
        std::optional<double> RelativeAbscissa(const BRepFilletAPI_MakeFillet &b, int ic, const gp_Pnt &p) {
            double before = 0.0;
            for (int j = 1; j <= b.NbEdges(ic); ++j) {
                const TopoDS_Edge &e = b.Edge(ic, j);
                if (const std::optional<double> t = ParameterOn(e, p)) {
                    const double start = BRep_Tool::Parameter(StartOf(b, ic, j), e);
                    const double along = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(e), std::min(start, *t), std::max(start, *t));
                    return (before + along) / b.Length(ic);
                }
                before += LengthOf(e);
            }
            return std::nullopt;
        }

        // between the given radii OCC interpolates; before the first and after the last the radius stays, across the seam of
        // a closed chain it runs straight from the last to the first
        TColgp_Array1OfPnt2d RadiusLaw(std::vector<gp_Pnt2d> at, bool closed) {
            std::sort(at.begin(), at.end(), [](const gp_Pnt2d &a, const gp_Pnt2d &c) { return a.X() < c.X(); });
            const gp_Pnt2d first = at.front(), last = at.back();
            const double span = 1.0 - last.X() + first.X();
            const double seam = closed && span > 0.0 ? last.Y() + (first.Y() - last.Y()) * (1.0 - last.X()) / span : first.Y();
            if (first.X() > 0.0)
                at.insert(at.begin(), gp_Pnt2d(0.0, closed ? seam : first.Y()));
            if (last.X() < 1.0)
                at.push_back(gp_Pnt2d(1.0, closed ? seam : last.Y()));
            TColgp_Array1OfPnt2d law(1, (int)at.size());
            for (size_t k = 0; k < at.size(); ++k)
                law.SetValue((int)k + 1, at[k]);
            return law;
        }

        void CheckRadiiOnChains(const TopoDS_Shape &solid, const std::vector<PickedEdge> &edges, const std::vector<RadiusAt> &radii) {
            BRepFilletAPI_MakeFillet b(solid);
            for (const PickedEdge &e : edges)
                if (b.Contour(e.edge) == 0)
                    b.Add(e.edge);
            for (const RadiusAt &r : radii) {
                bool on = false;
                for (int ic = 1; ic <= b.NbContours() && !on; ++ic)
                    on = RelativeAbscissa(b, ic, r.point).has_value();
                if (!on)
                    throw std::invalid_argument("Fillet: the point (" + NumberText(r.point.X()) + ", " + NumberText(r.point.Y()) + ", " +
                                                NumberText(r.point.Z()) + ") lies on none of the chains; give points on the edges to round");
            }
        }

    }

    // tests only
    bool &RoundingCheckFull() {
        static bool on = false;
        return on;
    }

    TopoDS_Shape Filleted(const TopoDS_Shape &solid, const std::vector<PickedEdge> &given, double r, const std::string &scope) {
        const std::vector<PickedEdge> edges = WithCorners("Fillet", solid, given);
        return Built<BRepFilletAPI_MakeFillet>("Fillet", solid, edges, scope, Reach{r, true},
                                               [r](BRepFilletAPI_MakeFillet &b, const std::vector<PickedEdge> &picked, const std::vector<size_t> &which) {
            for (size_t k : which)
                if (b.Contour(picked[k].edge) == 0)
                    b.Add(r, picked[k].edge);
        });
    }

    TopoDS_Shape Filleted(const TopoDS_Shape &solid, const std::vector<PickedEdge> &given, const std::vector<RadiusAt> &radii,
                          const std::string &scope) {
        const std::vector<PickedEdge> edges = WithCorners("Fillet", solid, given);
        CheckRadiiOnChains(solid, edges, radii);
        double largest = 0.0;
        for (const RadiusAt &r : radii)
            largest = std::max(largest, r.r);
        return Built<BRepFilletAPI_MakeFillet>("Fillet", solid, edges, scope, Reach{largest, true},
                                               [&radii](BRepFilletAPI_MakeFillet &b, const std::vector<PickedEdge> &picked, const std::vector<size_t> &which) {
            for (size_t k : which)
                if (b.Contour(picked[k].edge) == 0)
                    b.Add(picked[k].edge);
            for (int ic = 1; ic <= b.NbContours(); ++ic) {
                std::vector<gp_Pnt2d> at;
                for (const RadiusAt &r : radii)
                    if (const std::optional<double> u = RelativeAbscissa(b, ic, r.point))
                        at.emplace_back(*u, r.r);
                if (at.empty()) {
                    std::vector<size_t> mine;
                    for (size_t k : which)
                        if (b.Contour(picked[k].edge) == ic)
                            mine.push_back(k);
                    throw std::invalid_argument("Fillet: the chain through " + Ids(picked, mine) + " has no radius; give a point on it "
                                                "with its radius");
                }
                b.SetRadius(RadiusLaw(at, b.Closed(ic)), ic, 1);
            }
        });
    }

    TopoDS_Shape Chamfered(const TopoDS_Shape &solid, const std::vector<PickedEdge> &given, double d, const std::optional<double> &d2,
                           const std::optional<double> &angle, const std::string &scope) {
        const std::vector<PickedEdge> edges = WithCorners("Chamfer", solid, given);
        const double other = angle ? d * std::tan(*angle * std::numbers::pi / 180.0) : d2.value_or(d);
        return Built<BRepFilletAPI_MakeChamfer>("Chamfer", solid, edges, scope, Reach{std::max(d, other), false},
                                                [d, &d2, &angle](BRepFilletAPI_MakeChamfer &b, const std::vector<PickedEdge> &picked, const std::vector<size_t> &which) {
            for (size_t k : which) {
                const PickedEdge &e = picked[k];
                if (b.Contour(e.edge) != 0)
                    continue;
                if (angle)
                    b.AddDA(d, *angle * std::numbers::pi / 180.0, e.edge, e.first);
                else if (d2)
                    b.Add(d, *d2, e.edge, e.first);
                else
                    b.Add(d, e.edge);
            }
        });
    }

}
