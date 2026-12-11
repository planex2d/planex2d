// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <chrono>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Geom_Curve.hxx>
#include <Standard_Failure.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_DataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopTools_MapOfShape.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>

#include "planex/core/config.hpp"
#include "planex/integrations/netgenocc/onesurface.hpp"

namespace planex2d {

    struct PreSplitCounts {
        size_t planes = 0;
        size_t faces = 0;
        size_t pieces = 0;
        size_t leftToOCC = 0;
        double seconds = 0.0;
        double surfacesSeconds = 0.0;
        double splitSeconds = 0.0;
        double reshapeSeconds = 0.0;
        double applySeconds = 0.0;
        double stepSeconds = 0.0;
        double followSeconds = 0.0;
        double curvesSeconds = 0.0;
        double historySeconds = 0.0;
        std::string why;
        std::vector<std::string> reasons;

        // a session keeps its first reasons only, to look at; leftToOCC counts them all
        static constexpr size_t keptReasons = 1000;
        void CountLeftToOCC() {
            ++leftToOCC;
            if (reasons.size() < keptReasons)
                reasons.push_back(why);
        }
        // a later task's counts on top: its reason the latest where it has one
        void Add(const PreSplitCounts &later) {
            planes += later.planes;
            faces += later.faces;
            pieces += later.pieces;
            leftToOCC += later.leftToOCC;
            seconds += later.seconds;
            surfacesSeconds += later.surfacesSeconds;
            splitSeconds += later.splitSeconds;
            reshapeSeconds += later.reshapeSeconds;
            applySeconds += later.applySeconds;
            stepSeconds += later.stepSeconds;
            followSeconds += later.followSeconds;
            curvesSeconds += later.curvesSeconds;
            historySeconds += later.historySeconds;
            if (!later.why.empty())
                why = later.why;
            for (const std::string &r : later.reasons)
                if (reasons.size() < keptReasons)
                    reasons.push_back(r);
        }
    };
    PreSplitCounts &PreSplitCounted();

    // the warnings of one task held while it runs, the ones held before again afterwards
    struct HeldWarnings {
        std::vector<std::string> *before;

        explicit HeldWarnings(std::vector<std::string> &texts) : before(heldWarnings) { heldWarnings = &texts; }
        ~HeldWarnings() { heldWarnings = before; }
    };

    // f(k) for each k < n on planex's threads where it runs on them, else in order; inside one of their tasks too: its thread
    // runs the others' tasks while it waits. Each task's warnings and counts its own (its thread may run another's task
    // meanwhile), passed on afterwards in the order of k
    void ForEachIndexOf(size_t n, void (*f)(void *, size_t), void *of);
    template <class F>
    void ForEachIndex(size_t n, F f) {
        ForEachIndexOf(n, [](void *of, size_t k) { (*static_cast<F *>(of))(k); }, &f);
    }
    // tests only: off leaves every curved surface to OCC, so that a Boolean is pre-split in part (its planes)
    bool &PreSplitCurvedSurfaces();
    // tests only: on checks the parts each step changed with OCC's full check, and raises on one left invalid that the step's
    // own check let through
    bool &PreSplitCheckParts();
    double SecondsSince(std::chrono::steady_clock::time_point since);

    // the parts as the pre-split hands them on, and what each solid, face, edge and corner of the given ones became; the faces
    // on the planes it split, each with its plane's number
    struct PreSplitParts {
        std::vector<TopoDS_Shape> parts;
        TopTools_DataMapOfShapeListOfShape images;
        TopTools_DataMapOfShapeInteger planeOf;
    };
    PreSplitParts PreSplit(const std::vector<TopoDS_Shape> &parts);
    PreSplitParts PreSplitTogether(TopTools_ListOfShape &objects, TopTools_ListOfShape &tools);
    std::optional<TopoDS_Shape> SplitFace(const TopoDS_Face &face, const TopoDS_Shape &part, const TopoDS_Compound &curves);

    // OCC failing on the pre-split's pieces (it raises, or its result fails works) runs once more on the parts as given; where
    // that works the cause is the pre-split's: counted, and the tests raise it; where OCC fails on the parts as given too,
    // that is OCC's own and goes on as it comes. run copies the parts for OCC itself: OCC's normal mode changes its
    // arguments, and the pieces share the copies' edges
    template <class Run, class Works>
    auto WithPreSplitOrWhole(Run run, Works works) {
        if (!config::state->occ_fuse_pre_split)
            return run(false);
        std::string why;
        try {
            auto out = run(true);
            if (works(out))
                return out;
            why = "OCC's result on the pre-split's pieces failed its check";
        } catch (const Standard_Failure &x) {
            why = std::string("OCC failed on the pre-split's pieces: ") + x.GetMessageString();
        } catch (const std::runtime_error &x) {
            why = std::string("OCC failed on the pre-split's pieces: ") + x.what();
        }
        auto whole = run(false);
        if (!works(whole))
            return whole;
        if (PreSplitCheckParts())
            throw std::runtime_error(why);
        PreSplitCounts &counts = PreSplitCounted();
        counts.why = why;
        counts.CountLeftToOCC();
        return whole;
    }

    template <class Run>
    auto WithPreSplitOrWhole(Run run) {
        return WithPreSplitOrWhole(run, [](const auto &) { return true; });
    }

    // inside the pre-split: a part's shape and what takes its place; the parts' faces on one surface, each with its part
    struct PreSplitSwap {
        size_t part;
        TopoDS_Shape from, to;
    };
    using FacesOfParts = std::vector<std::pair<size_t, TopoDS_Face>>;
    using CurvesOfParts = std::vector<std::pair<size_t, TopoDS_Edge>>;

    // a part's edges with the faces that hold them and its corners with the edges that hold them, as
    // TopExp::MapShapesAndUniqueAncestors makes them; byFaces: every edge and corner of the part lies in a face, so a step
    // changes the maps only at the faces it rebuilds
    class AncestorMaps {
        private:
            void Drop(const TopoDS_Shape &face);
            void Add(const TopoDS_Shape &face);

        public:
            TopTools_IndexedDataMapOfShapeListOfShape facesOf, edgesOf;
            TopTools_MapOfShape faces;
            bool byFaces = false;

            void Map(const TopoDS_Shape &part);
            void FacesHolding(const TopoDS_Shape &s, TopTools_IndexedMapOfShape &into) const;
            void Replace(const std::vector<TopoDS_Shape> &old, const std::vector<TopoDS_Shape> &now);
    };

    std::optional<std::vector<PreSplitSwap>> CurvedSwaps(const std::vector<TopoDS_Shape> &parts, const std::vector<AncestorMaps> &ancestors,
                                                         const FacesOfParts &faces, const std::vector<std::optional<UVMap>> &maps,
                                                         const CurvesOfParts &curves, double q, size_t &pieces);
    TopoDS_Shape PieceCopyOf(const TopoDS_Face &piece);
    bool IsSameSense(const TopoDS_Edge &e, const TopoDS_Edge &x);

    double ParameterOn(const Handle(Geom_Curve) &c, double f, double l, const gp_Pnt &p);
    // ta < tb on the curve; against: the piece runs from tb to ta
    struct CurveRange {
        double ta, tb;
        bool against;
    };
    std::optional<CurveRange> RangeOn(const Handle(Geom_Curve) &c, double f, double l, double tolerance, const gp_Pnt &a, const gp_Pnt &b,
                                      const gp_Pnt &m);

    // what a shape of the parts given to the pre-split became in the builder's result: its pieces' images there, or a
    // piece itself where the builder left it as it was
    template <class Builder>
    class ThroughPreSplit {
        private:
            const TopTools_DataMapOfShapeListOfShape &images;
            Builder &builder;

        public:
            ThroughPreSplit(const TopTools_DataMapOfShapeListOfShape &images, Builder &builder) : images(images), builder(builder) {}
            TopTools_ListOfShape Modified(const TopoDS_Shape &s) const {
                const TopTools_ListOfShape *now = images.Seek(s);
                if (!now)
                    return builder.Modified(s);
                TopTools_ListOfShape out;
                for (const TopoDS_Shape &m : *now) {
                    const TopTools_ListOfShape &later = builder.Modified(m);
                    for (const TopoDS_Shape &x : later)
                        out.Append(x);
                    if (later.IsEmpty() && !m.IsSame(s) && !builder.IsDeleted(m))
                        out.Append(m);
                }
                return out;
            }
            TopTools_ListOfShape Generated(const TopoDS_Shape &s) const {
                const TopTools_ListOfShape *now = images.Seek(s);
                if (!now)
                    return builder.Generated(s);
                TopTools_ListOfShape out;
                for (const TopoDS_Shape &m : *now)
                    for (const TopoDS_Shape &g : builder.Generated(m))
                        out.Append(g);
                return out;
            }
    };

}
