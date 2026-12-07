// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <chrono>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Geom_Curve.hxx>
#include <TopTools_DataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>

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
    };
    PreSplitCounts &PreSplitCounted();
    // tests only: off leaves every curved surface to OCC, so that a Boolean is pre-split in part (its planes)
    bool &PreSplitCurvedSurfaces();
    // tests only: on checks the parts each step changed with OCC's full check, and raises on one left invalid that the step's
    // own check let through
    bool &PreSplitCheckParts();
    double SecondsSince(std::chrono::steady_clock::time_point since);

    // the parts as the pre-split hands them on, and what each solid, face, edge and corner of the given ones became
    struct PreSplitParts {
        std::vector<TopoDS_Shape> parts;
        TopTools_DataMapOfShapeListOfShape images;
    };
    PreSplitParts PreSplit(const std::vector<TopoDS_Shape> &parts);
    TopTools_DataMapOfShapeListOfShape PreSplitTogether(TopTools_ListOfShape &objects, TopTools_ListOfShape &tools);

    // inside the pre-split: a part's shape and what takes its place; the parts' faces on one surface, each with its part
    struct PreSplitSwap {
        size_t part;
        TopoDS_Shape from, to;
    };
    using FacesOfParts = std::vector<std::pair<size_t, TopoDS_Face>>;
    std::optional<std::vector<PreSplitSwap>> CurvedSwaps(const std::vector<TopoDS_Shape> &parts, const FacesOfParts &faces,
                                                             const std::vector<std::optional<UVMap>> &maps, double q, size_t &pieces);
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
