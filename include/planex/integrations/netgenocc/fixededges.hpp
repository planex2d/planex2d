// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <BRepTools_ReShape.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_DataMapOfShapeShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>

#include "planex/core/config.hpp"
#include "planex/core/vertex.hpp"
#include "planex/curves/edge.hpp"
#include "planex/integrations/netgenocc/presplit.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    class FixedEdges {
        public:
            // a part's fixed edge, forward, and the 2D points it starts and ends at
            struct Fixed {
                size_t part;
                TopoDS_Edge edge;
                Vertex start, end;
            };

        private:
            std::map<std::pair<double, double>, TopoDS_Vertex> cornerAt;
            double cornerTol = 0.0;
            std::vector<std::vector<size_t>> piecesOf;
            std::vector<size_t> cut;
            TopTools_DataMapOfShapeInteger fixedIndex;

            static std::pair<double, double> KeyOf2D(const Vertex &p) { return {p.x, p.y}; }
            std::map<std::pair<double, double>, TopoDS_Vertex>::const_iterator CornerNear(const Vertex &p) const;
            bool TakeCorner(size_t part, const TopoDS_Vertex &corner, const Vertex &p);
            bool HasOwnEnds(const Fixed &f) const;
            void TakeWhole(const Fixed &f, const TopoDS_Edge &made);
            bool IsSharingAFreeFormEdge() const;
            std::optional<TopoDS_Compound> ChainOf(const Fixed &f, std::vector<size_t> pieces) const;
            std::optional<TopoDS_Shape> RangePiece(const TopoDS_Edge &edge, const TopoDS_Edge &x) const;

        public:
            const std::vector<TopoDS_Shape> &parts;
            std::string where;
            TopTools_IndexedMapOfShape sources;
            std::vector<Fixed> fixed;
            std::vector<std::pair<Vertex, Vertex>> endsOf;
            std::vector<std::pair<TopoDS_Edge, bool>> edgeOf;
            // a made edge whose glued edge the export made two edges of (a closed spline): the second
            TopTools_DataMapOfShapeShape secondHalf;
            Handle(BRepTools_ReShape) toOwn = new BRepTools_ReShape;
            TopTools_DataMapOfShapeShape own;
            std::vector<PreSplitSwap> swaps;
            std::vector<PreSplitSwap> toRebuild;
            // the corners CloseGaps moved an edge's end onto
            std::vector<Vertex> movedTo;

            FixedEdges(const std::vector<TopoDS_Shape> &parts, std::string where) : parts(parts), where(std::move(where)) {}
            static std::optional<size_t> FixedIndexOf(const Edge &e);
            static std::optional<size_t> SourceIndexOf(const Edge &e);
            void Tag(size_t part, Wire &w, const std::vector<TopoDS_Edge> &edges, const std::vector<bool> &isFixed);
            bool CloseGaps(std::vector<Wire> &regions, const std::vector<size_t> &partOf, double gap, bool inLengths);
            void Sources(const Wire &glued, const std::vector<Wire> &regions);
            bool TakeFixed();
            void KeepCurvesOfCutEdges();
            bool IsMovedTo(const Vertex &p) const {
                return std::any_of(movedTo.begin(), movedTo.end(), [&](const Vertex &m) { return m.IsClose(p, Tol(NormInf(p))); });
            }
    };

}
