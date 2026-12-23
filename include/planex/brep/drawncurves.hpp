// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "planex/brep/boolean3d.hpp"
#include "planex/brep/edge3d.hpp"
#include "planex/brep/face3d.hpp"
#include "planex/brep/shape3d.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/bbox3.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/edge.hpp"
#include "planex/wire/wire.hpp"

namespace planex2d {

    // the picture's pieces between its crossings with the lines, on its exact curve
    std::vector<Edge> PiecesBetween(const Edge &picture, const std::vector<Line> &lines);

    // the pictures cut where the face's own turn of its surface begins, each piece moved into it
    std::vector<Edge> InTurnOf(const Face3d &f, std::vector<Edge> pictures);

    // one curve in space and its pictures in the faces it lies in
    class DrawnCurve {
        private:
            Edge3d edge;
            std::array<Vector3, 2> ends;
            std::optional<Curve<double, Vector3>> inSpace;
            bool isSpaceCurveMade = false;

            Vector3 PointAt(int k) const;
            std::optional<Edge> Carried(const SurfaceMap &map) const;
            std::vector<double> PolesOn(const SurfaceMap &map) const;
            std::optional<std::vector<Edge>> StraightOrRound(const SurfaceMap &map) const;
            std::optional<Edge> StraightOrRound(const SurfaceMap &map, double from, double to) const;
            std::optional<Edge> AsCut(const SurfaceMap &map) const;
            // both of the curve in space, once made
            std::optional<std::vector<Edge>> ByPoles(const PlaneMap &plane) const;
            std::optional<std::vector<Edge>> Fitted(const SurfaceMap &map) const;

        public:
            DrawnCurve(const Shape3d &curves, uint32_t e);
            // none where the curve does not lie in the face's surface over its whole length; each picture in the turn of the surface
            // that holds the face's own
            std::optional<std::vector<Edge>> PicturesOn(const Face3d &f);
            bool LiesIn(const SurfaceMap &map) const;
            BBox3 Box() const { return edge.TightBox(); }
    };

    // the wire's edges where they lie in space, with their properties
    Shape3d CurvesInPlane(const Wire &w);

    // made: the edges the curves made, with the curves' properties; missed: the curves that lie on no face
    struct CurveImprint {
        Shape3d shape;
        std::vector<uint32_t> made;
        std::vector<uint32_t> missed;
    };
    CurveImprint ImprintedAlong(const Shape3d &a, const Shape3d &curves, const std::string &call);
    // each solid whole, then each surface in the pieces the curves separate; body: the solid's index, a surface's shell's after them
    std::vector<SplitPiece> PiecesAlong(const CurveImprint &imprint, const std::string &call);

}
