// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <BRepAdaptor_Curve.hxx>
#include <TopoDS_Edge.hxx>

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    class EdgeReader {
        public:
            struct Use {
                const SurfaceMap *map = nullptr;
                Vertex start, end;
                std::optional<Edge> stored;
            };

        private:
            BRepAdaptor_Curve curve;
            Vector3 start, end;
            std::vector<const SurfaceMap *> maps;
            bool isLine = false, isCircle = false;
            Vector3 centre, normal, x;
            double radius = 0.0, sweep = 0.0;

            std::optional<std::pair<Vector3, Vector3>> CommonAxis() const;
            Vector3 PointAtFraction(double t) const;
            std::optional<Edge> ClosedForm(const Use &u) const;

        public:
            EdgeReader(const TopoDS_Edge &e, const Vector3 &start, const Vector3 &end, std::vector<const SurfaceMap *> maps);

            std::vector<Edge> Pictures(const std::vector<Use> &uses, const std::string &name) const;
            Curve3d FreeCurve() const;
    };

}
