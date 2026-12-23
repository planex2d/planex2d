// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "planex/brep/curve3d.hpp"
#include "planex/brep/readbody.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/edge.hpp"
#include "planex/curves/spline.hpp"

namespace planex2d {

    class EdgeReader {
        public:
            struct Use {
                const SurfaceMap *map = nullptr;
                Vertex start, end;
                std::optional<Edge> stored;
            };

        private:
            const ReadCurve &curve;
            Vector3 start, end;
            std::vector<const SurfaceMap *> maps;
            double tolerance = 0.0;
            bool isLine = false, isCircle = false;
            Vector3 centre, normal, x;
            double radius = 0.0, sweep = 0.0;

            std::optional<std::pair<Vector3, Vector3>> CommonAxis() const;
            Vector3 StoredAt(double t) const;
            // none where the surfaces' cut lies farther from the stored curve than the tube
            std::optional<Vector3> CutAt(double t) const;
            // the edge's points at equal fractions, for all its uses: the cut of its surfaces, or the stored curve all along
            struct Course {
                std::vector<Vector3> at;
                bool isStored = false;
            };
            void Refine(Course &course, size_t n) const;
            std::optional<Edge> ClosedForm(const Use &u) const;
            std::array<bool, 2> TouchingEnds() const;
            bool IsStoredLoose(const std::vector<Use> &uses) const;
            std::pair<Spline, double> Through(const Use &u, size_t chords, Course &course) const;
            std::optional<Edge> CutBetween(const Use &u, Course &course) const;

        public:
            EdgeReader(const ReadCurve &curve, const Vector3 &start, const Vector3 &end, std::vector<const SurfaceMap *> maps, double tolerance);

            std::vector<Edge> Pictures(const std::vector<Use> &uses, const std::string &name) const;
            Curve3d FreeCurve() const;
    };

}
