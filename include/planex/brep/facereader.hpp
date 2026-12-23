// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <optional>
#include <string>
#include <vector>

#include "planex/brep/readbody.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    // the file's (u, v) of a face in ours: (su u + shear v, sv v + ov), an angle run through quarter arcs first where isTurned;
    // or on a cone's sector (a plane's turned line's too) theta = su u, the distance from the tip s = coneStart + sv v and
    // the sector's point s (cos(theta sin), -sin(theta sin))
    class FaceReader {
        private:
            const ReadBody &body;
            const ReadFace &face;
            bool hasPictures = false;
            std::array<double, 4> range{};
            SurfaceMap map;
            double su = 1.0, sv = 1.0, shear = 0.0, ov = 0.0;
            std::array<bool, 2> isTurned{};
            bool isSector = false;
            double coneStart = 0.0, coneSine = 0.0;

            void Spindle(const AxisSystem &frame, double R, double r, double way, double start, const std::string &name);
            void Cone();
            BSplineMap BSplineOfFace();
            bool IsOwnKind();
            bool IsOwnExtrusion(double tol, double reach);
            bool IsTurnedLine(double tol, double reach);
            bool IsTurnedCircle(double tol);
            template <class F>
            std::array<double, 2> AnglesOver(const F &angleAt) const;
            std::array<double, 2> SweptRange(const std::string &name) const;
            std::array<double, 2> TubeRange() const;
            void SetCone(ConeMap cone);
            double MiddleOfWalk() const;
            double MiddleAngle() const;
            BSplineMap::PoleRow PoleRowNear(const Vector3 &p) const;

        public:
            FaceReader(const ReadBody &body, const ReadFace &face, const std::string &name);
            const SurfaceMap &Map() const { return map; }
            Vertex UV(const Vertex &q) const;
            // the surface's normal as the file has it is minus the map's
            bool IsFlipped() const { return su * sv < 0.0; }
            // turned: added to the picture's (u, v), whole turns
            std::optional<Edge> StoredPicture(const ReadPicture &picture, const Vertex &turned, const Vertex &a, const Vertex &b, bool isBesideBSpline, const std::string &name) const;
            // the surface unrolled: the map's (u, v), a cone's (angle about its axis, distance from its tip), any whole turn of
            // it a copy; near: the copy asked for
            Vertex Unrolled(const Vector3 &p, const Vertex &near) const;
            Vertex Rolled(const Vertex &w) const;
            // a whole turn per unrolled direction, 0 where the surface is not closed
            std::array<double, 2> Turns() const;
            // a row of the unrolled surface that is one point: the direction it runs in, where it lies, at the high end or the low
            struct Pole {
                size_t along = 0;
                double at = 0.0;
                bool isHigh = false;
                Vector3 point;
            };
            std::vector<Pole> Poles() const;
            // the pole within a file's tube of p
            std::optional<Pole> PoleAt(const Vector3 &p) const;
            // per use the unrolled points of its course (`ReadBody::CourseOf`), as the loop runs; empty for a pole's
            std::vector<std::vector<Vertex>> Walked(const std::vector<ReadUse> &loop) const;
            // the unrolled u from which the loop leaves a pole it reached at from: the way round it that keeps the face on its left
            double PastPole(const Pole &pole, double from, double to, bool isSameEdge) const;
            // the edge's own curve laid into the face's plane, from a to b as the edge runs; none on another surface or where the curve
            // leaves the plane
            std::optional<Edge> LaidPicture(const ReadCurve &curve, const Vertex &a, const Vertex &b) const;
            Vertex Corner(const Vector3 &p, const Vertex &near, bool isSingular) const;
            Vector3 SingularPoint(const Vector3 &p) const;
    };

}
