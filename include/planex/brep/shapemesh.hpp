// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstdint>
#include <map>
#include <vector>

#include "planex/brep/shape3d.hpp"
#include "planex/core/vector3.hpp"
#include "planex/core/vertex.hpp"
#include "planex/shape/face.hpp"

namespace planex2d {

    // tolerance: the most a triangle or an edge's segment lies off its surface or curve, a length, or where isRelative a fraction of the
    // edge's own box, a face's for its inside; angle: the most a segment turns, in degrees
    struct MeshFineness {
        double tolerance = 0.01;
        bool isRelative = true;
        double angle = 28.65;
    };

    // a shape in triangles, for views and STL: each 3D edge is divided once and both its faces use its points, so a solid's mesh is closed
    class ShapeMesh {
        public:
            // points: counterclockwise seen from outside the material (from the side a sheet's face points to); uv: each corner in the
            // face's own (u, v); normals: the surface's at each corner, out of the material
            struct Triangle {
                std::array<uint32_t, 3> points;
                uint32_t face = 0;
                std::array<Vertex, 3> uv;
                std::array<Vector3, 3> normals;
            };

            // an edge's points: their fractions along the curve's parameter, 0 and 1 its vertices
            struct EdgeRun {
                std::vector<double> at;
                std::vector<uint32_t> points;
            };

        private:
            std::vector<Vector3> points;
            std::vector<Triangle> triangles;
            std::vector<std::vector<uint32_t>> edgePoints;
            std::vector<uint32_t> leftOut;
            double worst = 1.0;

            // places: per segment to divide its number of parts
            EdgeRun Divided(const EdgeRun &run, const std::map<uint32_t, uint32_t> &places, const Edge3d &edge);

        public:
            ShapeMesh(const Shape3d &shape, const MeshFineness &fineness);
            // flat faces, each with its own points
            ShapeMesh(const std::vector<Face> &faces, const MeshFineness &fineness);

            // the shape's vertices first, in its order
            const std::vector<Vector3> &Points() const { return points; }
            // in the order of the shape's faces
            const std::vector<Triangle> &Triangles() const { return triangles; }
            // per 3D edge its points from start to end
            const std::vector<std::vector<uint32_t>> &EdgePoints() const { return edgePoints; }
            // the faces that have no triangles
            const std::vector<uint32_t> &LeftOut() const { return leftOut; }
            // 1 where every triangle's bound is within the tolerance and the angle, else the largest share by which one is over
            double Worst() const { return worst; }
            // of the closed meshes, by the triangles
            double Volume() const;
    };

}
