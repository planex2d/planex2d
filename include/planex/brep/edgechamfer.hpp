// SPDX-FileCopyrightText: 2026 Sebastian Hirnschall
// SPDX-License-Identifier: LGPL-2.1-or-later

#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "planex/brep/bsplinemap.hpp"
#include "planex/brep/ssi/cutpoint.hpp"
#include "planex/brep/surfacemap.hpp"
#include "planex/core/vector3.hpp"
#include "planex/curves/curve.hpp"
#include "planex/curves/edge.hpp"

namespace planex2d {

    // the chamfer of an edge between two faces of any kind. Its border on a face: for each point E of the edge, tangent T, the
    // point X on the face with (X - E) . T = 0 and |X - E| the length. Between two borders the straight lines of one E: a
    // B-spline face of degree 1 across, U along the edge (near its arc length), V = 0 on a, V = 1 on b
    class EdgeChamfer {
        public:
            // x, d1, d2: the border's point and its derivatives along the edge's arc length; advance: how fast x moves along T
            // as E does, 0 or below where the border folds
            struct Border {
                Vector3 x, d1, d2;
                double advance = 1.0;
            };

        private:
            SurfaceMap a, b;
            std::array<double, 2> lengths, sides{1.0, 1.0};
            Curve<double, Vector3> guide;
            std::array<Curve<double, Vector3>, 2> borders;
            BSplineMap face;
            bool isClosed = false;
            double start = 0.0, end = 0.0;

            ssi::CutPoint EdgeAt(double s) const;
            ssi::CutPoint EdgeOpposite(const Vector3 &p, double s) const;
            double GuideParam(const Vector3 &p) const;

        public:
            // edge: points of the edge in order along it; into: from the first towards each face's material; before, after: how
            // many of the first and last points lie beyond the edge's own ends
            EdgeChamfer(SurfaceMap a, SurfaceMap b, const std::array<double, 2> &lengths, const std::array<Vector3, 2> &into, const std::vector<ssi::CutPoint> &edge,
                        size_t before, size_t after, bool isClosed, const std::string &named);

            const BSplineMap &Face() const { return face; }
            double Start() const { return start; }
            double End() const { return end; }
            std::optional<Border> BorderAt(const ssi::CutPoint &e, size_t side) const;
            // the border's point opposite a point of the edge
            std::optional<Vector3> PointOpposite(const Vector3 &p, size_t side) const;
            // whether p lies farther from the edge, across it, than the border on its side
            bool IsPast(const Vector3 &p, size_t side) const { return Norm(p - EdgeOpposite(p, GuideParam(p)).x) > lengths[side]; }
            // the border's point s further along the edge than its point p
            Vector3 Further(const Vector3 &p, size_t side, double s) const;
            // the first point where the border, walked from the edge's middle past its start (isStart) or its end, meets the
            // surface and accept holds; raised where the border runs in the surface
            template <class Accept>
            std::optional<Vector3> EndOn(const SurfaceMap &ending, size_t side, bool isStart, const Accept &isAccepted) const {
                for (const Vector3 &p : CrossingsOn(ending, side, isStart))
                    if (isAccepted(p))
                        return p;
                return std::nullopt;
            }
            std::vector<Vector3> CrossingsOn(const SurfaceMap &ending, size_t side, bool isStart) const;
            // the border from one of its points to another (the same: once round a closed one) in the (u, v) of a face lying on its
            // surface
            std::optional<Edge> PictureOn(const SurfaceMap &on, size_t side, const Vector3 &from, const Vector3 &to, bool isWhole = false) const;
    };

}
